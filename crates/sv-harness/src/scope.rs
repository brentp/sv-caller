//! Index scopes: which whole contigs the aligner can see.
//!
//! A scope changes alignments (MAPQ, donor availability, interchromosomal
//! testability), so its [`ScopedReference::id`] is part of every case's identity
//! and results from different scopes are never combined.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::error::{Error, Result, invalid, io_err};
use crate::reference::{Reference, hex};

/// Which contigs an index covers.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ScopeSpec {
    /// These whole contigs.
    Contigs(Vec<String>),
    /// Every contig in the reference.
    All,
}

impl ScopeSpec {
    /// Parse `chr19`, `chr19,chr22` or `all`.
    pub fn parse(text: &str) -> Result<Self> {
        if text == "all" {
            return Ok(Self::All);
        }
        let contigs: Vec<String> = text
            .split(',')
            .filter(|c| !c.is_empty())
            .map(str::to_owned)
            .collect();
        if contigs.is_empty() {
            return Err(invalid("scope", "no contigs given"));
        }
        Ok(Self::Contigs(contigs))
    }

    /// Short human-readable label, such as `chr19` or `all`.
    pub fn label(&self) -> String {
        match self {
            Self::All => "all".into(),
            Self::Contigs(c) if c.len() <= 3 => c.join("+"),
            Self::Contigs(c) => format!("{}contigs", c.len()),
        }
    }
}

/// Files bwa-mem3 needs to load an index.
const INDEX_SUFFIXES: &[&str] = &[".bwt.2bit.64", ".amb", ".ann", ".pac"];

/// A FASTA holding exactly one scope, with the index prefix that goes with it.
///
/// Whole contigs keep their names, so VCF coordinates need no translation. The
/// filename includes the source fingerprint because shared-memory index segments
/// are keyed by basename: two different `chr19.fa` files would otherwise collide.
#[derive(Debug, Clone)]
pub struct ScopedReference {
    spec: ScopeSpec,
    reference: Reference,
    id: String,
}

impl ScopedReference {
    /// Create (or reuse) the scope's FASTA under `work_dir/scopes`.
    pub fn prepare(
        source: &Reference,
        spec: ScopeSpec,
        work_dir: impl AsRef<Path>,
    ) -> Result<Self> {
        let dir = work_dir.as_ref().join("scopes");
        std::fs::create_dir_all(&dir).map_err(io_err(&dir))?;

        let mut h = Sha256::new();
        h.update(source.fingerprint());
        if let ScopeSpec::Contigs(contigs) = &spec {
            for c in contigs {
                if source.contig_len(c).is_none() {
                    return Err(invalid(
                        "scope",
                        format!("{c} is not in {}", source.path().display()),
                    ));
                }
                h.update(c);
                h.update([0]);
            }
        }
        let hash = hex(&h.finalize())[..12].to_owned();
        let stem = source
            .path()
            .file_stem()
            .map_or_else(|| "reference".into(), |s| s.to_string_lossy().into_owned());
        let id = format!("{stem}.{}.{hash}", spec.label());
        let fasta = dir.join(format!("{id}.fa"));
        let fai = PathBuf::from(format!("{}.fai", fasta.display()));

        if !fasta.exists() || !fai.exists() {
            match &spec {
                ScopeSpec::All => link_all(source, &fasta, &fai)?,
                ScopeSpec::Contigs(contigs) => write_subset(source, contigs, &fasta, &fai)?,
            }
        }
        Ok(Self {
            reference: Reference::open(&fasta)?,
            spec,
            id,
        })
    }

    pub fn spec(&self) -> &ScopeSpec {
        &self.spec
    }

    /// Stable identity: source stem, scope label and hash. Also the file stem.
    pub fn id(&self) -> &str {
        &self.id
    }

    pub fn reference(&self) -> &Reference {
        &self.reference
    }

    /// The index prefix, which is the scope's FASTA path.
    pub fn index_prefix(&self) -> &Path {
        self.reference.path()
    }

    /// Required index files that do not exist yet.
    pub fn missing_index_files(&self) -> Vec<PathBuf> {
        INDEX_SUFFIXES
            .iter()
            .map(|s| PathBuf::from(format!("{}{s}", self.index_prefix().display())))
            .filter(|p| !p.is_file())
            .collect()
    }

    /// The command that builds this scope's index.
    pub fn index_command(&self, bwa_mem3: &Path) -> String {
        format!(
            "{} index {}",
            bwa_mem3.display(),
            self.index_prefix().display()
        )
    }

    /// Build the index with the `bwa-mem3` CLI, unless it already exists. The
    /// crate cannot build indexes, so this is a separate explicit setup step.
    pub fn build_index(&self, bwa_mem3: &Path) -> Result<()> {
        if self.missing_index_files().is_empty() {
            return Ok(());
        }
        let status = Command::new(bwa_mem3)
            .arg("index")
            .arg(self.index_prefix())
            .status()
            .map_err(io_err(bwa_mem3))?;
        if !status.success() {
            return Err(Error::Index(format!(
                "`{}` failed: {status}",
                self.index_command(bwa_mem3)
            )));
        }
        let missing = self.missing_index_files();
        if !missing.is_empty() {
            return Err(Error::Index(format!(
                "index build finished but files are missing: {missing:?}"
            )));
        }
        Ok(())
    }

    /// Estimated bytes needed to load the index: the FM-index, plus the 2-bit
    /// reference that bwa-mem3 unpacks to one byte per base on both strands.
    pub fn estimated_index_bytes(&self) -> Option<u64> {
        let size = |suffix: &str| {
            std::fs::metadata(format!("{}{suffix}", self.index_prefix().display()))
                .ok()
                .map(|m| m.len())
        };
        Some(size(".bwt.2bit.64")? + 8 * size(".pac")?)
    }

    /// Refuse to load an index that would not fit in available memory.
    pub fn check_memory(&self) -> Result<()> {
        let (Some(need), Some(avail)) = (self.estimated_index_bytes(), available_memory_bytes())
        else {
            return Ok(());
        };
        if need > avail {
            return Err(Error::Index(format!(
                "scope {} needs about {:.1} GB to load but only {:.1} GB is available; \
                 use a smaller scope, or free memory",
                self.id,
                need as f64 / 1e9,
                avail as f64 / 1e9
            )));
        }
        Ok(())
    }
}

fn write_subset(source: &Reference, contigs: &[String], fasta: &Path, fai: &Path) -> Result<()> {
    const WIDTH: u64 = 60;
    let tmp = fasta.with_extension("fa.tmp");
    let mut out = BufWriter::new(File::create(&tmp).map_err(io_err(&tmp))?);
    let mut index = String::new();
    let mut offset = 0u64;
    for contig in contigs {
        let len = source
            .contig_len(contig)
            .ok_or_else(|| invalid("scope", format!("{contig} is not in the reference")))?;
        let head = format!(">{contig}\n");
        out.write_all(head.as_bytes()).map_err(io_err(&tmp))?;
        offset += head.len() as u64;
        index += &format!("{contig}\t{len}\t{offset}\t{WIDTH}\t{}\n", WIDTH + 1);
        let mut pos = 0;
        while pos < len {
            let end = (pos + WIDTH).min(len);
            out.write_all(&source.fetch(contig, pos, end)?)
                .map_err(io_err(&tmp))?;
            out.write_all(b"\n").map_err(io_err(&tmp))?;
            offset += end - pos + 1;
            pos = end;
        }
    }
    out.flush().map_err(io_err(&tmp))?;
    drop(out);
    std::fs::rename(&tmp, fasta).map_err(io_err(fasta))?;
    std::fs::write(fai, index).map_err(io_err(fai))
}

/// The `all` scope is the source itself; link it so the index lands in the work
/// directory rather than next to someone else's reference.
fn link_all(source: &Reference, fasta: &Path, fai: &Path) -> Result<()> {
    let target = std::fs::canonicalize(source.path()).map_err(io_err(source.path()))?;
    if !fasta.exists() {
        std::os::unix::fs::symlink(&target, fasta).map_err(io_err(fasta))?;
    }
    let source_fai = format!("{}.fai", target.display());
    if !fai.exists() {
        std::os::unix::fs::symlink(&source_fai, fai).map_err(io_err(fai))?;
    }
    Ok(())
}

fn available_memory_bytes() -> Option<u64> {
    let text = std::fs::read_to_string("/proc/meminfo").ok()?;
    let line = text.lines().find(|l| l.starts_with("MemAvailable:"))?;
    let kb: u64 = line.split_whitespace().nth(1)?.parse().ok()?;
    Some(kb * 1024)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::testing::write_fasta;

    #[test]
    fn subset_keeps_names_and_coordinates() {
        let dir = tempfile::tempdir().unwrap();
        let seq: Vec<u8> = b"ACGTTGCA".iter().copied().cycle().take(200).collect();
        let p = write_fasta(dir.path(), "r.fa", &[("a", b"AAAA"), ("b", &seq)], 7);
        let source = Reference::open(&p).unwrap();
        let s = ScopedReference::prepare(
            &source,
            ScopeSpec::Contigs(vec!["b".into()]),
            dir.path().join("w"),
        )
        .unwrap();
        assert_eq!(s.reference().contigs().count(), 1);
        assert_eq!(
            s.reference().fetch("b", 50, 90).unwrap(),
            source.fetch("b", 50, 90).unwrap()
        );
        assert!(s.id().starts_with("r.b."));
        assert_eq!(s.missing_index_files().len(), 4);
    }

    #[test]
    fn different_sources_get_different_scope_ids() {
        let dir = tempfile::tempdir().unwrap();
        let w = dir.path().join("w");
        let a = write_fasta(dir.path(), "r.fa", &[("c", b"ACGT")], 4);
        let id_a = ScopedReference::prepare(
            &Reference::open(&a).unwrap(),
            ScopeSpec::Contigs(vec!["c".into()]),
            &w,
        )
        .unwrap()
        .id()
        .to_owned();
        let sub = dir.path().join("other");
        std::fs::create_dir(&sub).unwrap();
        let b = write_fasta(&sub, "r.fa", &[("c", b"ACGTAC")], 4);
        let id_b = ScopedReference::prepare(
            &Reference::open(&b).unwrap(),
            ScopeSpec::Contigs(vec!["c".into()]),
            &w,
        )
        .unwrap()
        .id()
        .to_owned();
        assert_ne!(id_a, id_b);
    }

    #[test]
    fn unknown_contig_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let p = write_fasta(dir.path(), "r.fa", &[("a", b"ACGT")], 4);
        let r = Reference::open(&p).unwrap();
        assert!(
            ScopedReference::prepare(&r, ScopeSpec::Contigs(vec!["z".into()]), dir.path()).is_err()
        );
    }
}
