//! Random access to a FASTA through its `.fai`, without loading contigs.

use std::collections::HashMap;
use std::fs::File;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::error::{Result, invalid, io_err};

/// One contig's name and length.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ContigInfo {
    pub name: String,
    pub len: u64,
}

#[derive(Debug, Clone)]
struct FaiEntry {
    info: ContigInfo,
    offset: u64,
    line_bases: u64,
    line_width: u64,
}

/// An indexed FASTA. Cheap to clone and safe to share across threads.
#[derive(Debug, Clone)]
pub struct Reference {
    path: PathBuf,
    file: Arc<File>,
    entries: Arc<Vec<FaiEntry>>,
    by_name: Arc<HashMap<String, usize>>,
    fingerprint: String,
}

impl Reference {
    /// Open `path`, which must have a `.fai` next to it.
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref().to_owned();
        let fai_path = PathBuf::from(format!("{}.fai", path.display()));
        let fai = std::fs::read_to_string(&fai_path).map_err(|e| {
            invalid(
                "reference",
                format!(
                    "cannot read {} ({e}); run `samtools faidx {}`",
                    fai_path.display(),
                    path.display()
                ),
            )
        })?;
        let file = File::open(&path).map_err(io_err(&path))?;
        let size = file.metadata().map_err(io_err(&path))?.len();

        let mut entries = Vec::new();
        let mut by_name = HashMap::new();
        for line in fai.lines().filter(|l| !l.is_empty()) {
            let f: Vec<&str> = line.split('\t').collect();
            let num = |i: usize| -> Result<u64> {
                f.get(i)
                    .and_then(|v| v.parse().ok())
                    .ok_or_else(|| invalid("fai", format!("bad line: {line}")))
            };
            let entry = FaiEntry {
                info: ContigInfo {
                    name: f[0].to_owned(),
                    len: num(1)?,
                },
                offset: num(2)?,
                line_bases: num(3)?,
                line_width: num(4)?,
            };
            if entry.line_bases == 0 || entry.line_width < entry.line_bases {
                return Err(invalid("fai", format!("bad line lengths: {line}")));
            }
            by_name.insert(entry.info.name.clone(), entries.len());
            entries.push(entry);
        }

        // Cheap identity: the .fai pins names, lengths and layout. Hashing the
        // bases of a whole genome on every run would cost seconds per start.
        let mut h = Sha256::new();
        h.update(fai.as_bytes());
        h.update(size.to_le_bytes());
        let fingerprint = hex(&h.finalize());

        Ok(Self {
            path,
            file: Arc::new(file),
            entries: Arc::new(entries),
            by_name: Arc::new(by_name),
            fingerprint,
        })
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    /// SHA-256 of the `.fai` and the FASTA's size.
    pub fn fingerprint(&self) -> &str {
        &self.fingerprint
    }

    pub fn contigs(&self) -> impl Iterator<Item = &ContigInfo> {
        self.entries.iter().map(|e| &e.info)
    }

    pub fn contig_len(&self, contig: &str) -> Option<u64> {
        self.by_name.get(contig).map(|&i| self.entries[i].info.len)
    }

    /// Fetch `[start, end)` as uppercase bases.
    pub fn fetch(&self, contig: &str, start: u64, end: u64) -> Result<Vec<u8>> {
        let e = self
            .by_name
            .get(contig)
            .map(|&i| &self.entries[i])
            .ok_or_else(|| invalid("contig", format!("{contig} is not in the reference")))?;
        if start > end || end > e.info.len {
            return Err(invalid(
                "interval",
                format!("{contig}:{start}-{end} is outside 0-{}", e.info.len),
            ));
        }
        if start == end {
            return Ok(Vec::new());
        }
        let byte = |p: u64| e.offset + p / e.line_bases * e.line_width + p % e.line_bases;
        let (from, to) = (byte(start), byte(end - 1) + 1);
        let mut raw = vec![0u8; (to - from) as usize];
        self.file
            .read_exact_at(&mut raw, from)
            .map_err(io_err(&self.path))?;
        raw.retain(|b| !matches!(b, b'\n' | b'\r'));
        raw.make_ascii_uppercase();
        if raw.len() as u64 != end - start {
            return Err(invalid(
                "fasta",
                format!("{contig}:{start}-{end} does not match its .fai layout"),
            ));
        }
        Ok(raw)
    }
}

pub(crate) fn hex(bytes: &[u8]) -> String {
    use std::fmt::Write;
    bytes.iter().fold(String::new(), |mut s, b| {
        let _ = write!(s, "{b:02x}");
        s
    })
}

#[cfg(test)]
pub(crate) mod testing {
    use super::*;
    use std::io::Write;

    /// Write a FASTA and `.fai` with the given line width.
    pub fn write_fasta(dir: &Path, name: &str, contigs: &[(&str, &[u8])], width: usize) -> PathBuf {
        let path = dir.join(name);
        let mut fa = File::create(&path).unwrap();
        let mut fai = String::new();
        let mut offset = 0u64;
        for (contig, seq) in contigs {
            let head = format!(">{contig} description\n");
            fa.write_all(head.as_bytes()).unwrap();
            offset += head.len() as u64;
            fai += &format!(
                "{contig}\t{}\t{offset}\t{width}\t{}\n",
                seq.len(),
                width + 1
            );
            for line in seq.chunks(width) {
                fa.write_all(line).unwrap();
                fa.write_all(b"\n").unwrap();
                offset += line.len() as u64 + 1;
            }
        }
        std::fs::write(format!("{}.fai", path.display()), fai).unwrap();
        path
    }
}

#[cfg(test)]
mod tests {
    use super::testing::write_fasta;
    use super::*;

    #[test]
    fn fetch_crosses_lines_and_uppercases() {
        let dir = tempfile::tempdir().unwrap();
        let p = write_fasta(
            dir.path(),
            "r.fa",
            &[("a", b"ACGTacgtAC"), ("b", b"GGGGCCCC")],
            4,
        );
        let r = Reference::open(&p).unwrap();
        assert_eq!(r.fetch("a", 2, 7).unwrap(), b"GTACG");
        assert_eq!(r.fetch("a", 0, 10).unwrap(), b"ACGTACGTAC");
        assert_eq!(r.fetch("b", 3, 5).unwrap(), b"GC");
        assert_eq!(r.fetch("b", 8, 8).unwrap(), b"");
        assert!(r.fetch("a", 0, 11).is_err());
        assert!(r.fetch("nope", 0, 1).is_err());
    }

    #[test]
    fn missing_fai_says_how_to_fix_it() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("x.fa");
        std::fs::write(&p, ">a\nACGT\n").unwrap();
        let e = Reference::open(&p).unwrap_err().to_string();
        assert!(e.contains("samtools faidx"), "{e}");
    }
}
