//! Saving cases, and replaying them.
//!
//! A saved case holds its BAM, because an aligner upgrade can change what a seed
//! regenerates. Replay from the saved BAM needs no aligner or index.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};

use crate::align::AlignerIdentity;
use crate::bam::AlignedSample;
use crate::caller::Caller;
use crate::case::Case;
use crate::error::{Result, invalid, io_err};
use crate::eval::MatchRules;
use crate::harness::{CaseResult, Harness, Materialized};
use crate::profile::SimProfile;
use crate::reference::Reference;
use crate::sim::{FragmentOrigin, Region, SimulatedCase};

/// Which cases keep artifacts.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ArtifactPolicy {
    None,
    Failures,
    All,
}

impl ArtifactPolicy {
    pub fn should_write(self, result: &CaseResult) -> bool {
        match self {
            Self::None => false,
            Self::Failures => result.is_failure(),
            Self::All => true,
        }
    }
}

/// Everything needed to understand or rerun a saved case.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseManifest {
    pub case: Case,
    pub seed: u64,
    pub profile: SimProfile,
    pub rules: MatchRules,
    pub scope: String,
    pub scope_fasta: PathBuf,
    pub reference_fingerprint: String,
    pub aligner: AlignerIdentity,
    pub context: Region,
    pub truncated: bool,
    pub command: Option<String>,
    /// Older artifacts omit these and replay with current caller defaults.
    #[serde(default)]
    pub caller_name: String,
    #[serde(default)]
    pub caller_parameters: BTreeMap<String, String>,
}

const MANIFEST: &str = "case.json";
const ORIGINS: &str = "origins.json";
const BAM: &str = "reads.bam";
const RESULT: &str = "result.json";
const VCF: &str = "calls.vcf";

/// A directory name that is safe however the case ID is spelled.
fn dir_name(id: &str) -> String {
    id.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.') {
                c
            } else {
                '_'
            }
        })
        .collect()
}

pub(crate) fn write_case_artifacts(
    out_dir: &Path,
    harness: &Harness<'_>,
    result: &CaseResult,
    m: &Materialized,
    command: Option<&str>,
    caller: Option<&dyn Caller>,
) -> Result<PathBuf> {
    let dir = out_dir.join(dir_name(&result.case.id));
    std::fs::create_dir_all(&dir).map_err(io_err(&dir))?;
    let reference = harness.scope().reference();
    let manifest = CaseManifest {
        case: result.case.clone(),
        seed: result.seed,
        profile: harness.profile().clone(),
        rules: harness.rules().clone(),
        scope: harness.scope().id().to_owned(),
        scope_fasta: reference.path().to_owned(),
        reference_fingerprint: reference.fingerprint().to_owned(),
        aligner: harness.aligner_identity(),
        context: m.sim.context.clone(),
        truncated: m.sim.truncated,
        command: command.map(str::to_owned),
        caller_name: caller.map_or("oracle", |c| c.name()).to_owned(),
        caller_parameters: caller.map_or_else(BTreeMap::new, |c| c.parameters()),
    };
    write_json(&dir.join(MANIFEST), &manifest)?;
    write_json(&dir.join(ORIGINS), &m.sim.origins)?;
    write_json(&dir.join(RESULT), result)?;
    m.alignments.write_bam_file(dir.join(BAM))?;
    let vcf = dir.join(VCF);
    std::fs::write(&vcf, calls_vcf(result, m.alignments.header())).map_err(io_err(&vcf))?;
    Ok(dir)
}

fn write_json<T: Serialize>(path: &Path, value: &T) -> Result<()> {
    let f = std::fs::File::create(path).map_err(io_err(path))?;
    serde_json::to_writer_pretty(std::io::BufWriter::new(f), value)?;
    Ok(())
}

fn read_json<T: for<'de> Deserialize<'de>>(path: &Path) -> Result<T> {
    let f = std::fs::File::open(path).map_err(io_err(path))?;
    Ok(serde_json::from_reader(std::io::BufReader::new(f))?)
}

/// A minimal VCF of the calls, for inspection. Coordinates follow VCF: `POS` is the
/// 1-based anchor base just before the changed bases.
fn calls_vcf(result: &CaseResult, header: &crate::bam::BamHeader) -> String {
    use std::fmt::Write;
    let mut out = String::from("##fileformat=VCFv4.2\n");
    out += "##source=sv-harness\n";
    for c in &header.contigs {
        let _ = writeln!(out, "##contig=<ID={},length={}>", c.name, c.len);
    }
    out += "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n";
    out += "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n";
    out += "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length\">\n";
    out += "##INFO=<ID=DV,Number=1,Type=Integer,Description=\"Unique supporting fragments\">\n";
    out += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    for (i, c) in result.calls.iter().enumerate() {
        let filter = if c.filters.is_empty() {
            "PASS".to_owned()
        } else {
            c.filters.join(";")
        };
        let svtype = format!("{:?}", c.kind).to_uppercase();
        let mut info = format!("SVTYPE={svtype};END={}", c.end);
        if let Some(l) = c.sv_len() {
            let _ = write!(info, ";SVLEN={l}");
        }
        if let Some(n) = c.support {
            let _ = write!(info, ";DV={n}");
        }
        let _ = writeln!(
            out,
            "{}\t{}\tcall{i}\tN\t<{svtype}>\t.\t{filter}\t{info}",
            c.contig,
            c.start.max(1)
        );
    }
    out
}

/// A case loaded from disk.
pub struct SavedCase {
    pub manifest: CaseManifest,
    materialized: Materialized,
}

impl SavedCase {
    pub fn load(dir: impl AsRef<Path>) -> Result<Self> {
        let dir = dir.as_ref();
        let manifest: CaseManifest = read_json(&dir.join(MANIFEST))?;
        let origins: Vec<FragmentOrigin> = read_json(&dir.join(ORIGINS))?;
        let alignments = AlignedSample::read_bam_file(dir.join(BAM))?;
        let sim = SimulatedCase {
            case: manifest.case.clone(),
            seed: manifest.seed,
            context: manifest.context.clone(),
            truncated: manifest.truncated,
            // Reads are in the BAM. Evaluation uses only their origins.
            fragments: Vec::new(),
            origins,
            discarded_n: 0,
        };
        let materialized = Materialized::from_saved(sim, alignments, &manifest.profile);
        Ok(Self {
            manifest,
            materialized,
        })
    }

    pub fn materialized(&self) -> &Materialized {
        &self.materialized
    }

    /// Run `caller` on the saved BAM. `reference` is the scope's FASTA, or any FASTA
    /// with the same fingerprint; a different one is rejected.
    pub fn replay(&self, caller: &dyn Caller, reference: &Reference) -> Result<CaseResult> {
        if reference.fingerprint() != self.manifest.reference_fingerprint {
            return Err(invalid(
                "replay",
                format!(
                    "{} is not the reference this case was saved with ({})",
                    reference.path().display(),
                    self.manifest.scope_fasta.display()
                ),
            ));
        }
        self.materialized
            .evaluate_with(caller, reference, &self.manifest.rules)
    }
}
