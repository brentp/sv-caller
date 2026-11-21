//! A single-sample short-read structural variant caller.
//!
//! One sequential scan of a coordinate-sorted BAM extracts compact observations
//! ([`evidence`]). Clustering and typing use only those observations, plus local
//! reference sequence ([`calling`]), and write a VCF ([`vcf`]).

pub mod allele;
pub mod alternative;
pub mod assemble;
pub mod bam;
pub mod calling;
pub mod clips;
pub mod config;
pub mod edits;
pub mod error;
pub mod evidence;
pub mod expand;
pub mod fit;
pub mod genotype;
pub mod paths;
pub mod pool;
pub mod reference;
pub mod repeat;
pub mod spans;
pub mod vcf;

pub use bam::Alignment;
pub use calling::{CallSet, Candidate, Kind, SvCall, call_evidence};
pub use config::{Config, Library};
pub use error::{Error, Result};
pub use evidence::{Evidence, Extractor};
pub use reference::{Fasta, MemoryRef, RefSource};

/// Run the whole caller on decoded records.
pub fn call_records<'a>(
    records: impl IntoIterator<Item = &'a Alignment>,
    contigs: &bam::Contigs,
    reference: &dyn RefSource,
    config: &Config,
    library: &Library,
) -> Result<CallSet> {
    let mut extractor = Extractor::new(config, library, contigs);
    for r in records {
        extractor.push(r);
    }
    call_evidence(extractor.finish(), contigs, reference, config, library)
}

mod correction;
mod fasthash;
