//! Aligning simulated reads on request.
//!
//! [`Aligner`] is a trait so simulation and evaluation can be tested without
//! C++, and so another mapper could be compared later. The real implementation,
//! `BwaMem3Aligner`, sits behind the `bwa` feature.

use serde::{Deserialize, Serialize};

use crate::bam::BamHeader;
use crate::error::Result;
use crate::sim::SimFragment;

/// What produced a set of alignments. Recorded with every case, because an
/// aligner upgrade can change the alignments regenerated from a seed.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AlignerIdentity {
    pub name: String,
    pub version: String,
    pub options: String,
    /// Insert-size model supplied to the aligner, if any.
    pub insert_model: Option<InsertModelSummary>,
}

/// The FR insert-size model an aligner uses for pairing.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct InsertModelSummary {
    pub mean: f64,
    pub std: f64,
    pub low: i32,
    pub high: i32,
}

/// Maps read pairs to the scope it was built for.
///
/// `align` is called concurrently and must be deterministic for a given input:
/// one call must not depend on any other.
pub trait Aligner: Send + Sync {
    fn identity(&self) -> AlignerIdentity;

    /// Header for the records this aligner returns.
    fn header(&self) -> BamHeader;

    /// Align one case. Returns BAM record bodies, in any order.
    fn align(&self, fragments: &[SimFragment]) -> Result<Vec<Vec<u8>>>;
}

#[cfg(feature = "bwa")]
pub use bwa::{BwaMem3Aligner, BwaOptions};

#[cfg(feature = "bwa")]
mod bwa {
    use std::time::{Duration, Instant};

    use bwa_mem3_rs::{BwaIndex, MemOpts, MemPeStat, PeOrientation, ReadPair};

    use super::{Aligner, AlignerIdentity, InsertModelSummary};
    use crate::bam::{BamHeader, HeaderContig};
    use crate::case::Case;
    use crate::error::{Error, Result};
    use crate::profile::SimProfile;
    use crate::rng::Stream;
    use crate::scope::ScopedReference;
    use crate::sim::{SimFragment, simulate};

    /// Pairs used to estimate the insert-size model.
    const PILOT_PAIRS: usize = 5_000;

    /// Options that change alignments.
    #[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
    pub struct BwaOptions {
        /// Soft-clip supplementary alignments (`-Y`). Default is `bwa mem`'s
        /// behavior, which hard-clips them.
        pub soft_clip_supplementary: bool,
    }

    /// `bwa-mem3` with one fixed insert-size model.
    ///
    /// `align_batch` would otherwise estimate the model from each case, where
    /// about 1,000 pairs vary by case and an SV can skew them. Each case is one
    /// call, because bwa-mem3 breaks ties by read ordinal: this keeps a case's
    /// alignments independent of the rest of the panel and of worker count.
    pub struct BwaMem3Aligner {
        index: BwaIndex,
        opts: MemOpts,
        pestat: MemPeStat,
        scope_id: String,
        options: BwaOptions,
        load_time: Duration,
        pilot_time: Duration,
    }

    impl BwaMem3Aligner {
        /// Load the scope's index, then estimate the insert-size model from a
        /// seeded null pilot drawn from `profile`.
        pub fn open(
            scope: &ScopedReference,
            profile: &SimProfile,
            options: BwaOptions,
        ) -> Result<Self> {
            let missing = scope.missing_index_files();
            if !missing.is_empty() {
                return Err(Error::Index(format!(
                    "scope {} has no index (missing {} files); run `sv-harness setup` or `bwa-mem3 index {}`",
                    scope.id(),
                    missing.len(),
                    scope.index_prefix().display()
                )));
            }
            scope.check_memory()?;
            let t = Instant::now();
            let index = BwaIndex::load(scope.index_prefix())
                .map_err(|e| Error::Index(format!("load failed: {e}")))?;
            let load_time = t.elapsed();

            let mut opts = MemOpts::new().map_err(aligner_err)?;
            opts.set_pe(true);
            opts.set_soft_clip_supplementary(options.soft_clip_supplementary);

            let t = Instant::now();
            let pestat = estimate_model(&index, &opts, scope, profile)?;
            Ok(Self {
                index,
                opts,
                pestat,
                scope_id: scope.id().to_owned(),
                options,
                load_time,
                pilot_time: t.elapsed(),
            })
        }

        pub fn load_time(&self) -> Duration {
            self.load_time
        }

        pub fn pilot_time(&self) -> Duration {
            self.pilot_time
        }
    }

    fn aligner_err(e: bwa_mem3_rs::Error) -> Error {
        Error::Aligner(e.to_string())
    }

    fn pairs_of(fragments: &[SimFragment]) -> Vec<ReadPair<'_>> {
        fragments
            .iter()
            .map(|f| ReadPair {
                name_r1: f.qname.as_bytes(),
                seq_r1: &f.seq1,
                qual_r1: Some(&f.qual1),
                name_r2: f.qname.as_bytes(),
                seq_r2: &f.seq2,
                qual_r2: Some(&f.qual2),
            })
            .collect()
    }

    /// Draw null fragments from random places in the scope and estimate from them.
    fn estimate_model(
        index: &BwaIndex,
        opts: &MemOpts,
        scope: &ScopedReference,
        profile: &SimProfile,
    ) -> Result<MemPeStat> {
        let reference = scope.reference();
        let contigs: Vec<_> = reference.contigs().cloned().collect();
        let total: u64 = contigs.iter().map(|c| c.len).sum();
        let mut rng = Stream::new(scope.id(), 0, "pilot");

        // A small flank gives few pairs per window, so the pilot samples many
        // places. Windows that are mostly `N` simply yield no fragments.
        let mut window_profile = profile.clone();
        window_profile.flank = profile.min_flank().max(1_000) as u32;
        let mut fragments = Vec::with_capacity(PILOT_PAIRS);
        for attempt in 0..PILOT_PAIRS {
            if fragments.len() >= PILOT_PAIRS {
                break;
            }
            let mut at = rng.below(total.max(1));
            let contig = contigs
                .iter()
                .find(|c| {
                    if at < c.len {
                        true
                    } else {
                        at -= c.len;
                        false
                    }
                })
                .expect("offset is below the total length");
            let case = Case::null_region(&contig.name, at, at);
            let key = format!("pilot-{attempt}");
            let case = Case { key, ..case };
            if let Ok(sim) = simulate(&case, reference, &window_profile, 0)? {
                fragments.extend(sim.fragments);
            }
        }
        fragments.truncate(PILOT_PAIRS);
        if fragments.len() < 100 {
            return Err(Error::Aligner(format!(
                "pilot produced only {} pairs; scope {} is too small or mostly N",
                fragments.len(),
                scope.id()
            )));
        }
        let model = bwa_mem3_rs::estimate_pestat(index, opts, &pairs_of(&fragments))
            .map_err(aligner_err)?;
        if model.orientation(PeOrientation::Fr).failed {
            return Err(Error::Aligner(
                "pilot could not estimate an FR insert-size model".into(),
            ));
        }
        Ok(model)
    }

    impl Aligner for BwaMem3Aligner {
        fn identity(&self) -> AlignerIdentity {
            let fr = self.pestat.orientation(PeOrientation::Fr);
            AlignerIdentity {
                name: "bwa-mem3-rs".into(),
                version: bwa_mem3_rs::version().to_string(),
                options: format!(
                    "scope={} soft_clip_supplementary={}",
                    self.scope_id, self.options.soft_clip_supplementary
                ),
                insert_model: Some(InsertModelSummary {
                    mean: fr.avg,
                    std: fr.std,
                    low: fr.low,
                    high: fr.high,
                }),
            }
        }

        fn header(&self) -> BamHeader {
            let contigs = self
                .index
                .contigs()
                .map(|(name, len)| HeaderContig {
                    name: name.to_owned(),
                    len: len as u64,
                })
                .collect();
            BamHeader::for_simulation(contigs, "bwa-mem3-rs")
        }

        fn align(&self, fragments: &[SimFragment]) -> Result<Vec<Vec<u8>>> {
            if fragments.is_empty() {
                return Ok(Vec::new());
            }
            let pairs = pairs_of(fragments);
            let (batch, _) =
                bwa_mem3_rs::align_batch(&self.index, &self.opts, &pairs, Some(&self.pestat))
                    .map_err(aligner_err)?;
            // Each packed record starts with its u32 block size.
            Ok(batch.iter().map(|r| r.bytes[4..].to_vec()).collect())
        }
    }
}
