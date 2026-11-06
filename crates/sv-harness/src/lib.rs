//! Rapidly generate and test SVs and non-SVs.
//!
//! Given a reference and an event, or a deliberate absence of one, the harness
//! simulates a 30x heterozygous local sample, aligns the reads on request with a
//! real aligner, runs a caller, and reports what happened at each stage. See
//! `docs/testing-harness.md` for the design.
//!
//! # The pipeline
//!
//! ```text
//! Case --simulate--> SimulatedCase --Aligner--> AlignedSample --Caller--> CallerOutput
//!                          |                                                  |
//!                    origins (truth)  -------------> evaluate <---------------+
//! ```
//!
//! The types enforce the rule that matters most: a [`Caller`] receives a
//! [`CallerInput`], which holds alignments, a reference, a broad region and library
//! parameters. Truth stays in the simulation's side table, read names are opaque,
//! and nothing connects the two.
//!
//! # Testing a caller
//!
//! ```no_run
//! # #[cfg(feature = "bwa")]
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! use sv_harness::{
//!     Allele, BwaMem3Aligner, BwaOptions, Case, Harness, NaiveCigarCaller, Reference,
//!     RunOptions, ScopeSpec, ScopedReference, SimProfile,
//! };
//!
//! let source = Reference::open("GRCh38.fa")?;
//! let scope = ScopedReference::prepare(
//!     &source,
//!     ScopeSpec::parse("chr19")?,
//!     ".sv-harness",
//! )?;
//! let profile = SimProfile::default(); // 30x, 2x150, 1/500 base errors
//! let aligner = BwaMem3Aligner::open(&scope, &profile, BwaOptions::default())?;
//! let harness = Harness::new(&scope, &aligner, profile, 7)?;
//!
//! let case = Case::inline(Allele::deletion("chr19", 1_000_000, 500));
//! let report = harness.run_panel(&[case], &NaiveCigarCaller::default(), &RunOptions::default())?;
//! println!("{}", report.render());
//! # Ok(()) }
//! # #[cfg(not(feature = "bwa"))]
//! # fn main() {}
//! ```
//!
//! To work on alignments directly, as a caller's own tests can,
//! [`Harness::materialize`] returns a [`Materialized`] whose
//! [`input`](Materialized::input) is exactly what a caller would receive.

pub mod align;
pub mod artifact;
pub mod bam;
pub mod caller;
pub mod case;
pub mod catalog;
pub mod error;
pub mod eval;
pub mod external;
pub mod generate;
pub mod gnomad;
pub mod harness;
pub mod profile;
pub mod reference;
pub mod report;
pub mod rng;
pub mod scope;
pub mod sim;

pub use align::{Aligner, AlignerIdentity};
#[cfg(feature = "bwa")]
pub use align::{BwaMem3Aligner, BwaOptions};
pub use artifact::{ArtifactPolicy, CaseManifest, SavedCase};
pub use bam::{AlignedSample, BamHeader, HeaderContig, RawRecord, RecordBuilder};
pub use caller::{
    Call, CallKind, Caller, CallerError, CallerInput, CallerOutput, CallerTrace, NaiveCigarCaller,
    NullCaller, TracedCandidate, TracedObservation,
};
pub use case::{
    Allele, Case, CaseKind, CaseSource, InlineEvent, InsertSource, SvKind, parse_inline,
};
pub use catalog::{Allocation, CatalogFilter, Regions, Selection, Site, SiteCatalog};
pub use error::{Error, Result, SkipReason};
pub use eval::{Evaluation, Funnel, MatchClass, MatchRules, Outcome, Signals};
pub use external::{BATCH_MANIFEST, BatchEntry, VcfCaller, assign_batches, write_manifest};
pub use generate::{GeneratorConfig, InsertMode, generate_cases, inline_case};
pub use harness::{CaseResult, CaseStatus, Harness, Materialized, Progress, RunOptions, Timing};
pub use profile::{FragmentModel, LibraryModel, MateTags, SimProfile};
pub use reference::Reference;
pub use report::{Comparison, PanelReport, PanelSummary};
pub use scope::{ScopeSpec, ScopedReference};
pub use sim::{FragmentOrigin, Hap, Region, Relation, SimulatedCase, simulate};
