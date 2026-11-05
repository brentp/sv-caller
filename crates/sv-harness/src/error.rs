//! Errors, and the reasons a case is skipped rather than run.

use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};

/// A failure of the harness itself. A case the harness cannot represent is a
/// [`SkipReason`], not an error.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("{path}: {source}")]
    Io {
        path: PathBuf,
        source: std::io::Error,
    },
    #[error("invalid {what}: {detail}")]
    Invalid { what: &'static str, detail: String },
    #[error("index: {0}")]
    Index(String),
    #[error("aligner: {0}")]
    Aligner(String),
    #[error("json: {0}")]
    Json(#[from] serde_json::Error),
}

pub type Result<T> = std::result::Result<T, Error>;

pub(crate) fn io_err(path: impl AsRef<Path>) -> impl FnOnce(std::io::Error) -> Error {
    let path = path.as_ref().to_owned();
    move |source| Error::Io { path, source }
}

pub(crate) fn invalid(what: &'static str, detail: impl Into<String>) -> Error {
    Error::Invalid {
        what,
        detail: detail.into(),
    }
}

/// Why a requested case was not run. Skips are always reported, never passes.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "reason", rename_all = "snake_case")]
pub enum SkipReason {
    /// The contig is not in the index scope.
    ContigOutOfScope { contig: String },
    /// The VCF's REF does not match the reference sequence.
    RefMismatch { contig: String, pos: u64 },
    /// The event needs more context than the profile allows.
    ContextTooLarge { length: u64, max: u64 },
    /// The record cannot be turned into an explicit allele (symbolic, `*`, ...).
    UnsupportedAllele { detail: String },
    /// A replacement that is neither a clean deletion nor a clean insertion.
    ComplexAllele,
    /// The VCF record has a non-PASS FILTER.
    FilteredRecord { filter: String },
    /// Multiallelic record with no allele selected.
    Multiallelic,
    /// Too much of the context is `N` to place fragments.
    UnplaceableContext { placed: u64, requested: u64 },
    /// Outside the supplied benchmark regions.
    OutsideRegions,
}

impl SkipReason {
    /// A stable short label, used to tally skips in reports.
    pub fn label(&self) -> &'static str {
        match self {
            SkipReason::ContigOutOfScope { .. } => "contig_out_of_scope",
            SkipReason::RefMismatch { .. } => "ref_mismatch",
            SkipReason::ContextTooLarge { .. } => "context_too_large",
            SkipReason::UnsupportedAllele { .. } => "unsupported_allele",
            SkipReason::ComplexAllele => "complex_allele",
            SkipReason::FilteredRecord { .. } => "filtered_record",
            SkipReason::Multiallelic => "multiallelic",
            SkipReason::UnplaceableContext { .. } => "unplaceable_context",
            SkipReason::OutsideRegions => "outside_regions",
        }
    }
}
