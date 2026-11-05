//! Testing a candidate by realigning reads to the allele it proposes.
//!
//! Each candidate with known sequence defines an alternate contig. A read supports the
//! allele if it aligns to that contig clearly better than to the reference. This uses
//! only reads kept during the discovery scan, so it adds no alignment-file access.

use wfa2lib_rs::aligner::{AffineAligner, AlignmentScope};
use wfa2lib_rs::penalties::{AffinePenalties, WavefrontPenalties};

use crate::calling::{Candidate, Kind};
use crate::config::{Config, Library};
use crate::error::Result;
use crate::evidence::RetainedRead;
use crate::fit::Fit;
use crate::reference::RefSource;

const MISMATCH: i32 = 4;

/// Scores a whole read against any part of a contig. Lower is better; zero is an
/// exact match.
pub struct ReadScorer {
    aligner: AffineAligner,
    max_score: i32,
}

impl ReadScorer {
    pub fn new(max_score: i32) -> Self {
        let mut aligner = AffineAligner::new(WavefrontPenalties::new_affine(AffinePenalties {
            match_: 0,
            mismatch: MISMATCH,
            gap_opening: 6,
            gap_extension: 2,
        }));
        aligner.set_alignment_scope(AlignmentScope::ComputeScore);
        aligner.set_max_alignment_steps(max_score);
        Self { aligner, max_score }
    }

    /// The best score of `read` anywhere in `contig`, capped at this scorer's limit: a
    /// read this far from a contig does not fit it at all.
    pub fn score(&mut self, read: &[u8], contig: &[u8]) -> i32 {
        if read.is_empty() || contig.is_empty() {
            return self.max_score;
        }
        let free = contig.len() as i32;
        self.aligner.set_alignment_free_ends(0, 0, free, free);
        let score = self.aligner.align_endsfree(read, contig).abs();
        if matches!(
            self.aligner.status(),
            wfa2lib_rs::aligner::AlignStatus::MaxStepsReached
        ) {
            return self.max_score;
        }
        score.min(self.max_score)
    }
}

/// The contigs that compare a candidate's allele with the reference.
struct Contigs {
    alt: Vec<u8>,
    /// One contig per reference breakpoint, or one if the breakpoints are close.
    reference: Vec<Vec<u8>>,
}

fn build_contigs(
    c: &Candidate,
    contig: &str,
    reference: &dyn RefSource,
    flank: i64,
) -> Result<Option<Contigs>> {
    let inserted: &[u8] = match (c.kind, &c.seq) {
        (Kind::Del, _) => &[],
        (Kind::Ins, Some(s)) => s,
        _ => return Ok(None),
    };
    let lo = (c.start - flank).max(0);
    let left = reference.fetch(contig, lo as u64, c.start.max(0) as u64)?;
    let right = reference.fetch(contig, c.end.max(0) as u64, (c.end + flank) as u64)?;
    let mut alt = Vec::with_capacity(left.len() + inserted.len() + right.len());
    alt.extend_from_slice(&left);
    alt.extend_from_slice(inserted);
    alt.extend_from_slice(&right);

    let reference_contigs = if c.end - c.start > flank {
        vec![
            reference.fetch(contig, lo as u64, (c.start + flank) as u64)?,
            reference.fetch(
                contig,
                (c.end - flank).max(0) as u64,
                (c.end + flank) as u64,
            )?,
        ]
    } else {
        vec![reference.fetch(contig, lo as u64, (c.end + flank) as u64)?]
    };
    Ok(Some(Contigs {
        alt,
        reference: reference_contigs,
    }))
}

/// Fragments with a read clearly better explained by the candidate's allele. `None`
/// means this candidate has no allele to test, because its sequence is unknown.
pub fn alt_support(
    c: &Candidate,
    contig: &str,
    reads: &[RetainedRead],
    reference: &dyn RefSource,
    scorer: &mut ReadScorer,
    config: &Config,
    library: &Library,
) -> Result<Option<Fit>> {
    let flank = i64::from(library.read_len) * 2;
    let Some(contigs) = build_contigs(c, contig, reference, flank)? else {
        return Ok(None);
    };
    let reach = library.median as i64;
    let (lo, hi) = (c.start - reach, c.end + reach);

    // Reads are sorted by start; a read cannot end much past the fragment window.
    let first = reads.partition_point(|r| (r.tid, r.start) < (c.tid, lo - reach));
    let mut fit = Fit::default();
    for r in &reads[first..] {
        if r.tid != c.tid || r.start > hi {
            break;
        }
        if r.end < lo || fit.fragments.contains(&r.frag) {
            continue;
        }
        let alt = scorer.score(&r.seq, &contigs.alt);
        // On the right allele a read differs only by sequencing errors. Merely beating
        // the reference is not enough: a nearby wrong allele also explains a clip.
        let allowed = (r.seq.len() as f64 * config.fit_max_mismatch).floor() as i32 * MISMATCH;
        if alt > allowed {
            continue;
        }
        let best_ref = contigs
            .reference
            .iter()
            .map(|x| scorer.score(&r.seq, x))
            .min()
            .unwrap_or(scorer.max_score);
        if alt + config.alt_margin <= best_ref {
            fit.fragments.insert(r.frag);
            fit.mismatches += (alt / MISMATCH) as u32;
        }
    }
    Ok(Some(fit))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scores_match_hand_worked_penalties() {
        let mut s = ReadScorer::new(200);
        let contig = b"GGGGGGACGTTGCAAGCTTAGCTAGGCTAACCCCCC";
        // Exact, anywhere in the contig.
        assert_eq!(s.score(b"ACGTTGCAAGCT", contig), 0);
        assert_eq!(s.score(b"GCTAACCCCCC", contig), 0);
        // One mismatch costs 4.
        assert_eq!(s.score(b"ACGTTGTAAGCT", contig), 4);
        // A one-base deletion from the read costs open 6 + extend 2.
        assert_eq!(s.score(b"ACGTTGAAGCTT", contig), 8);
        // The read must align entirely: unmatched read bases are not free.
        assert!(s.score(b"ACGTTGCATTTTTTTTTTTT", contig) > 0);
    }

    #[test]
    fn a_gap_near_the_read_start_is_still_found() {
        let mut s = ReadScorer::new(200);
        let contig = b"TTTTTTTTACGTACGATTGCCATAGGATCCGATAGCTTAGGCATCGATTACGGATCTTTTTTTT";
        // Three contig bases are missing from the read after its first 6: open 6 +
        // 3 extensions at 2.
        let read = b"ACGTACTGCCATAGGATCCGATAGCTTAGGCATCGATTACGGATC";
        assert_eq!(s.score(read, contig), 12);
    }

    #[test]
    fn a_read_nothing_like_the_contig_hits_the_cap() {
        let mut s = ReadScorer::new(40);
        assert_eq!(s.score(&[b'T'; 100], &[b'G'; 200]), 40);
        // The scorer still works afterwards.
        assert_eq!(s.score(b"GGGG", &[b'G'; 200]), 0);
    }
}
