//! Testing a candidate by realigning reads to the allele it proposes.
//!
//! Each candidate with known sequence defines an alternate contig. A read supports the
//! allele if it aligns to that contig clearly better than to the reference. This uses
//! only reads kept during the discovery scan, so it adds no alignment-file access.

use std::collections::{BTreeSet, HashMap};

use wfa2lib_rs::aligner::{AffineAligner, AlignmentScope};
use wfa2lib_rs::penalties::{AffinePenalties, WavefrontPenalties};

use crate::calling::{Candidate, Kind};
use crate::config::{Config, Library};
use crate::error::Result;
use crate::evidence::{Evidence, FragId, RetainedRead};
use crate::fit::Fit;
use crate::reference::RefSource;

pub(crate) const MISMATCH: i32 = 4;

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
    // A tandem duplication adds one junction. Around it the alternate haplotype is the end of
    // the copied interval followed by its start, whatever lies between them.
    if let Some((from, to)) = c.tandem() {
        let around = |at: i64| {
            reference.fetch(
                contig,
                (at - flank).max(0) as u64,
                (at + flank).max(0) as u64,
            )
        };
        let mut alt = reference.fetch(contig, (to - flank).max(0) as u64, to.max(0) as u64)?;
        alt.extend(reference.fetch(contig, from.max(0) as u64, (from + flank).max(0) as u64)?);
        let reference_contigs = if to - from > flank {
            vec![around(from)?, around(to)?]
        } else {
            vec![reference.fetch(
                contig,
                (from - flank).max(0) as u64,
                (to + flank).max(0) as u64,
            )?]
        };
        return Ok(Some(Contigs {
            alt,
            reference: reference_contigs,
        }));
    }
    let inserted: &[u8] = match (c.kind, &c.seq) {
        (Kind::Del, None) => &[],
        (Kind::Del | Kind::Ins, Some(s)) => s,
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
    let (lo, hi) = match c.tandem() {
        Some((from, to)) => (from - reach, to + reach),
        None => (c.start - reach, c.end + reach),
    };
    // Only reads reaching a junction matter, and a tandem copy's are at its two ends.
    let beside = |r: &RetainedRead| match c.tandem() {
        Some((from, to)) => {
            r.end >= from - reach && r.start <= from + reach
                || r.end >= to - reach && r.start <= to + reach
        }
        None => true,
    };

    // Reads are sorted by start; a read cannot end much past the fragment window.
    let first = reads.partition_point(|r| (r.tid, r.start) < (c.tid, lo - reach));
    let mut fit = Fit::default();
    for r in &reads[first..] {
        if r.tid != c.tid || r.start > hi {
            break;
        }
        if r.end < lo || !beside(r) || fit.fragments.contains(&r.frag) {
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

/// Orthogonal read evidence for one complete allele, deduplicated per fragment.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct AlleleBalance {
    pub alt: BTreeSet<FragId>,
    pub reference: BTreeSet<FragId>,
    /// At least one read fits no available haplotype, even if its mate fits ALT.
    pub neither: BTreeSet<FragId>,
    /// All bounded, eligible fragments examined, including ambiguous/tied reads.
    pub examined: usize,
}

impl AlleleBalance {
    pub fn contradicts(&self, config: &Config) -> bool {
        self.neither.len() >= config.min_support as usize
            && self.neither.len() as f64 >= config.unexplained_fraction * self.examined as f64
    }
}

/// Test the allele without assuming every sample has REF plus exactly one ALT.
/// Other independently supported local hypotheses can explain reads on a second
/// non-reference haplotype. Ambiguous reads do not count as ALT preference or as
/// unexplained reads. Only confidently mapped local reads/context are examined;
/// XA placements and rescued mates are assembly inputs, not independent anchors.
// Explicit inputs keep this scoring independent of caller or BAM state.
#[allow(clippy::too_many_arguments)]
pub fn allele_balance(
    c: &Candidate,
    alternatives: &[&Candidate],
    contig: &str,
    evidence: &Evidence,
    reference: &dyn RefSource,
    scorer: &mut ReadScorer,
    config: &Config,
    library: &Library,
) -> Result<Option<AlleleBalance>> {
    let flank = i64::from(library.read_len) * 2;
    let Some(contigs) = build_contigs(c, contig, reference, flank)? else {
        return Ok(None);
    };
    // A tandem duplication's reads lie at both ends of the copied interval.
    let (first_at, last_at) = c.tandem().unwrap_or((c.start, c.end));
    let near = |start: i64, end: i64| {
        let inside = |at: i64| start >= at - flank && end <= at + flank;
        inside(first_at) || inside(last_at)
            // A CIGAR/split read spanning a long deletion has endpoints on
            // different flanks; its reference span is much longer than its sequence.
            || (start >= first_at - flank && start <= first_at
                && end >= last_at && end <= last_at + flank)
    };
    // Built only if a read fits neither primary hypothesis. The competing contigs
    // borrow no new BAM records, and are discarded after this candidate's test.
    let mut other_contigs: Option<Vec<Vec<u8>>> = None;
    const ALT: u8 = 1;
    const REF: u8 = 2;
    const NEITHER: u8 = 8;
    let mut fragments: HashMap<FragId, u8> = HashMap::new();
    let mut test = |seq: &[u8], frag: FragId| -> Result<()> {
        // A carrier's background is offered to REF as well, so background SNPs
        // can explain reads without manufacturing preference for the SV.
        let alt = std::iter::once(contigs.alt.as_slice())
            .chain(c.context_alt.iter().map(Vec::as_slice))
            .map(|x| scorer.score(seq, x))
            .min()
            .unwrap_or(scorer.max_score);
        let best_ref = contigs
            .reference
            .iter()
            .chain(&c.context_ref)
            .map(|x| scorer.score(seq, x))
            .min()
            .unwrap_or(scorer.max_score);
        let flags = fragments.entry(frag).or_default();
        if alt <= config.unexplained_score || best_ref <= config.unexplained_score {
            if alt + config.alt_margin <= best_ref {
                *flags |= ALT;
            } else if best_ref + config.alt_margin <= alt {
                *flags |= REF;
            }
            return Ok(());
        }
        if other_contigs.is_none() {
            let mut others = Vec::new();
            for other in alternatives {
                if std::ptr::eq(c, *other)
                    || other.tid != c.tid
                    || !other.precise
                    || !other.filters.is_empty()
                    || other.alt_support.is_none_or(|n| n < config.min_support)
                    || other.start > c.end + flank
                    || other.end < c.start - flank
                {
                    continue;
                }
                if let Some(other) = build_contigs(other, contig, reference, flank)? {
                    others.push(other.alt);
                }
            }
            other_contigs = Some(others);
        }
        if !other_contigs
            .as_ref()
            .unwrap()
            .iter()
            .any(|other| scorer.score(seq, other) <= config.unexplained_score)
        {
            *flags |= NEITHER;
        }
        Ok(())
    };
    let first = evidence
        .reads
        .partition_point(|r| (r.tid, r.start) < (c.tid, first_at - flank));
    for read in &evidence.reads[first..] {
        if read.tid != c.tid || read.start > last_at + flank {
            break;
        }
        if near(
            read.start - i64::from(read.lead_clip),
            read.end + i64::from(read.trail_clip),
        ) {
            test(&read.seq, read.frag)?;
        }
    }
    let first = evidence
        .context
        .partition_point(|r| (r.tid, r.start) < (c.tid, first_at - flank));
    for read in &evidence.context[first..] {
        if read.tid != c.tid || read.start > last_at + flank {
            break;
        }
        if near(read.start, read.end) {
            test(&read.seq, read.frag)?;
        }
    }
    let mut balance = AlleleBalance {
        examined: fragments.len(),
        ..AlleleBalance::default()
    };
    for (frag, flags) in fragments {
        // Mates are orthogonal evidence. An ALT-preferring read does not explain
        // a different mate's missing payload; a tied flank read does not erase ALT.
        // Their fragment contributes once to depth, but may carry both signs.
        if flags & ALT != 0 {
            balance.alt.insert(frag);
        }
        if flags & REF != 0 {
            balance.reference.insert(frag);
        }
        if flags & NEITHER != 0 {
            balance.neither.insert(frag);
        }
    }
    Ok(Some(balance))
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
    fn balance_reference() -> Vec<u8> {
        let mut x = 51u64;
        (0..2000)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 60) as usize & 3]
            })
            .collect()
    }

    fn balance_library() -> Library {
        Library {
            median: 350.0,
            sigma: 50.0,
            read_len: 100,
        }
    }

    fn test_read(seq: Vec<u8>, frag: FragId) -> RetainedRead {
        RetainedRead {
            tid: 0,
            start: 950,
            end: 1000,
            lead_clip: 0,
            trail_clip: 50,
            seq,
            frag,
        }
    }

    #[test]
    fn read_balance_preserves_mixed_mate_evidence_without_double_counting_depth() {
        use crate::reference::MemoryRef;
        let reference_seq = balance_reference();
        let reference = MemoryRef(HashMap::from([("c".into(), reference_seq.clone())]));
        let c = Candidate::new(Kind::Del, 0, 1000, 1060);
        let mut alt = reference_seq[950..1000].to_vec();
        alt.extend_from_slice(&reference_seq[1060..1110]);
        let neither = vec![b'N'; 100];
        let evidence = Evidence {
            reads: vec![
                test_read(alt.clone(), 1),
                test_read(alt, 1),
                test_read(neither.clone(), 1),
                test_read(reference_seq[800..900].to_vec(), 1),
                test_read(reference_seq[950..1050].to_vec(), 2),
                test_read(neither, 3),
            ],
            ..Evidence::default()
        };
        let b = allele_balance(
            &c,
            &[],
            "c",
            &evidence,
            &reference,
            &mut ReadScorer::new(150),
            &Config::default(),
            &balance_library(),
        )
        .unwrap()
        .unwrap();
        assert_eq!(b.alt, BTreeSet::from([1]));
        assert_eq!(b.reference, BTreeSet::from([2]));
        assert_eq!(b.neither, BTreeSet::from([1, 3]));
        assert_eq!(b.examined, 3);
    }

    #[test]
    fn read_balance_keeps_junction_reads_spanning_a_long_reference_gap() {
        use crate::reference::MemoryRef;
        let seq = balance_reference();
        let reference = MemoryRef(HashMap::from([("c".into(), seq.clone())]));
        let c = Candidate::new(Kind::Del, 0, 500, 1500);
        let mut read_seq = seq[450..500].to_vec();
        read_seq.extend_from_slice(&seq[1500..1550]);
        let read = RetainedRead {
            tid: 0,
            start: 450,
            end: 1550,
            lead_clip: 0,
            trail_clip: 0,
            seq: read_seq,
            frag: 1,
        };
        let evidence = Evidence {
            reads: vec![read],
            ..Evidence::default()
        };
        let balance = allele_balance(
            &c,
            &[],
            "c",
            &evidence,
            &reference,
            &mut ReadScorer::new(150),
            &Config::default(),
            &balance_library(),
        )
        .unwrap()
        .unwrap();
        assert_eq!(balance.alt, BTreeSet::from([1]));
        assert!(balance.neither.is_empty());
    }

    #[test]
    fn second_nonreference_haplotype_explains_otherwise_unmatched_reads() {
        use crate::reference::MemoryRef;
        let reference_seq = balance_reference();
        let reference = MemoryRef(HashMap::from([("c".into(), reference_seq.clone())]));
        let mut a = Candidate::new(Kind::Ins, 0, 1000, 1000);
        a.seq = Some(vec![b'A'; 90]);
        a.precise = true;
        a.alt_support = Some(2);
        let mut b = Candidate::new(Kind::Ins, 0, 1000, 1000);
        b.seq = Some(vec![b'C'; 90]);
        b.precise = true;
        b.alt_support = Some(2);
        let alt_read = |payload: u8| {
            let mut seq = reference_seq[950..1000].to_vec();
            seq.extend_from_slice(&[payload; 50]);
            seq
        };
        let evidence = Evidence {
            reads: vec![
                test_read(alt_read(b'A'), 1),
                test_read(alt_read(b'C'), 2),
                test_read(alt_read(b'C'), 3),
            ],
            ..Evidence::default()
        };
        let classify = |alternatives: &[&Candidate]| {
            allele_balance(
                &a,
                alternatives,
                "c",
                &evidence,
                &reference,
                &mut ReadScorer::new(150),
                &Config::default(),
                &balance_library(),
            )
            .unwrap()
            .unwrap()
        };
        assert_eq!(classify(&[]).neither, BTreeSet::from([2, 3]));
        let explained = classify(&[&a, &b]);
        assert_eq!(explained.alt, BTreeSet::from([1]));
        assert!(explained.neither.is_empty());
        assert_eq!(explained.examined, 3);
        b.filters.push("LowRepeatSpanEvidence");
        assert_eq!(classify(&[&b]).neither, BTreeSet::from([2, 3]));
    }

    #[test]
    fn tied_flank_reads_are_examined_but_not_negative_or_allele_support() {
        use crate::reference::MemoryRef;
        let seq = balance_reference();
        let reference = MemoryRef(HashMap::from([("c".into(), seq.clone())]));
        let c = Candidate::new(Kind::Del, 0, 1000, 1060);
        let evidence = Evidence {
            context: vec![crate::evidence::ContextRead {
                tid: 0,
                start: 800,
                end: 900,
                seq: seq[800..900].to_vec(),
                frag: 7,
            }],
            ..Evidence::default()
        };
        let b = allele_balance(
            &c,
            &[],
            "c",
            &evidence,
            &reference,
            &mut ReadScorer::new(150),
            &Config::default(),
            &balance_library(),
        )
        .unwrap()
        .unwrap();
        assert_eq!(b.examined, 1);
        assert!(b.alt.is_empty() && b.reference.is_empty() && b.neither.is_empty());
    }

    #[test]
    fn carrier_context_rescues_junctions_without_crediting_background_snps() {
        use crate::reference::MemoryRef;
        let seq = balance_reference();
        let reference = MemoryRef(HashMap::from([("c".into(), seq.clone())]));
        let mut background = seq.clone();
        for at in (950..1120).step_by(10) {
            background[at] = if background[at] == b'A' { b'C' } else { b'A' };
        }
        let mut carrier = background.clone();
        carrier.drain(1000..1060);
        let evidence = Evidence {
            reads: vec![
                test_read(carrier[950..1050].to_vec(), 1),
                test_read(background[950..1050].to_vec(), 2),
            ],
            ..Evidence::default()
        };
        let mut c = Candidate::new(Kind::Del, 0, 1000, 1060);
        let classify = |c: &Candidate| {
            allele_balance(
                c,
                &[],
                "c",
                &evidence,
                &reference,
                &mut ReadScorer::new(150),
                &Config::default(),
                &balance_library(),
            )
            .unwrap()
            .unwrap()
        };
        assert_eq!(classify(&c).neither, BTreeSet::from([1, 2]));
        c.context_alt.push(carrier);
        c.context_ref.push(background);
        let b = classify(&c);
        assert_eq!(b.alt, BTreeSet::from([1]));
        assert_eq!(b.reference, BTreeSet::from([2]));
        assert!(b.neither.is_empty());
    }

    #[test]
    fn deletion_contig_preserves_replacement_sequence() {
        use crate::reference::MemoryRef;
        let seq = balance_reference();
        let reference = MemoryRef(HashMap::from([("c".into(), seq.clone())]));
        let mut c = Candidate::new(Kind::Del, 0, 1000, 1060);
        c.seq = Some(b"ACGT".to_vec());
        let contigs = build_contigs(&c, "c", &reference, 100).unwrap().unwrap();
        let mut expected = seq[900..1000].to_vec();
        expected.extend_from_slice(b"ACGT");
        expected.extend_from_slice(&seq[1060..1160]);
        assert_eq!(contigs.alt, expected);
    }
}
