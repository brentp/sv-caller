//! One diploid likelihood over all the alleles proposed at a locus.
//!
//! Follows Manta's published scoring, `P(d|a) = P(len|a) P(r1|a) P(r2|a)` with independent
//! fragments, extended from one alternate allele to several: every unordered pair of
//! haplotypes, the reference among them, is a genotype.
//!
//! Each read is aligned to each whole haplotype, with no assumption about where it lands,
//! so one read in a repeat can have many placements. A fragment takes the placements of its
//! two reads that best explain both the bases and the implied fragment length. Reads crossing
//! one junction fit any copy count of a repeat; a read or fragment reaching past the whole
//! allele does not, and this is the only evidence here that separates copy counts.
//!
//! All sites are treated alike. Uses reads and reference bases only.

use std::collections::BTreeMap;

use crate::assemble::reverse_complement;
use crate::calling::{Candidate, Kind};
use crate::config::{Config, Library};
use crate::error::Result;
use crate::evidence::{Evidence, FragId};
use crate::reference::RefSource;

/// Manta's SV heterozygosity. `P(R,a) = THETA`, `P(a,a) = THETA / 2`, shared among alleles.
const THETA: f64 = 1e-5;
/// Prior weight of two different alternate alleles, relative to `THETA`. Manta has a single
/// alternate allele, so this is ours. Compound heterozygotes are ordinary at tandem repeats.
const COMPOUND: f64 = 0.1;
/// Manta's chance that a fragment's length says nothing about its allele.
const CHIMERA: f64 = 1e-3;
/// Manta's chance that a read belongs to another haplotype, for each kind of haplotype.
const MAPPING_ERROR_REF: f64 = 1e-6;
const MAPPING_ERROR_ALT: f64 = 1e-4;
/// Per-base error, fixed because retained reads hold no base qualities.
const BASE_ERROR: f64 = 0.01;
/// Placements further than this from a read's best on a haplotype are not considered.
const PLACEMENT_MARGIN: i32 = 2;
/// Most placements kept for one read on one haplotype. Thinned evenly along the repeat,
/// which leaves the spacing small compared with the spread of fragment lengths.
const MAX_PLACEMENTS: usize = 64;
/// Most fragments scored at a locus, so a collapsed repeat cannot take unbounded time.
const MAX_FRAGMENTS: usize = 3_000;

fn edit_cost() -> f64 {
    (BASE_ERROR / 3.0).ln()
}

/// A read compiled for approximate search: Myers's bit-vector algorithm, in 64-bit blocks.
/// It costs a few word operations per haplotype base, whatever the read's fit.
pub(crate) struct Pattern {
    len: usize,
    peq: [Vec<u64>; 4],
    pv: Vec<u64>,
    mv: Vec<u64>,
    row: Vec<i32>,
}

fn code(base: u8) -> usize {
    match base {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

impl Pattern {
    pub(crate) fn new(read: &[u8]) -> Self {
        let blocks = read.len().div_ceil(64).max(1);
        let mut peq = [
            vec![0u64; blocks],
            vec![0u64; blocks],
            vec![0u64; blocks],
            vec![0u64; blocks],
        ];
        for (i, &b) in read.iter().enumerate() {
            let c = code(b);
            if c < 4 {
                peq[c][i / 64] |= 1 << (i % 64);
            }
        }
        Self {
            len: read.len(),
            peq,
            pv: vec![0; blocks],
            mv: vec![0; blocks],
            row: Vec::new(),
        }
    }

    /// For each end in `text`, the edit distance of the whole read to some substring of
    /// `text` ending there.
    pub(crate) fn scan(&mut self, text: &[u8]) -> &[i32] {
        self.row.clear();
        self.row.reserve(text.len());
        if self.len == 0 {
            self.row.resize(text.len(), 0);
            return &self.row;
        }
        let blocks = self.pv.len();
        let top_last = (self.len - 1) % 64;
        self.pv.fill(!0);
        self.mv.fill(0);
        let mut score = self.len as i32;
        for &t in text {
            let c = code(t);
            // A free start in the text: entering the top of each column costs nothing.
            let mut hin = 0i32;
            for b in 0..blocks {
                let eq0 = if c < 4 { self.peq[c][b] } else { 0 };
                let (pv, mv) = (self.pv[b], self.mv[b]);
                let xv = eq0 | mv;
                let eq = eq0 | u64::from(hin < 0);
                let xh = ((eq & pv).wrapping_add(pv) ^ pv) | eq;
                let mut ph = mv | !(xh | pv);
                let mut mh = pv & xh;
                let top = if b + 1 == blocks { top_last } else { 63 };
                let hout = ((ph >> top) & 1) as i32 - ((mh >> top) & 1) as i32;
                ph <<= 1;
                mh <<= 1;
                if hin < 0 {
                    mh |= 1;
                } else if hin > 0 {
                    ph |= 1;
                }
                self.pv[b] = mh | !(xv | ph);
                self.mv[b] = ph & xv;
                hin = hout;
            }
            score += hin;
            self.row.push(score);
        }
        &self.row
    }
}

/// Where a read lands on a haplotype. `start` assumes no net gap, which is accurate to a few
/// bases: small against the spread of fragment lengths.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Placement {
    start: usize,
    end: usize,
    edits: i32,
}

/// The distinct best placements of a read: local minima of its edit distance along the
/// haplotype, near its best. Empty if it fits nowhere within `max_edits`.
fn placements(pattern: &mut Pattern, text: &[u8], max_edits: i32) -> Vec<Placement> {
    let len = pattern.len;
    let row = pattern.scan(text);
    let Some(&best) = row.iter().min() else {
        return Vec::new();
    };
    if best > max_edits {
        return Vec::new();
    }
    let limit = (best + PLACEMENT_MARGIN).min(max_edits);
    let mut out = Vec::new();
    for (j, &d) in row.iter().enumerate() {
        let before = j.checked_sub(1).map_or(i32::MAX, |i| row[i]);
        let after = row.get(j + 1).copied().unwrap_or(i32::MAX);
        if d <= limit && d <= before && d < after {
            out.push(Placement {
                start: (j + 1).saturating_sub(len),
                end: j + 1,
                edits: d,
            });
        }
    }
    if out.len() > MAX_PLACEMENTS {
        // Prefer the closest fits, then keep them spread along the haplotype.
        let top = out.iter().filter(|p| p.edits == best).count();
        if top >= MAX_PLACEMENTS {
            out.retain(|p| p.edits == best);
        } else {
            let mut cut = best;
            while out.iter().filter(|p| p.edits <= cut + 1).count() <= MAX_PLACEMENTS {
                cut += 1;
            }
            out.retain(|p| p.edits <= cut);
        }
        let n = out.len();
        if n > MAX_PLACEMENTS {
            out = (0..MAX_PLACEMENTS)
                .map(|i| out[i * n / MAX_PLACEMENTS])
                .collect();
        }
    }
    out
}

/// One haplotype: its bases, and where stretches of reference were left out of them. Parts of
/// a long reference interval that no read can reach are replaced by a run of `N`.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Haplotype {
    seq: Vec<u8>,
    /// `(position, bases)`: this many true bases lie at this position beyond those written.
    jumps: Vec<(usize, i64)>,
}

impl Haplotype {
    /// True distance between two positions on this haplotype.
    fn distance(&self, from: usize, to: usize) -> i64 {
        let skipped: i64 = self
            .jumps
            .iter()
            .filter(|&&(at, _)| from <= at && at < to)
            .map(|&(_, bases)| bases)
            .sum();
        to as i64 - from as i64 + skipped
    }
}

/// An allele: reference `[start, end)` replaced by `seq`.
#[derive(Debug, Clone, Copy)]
struct Allele<'a> {
    start: i64,
    end: i64,
    seq: &'a [u8],
    /// A tandem copy of this reference interval, in place of `seq`.
    tandem: Option<(i64, i64)>,
}

fn allele_of(c: &Candidate) -> Option<Allele<'_>> {
    let tandem = c.tandem();
    if let Some((from, _)) = tandem {
        return Some(Allele {
            start: from,
            end: from,
            seq: &[],
            tandem,
        });
    }
    match (c.kind, &c.seq) {
        (Kind::Del, None) => Some(Allele {
            start: c.start,
            end: c.end,
            seq: &[],
            tandem,
        }),
        (Kind::Del | Kind::Ins, Some(s)) => Some(Allele {
            start: c.start,
            end: c.end,
            seq: s,
            tandem,
        }),
        _ => None,
    }
}

/// Reference intervals reads can reach from any breakpoint, and their bases.
struct Pieces {
    spans: Vec<(i64, i64)>,
    bases: Vec<Vec<u8>>,
    spacer: usize,
}

impl Pieces {
    fn new(
        alleles: &[Allele<'_>],
        contig: &str,
        reference: &dyn RefSource,
        pad: i64,
        spacer: usize,
    ) -> Result<Self> {
        let mut around: Vec<(i64, i64)> = alleles
            .iter()
            .flat_map(|a| {
                // A read crossing a tandem copy's junction aligns at either of its ends.
                let (first, last) = a.tandem.unwrap_or((a.start, a.end));
                [first, last]
            })
            .map(|at| ((at - pad).max(0), at + pad))
            .collect();
        around.sort_unstable();
        let mut spans: Vec<(i64, i64)> = Vec::new();
        for (lo, hi) in around {
            match spans.last_mut() {
                Some(last) if lo <= last.1 + 2 * spacer as i64 => last.1 = last.1.max(hi),
                _ => spans.push((lo, hi)),
            }
        }
        let bases = spans
            .iter()
            .map(|&(lo, hi)| reference.fetch(contig, lo as u64, hi as u64))
            .collect::<Result<Vec<_>>>()?;
        // A contig can end inside a piece.
        for (span, b) in spans.iter_mut().zip(&bases) {
            span.1 = span.0 + b.len() as i64;
        }
        Ok(Self {
            spans,
            bases,
            spacer,
        })
    }

    /// The reference coordinate of a position on the reference haplotype.
    fn coordinate(&self, position: usize) -> i64 {
        let mut at = position as i64;
        for &(lo, hi) in &self.spans {
            if at < hi - lo {
                return lo + at;
            }
            at -= hi - lo;
            if at < self.spacer as i64 {
                return hi;
            }
            at -= self.spacer as i64;
        }
        self.spans.last().map_or(0, |s| s.1)
    }

    /// Append the reference bases of `[from, to)` that these pieces hold.
    fn emit(&self, from: i64, to: i64, hap: &mut Haplotype) {
        let mut last: Option<i64> = None;
        for (&(lo, hi), bases) in self.spans.iter().zip(&self.bases) {
            let (a, b) = (lo.max(from), hi.min(to));
            if a >= b {
                continue;
            }
            if let Some(prev) = last {
                hap.seq.extend(std::iter::repeat_n(b'N', self.spacer));
                hap.jumps
                    .push((hap.seq.len(), a - prev - self.spacer as i64));
            }
            hap.seq
                .extend_from_slice(&bases[(a - lo) as usize..(b - lo) as usize]);
            last = Some(b);
        }
    }

    fn reference(&self) -> Haplotype {
        let mut hap = Haplotype {
            seq: Vec::new(),
            jumps: Vec::new(),
        };
        self.emit(i64::MIN, i64::MAX, &mut hap);
        hap
    }

    fn alternate(&self, allele: &Allele<'_>) -> Haplotype {
        let mut hap = Haplotype {
            seq: Vec::new(),
            jumps: Vec::new(),
        };
        // The reference up to the interval's end, then again from its start: long tandem
        // copies need no bases of their middle, which no read here can reach.
        if let Some((from, to)) = allele.tandem {
            self.emit(i64::MIN, to, &mut hap);
            self.emit(from, i64::MAX, &mut hap);
            return hap;
        }
        self.emit(i64::MIN, allele.start, &mut hap);
        hap.seq.extend_from_slice(allele.seq);
        self.emit(allele.end, i64::MAX, &mut hap);
        hap
    }
}

/// Rescued reads indexed by the position of their anchoring mates.
#[derive(Debug, Clone, Default)]
pub struct RescuedIndex(Vec<(i32, i64, usize)>);

impl RescuedIndex {
    pub fn new(evidence: &Evidence) -> Self {
        let mut index: Vec<_> = evidence
            .rescued
            .iter()
            .enumerate()
            .map(|(i, r)| (r.tid, r.pos, i))
            .collect();
        index.sort_unstable();
        Self(index)
    }
}

/// The reads of each fragment that can reach these reference intervals.
fn gather_fragments<'a>(
    tid: i32,
    spans: &[(i64, i64)],
    evidence: &'a Evidence,
    rescued: &RescuedIndex,
) -> BTreeMap<FragId, Vec<&'a [u8]>> {
    let mut fragments: BTreeMap<FragId, Vec<&'a [u8]>> = BTreeMap::new();
    let (Some(&(lo, _)), Some(&(_, hi))) = (spans.first(), spans.last()) else {
        return fragments;
    };
    let reaches = |start: i64, end: i64| {
        let i = spans.partition_point(|&(_, span_end)| span_end <= start);
        spans
            .get(i)
            .is_some_and(|&(span_start, _)| span_start < end)
    };
    // Reads start at most about a read before the interval they reach; a read spanning a
    // long gap is seen from its start, and its far side is what reaches a later piece.
    let reach_back = 1_000;
    let first = evidence
        .reads
        .partition_point(|r| (r.tid, r.start) < (tid, lo - reach_back));
    for r in &evidence.reads[first..] {
        if r.tid != tid || r.start >= hi {
            break;
        }
        if reaches(r.start, r.end.max(r.start + 1)) {
            fragments.entry(r.frag).or_default().push(&r.seq);
        }
    }
    let first = evidence
        .context
        .partition_point(|r| (r.tid, r.start) < (tid, lo - reach_back));
    for r in &evidence.context[first..] {
        if r.tid != tid || r.start >= hi {
            break;
        }
        if reaches(r.start, r.end.max(r.start + 1)) {
            fragments.entry(r.frag).or_default().push(&r.seq);
        }
    }
    let first = rescued
        .0
        .partition_point(|&(t, pos, _)| (t, pos) < (tid, lo));
    for &(t, pos, i) in &rescued.0[first..] {
        if t != tid || pos >= hi {
            break;
        }
        if !reaches(pos, pos + 1) {
            continue;
        }
        let r = &evidence.rescued[i];
        let reads = fragments.entry(r.frag).or_default();
        // A read can be both retained and rescued; it is still one observation.
        let same = reads
            .iter()
            .any(|&s| s == r.seq.as_slice() || reverse_complement(s) == r.seq);
        if !same {
            reads.push(&r.seq);
        }
    }
    for reads in fragments.values_mut() {
        reads.truncate(2);
    }
    fragments
}

/// Fragment-length probability: Manta's "this length or a more extreme one", mixed with the
/// chance of a chimera. The best possible value is close to one.
fn length_log_probability(length: i64, library: &Library) -> f64 {
    let z = (length as f64 - library.median).abs() / library.sigma.max(1.0);
    ((1.0 - CHIMERA) * erfc(z / std::f64::consts::SQRT_2) + CHIMERA).ln()
}

/// Complementary error function, to about seven digits (Numerical Recipes' `erfcc`).
fn erfc(x: f64) -> f64 {
    let z = x.abs();
    let t = 1.0 / (1.0 + 0.5 * z);
    let r = t
        * (-z * z - 1.26551223
            + t * (1.00002368
                + t * (0.37409196
                    + t * (0.09678418
                        + t * (-0.18628806
                            + t * (0.27886807
                                + t * (-1.13520398
                                    + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))))
            .exp();
    if x >= 0.0 { r } else { 2.0 - r }
}

fn log_add(a: f64, b: f64) -> f64 {
    let (hi, lo) = if a > b { (a, b) } else { (b, a) };
    hi + (lo - hi).exp().ln_1p()
}

/// The log likelihood of one fragment on each haplotype, and the extent of its likeliest
/// placement on the first of them, the reference. `reads[r][h]` holds read `r`'s placements on
/// haplotype `h`, and `unplaced` is the score of a read with none.
fn fragment_likelihoods(
    reads: &[Vec<Vec<Placement>>],
    haplotypes: &[Haplotype],
    unplaced: f64,
    library: &Library,
) -> (Vec<f64>, Option<(usize, usize)>) {
    let cost = edit_cost();
    // Each read's best fit on each haplotype, for what a mismapping could explain.
    let best: Vec<Vec<f64>> = reads
        .iter()
        .map(|by_hap| {
            by_hap
                .iter()
                .map(|p| {
                    p.iter()
                        .map(|x| f64::from(x.edits) * cost)
                        .fold(unplaced, f64::max)
                })
                .collect()
        })
        .collect();
    let mixed = |r: usize, h: usize, own: f64| {
        let other = (0..haplotypes.len())
            .filter(|&o| o != h)
            .map(|o| best[r][o])
            .fold(f64::NEG_INFINITY, f64::max);
        let m = if h == 0 {
            MAPPING_ERROR_REF
        } else {
            MAPPING_ERROR_ALT
        };
        if other.is_finite() {
            log_add((1.0 - m).ln() + own, m.ln() + other)
        } else {
            own
        }
    };
    let mut extent = None;
    let likelihoods = (0..haplotypes.len())
        .map(|h| {
            if let [first, second] = reads
                && !first[h].is_empty()
                && !second[h].is_empty()
            {
                let mut top = (f64::NEG_INFINITY, 0.0, 0.0, 0.0);
                for a in &first[h] {
                    for b in &second[h] {
                        let (la, lb) = (f64::from(a.edits) * cost, f64::from(b.edits) * cost);
                        let (from, to) = (a.start.min(b.start), a.end.max(b.end));
                        let g = length_log_probability(haplotypes[h].distance(from, to), library);
                        if la + lb + g > top.0 {
                            top = (la + lb + g, la, lb, g);
                            if h == 0 {
                                extent = Some((from, to));
                            }
                        }
                    }
                }
                mixed(0, h, top.1) + mixed(1, h, top.2) + top.3
            } else {
                if h == 0 {
                    // Of a pair with one read unplaced, the placed read says where it lies.
                    let placed = reads.iter().filter_map(|by_hap| {
                        by_hap[0]
                            .iter()
                            .min_by_key(|p| p.edits)
                            .map(|p| (p.start, p.end))
                    });
                    extent = placed.reduce(|x, y| (x.0.min(y.0), x.1.max(y.1)));
                }
                (0..reads.len()).map(|r| mixed(r, h, best[r][h])).sum()
            }
        })
        .collect();
    (likelihoods, extent)
}

/// The verdict on a locus's alleles.
#[derive(Debug, Clone, PartialEq)]
pub struct LocusGenotype {
    /// The likeliest pair: indexes into the alleles given, or `None` for the reference.
    pub pair: (Option<usize>, Option<usize>),
    /// `-10 log10 P(reference homozygote | reads)`.
    pub qual: f64,
    /// `-10 log10 P(the likeliest pair is wrong | reads)`.
    pub gq: f64,
    /// For each allele, `-10 log10 P(no haplotype carries it | reads)`.
    pub allele_gq: Vec<f64>,
}

fn phred(log_p: f64) -> f64 {
    (-10.0 * log_p / std::f64::consts::LN_10).clamp(0.0, 9_999.0)
}

/// The posterior over diploid pairs of haplotypes, on a log scale.
struct PairPosterior {
    best: (usize, usize),
    /// For each haplotype, the probability that neither copy is it.
    absent: Vec<f64>,
    /// The probability that the best pair is wrong.
    wrong: f64,
    /// The probability of two copies of the reference.
    reference: f64,
}

/// Choose among log likelihoods per fragment per haplotype, where haplotype 0 is the
/// reference. Each returned index is a haplotype.
///
/// A fragment lying inside the reference a haplotype removes cannot have come from that
/// haplotype, so it says nothing against a pair holding it: all of it goes to the other copy.
/// Otherwise each one would charge a deletion what any allele keeping that sequence avoids,
/// and more so the larger the deletion.
fn best_pair(
    likelihoods: &[Vec<f64>],
    extents: &[Option<(i64, i64)>],
    removed: &[Option<(i64, i64)>],
) -> PairPosterior {
    let haplotypes = removed.len();
    let k = haplotypes - 1;
    let half = 0.5f64.ln();
    let lacks = |h: usize, d: usize| match (removed[h], extents[d]) {
        (Some((from, to)), Some((lo, hi))) => from <= lo && hi <= to,
        _ => false,
    };
    let mut pairs = Vec::new();
    for a in 0..haplotypes {
        for b in a..haplotypes {
            let prior = match (a, b) {
                (0, 0) => 1.0 - 1.5 * THETA,
                (0, _) => THETA / k as f64,
                _ if a == b => THETA / (2 * k) as f64,
                _ => COMPOUND * THETA / (k * (k - 1) / 2) as f64,
            };
            let total: f64 = prior.ln()
                + likelihoods
                    .iter()
                    .enumerate()
                    .map(|(d, l)| {
                        if a == b {
                            return l[a];
                        }
                        match (lacks(a, d), lacks(b, d)) {
                            (true, false) => l[b],
                            (false, true) => l[a],
                            _ => half + log_add(l[a], l[b]),
                        }
                    })
                    .sum::<f64>();
            pairs.push((a, b, total));
        }
    }
    // Earlier haplotypes win exact ties, which are common when no read separates two alleles.
    let &(a, b, _) = pairs
        .iter()
        .reduce(|x, y| if y.2 > x.2 + 1e-9 { y } else { x })
        .expect("the reference pair always exists");
    let sum = |keep: &dyn Fn(usize, usize) -> bool| {
        pairs
            .iter()
            .filter(|&&(x, y, _)| keep(x, y))
            .map(|&(_, _, t)| t)
            .fold(f64::NEG_INFINITY, log_add)
    };
    let total = sum(&|_, _| true);
    let absent: Vec<f64> = (0..haplotypes)
        .map(|h| sum(&|x, y| x != h && y != h) - total)
        .collect();
    PairPosterior {
        best: (a, b),
        absent,
        wrong: sum(&|x, y| (x, y) != (a, b)) - total,
        reference: pairs[0].2 - total,
    }
}

/// Score every diploid pair of the candidates' haplotypes against local reads. `None` if no
/// candidate has an allele. Candidates earlier in the list win exact ties.
#[allow(clippy::too_many_arguments)]
pub fn genotype_locus(
    candidates: &[&Candidate],
    contig: &str,
    evidence: &Evidence,
    rescued: &RescuedIndex,
    reference: &dyn RefSource,
    config: &Config,
    library: &Library,
) -> Result<Option<LocusGenotype>> {
    let alleles: Vec<(usize, Allele<'_>)> = candidates
        .iter()
        .enumerate()
        .filter_map(|(i, c)| allele_of(c).map(|a| (i, a)))
        .take(config.genotype_max_alleles)
        .collect();
    let Some(&(first, _)) = alleles.first() else {
        return Ok(None);
    };
    let read_len = i64::from(library.read_len);
    let pad = (library.median + 4.0 * library.sigma) as i64 + 2 * read_len;
    let bare: Vec<Allele<'_>> = alleles.iter().map(|&(_, a)| a).collect();
    let pieces = Pieces::new(
        &bare,
        contig,
        reference,
        pad,
        library.read_len as usize + 50,
    )?;

    // Equivalent placements of one change give the same haplotype, and count as one allele.
    let mut haplotypes = vec![pieces.reference()];
    // For each haplotype after the reference, which candidate it stands for.
    let mut owners: Vec<usize> = Vec::new();
    // For each candidate, the haplotype it gives, if any.
    let mut hap_of: Vec<Option<usize>> = vec![None; candidates.len()];
    for &(i, allele) in &alleles {
        let hap = pieces.alternate(&allele);
        match haplotypes.iter().position(|h| h.seq == hap.seq) {
            Some(h) => hap_of[i] = Some(h),
            None => {
                haplotypes.push(hap);
                owners.push(i);
                hap_of[i] = Some(haplotypes.len() - 1);
            }
        }
    }
    let n = candidates.len();
    if owners.is_empty() {
        // Every proposal spells the reference.
        return Ok(Some(LocusGenotype {
            pair: (None, None),
            qual: 0.0,
            gq: 0.0,
            allele_gq: vec![0.0; n],
        }));
    }

    let tid = candidates[first].tid;
    let fragments = gather_fragments(tid, &pieces.spans, evidence, rescued);
    let stride = fragments.len().div_ceil(MAX_FRAGMENTS).max(1);
    let max_edits = (library.read_len / 10).max(1) as i32;
    let unplaced = f64::from(max_edits + 1) * edit_cost();
    let mut likelihoods = Vec::with_capacity(fragments.len() / stride + 1);
    let mut extents = Vec::with_capacity(fragments.len() / stride + 1);
    for reads in fragments.values().step_by(stride) {
        let placed: Vec<Vec<Vec<Placement>>> = reads
            .iter()
            .map(|read| {
                let mut pattern = Pattern::new(read);
                haplotypes
                    .iter()
                    .map(|h| placements(&mut pattern, &h.seq, max_edits))
                    .collect()
            })
            .collect();
        let (likelihood, extent) = fragment_likelihoods(&placed, &haplotypes, unplaced, library);
        likelihoods.push(likelihood);
        extents.push(extent.map(|(from, to)| {
            (
                pieces.coordinate(from),
                pieces.coordinate(to.saturating_sub(1)) + 1,
            )
        }));
    }

    let mut removed = vec![None; haplotypes.len()];
    for &(i, allele) in &alleles {
        if let Some(h) = hap_of[i]
            && h > 0
            && owners[h - 1] == i
            && allele.end > allele.start
        {
            removed[h] = Some((allele.start, allele.end));
        }
    }
    let posterior = best_pair(&likelihoods, &extents, &removed);
    let (a, b) = posterior.best;
    let owner = |h: usize| (h > 0).then(|| owners[h - 1]);
    let mut allele_gq = vec![0.0; n];
    for i in 0..n {
        let Some(h) = hap_of[i] else { continue };
        if h == 0 {
            continue;
        }
        allele_gq[i] = phred(posterior.absent[h]);
    }
    Ok(Some(LocusGenotype {
        pair: (owner(a), owner(b)),
        qual: phred(posterior.reference),
        gq: phred(posterior.wrong),
        allele_gq,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::{ContextRead, RetainedRead};
    use crate::reference::MemoryRef;
    use std::collections::HashMap;

    fn random(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 60) as usize & 3]
            })
            .collect()
    }

    fn library() -> Library {
        Library {
            median: 300.0,
            sigma: 30.0,
            read_len: 100,
        }
    }

    /// Quadratic semi-global edit distance, for checking the bit-vector version.
    fn brute(read: &[u8], text: &[u8]) -> Vec<i32> {
        let mut column: Vec<i32> = (0..=read.len() as i32).collect();
        let mut out = Vec::new();
        for &t in text {
            let mut diagonal = column[0];
            column[0] = 0;
            for i in 1..=read.len() {
                let same = read[i - 1] == t && code(t) < 4;
                let next = (diagonal + i32::from(!same))
                    .min(column[i] + 1)
                    .min(column[i - 1] + 1);
                diagonal = column[i];
                column[i] = next;
            }
            out.push(column[read.len()]);
        }
        out
    }

    #[test]
    fn bit_vector_search_matches_the_quadratic_algorithm() {
        for (seed, len) in [
            (1, 10),
            (2, 63),
            (3, 64),
            (4, 65),
            (5, 128),
            (6, 150),
            (7, 200),
        ] {
            let text = random(600, seed);
            let mut read = text[100..100 + len].to_vec();
            read[len / 2] = b'N';
            read.remove(len / 3);
            assert_eq!(
                Pattern::new(&read).scan(&text),
                brute(&read, &text).as_slice(),
                "read length {len}"
            );
            let other = random(len, seed + 100);
            assert_eq!(
                Pattern::new(&other).scan(&text),
                brute(&other, &text).as_slice()
            );
        }
    }

    #[test]
    fn a_read_in_a_repeat_has_a_placement_at_every_copy() {
        let unit = random(20, 9);
        let mut text = random(100, 10);
        for _ in 0..6 {
            text.extend_from_slice(&unit);
        }
        text.extend(random(100, 11));
        let read: Vec<u8> = unit.iter().cycle().take(40).copied().collect();
        let p = placements(&mut Pattern::new(&read), &text, 4);
        let exact: Vec<_> = p.iter().filter(|x| x.edits == 0).map(|x| x.start).collect();
        assert_eq!(exact, vec![100, 120, 140, 160, 180]);
        assert!(placements(&mut Pattern::new(&random(40, 12)), &text, 4).is_empty());
    }

    #[test]
    fn a_haplotype_measures_true_distance_across_left_out_reference() {
        let seq = random(10_000, 13);
        let r = MemoryRef(HashMap::from([("c".to_owned(), seq.clone())]));
        let a = Allele {
            start: 1_000,
            end: 9_000,
            seq: b"",
            tandem: None,
        };
        let pieces = Pieces::new(&[a], "c", &r, 200, 150).unwrap();
        let reference = pieces.reference();
        assert_eq!(pieces.spans, vec![(800, 1200), (8800, 9200)]);
        assert_eq!(reference.seq.len(), 400 + 150 + 400);
        assert_eq!(
            reference.distance(100, 800),
            100 + 7600 + 300 + 150 - 150 + 150
        );
        assert_eq!(reference.distance(100, 300), 200);
        let alternate = pieces.alternate(&a);
        assert_eq!(alternate.seq.len(), 400);
        assert!(alternate.jumps.is_empty());
        assert_eq!(alternate.seq[..200], seq[800..1000]);
        assert_eq!(alternate.seq[200..], seq[9000..9200]);
    }

    #[test]
    fn a_tandem_haplotype_joins_the_interval_end_to_its_start() {
        let seq = random(30_000, 14);
        let r = MemoryRef(HashMap::from([("c".to_owned(), seq.clone())]));
        let a = Allele {
            start: 8_000,
            end: 8_000,
            seq: b"",
            tandem: Some((8_000, 20_000)),
        };
        let pieces = Pieces::new(&[a], "c", &r, 200, 150).unwrap();
        assert_eq!(pieces.spans, vec![(7_800, 8_200), (19_800, 20_200)]);
        let hap = pieces.alternate(&a);
        // Left flank and interval start, end of the interval, its start again, then its end
        // and the right flank.
        assert_eq!(hap.seq.len(), 400 + 150 + 200 + 200 + 150 + 400);
        assert_eq!(
            hap.seq[550..950],
            [&seq[19_800..20_000], &seq[8_000..8_200]].concat()
        );
        // A fragment over the junction has its length on this haplotype, with nothing
        // between its reads, and reads either side of it are the interval's length apart.
        assert_eq!(hap.distance(800, 900), 100);
        assert_eq!(hap.distance(100, 800), 700 + 12_000 - 400 - 150);
        // A fragment whose reads lie on the two ends of the interval only fits here.
        let reference = pieces.reference();
        assert_eq!(reference.distance(100, 700), 600 + 12_000 - 400 - 150);
    }

    /// Sample both reads of evenly placed fragments from a haplotype.
    fn sample(
        hap: &[u8],
        frag_from: u32,
        length: usize,
        n: usize,
        step: usize,
    ) -> Vec<(u32, Vec<u8>, Vec<u8>)> {
        (0..n)
            .map(|i| {
                let at = 50 + i * step;
                (
                    frag_from + i as u32,
                    hap[at..at + 100].to_vec(),
                    hap[at + length - 100..at + length].to_vec(),
                )
            })
            .collect()
    }

    /// Reads as context records near `at` of the reference: the likelihood looks only at
    /// their bases, wherever an aligner put them.
    fn evidence_of(fragments: &[(u32, Vec<u8>, Vec<u8>)], at: i64) -> Evidence {
        let mut context = Vec::new();
        for (frag, a, b) in fragments {
            for seq in [a, b] {
                context.push(ContextRead {
                    frag: *frag,
                    tid: 0,
                    start: at,
                    end: at + 100,
                    seq: seq.clone(),
                });
            }
        }
        Evidence {
            context,
            ..Evidence::default()
        }
    }

    fn insertion(start: i64, seq: &[u8]) -> Candidate {
        let mut c = Candidate::new(Kind::Ins, 0, start, start);
        c.seq = Some(seq.to_vec());
        c.inserted = Some(seq.len() as u32);
        c.precise = true;
        c
    }

    fn genotype(candidates: &[&Candidate], reference: &[u8], evidence: &Evidence) -> LocusGenotype {
        let r = MemoryRef(HashMap::from([("c".to_owned(), reference.to_vec())]));
        genotype_locus(
            candidates,
            "c",
            evidence,
            &RescuedIndex::new(evidence),
            &r,
            &Config::default(),
            &library(),
        )
        .unwrap()
        .unwrap()
    }

    fn with_insertion(reference: &[u8], at: usize, seq: &[u8]) -> Vec<u8> {
        [&reference[..at], seq, &reference[at..]].concat()
    }

    #[test]
    fn reference_reads_give_the_reference_homozygote() {
        let seq = random(3_000, 21);
        let wrong = insertion(1_500, &random(80, 22));
        let reads = sample(&seq[1_100..], 0, 300, 30, 20);
        let g = genotype(&[&wrong], &seq, &evidence_of(&reads, 1_400));
        assert_eq!(g.pair, (None, None));
        assert!(g.qual < 1.0, "{g:?}");
    }

    #[test]
    fn a_heterozygous_allele_beats_a_wrong_sequence_and_its_homozygote() {
        let seq = random(3_000, 23);
        let payload = random(80, 24);
        let truth = insertion(1_500, &payload);
        let decoy = insertion(1_500, &random(80, 25));
        let hap = with_insertion(&seq, 1_500, &payload);
        let mut reads = sample(&hap[1_150..], 0, 300, 25, 20);
        reads.extend(sample(&seq[1_150..], 100, 300, 25, 20));
        let g = genotype(&[&decoy, &truth], &seq, &evidence_of(&reads, 1_400));
        assert_eq!(g.pair, (None, Some(1)), "{g:?}");
        assert!(g.qual > 20.0 && g.gq > 20.0, "{g:?}");
        assert!(g.allele_gq[1] > 20.0 && g.allele_gq[0] < 1.0, "{g:?}");
    }

    #[test]
    fn two_real_alleles_are_both_kept() {
        let seq = random(3_000, 26);
        let (x, y) = (random(80, 27), random(90, 28));
        let (cx, cy) = (insertion(1_500, &x), insertion(1_500, &y));
        let mut reads = sample(&with_insertion(&seq, 1_500, &x)[1_150..], 0, 300, 25, 20);
        reads.extend(sample(
            &with_insertion(&seq, 1_500, &y)[1_150..],
            100,
            300,
            25,
            20,
        ));
        let g = genotype(&[&cx, &cy], &seq, &evidence_of(&reads, 1_400));
        assert_eq!(g.pair, (Some(0), Some(1)), "{g:?}");
    }

    /// Copy counts of a tandem repeat that crossing reads cannot tell apart.
    fn repeat_locus() -> (Vec<u8>, Vec<u8>) {
        let unit = random(30, 31);
        let mut seq = random(1_500, 32);
        // Longer than a read, so that no read reaches past the event.
        for _ in 0..8 {
            seq.extend_from_slice(&unit);
        }
        seq.extend(random(1_500, 33));
        (seq, unit)
    }

    #[test]
    fn fragment_lengths_separate_copy_counts_that_reads_cannot() {
        let (seq, unit) = repeat_locus();
        let two: Vec<u8> = unit.iter().cycle().take(60).copied().collect();
        let six: Vec<u8> = unit.iter().cycle().take(180).copied().collect();
        let (right, wrong) = (insertion(1_500, &two), insertion(1_500, &six));
        let hap = with_insertion(&seq, 1_500, &two);
        // The repeat on this haplotype is [1500, 1800), longer than a read. These fragments
        // have both ends just outside it: reads see only a junction, and lengths see the rest.
        let reads = sample(&hap[1_340..], 0, 500, 10, 1);
        let library = Library {
            median: 500.0,
            sigma: 30.0,
            read_len: 100,
        };
        let r = MemoryRef(HashMap::from([("c".to_owned(), seq.clone())]));
        let evidence = evidence_of(&reads, 1_400);
        let g = genotype_locus(
            &[&wrong, &right],
            "c",
            &evidence,
            &RescuedIndex::new(&evidence),
            &r,
            &Config::default(),
            &library,
        )
        .unwrap()
        .unwrap();
        assert_eq!(g.pair, (Some(1), Some(1)), "{g:?}");
        assert!(g.allele_gq[1] > 20.0, "{g:?}");
    }

    #[test]
    fn with_no_read_to_separate_them_the_first_allele_wins_with_low_confidence() {
        // A two-copy repeat a read can cross, so the reference is told from both alleles,
        // while reads leaving it on one side fit either larger copy count.
        let unit = random(20, 34);
        let mut seq = random(1_500, 35);
        seq.extend_from_slice(&unit);
        seq.extend_from_slice(&unit);
        seq.extend(random(1_500, 36));
        let four: Vec<u8> = unit.iter().cycle().take(80).copied().collect();
        let six: Vec<u8> = unit.iter().cycle().take(120).copied().collect();
        let (a, b) = (insertion(1_500, &four), insertion(1_500, &six));
        let hap = with_insertion(&seq, 1_500, &four);
        let evidence = Evidence {
            reads: (0..12)
                .map(|i| RetainedRead {
                    tid: 0,
                    start: 1_490 + i,
                    end: 1_590 + i,
                    lead_clip: 0,
                    trail_clip: 0,
                    seq: hap[1_490 + i as usize..1_590 + i as usize].to_vec(),
                    frag: i as u32,
                })
                .collect(),
            ..Evidence::default()
        };
        let forward = genotype(&[&a, &b], &seq, &evidence);
        let backward = genotype(&[&b, &a], &seq, &evidence);
        assert_eq!(forward.pair, (Some(0), Some(0)), "{forward:?}");
        assert_eq!(backward.pair, (Some(0), Some(0)), "{backward:?}");
        assert!(forward.qual > 20.0, "{forward:?}");
        assert!(forward.gq < 10.0, "{forward:?}");
    }

    #[test]
    fn reads_inside_a_deletion_do_not_favour_an_allele_that_keeps_them() {
        let seq = random(4_000, 61);
        let del = {
            let mut c = Candidate::new(Kind::Del, 0, 1_500, 2_100);
            c.precise = true;
            c
        };
        // A decoy elsewhere in the deleted interval that no read supports.
        let decoy = insertion(1_800, &random(70, 62));
        let hap = [&seq[..1_500], &seq[2_100..]].concat();
        // Six fragments prove the deletion. Many more lie inside it, on the other copy.
        let mut reads = sample(&hap[1_200..], 0, 300, 6, 40);
        reads.extend(sample(&seq[1_500..], 100, 300, 40, 6));
        let g = genotype(&[&decoy, &del], &seq, &evidence_of(&reads, 1_400));
        assert_eq!(g.pair, (None, Some(1)), "{g:?}");
        assert!(g.allele_gq[1] > 20.0, "{g:?}");
    }

    #[test]
    fn equivalent_alleles_count_once() {
        let seq = random(3_000, 41);
        let payload = random(80, 42);
        let (a, b) = (insertion(1_500, &payload), insertion(1_500, &payload));
        let hap = with_insertion(&seq, 1_500, &payload);
        let reads = sample(&hap[1_150..], 0, 300, 25, 20);
        let g = genotype(&[&a, &b], &seq, &evidence_of(&reads, 1_400));
        assert_eq!(g.pair, (Some(0), Some(0)), "{g:?}");
        assert_eq!(g.allele_gq[0], g.allele_gq[1]);
    }

    #[test]
    fn a_long_deletion_is_scored_without_holding_its_interior() {
        let seq = random(60_000, 51);
        let (start, end) = (10_000, 50_000);
        let c = Candidate::new(Kind::Del, 0, start, end);
        let mut c = c;
        c.precise = true;
        let hap = [&seq[9_000..10_000], &seq[50_000..51_000]].concat();
        let reads = sample(&hap[600..], 0, 300, 30, 20);
        let g = genotype(&[&c], &seq, &evidence_of(&reads, 9_900));
        assert_eq!(g.pair.1, Some(0), "{g:?}");
        assert!(g.qual > 20.0, "{g:?}");
    }
}
