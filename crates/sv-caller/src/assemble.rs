//! Local assembly: building alleles from reads that disagree with the reference.
//!
//! In a repeat, an aligner rarely reports a long gap for a read crossing an event. It
//! writes short clips, small wrong gaps and mismatches instead, each too weak to place
//! the event, but the reads' bases still spell the allele. So reads with any such
//! signal are assembled locus by locus, and each contig is aligned back to the local
//! reference to read off the differences. A contig's allele is only a hypothesis until
//! whole reads fit it, in the same test as every other candidate.

use std::borrow::Cow;
use std::collections::BTreeSet;

use crate::fasthash::{HashMap, HashSet};

use wfa2lib_rs::aligner::{Affine2pAligner, AlignStatus, AlignmentScope};
use wfa2lib_rs::penalties::{Affine2pPenalties, WavefrontPenalties};

use crate::clips::{assemble_insertion, place};
use crate::config::{Config, Library};
use crate::edits::{Edit, anchored_ops, reduce, with_undone};
use crate::error::Result;
use crate::evidence::{Evidence, FragId, Side};
use crate::paths::{
    AnchoredPath, HaplotypeFit, MAX_BACKGROUND_CHANGE, Mates, PathParams, Tables, WindowFit,
    fits_only_beyond, search, unexplained,
};
use crate::pool::{PoolIndex, anchored_allele, bridging_fragments};
use crate::reference::RefSource;

/// A locus with enough disagreeing reads to be worth assembling.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Region {
    pub tid: i32,
    pub start: i64,
    pub end: i64,
    /// Indexes into `Evidence::reads`.
    pub reads: Vec<usize>,
    /// Indexes into `Evidence::rescued`.
    pub rescued: Vec<usize>,
    /// Indexes into `Evidence::context`.
    pub context: Vec<usize>,
    /// Placements in `Evidence::alternatives.hits` overlapping this assembly window.
    pub alternatives: Vec<usize>,
}

impl Region {
    /// How many of [`Self::seqs`], which come last, were recruited from alternatives.
    pub fn seqs_from_alternatives(&self, evidence: &Evidence) -> usize {
        self.seqs(evidence).len() - self.reads.len() - self.rescued.len() - self.context.len()
    }

    /// The reads placed at this locus, with their fragments.
    pub fn fragments<'a>(&self, evidence: &'a Evidence) -> Vec<(FragId, &'a [u8])> {
        let reads = self
            .reads
            .iter()
            .map(|&i| (evidence.reads[i].frag, evidence.reads[i].seq.as_slice()));
        let rescued = self
            .rescued
            .iter()
            .map(|&i| (evidence.rescued[i].frag, evidence.rescued[i].seq.as_slice()));
        let context = self
            .context
            .iter()
            .map(|&i| (evidence.context[i].frag, evidence.context[i].seq.as_slice()));
        reads.chain(rescued).chain(context).collect()
    }

    /// Every sequence to assemble here: local reads first, then recruited ones.
    pub fn seqs<'a>(&self, evidence: &'a Evidence) -> Vec<Cow<'a, [u8]>> {
        self.seqs_by_fragment(evidence)
            .into_iter()
            .map(|(_, s)| s)
            .collect()
    }

    /// [`Self::seqs`], with the fragment of each.
    pub fn seqs_by_fragment<'a>(&self, evidence: &'a Evidence) -> Vec<(FragId, Cow<'a, [u8]>)> {
        let reads = self
            .reads
            .iter()
            .map(|&i| (evidence.reads[i].frag, evidence.reads[i].seq.as_slice()));
        let rescued = self
            .rescued
            .iter()
            .map(|&i| (evidence.rescued[i].frag, evidence.rescued[i].seq.as_slice()));
        let context = self
            .context
            .iter()
            .map(|&i| (evidence.context[i].frag, evidence.context[i].seq.as_slice()));
        let mut existing: HashMap<FragId, Vec<&[u8]>> = HashMap::default();
        let mut seqs = Vec::new();
        for (frag, seq) in reads.chain(rescued).chain(context) {
            if !self.alternatives.is_empty() {
                existing.entry(frag).or_default().push(seq);
            }
            seqs.push((frag, Cow::Borrowed(seq)));
        }
        let mut seen = HashSet::default();
        for &i in &self.alternatives {
            let hit = &evidence.alternatives.hits[i];
            let read = &evidence.alternatives.reads[hit.read];
            let seq = if hit.flip {
                Cow::Owned(reverse_complement(&read.seq))
            } else {
                Cow::Borrowed(read.seq.as_slice())
            };
            let distinct_orientation = hit.flip && seq.as_ref() != read.seq;
            if !seen.insert((hit.read, distinct_orientation)) {
                continue;
            }
            // XA can point back to the same locus as an existing primary/rescued
            // read. Repeated placements must not multiply its graph support.
            if existing
                .get(&read.frag)
                .is_some_and(|ss| ss.iter().any(|s| *s == seq.as_ref()))
            {
                continue;
            }
            seqs.push((read.frag, seq));
        }
        seqs
    }
}

/// Group reads with signal into loci, keeping those with enough distinct fragments.
/// Reads must be in coordinate order, as extraction leaves them.
pub fn active_regions(evidence: &Evidence, config: &Config, library: &Library) -> Vec<Region> {
    // Signal within a fragment of other signal is one locus: the two sides of a deletion.
    let gap = library.median as i64;
    let mut regions: Vec<Region> = Vec::new();
    // Unmapped mates mark a locus too: a long insertion leaves little else.
    let unplaced: Vec<usize> = (0..evidence.rescued.len())
        .filter(|&i| evidence.rescued[i].unmapped)
        .collect();
    type RegionSignal = (i32, i64, i64, Option<usize>, Option<FragId>);
    let mut events: Vec<RegionSignal> = evidence
        .reads
        .iter()
        .enumerate()
        .map(|(i, r)| (r.tid, r.start, r.end, Some(i), Some(r.frag)))
        .collect();
    events.extend(unplaced.iter().map(|&i| {
        let r = &evidence.rescued[i];
        (r.tid, r.pos, r.pos + 1, None, None)
    }));
    // Discordant inward-facing pairs connect the two sides of a deletion, even
    // when the flanks would otherwise be assembled in different reference windows.
    let read_len = i64::from(library.read_len);
    events.extend(evidence.pairs.iter().filter_map(|p| {
        let start = (p.left - read_len).max(0);
        let end = p.right + read_len;
        (end - start <= config.asm_max_region).then_some((p.tid, start, end, None, Some(p.frag)))
    }));
    events.sort_by_key(|e| (e.0, e.1, e.2));
    let mut frags: Vec<BTreeSet<FragId>> = Vec::new();
    for (tid, start, end, read, frag) in events {
        let extend = regions.last().is_some_and(|r| {
            r.tid == tid
                && start <= r.end + gap
                && end.max(r.end) - r.start <= config.asm_max_region
        });
        if !extend {
            regions.push(Region {
                tid,
                start,
                end,
                reads: Vec::new(),
                rescued: Vec::new(),
                context: Vec::new(),
                alternatives: Vec::new(),
            });
            frags.push(BTreeSet::new());
        }
        let region = regions.last_mut().expect("just ensured");
        region.end = region.end.max(end);
        if let Some(i) = read {
            region.reads.push(i);
        }
        if let Some(frag) = frag {
            frags.last_mut().expect("parallel to regions").insert(frag);
        }
    }
    // Count unmapped mates by the fragment they belong to, within mate distance.
    let reach = (library.median + config.pe_z * library.sigma) as i64;
    let mut order: Vec<usize> = (0..evidence.rescued.len()).collect();
    order.sort_by_key(|&i| (evidence.rescued[i].tid, evidence.rescued[i].pos));
    for &i in &order {
        let r = &evidence.rescued[i];
        let first = regions.partition_point(|g| (g.tid, g.end + reach) < (r.tid, r.pos));
        for (g, f) in regions.iter_mut().zip(frags.iter_mut()).skip(first) {
            if g.tid != r.tid || g.start - reach > r.pos {
                break;
            }
            g.rescued.push(i);
            if r.unmapped {
                f.insert(r.frag);
            }
        }
    }
    let mut regions: Vec<Region> = regions
        .into_iter()
        .zip(frags)
        .filter(|(_, f)| f.len() as u32 >= config.asm_min_reads)
        .map(|(g, _)| g)
        .collect();
    // Ordinary reads are kept in coordinate order, around all signal.
    let context = &evidence.context;
    for g in &mut regions {
        g.alternatives = evidence.alternatives.overlapping(
            g.tid,
            g.start - config.asm_context,
            g.end + config.asm_context,
        );
        let first =
            context.partition_point(|r| (r.tid, r.start) < (g.tid, g.start - config.asm_context));
        g.context = (first..context.len())
            .take_while(|&i| {
                context[i].tid == g.tid && context[i].start <= g.end + config.asm_context
            })
            .collect();
    }
    regions
}

/// One assembled sequence.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Contig {
    pub seq: Vec<u8>,
    /// The walk met a k-mer twice, so `k` is too short to resolve a repeat here and the
    /// sequence may have lost copies.
    pub looped: bool,
}

/// Walk the de Bruijn graph of `reads`: from the best-supported unused k-mer, follow the
/// best-supported extension each way until support ends or a k-mer repeats.
pub fn assemble(
    reads: &[&[u8]],
    k: usize,
    min_count: u32,
    max_contigs: usize,
    max_len: usize,
) -> Vec<Contig> {
    let mut counts: HashMap<&[u8], u32> = HashMap::default();
    for r in reads {
        if r.len() < k {
            continue;
        }
        for w in r.windows(k) {
            if !w.contains(&b'N') {
                *counts.entry(w).or_default() += 1;
            }
        }
    }
    counts.retain(|_, n| *n >= min_count);
    let mut seeds: Vec<(&[u8], u32)> = counts.iter().map(|(w, n)| (*w, *n)).collect();
    seeds.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));

    let mut used: HashSet<Vec<u8>> = HashSet::default();
    let mut contigs = Vec::new();
    for (seed, _) in seeds {
        if contigs.len() >= max_contigs {
            break;
        }
        if used.contains(seed) {
            continue;
        }
        let mut seen: HashSet<Vec<u8>> = [seed.to_vec()].into_iter().collect();
        let mut looped = false;
        let right = extend(seed, &counts, &mut seen, &mut looped, max_len, true);
        let left = extend(seed, &counts, &mut seen, &mut looped, max_len, false);
        let mut seq = Vec::with_capacity(left.len() + seed.len() + right.len());
        seq.extend(left.iter().rev());
        seq.extend_from_slice(seed);
        seq.extend_from_slice(&right);
        used.extend(seen);
        contigs.push(Contig { seq, looped });
    }
    contigs
}

/// Walk with the longest context that reads support at each step, rather than one k-mer
/// size. Short k-mers survive thin coverage but cannot tell near-identical copies apart;
/// long ones can, wherever a read reaches that far. Given `ks`, a step uses the longest
/// size with any supported extension, so a walk only falls back on a short context
/// where no read holds a longer one. It stops when the longest context repeats.
pub fn assemble_longest_context(
    reads: &[&[u8]],
    ks: &[usize],
    min_count: u32,
    max_contigs: usize,
    max_len: usize,
) -> Vec<Contig> {
    assemble_longest_context_within(reads, ks, min_count, max_contigs, max_len, 2_000_000)
}

/// [`assemble_longest_context`] with its own limit on k-mer observations.
pub fn assemble_longest_context_within(
    reads: &[&[u8]],
    ks: &[usize],
    min_count: u32,
    max_contigs: usize,
    max_len: usize,
    max_observations: usize,
) -> Vec<Contig> {
    let mut ks: Vec<usize> = ks
        .iter()
        .copied()
        .filter(|&k| k > 0 && k <= max_len)
        .collect();
    ks.sort_unstable_by(|a, b| b.cmp(a));
    ks.dedup();
    let (Some(&longest), Some(&shortest)) = (ks.first(), ks.last()) else {
        return Vec::new();
    };
    // The ordinary fixed-k pass remains available if this extra graph would be
    // too large. Bound all count maps before allocating any of them, including
    // repeated observations; distinct keys cannot exceed this total.
    let mut observations = 0usize;
    for &k in &ks {
        for read in reads.iter().filter(|read| read.len() >= k) {
            let Some(total) = observations.checked_add(read.len() - k + 1) else {
                return Vec::new();
            };
            if total > max_observations {
                return Vec::new();
            }
            observations = total;
        }
    }
    let counts: Vec<HashMap<&[u8], u32>> = ks
        .iter()
        .map(|&k| {
            let mut c: HashMap<&[u8], u32> = HashMap::default();
            for r in reads.iter().filter(|r| r.len() >= k) {
                for w in r.windows(k) {
                    if !w.contains(&b'N') {
                        *c.entry(w).or_default() += 1;
                    }
                }
            }
            c.retain(|_, n| *n >= min_count);
            c
        })
        .collect();
    let lowest = counts.last().expect("ks is not empty");
    let mut seeds: Vec<(&[u8], u32)> = lowest.iter().map(|(w, n)| (*w, *n)).collect();
    seeds.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));

    let walk = |mut seq: Vec<u8>| -> Contig {
        let mut looped = false;
        for rightward in [true, false] {
            let mut seen: HashSet<Vec<u8>> = HashSet::default();
            while seq.len() < max_len {
                let Some(b) = next_base(&seq, &ks, &counts, rightward) else {
                    break;
                };
                if rightward {
                    seq.push(b);
                } else {
                    seq.insert(0, b);
                }
                // A context shorter than the longest can recur without a loop.
                if seq.len() >= longest {
                    let key = if rightward {
                        seq[seq.len() - longest..].to_vec()
                    } else {
                        seq[..longest].to_vec()
                    };
                    if !seen.insert(key) {
                        looped = true;
                        break;
                    }
                }
            }
        }
        Contig { seq, looped }
    };
    let mut used: HashSet<Vec<u8>> = HashSet::default();
    let mut contigs = Vec::new();
    for (seed, _) in seeds {
        if contigs.len() >= max_contigs {
            break;
        }
        if used.contains(seed) {
            continue;
        }
        let contig = walk(seed.to_vec());
        used.extend(contig.seq.windows(shortest).map(<[u8]>::to_vec));
        contigs.push(contig);
    }
    contigs
}

/// The best-supported next base under the longest context with any support.
fn next_base(
    seq: &[u8],
    ks: &[usize],
    counts: &[HashMap<&[u8], u32>],
    rightward: bool,
) -> Option<u8> {
    for (&k, table) in ks.iter().zip(counts) {
        if seq.len() + 1 < k {
            continue;
        }
        let mut trial = vec![0; k];
        let mut best: Option<(u32, u8)> = None;
        for b in *b"ACGT" {
            if rightward {
                trial[..k - 1].copy_from_slice(&seq[seq.len() - (k - 1)..]);
                trial[k - 1] = b;
            } else {
                trial[1..].copy_from_slice(&seq[..k - 1]);
                trial[0] = b;
            }
            if let Some(&n) = table.get(trial.as_slice())
                && best.is_none_or(|(m, _)| n > m)
            {
                best = Some((n, b));
            }
        }
        if let Some((_, b)) = best {
            return Some(b);
        }
    }
    None
}

fn extend(
    seed: &[u8],
    counts: &HashMap<&[u8], u32>,
    seen: &mut HashSet<Vec<u8>>,
    looped: &mut bool,
    max_len: usize,
    rightward: bool,
) -> Vec<u8> {
    let k = seed.len();
    let mut window = seed.to_vec();
    let mut trial = vec![0; k];
    let mut added = Vec::new();
    while added.len() < max_len {
        let mut best: Option<(u32, u8)> = None;
        // A fixed base order keeps ties deterministic.
        for b in *b"ACGT" {
            step(&window, b, rightward, &mut trial);
            if let Some(&n) = counts.get(trial.as_slice())
                && best.is_none_or(|(m, _)| n > m)
            {
                best = Some((n, b));
            }
        }
        let Some((_, b)) = best else {
            break;
        };
        step(&window, b, rightward, &mut trial);
        std::mem::swap(&mut window, &mut trial);
        if !seen.insert(window.clone()) {
            *looped = true;
            break;
        }
        added.push(b);
    }
    added
}

/// The k-mer one base along from `window`, in the direction of travel.
fn step(window: &[u8], b: u8, rightward: bool, out: &mut [u8]) {
    let k = window.len();
    if rightward {
        out[..k - 1].copy_from_slice(&window[1..]);
        out[k - 1] = b;
    } else {
        out[1..].copy_from_slice(&window[..k - 1]);
        out[0] = b;
    }
}

/// A difference between a contig and the reference: `[start, end)` becomes `alt`.
/// Coordinates are relative to the reference window given to [`ContigAligner::variants`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContigVariant {
    pub start: i64,
    pub end: i64,
    pub alt: Vec<u8>,
}

/// Bases at the end of a contig that do not follow the reference window: the contig leaves
/// the reference at `pos`, in window coordinates.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContigTail {
    pub pos: i64,
    pub side: Side,
    pub seq: Vec<u8>,
}

/// What aligning one contig found.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ContigDifferences {
    pub variants: Vec<ContigVariant>,
    pub tails: Vec<ContigTail>,
}

/// Aligns contigs to a reference window. The contig must align in full, and the window
/// may overhang at both ends. Two-piece gap costs let one long gap beat many short ones.
pub struct ContigAligner {
    aligner: Affine2pAligner,
}

impl ContigAligner {
    pub fn new(max_score: i32) -> Self {
        let mut aligner =
            Affine2pAligner::new(WavefrontPenalties::new_affine2p(Affine2pPenalties {
                match_: 0,
                mismatch: 4,
                gap_opening1: 6,
                gap_extension1: 2,
                gap_opening2: 24,
                gap_extension2: 1,
            }));
        aligner.set_alignment_scope(AlignmentScope::ComputeAlignment);
        aligner.set_max_alignment_steps(max_score);
        Self { aligner }
    }

    /// The differences of at least `min_change` bases with at least `min_anchor` aligned
    /// contig bases beyond them.
    pub fn variants(
        &mut self,
        contig: &[u8],
        window: &[u8],
        min_change: i64,
        min_anchor: usize,
        merge_gap: usize,
    ) -> Vec<ContigVariant> {
        self.differences(contig, window, min_change, min_anchor, merge_gap)
            .variants
    }

    /// The differences, as for [`Self::variants`], and any ends with no home in the window.
    pub fn differences(
        &mut self,
        contig: &[u8],
        window: &[u8],
        min_change: i64,
        min_anchor: usize,
        merge_gap: usize,
    ) -> ContigDifferences {
        if contig.is_empty() || window.is_empty() {
            return ContigDifferences::default();
        }
        let free = window.len() as i32;
        self.aligner.set_alignment_free_ends(0, 0, free, free);
        self.aligner.align_endsfree(contig, window);
        if !matches!(self.aligner.status(), AlignStatus::Completed) {
            return ContigDifferences::default();
        }
        let ops = self.aligner.cigar().operations_slice();
        differences_of(ops, contig, window, min_change, min_anchor, merge_gap)
    }

    /// Operations aligning all of `alt` to all of `reference`, within the score limit.
    pub fn end_to_end(&mut self, alt: &[u8], reference: &[u8]) -> Option<&[u8]> {
        if alt.is_empty() || reference.is_empty() {
            return None;
        }
        self.aligner.align_end2end(alt, reference);
        matches!(self.aligner.status(), AlignStatus::Completed)
            .then(|| self.aligner.cigar().operations_slice())
    }
}

/// Read differences from alignment operations: `M`/`X` consume both, `I` consumes the
/// reference only and `D` the contig only. Nearby differences join into one, since a
/// repeat's event is often written as several gaps.
fn differences_of(
    ops: &[u8],
    contig: &[u8],
    window: &[u8],
    min_change: i64,
    min_anchor: usize,
    merge_gap: usize,
) -> ContigDifferences {
    // Leading and trailing window bases consumed as free ends are not differences.
    let first = ops.iter().position(|&o| o != b'I').unwrap_or(ops.len());
    let last = ops.iter().rposition(|&o| o != b'I').map_or(0, |i| i + 1);
    let (mut r, mut q) = (first, 0);

    let mut groups: Vec<(usize, usize, usize, usize)> = Vec::new();
    let mut run = usize::MAX;
    for &op in &ops[first..last.max(first)] {
        match op {
            b'M' => {
                r += 1;
                q += 1;
                run = run.saturating_add(1);
            }
            b'X' | b'I' | b'D' => {
                let (r0, q0) = (r, q);
                match op {
                    b'X' => {
                        r += 1;
                        q += 1;
                    }
                    b'I' => r += 1,
                    _ => q += 1,
                }
                if run <= merge_gap
                    && let Some(g) = groups.last_mut()
                {
                    g.1 = r;
                    g.3 = q;
                } else {
                    groups.push((r0, r, q0, q));
                }
                run = 0;
            }
            _ => {}
        }
    }

    let mut out = ContigDifferences::default();
    for (mut r0, mut r1, mut q0, mut q1) in groups {
        let change = (q1 - q0) as i64 - (r1 - r0) as i64;
        // Ends first: a gain at an end means bases with nowhere to go. It takes many
        // bases to make a gap cheaper than mismatches, so any such gain is a real tail.
        if q0 < min_anchor && q1 < contig.len() && change >= min_anchor as i64 {
            out.tails.push(ContigTail {
                pos: r1 as i64,
                side: Side::Right,
                seq: contig[..q1].to_vec(),
            });
            continue;
        }
        if contig.len() - q1 < min_anchor && q0 > 0 && change >= min_anchor as i64 {
            out.tails.push(ContigTail {
                pos: r0 as i64,
                side: Side::Left,
                seq: contig[q0..].to_vec(),
            });
            continue;
        }
        if change.abs() < min_change || q0 < min_anchor || contig.len() - q1 < min_anchor {
            continue;
        }
        // Mismatches at a group's edges are not part of the change.
        while r1 > r0 && q1 > q0 && window[r1 - 1] == contig[q1 - 1] {
            r1 -= 1;
            q1 -= 1;
        }
        while r1 > r0 && q1 > q0 && window[r0] == contig[q0] {
            r0 += 1;
            q0 += 1;
        }
        out.variants.push(ContigVariant {
            start: r0 as i64,
            end: r1 as i64,
            alt: contig[q0..q1].to_vec(),
        });
    }
    out
}

/// One allele assembled at a locus. Coordinates are on the contig.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct AssembledAllele {
    pub tid: i32,
    pub start: i64,
    pub end: i64,
    /// `None` is an insertion whose two sides were found, but not its middle.
    pub alt: Option<Vec<u8>>,
    /// Ordinary-length fragments crossing its weakest base, when that was measured.
    pub bridging: u32,
    /// The anchored search's likeliest allele at its locus.
    pub anchored: bool,
    /// Whether whole fragments were compared across this allele's locus.
    pub compared: bool,
    /// Its log likelihood relative to the likeliest there, when compared.
    pub lead: i64,
    /// Fragments that fit it much better than the reference, wherever their reads were
    /// aligned. A read in a repeat often sits on the wrong copy, so its own coordinates
    /// cannot test an allele.
    pub preferring: Vec<FragId>,
    /// Bounded assembly carriers and their background-only competitors, in local context.
    pub context_alt: Vec<Vec<u8>>,
    pub context_ref: Vec<Vec<u8>>,
}

/// A looped walk may have lost repeat copies. When the precision profile is
/// enabled, exclude it before deduplication so an identical non-looped walk
/// can still be tested.
fn eligible_contig_differences(
    aligner: &mut ContigAligner,
    contig: &Contig,
    window: &[u8],
    config: &Config,
    tried: &mut HashSet<Vec<u8>>,
) -> Option<ContigDifferences> {
    if (config.asm_reject_looped && contig.looped) || !tried.insert(contig.seq.clone()) {
        return None;
    }
    Some(aligner.differences(
        &contig.seq,
        window,
        i64::from(config.min_sv_len),
        config.asm_min_anchor,
        config.asm_merge_gap,
    ))
}

/// The anchored search's limits under a configuration.
pub fn path_params(config: &Config, library: &Library) -> PathParams {
    PathParams {
        ks: config.asm_kmers.clone(),
        min_count: config.asm_min_kmer_count,
        thin: 6,
        min_share: 0.05,
        margin: library.read_len as usize,
        max_paths: config.asm_paths_max,
        max_steps: 400_000,
        max_len: config.asm_pool_max_contig,
        max_laps: 64,
        min_change: i64::from(config.min_sv_len),
        max_observations: config.asm_pool_max_observations,
    }
}

/// Log prior against an allele that both removes and adds bases: one change in a thousand.
const COMPLEX_ALLELE_PRIOR: f64 = 6.9;
/// And per base it replaces: the more it replaces, the more differences it can hide.
const COMPLEX_BASE_PRIOR: f64 = 0.1;
/// Log prior for an allele a greedy walk also spelled. Below this gap (nominal `p = 0.001`,
/// one degree of freedom) fragments do not reject one allele for another.
const WALKED_ALLELE_PRIOR: f64 = 5.4;

/// Reference searched beyond a window for reads that came from there.
const NEARBY_REFERENCE: i64 = 2_000;

/// Largest mismatch fraction for a read to count as placed on a haplotype, when comparing
/// haplotypes. More than a single read's fit allows, since a read holds background variants
/// as well as errors, and each mismatch already costs its fragment a hundredfold.
const HAPLOTYPE_MISMATCH: f64 = 0.02;

/// Log odds at which a fragment favours one haplotype over another.
const PREFERRING_MARGIN: f64 = 6.9;

/// A locus's reads, ready to compare haplotypes of `window`.
pub struct LocusFit<'a> {
    fit: HaplotypeFit<'a>,
    window: &'a [u8],
    on_window: WindowFit<'a>,
    /// Each fragment's probability with no event: on the reference, or on whichever path
    /// with only small differences suits it best.
    no_event: Vec<f64>,
}

/// An allele's fit to the locus's fragments.
#[derive(Debug, Clone, PartialEq)]
pub struct AlleleFit {
    /// Log likelihood of a sample carrying the allele, heterozygous or homozygous.
    pub likelihood: f64,
    on_alt: Vec<f64>,
}

impl<'a> LocusFit<'a> {
    pub fn new(placed: &[(FragId, &'a [u8])], window: &'a [u8], library: &Library) -> Self {
        let fit = HaplotypeFit::new(placed, library, HAPLOTYPE_MISMATCH);
        let on_window = fit.on_window(window);
        let no_event = on_window.probabilities.clone();
        Self {
            fit,
            window,
            on_window,
            no_event,
        }
    }

    /// Log likelihood of a sample with no event.
    pub fn reference(&self) -> f64 {
        self.no_event.iter().map(|p| p.ln()).sum()
    }

    /// Take these small differences as part of a sample with no event. A sample has small
    /// variants of its own, and a read holding two of them fits nowhere on the reference but
    /// does fit an extra copy of a repeat that holds them. Taken fragment by fragment, so
    /// neither hypothesis gets credit for explaining reads that have nothing to do with it.
    pub fn allow_background(&mut self, small: &[AnchoredPath]) {
        for p in small {
            let on_small = self.fit.allele_probabilities(
                self.window,
                &self.on_window,
                (p.start, p.end),
                &p.alt,
            );
            for (best, s) in self.no_event.iter_mut().zip(on_small) {
                *best = best.max(s);
            }
        }
    }

    pub fn allele(&self, start: usize, end: usize, alt: &[u8]) -> AlleleFit {
        let on_alt = self
            .fit
            .allele_probabilities(self.window, &self.on_window, (start, end), alt);
        AlleleFit {
            likelihood: self.fit.diploid(&on_alt, &self.no_event),
            on_alt,
        }
    }

    /// An allele's fit, where its haplotype may also hold the small differences of `carriers`,
    /// fragment by fragment, as for a sample with no event. Then those differences favour neither.
    pub fn allele_carried(
        &self,
        start: usize,
        end: usize,
        alt: &[u8],
        carriers: &[AnchoredPath],
    ) -> AlleleFit {
        let mut on_alt =
            self.fit
                .allele_probabilities(self.window, &self.on_window, (start, end), alt);
        for c in carriers {
            let on_carrier = self.fit.allele_probabilities(
                self.window,
                &self.on_window,
                (c.start, c.end),
                &c.alt,
            );
            for (best, p) in on_alt.iter_mut().zip(on_carrier) {
                *best = best.max(p);
            }
        }
        AlleleFit {
            likelihood: self.fit.diploid(&on_alt, &self.no_event),
            on_alt,
        }
    }

    /// Fragments that favour the allele over no event clearly enough to count one by one: a
    /// thousand to one, which a single mismatch cannot do alone.
    pub fn preferring(&self, allele: &AlleleFit) -> Vec<FragId> {
        self.fit
            .preferring(&allele.on_alt, &self.no_event, PREFERRING_MARGIN)
    }

    /// How much better `other` explains the fragments as the second haplotype beside
    /// `first`, compared with `first`'s own likeliest genotype.
    pub fn added_by(&self, first: &AlleleFit, other: &AlleleFit) -> f64 {
        let both: f64 = first
            .on_alt
            .iter()
            .zip(&other.on_alt)
            .map(|(a, b)| (0.5 * a + 0.5 * b).ln())
            .sum();
        both - first.likelihood
    }
}

/// Reads for the anchored search and for comparing alleles: all those at a region, then
/// `recruited`. Returns sequences to assemble, deduplicated, and reads by fragment to compare
/// alleles with. Those placed here only by `XA` or MAPQ 0 can complete a path but do not vote
/// on one: their best place is elsewhere. Reads that fit `nearby` reference, but not the
/// window, come from beyond it. A path through them would leave the window and come back,
/// explaining them with no change to the sample, so they take no part.
#[allow(clippy::type_complexity)]
fn locus_reads<'a>(
    held: &'a [(FragId, Cow<'a, [u8]>)],
    from_alternatives: usize,
    recruited: &'a [(FragId, Vec<u8>)],
    window: &[u8],
    nearby: &[u8],
    config: &Config,
) -> (Vec<&'a [u8]>, Vec<(FragId, &'a [u8])>) {
    let all: Vec<&[u8]> = held
        .iter()
        .map(|(_, s)| s.as_ref())
        .chain(recruited.iter().map(|(_, s)| s.as_slice()))
        .collect();
    let beyond: HashSet<&[u8]> = fits_only_beyond(&all, window, nearby, config.fit_max_mismatch)
        .into_iter()
        .collect();
    let mut input: Vec<&[u8]> = Vec::with_capacity(all.len());
    let mut seen: HashSet<&[u8]> = HashSet::default();
    let mut placed: Vec<(FragId, &[u8])> = Vec::with_capacity(all.len());
    let local = held.len() - from_alternatives;
    for (i, (f, s)) in held.iter().enumerate() {
        let s = s.as_ref();
        if beyond.contains(s) {
            continue;
        }
        input.push(s);
        if i < local {
            seen.insert(s);
            placed.push((*f, s));
        }
    }
    for (f, s) in recruited {
        if beyond.contains(s.as_slice()) {
            continue;
        }
        placed.push((*f, s));
        if seen.insert(s) {
            input.push(s);
        }
    }
    (input, placed)
}

/// The region's range within `window`, which starts at `lo`.
fn active_range(region: &Region, lo: i64, window: &[u8]) -> (usize, usize) {
    (
        usize::try_from(region.start - lo).unwrap_or(0),
        usize::try_from(region.end - lo)
            .unwrap_or(0)
            .min(window.len()),
    )
}

/// The anchored search at a locus: over all reads, and again letting those the reference does not explain offer steps of their own.
/// At a branch, reads of the other haplotype are often far fewer than the reference's, and a
/// read that fits the reference says nothing about them. Pairs in `placed` guide both.
/// Returns the alleles, then the paths with only small differences.
pub fn locus_paths(
    input: &[&[u8]],
    placed: &[(FragId, &[u8])],
    window: &[u8],
    active: (usize, usize),
    config: &Config,
    library: &Library,
) -> (Vec<AnchoredPath>, Vec<AnchoredPath>) {
    // Correct assembly copies only. Paired-read guidance and all allele/support
    // scoring keep the original reads, including their errors and small variants.
    let corrected = crate::correction::correct_assembly_reads(placed);
    let lookup: HashMap<&[u8], &[u8]> = placed
        .iter()
        .zip(&corrected)
        .map(|((_, original), copy)| (*original, copy.as_slice()))
        .collect();
    let copies: Vec<&[u8]> = input
        .iter()
        .map(|&r| lookup.get(r).copied().unwrap_or(r))
        .collect();
    let input = copies.as_slice();
    let params = path_params(config, library);
    let Some(tables) = Tables::new(input, &params) else {
        return Default::default();
    };
    let mates = Mates::new(placed, library, config);
    let (mut found, mut small) = search(
        &tables,
        None,
        mates.as_ref(),
        &HashSet::default(),
        window,
        active,
        &params,
    );
    let left_over = unexplained(input, window, config.fit_max_mismatch);
    if let Some(priority) = Tables::new(&left_over, &params) {
        let seen: HashSet<(usize, usize, Vec<u8>)> = found
            .iter()
            .chain(&small)
            .map(|p| (p.start, p.end, p.alt.clone()))
            .collect();
        let (more, more_small) = search(
            &tables,
            Some(&priority),
            mates.as_ref(),
            &seen,
            window,
            active,
            &params,
        );
        found.extend(more);
        small.extend(more_small);
    }
    (found, small)
}

/// A haplotype from the anchored search, and how well whole fragments fit it.
#[derive(Debug, Clone, PartialEq)]
pub struct ScoredPath {
    pub path: AnchoredPath,
    pub likelihood: f64,
    pub reference: f64,
}

/// Alleles from the anchored search at a region, likeliest first. For analysis; assembly
/// compares them together with its other alleles.
#[allow(clippy::too_many_arguments)]
pub fn scored_paths(
    region: &Region,
    evidence: &Evidence,
    window: &[u8],
    nearby: &[u8],
    lo: i64,
    recruited: &[(FragId, Vec<u8>)],
    config: &Config,
    library: &Library,
) -> Vec<ScoredPath> {
    let held = region.seqs_by_fragment(evidence);
    let (input, placed) = locus_reads(
        &held,
        region.seqs_from_alternatives(evidence),
        recruited,
        window,
        nearby,
        config,
    );
    let (paths, small) = locus_paths(
        &input,
        &placed,
        window,
        active_range(region, lo, window),
        config,
        library,
    );
    let mut fit = LocusFit::new(&placed, window, library);
    fit.allow_background(&small);
    let mut scored: Vec<ScoredPath> = paths
        .into_iter()
        .map(|path| ScoredPath {
            likelihood: fit.allele(path.start, path.end, &path.alt).likelihood,
            reference: fit.reference(),
            path,
        })
        .collect();
    scored.sort_by(|a, b| b.likelihood.total_cmp(&a.likelihood));
    scored
}

/// Most haplotypes that keep an allele's small differences, offered per locus as a sample with
/// no event, and most tried on one structural edit.
const MAX_BACKGROUND_HAPLOTYPES: usize = 8;
const MAX_CARRIERS: usize = 4;
/// Alignment budget per reduction block. Unique anchors may split a net deletion
/// into individually bounded blocks when whole-allele alignment exceeds this budget.
const MAX_REDUCE_SCORE: i32 = 1_024;

/// Alleles reduced to their structural edits. A path spells its haplotype's small variants too,
/// so the bases from its first to its last difference can be thousands long with only one real
/// change among them, and a sample has an SV only if some edit in it is SV-sized. An allele with
/// no such edit goes. Unrelated or out-of-budget alleles stay whole. Returns the alleles;
/// whether each was walked; the haplotypes that hold each edit with its small differences; and
/// haplotypes with those differences alone, for a sample with no event.
#[allow(clippy::type_complexity)]
fn reduced_alleles(
    alleles: Vec<AssembledAllele>,
    walked: usize,
    window: &[u8],
    lo: i64,
    config: &Config,
) -> (
    Vec<AssembledAllele>,
    Vec<bool>,
    Vec<Vec<AnchoredPath>>,
    Vec<AnchoredPath>,
) {
    let mut aligner = ContigAligner::new(MAX_REDUCE_SCORE);
    let mut out: Vec<AssembledAllele> = Vec::new();
    let mut was_walked: Vec<bool> = Vec::new();
    let mut carriers: Vec<Vec<AnchoredPath>> = Vec::new();
    let mut backgrounds: Vec<AnchoredPath> = Vec::new();
    let mut at: HashMap<(i64, i64, Vec<u8>), usize> = HashMap::default();
    let min_structural = i64::from(config.min_sv_len);
    for (i, a) in alleles.into_iter().enumerate() {
        let is_walked = i < walked;
        let mut add = |a: AssembledAllele, carrier: Option<AnchoredPath>| {
            let key = (a.start, a.end, a.alt.clone().unwrap_or_default());
            let n = *at.entry(key).or_insert_with(|| {
                out.push(AssembledAllele {
                    bridging: 0,
                    ..a.clone()
                });
                was_walked.push(false);
                carriers.push(Vec::new());
                out.len() - 1
            });
            out[n].bridging = out[n].bridging.max(a.bridging);
            was_walked[n] |= is_walked;
            if let Some(c) = carrier
                && carriers[n].len() < MAX_CARRIERS
                && !carriers[n].contains(&c)
            {
                carriers[n].push(c);
            }
        };
        let alt = a.alt.as_deref().unwrap_or_default();
        let (start, end) = ((a.start - lo) as usize, (a.end - lo) as usize);
        let bounded = alt.len().abs_diff(end - start) <= MAX_REDUCE_SCORE as usize;
        let mut ops = if alt.is_empty() || end <= start {
            None
        } else if bounded {
            aligner
                .end_to_end(alt, &window[start..end])
                .map(<[u8]>::to_vec)
        } else {
            None
        };
        if ops.is_none() && !alt.is_empty() && end > start && alt.len() < end - start {
            // Long gains can have indistinguishable repeat-copy counts. Preserve their
            // existing competition until fragment evidence can choose among them.
            ops = anchored_ops(alt, &window[start..end], 31, |a, r| {
                if a.len().abs_diff(r.len()) > MAX_REDUCE_SCORE as usize {
                    return None;
                }
                aligner.end_to_end(a, r).map(<[u8]>::to_vec)
            });
        }
        let reduced = ops.as_deref().and_then(|ops| {
            reduce(
                ops,
                alt,
                &window[start..end],
                config.asm_merge_gap,
                min_structural,
                MAX_BACKGROUND_CHANGE,
            )
        });
        let Some(r) = reduced else {
            add(a, None);
            continue;
        };
        // With no small differences to keep, this is the reference and needs no comparison.
        let keeps_background = r.no_event != window[start..end];
        let known = backgrounds
            .iter()
            .any(|b| b.alt == r.no_event && b.start == start && b.end == end);
        let offered = keeps_background && (known || backgrounds.len() < MAX_BACKGROUND_HAPLOTYPES);
        if offered && !known {
            backgrounds.push(AnchoredPath {
                start,
                end,
                alt: r.no_event.clone(),
                cost: 0,
            });
        }
        for e in &r.structural {
            let others: Vec<Edit> = r.undone.iter().copied().filter(|o| o != e).collect();
            // Only with its background also open to no event, or those differences would
            // count for the edit alone.
            let carrier = offered.then(|| AnchoredPath {
                start,
                end,
                alt: with_undone(alt, &window[start..end], &others),
                cost: 0,
            });
            add(
                AssembledAllele {
                    start: lo + (start + e.on_reference.0) as i64,
                    end: lo + (start + e.on_reference.1) as i64,
                    alt: Some(alt[e.on_alt.0..e.on_alt.1].to_vec()),
                    ..a.clone()
                },
                carrier,
            );
        }
    }
    (out, was_walked, carriers, backgrounds)
}

/// Compare a region's alleles and the anchored search's by how well whole fragments fit
/// each, and keep the likeliest, flagged, along with those that explain fragments it does
/// not. An allele with no sequence, or reaching outside the window, cannot be compared and
/// is left alone. Reads crossing one junction fit many wrong alleles, and only one call can
/// be right at a locus unless a second explains reads the first leaves over.
#[allow(clippy::too_many_arguments)]
fn compare_alleles(
    region: &Region,
    evidence: &Evidence,
    window: &[u8],
    nearby: &[u8],
    lo: i64,
    recruited: &[(FragId, Vec<u8>)],
    found: BTreeSet<AssembledAllele>,
    config: &Config,
    library: &Library,
) -> BTreeSet<AssembledAllele> {
    let held = region.seqs_by_fragment(evidence);
    let (input, placed) = locus_reads(
        &held,
        region.seqs_from_alternatives(evidence),
        recruited,
        window,
        nearby,
        config,
    );
    let (paths, small) = locus_paths(
        &input,
        &placed,
        window,
        active_range(region, lo, window),
        config,
        library,
    );
    let mut fit = LocusFit::new(&placed, window, library);
    fit.allow_background(&small);
    let hi = lo + window.len() as i64;
    let (mut alleles, other): (Vec<_>, Vec<_>) = found
        .into_iter()
        .partition(|a| a.alt.is_some() && a.start >= lo && a.end <= hi && a.start <= a.end);
    let mut kept: BTreeSet<_> = other.into_iter().collect();
    if config.asm_retain_graph {
        // Whole-window competition can lose an independent nearby SV to a long
        // repeat haplotype. Keep graph haplotypes for local read preference
        // and the diploid model, without credit from the global path fit.
        for a in &alleles {
            if a.alt.is_some() {
                let mut local = a.clone();
                local.preferring.clear();
                local.compared = false;
                local.anchored = false;
                local.lead = 0;
                kept.insert(local);
            }
        }
    }
    let known: HashSet<(i64, i64, Vec<u8>)> = alleles
        .iter()
        .filter_map(|a| Some((a.start, a.end, a.alt.clone()?)))
        .collect();
    let walked = alleles.len();
    for p in paths {
        let (start, end) = (lo + p.start as i64, lo + p.end as i64);
        if !known.contains(&(start, end, p.alt.clone())) {
            alleles.push(AssembledAllele {
                tid: region.tid,
                start,
                end,
                alt: Some(p.alt),
                bridging: 0,
                anchored: false,
                compared: false,
                lead: 0,
                preferring: Vec::new(),
                context_alt: Vec::new(),
                context_ref: Vec::new(),
            });
        }
    }
    let (alleles, walked, carriers, backgrounds) =
        reduced_alleles(alleles, walked, window, lo, config);
    fit.allow_background(&backgrounds);
    if alleles.is_empty() {
        return kept;
    }
    let fits: Vec<AlleleFit> = alleles
        .iter()
        .zip(&carriers)
        .map(|(a, c)| {
            fit.allele_carried(
                (a.start - lo) as usize,
                (a.end - lo) as usize,
                a.alt.as_deref().unwrap_or_default(),
                c,
            )
        })
        .collect();
    // Reads may not separate two alleles, so this also weighs how likely each is before
    // seeing them. A second change in one allele is rare. A walk's allele is the single
    // reading of its reads, where the search also lists every lap of a cycle.
    let replaced = |a: &AssembledAllele| -> f64 {
        let alt = a.alt.as_deref().map_or(0, <[u8]>::len) as i64;
        alt.min(a.end - a.start) as f64
    };
    let score = |i: usize| -> f64 {
        let r = replaced(&alleles[i]);
        fits[i].likelihood
            - if r > 0.0 {
                COMPLEX_ALLELE_PRIOR + COMPLEX_BASE_PRIOR * r
            } else {
                0.0
            }
            + if walked[i] { WALKED_ALLELE_PRIOR } else { 0.0 }
    };
    let mut order: Vec<usize> = (0..fits.len()).collect();
    order.sort_by(|&a, &b| score(b).total_cmp(&score(a)));
    let best = order[0];
    if fits[best].likelihood - fit.reference() < config.asm_paths_second {
        return kept;
    }
    // The likeliest allele of each of the likeliest sizes go on to the diploid model, which
    // tells sizes apart better. Beyond those, only what explains other fragments stays.
    let mut sizes: HashSet<i64> = HashSet::default();
    let mut chosen: HashSet<usize> = HashSet::default();
    for &i in &order {
        let a = &alleles[i];
        let change = a.alt.as_deref().map_or(0, <[u8]>::len) as i64 - (a.end - a.start);
        if sizes.len() < config.asm_paths_keep && sizes.insert(change) {
            chosen.insert(i);
        }
    }
    let lead = fits[best].likelihood;
    for (i, mut a) in alleles.into_iter().enumerate() {
        if chosen.contains(&i) || fit.added_by(&fits[best], &fits[i]) >= config.asm_paths_second {
            a.anchored = i == best;
            a.compared = true;
            a.lead = (fits[i].likelihood - lead) as i64;
            // Whole fragments are poor witnesses for an allele that both removes and adds
            // bases: a path joining two copies of a repeat explains reads on both by chance.
            // Such an allele must pass on reads at their own coordinates.
            if replaced(&a) == 0.0 {
                a.preferring = fit.preferring(&fits[i]);
            }
            if config.asm_balance_background {
                let spell = |p: &AnchoredPath| {
                    let mut seq = window[..p.start].to_vec();
                    seq.extend_from_slice(&p.alt);
                    seq.extend_from_slice(&window[p.end..]);
                    seq
                };
                a.context_alt = carriers[i].iter().map(spell).collect();
                a.context_ref = backgrounds
                    .iter()
                    .chain(&small)
                    .take(MAX_BACKGROUND_HAPLOTYPES)
                    .map(spell)
                    .collect();
            }
            kept.insert(a);
        }
    }
    kept
}

/// Assemble every active region at each k-mer size, and collect the alleles found.
pub fn assembled_alleles(
    evidence: &Evidence,
    name_of: &dyn Fn(i32) -> Option<String>,
    reference: &dyn RefSource,
    config: &Config,
    library: &Library,
) -> Result<Vec<AssembledAllele>> {
    let regions = active_regions(evidence, config, library);
    if regions.is_empty() {
        return Ok(Vec::new());
    }
    let mut aligner = ContigAligner::new(config.asm_max_score);
    let mut all_alleles = BTreeSet::new();
    let pool_index = PoolIndex::new(&evidence.pool, config.asm_pool_max_kmer_reads);
    let started = std::time::Instant::now();
    let mut slow = 0.0f64;
    for (index, region) in regions.iter().enumerate() {
        if index > 0 && index % 1000 == 0 {
            eprintln!(
                "[assembly] {index}/{} regions in {:.1}s ({:.1}s in regions over 5s)",
                regions.len(),
                started.elapsed().as_secs_f64(),
                slow
            );
        }
        let region_started = std::time::Instant::now();
        let mut alleles = BTreeSet::new();
        let Some(contig_name) = name_of(region.tid) else {
            continue;
        };
        let sequence_storage = region.seqs(evidence);
        let original = region.fragments(evidence);
        let corrected = crate::correction::correct_assembly_reads(&original);
        let mut seqs: Vec<&[u8]> = sequence_storage.iter().map(|s| s.as_ref()).collect();
        for (seq, copy) in seqs.iter_mut().zip(&corrected) {
            *seq = copy;
        }
        let lo = (region.start - config.asm_pad).max(0);
        let window = reference.fetch(
            &contig_name,
            lo as u64,
            (region.end + config.asm_pad) as u64,
        )?;
        let mut tried = HashSet::default();
        let mut tails: BTreeSet<(i64, Side, Vec<u8>)> = BTreeSet::new();
        // Ambiguous reads can complete a repeat, but they can also add copies from elsewhere
        // that steer a walk off the path local reads spell. So assemble with and without
        // them, and let reads and the allele choice decide between the results.
        let local = seqs.len() - region.seqs_from_alternatives(evidence);
        let mut inputs: Vec<&[&[u8]]> = vec![&seqs[..local]];
        if local < seqs.len() {
            inputs.push(&seqs);
        }
        for (&k, input) in config
            .asm_kmers
            .iter()
            .flat_map(|k| inputs.iter().map(move |input| (k, input)))
        {
            let contigs = assemble(
                input,
                k,
                config.asm_min_kmer_count,
                config.asm_max_contigs,
                config.asm_max_contig,
            );
            for contig in contigs {
                let Some(found) =
                    eligible_contig_differences(&mut aligner, &contig, &window, config, &mut tried)
                else {
                    continue;
                };
                for v in found.variants {
                    alleles.insert(AssembledAllele {
                        tid: region.tid,
                        start: lo + v.start,
                        end: lo + v.end,
                        alt: Some(v.alt),
                        bridging: 0,
                        anchored: false,
                        compared: false,
                        lead: 0,
                        preferring: Vec::new(),
                        context_alt: Vec::new(),
                        context_ref: Vec::new(),
                    });
                }
                tails.extend(found.tails.into_iter().map(|t| (lo + t.pos, t.side, t.seq)));
            }
        }
        // A read may support a long context through a repeat and a short context
        // beyond it where coverage thins. Keep each walk on this region's retained
        // reads, in the same local/ambiguous tiers used by fixed-k assembly.
        if config.asm_multi_context {
            for input in &inputs {
                for contig in assemble_longest_context(
                    input,
                    &config.asm_kmers,
                    config.asm_min_kmer_count,
                    config.asm_max_contigs,
                    config.asm_max_contig,
                ) {
                    let Some(found) = eligible_contig_differences(
                        &mut aligner,
                        &contig,
                        &window,
                        config,
                        &mut tried,
                    ) else {
                        continue;
                    };
                    for v in found.variants {
                        alleles.insert(AssembledAllele {
                            tid: region.tid,
                            start: lo + v.start,
                            end: lo + v.end,
                            alt: Some(v.alt),
                            bridging: 0,
                            anchored: false,
                            compared: false,
                            lead: 0,
                            preferring: Vec::new(),
                            context_alt: Vec::new(),
                            context_ref: Vec::new(),
                        });
                    }
                    tails.extend(found.tails.into_iter().map(|t| (lo + t.pos, t.side, t.seq)));
                }
            }
        }
        let mut recruited = Vec::new();
        if config.asm_pool {
            // In a fixed order: which read is reached first must not vary between runs.
            let seeds: BTreeSet<&Vec<u8>> = tried.iter().collect();
            recruited = pool_index.recruit(
                seeds.iter().map(|s| s.as_slice()),
                &window,
                config.asm_pool_max_reads,
            );
            if !recruited.is_empty() {
                let have: HashSet<&[u8]> = seqs.iter().copied().collect();
                let mut input = seqs.clone();
                input.extend(
                    recruited
                        .iter()
                        .map(|(_, s)| s.as_slice())
                        .filter(|s| !have.contains(s)),
                );
                let mut placed = region.fragments(evidence);
                placed.extend(recruited.iter().map(|(f, s)| (*f, s.as_slice())));
                let reach = config.pe_z * library.sigma;
                let spans = (
                    (library.median - reach) as i64,
                    (library.median + reach) as i64,
                );
                let contigs = assemble_longest_context_within(
                    &input,
                    &config.asm_kmers,
                    config.asm_min_kmer_count,
                    config.asm_pool_max_contigs,
                    config.asm_pool_max_contig,
                    config.asm_pool_max_observations,
                );
                for contig in contigs {
                    if !tried.insert(contig.seq.clone()) {
                        continue;
                    }
                    let Some(a) = anchored_allele(
                        &contig.seq,
                        &window,
                        i64::from(config.min_sv_len),
                        library.read_len as usize,
                    ) else {
                        continue;
                    };
                    // A junction is crossed as well as the bases between them.
                    let from = a.on_contig.0.saturating_sub(1);
                    let to = (a.on_contig.1 + 1).min(contig.seq.len());
                    let bridging = bridging_fragments(
                        &contig.seq,
                        &placed,
                        (from, to),
                        spans,
                        config.fit_max_mismatch,
                    );
                    if bridging >= config.asm_pool_min_bridging {
                        alleles.insert(AssembledAllele {
                            tid: region.tid,
                            start: lo + a.start,
                            end: lo + a.end,
                            alt: Some(a.alt),
                            bridging,
                            anchored: false,
                            compared: false,
                            lead: 0,
                            preferring: Vec::new(),
                            context_alt: Vec::new(),
                            context_ref: Vec::new(),
                        });
                    }
                }
            }
        }
        if config.asm_hidden_split_frags > 0 {
            for (start, end, alt) in hidden_split_alleles(region, evidence, &window, lo, config) {
                alleles.insert(AssembledAllele {
                    tid: region.tid,
                    start,
                    end,
                    alt: Some(alt),
                    bridging: 0,
                    anchored: false,
                    compared: false,
                    lead: 0,
                    preferring: Vec::new(),
                    context_alt: Vec::new(),
                    context_ref: Vec::new(),
                });
            }
        }
        alleles_from_tails(
            region.tid,
            &contig_name,
            &tails,
            reference,
            config,
            library,
            &mut alleles,
        )?;
        if config.asm_paths && std::env::var("X_NOPATHS").is_err() {
            let nearby = reference.fetch(
                &contig_name,
                (lo - NEARBY_REFERENCE).max(0) as u64,
                (lo + window.len() as i64 + NEARBY_REFERENCE) as u64,
            )?;
            alleles = compare_alleles(
                region, evidence, &window, &nearby, lo, &recruited, alleles, config, library,
            );
        }
        let took = region_started.elapsed().as_secs_f64();
        if took > 5.0 {
            slow += took;
            eprintln!(
                "[assembly] slow region {}:{}-{} took {took:.1}s: {} reads, {} context, {} rescued, {} alternatives",
                contig_name,
                region.start,
                region.end,
                region.reads.len(),
                region.context.len(),
                region.rescued.len(),
                region.alternatives.len()
            );
        }
        all_alleles.append(&mut alleles);
    }
    eprintln!(
        "[assembly] {} regions in {:.1}s ({slow:.1}s in regions over 5s)",
        regions.len(),
        started.elapsed().as_secs_f64()
    );
    Ok(all_alleles.into_iter().collect())
}

/// Alleles from reads that fit the reference better in two parts than in one.
///
/// In a repeat, a read crossing a copy-number change often aligns whole with a few
/// mismatches, because the copies are alike. Its two parts then lie on two diagonals of
/// the reference, a whole number of copies apart when the repeat is regular. Trying the
/// diagonals seeded by the read's own k-mers tests each copy count the read could show,
/// with no list of repeats and no enumeration of alleles.
///
/// A read inside bases the reference lacks also splits this way: the part in those bases
/// lands on a similar copy nearby, while the rest stays on the flank the aligner chose.
/// Such reads scatter over several jump sizes, and all keep one flank. So an allele needs
/// the reads of a real junction: placed from both flanks, or, because an aligner can
/// favor one flank throughout, the only proposal here, from clearly different split
/// positions.
fn hidden_split_alleles(
    region: &Region,
    evidence: &Evidence,
    window: &[u8],
    lo: i64,
    config: &Config,
) -> Vec<(i64, i64, Vec<u8>)> {
    const SEED: usize = 14;
    #[derive(Default)]
    struct Vote {
        frags: BTreeSet<FragId>,
        from_left: bool,
        from_right: bool,
        splits: BTreeSet<usize>,
    }
    if window.len() < SEED {
        return Vec::new();
    }
    let mut seeds: HashMap<&[u8], Vec<i64>> = HashMap::default();
    for (i, w) in window.windows(SEED).enumerate() {
        seeds.entry(w).or_default().push(i as i64);
    }
    let min_change = i64::from(config.min_sv_len);
    let overhang = config.fit_min_overhang as usize;
    let mut votes: HashMap<(i64, i64), Vote> = HashMap::default();
    for &i in &region.reads {
        let r = &evidence.reads[i];
        let len = r.seq.len();
        if len < 2 * overhang + SEED {
            continue;
        }
        let left = r.start - i64::from(r.lead_clip) - lo;
        let right = r.end + i64::from(r.trail_clip) - len as i64 - lo;
        let mut pairs: BTreeSet<(i64, i64)> = BTreeSet::new();
        for (q, w) in r.seq.windows(SEED).enumerate() {
            let Some(hits) = seeds.get(w) else { continue };
            for &p in hits {
                let d = p - q as i64;
                pairs.insert((left, d));
                pairs.insert((d, right));
            }
        }
        let on = |d: i64, q: usize| -> bool {
            usize::try_from(d + q as i64)
                .ok()
                .and_then(|p| window.get(p))
                .is_some_and(|&b| b == r.seq[q])
        };
        let whole = (0..len).filter(|&q| !on(left, q)).count();
        let whole = whole.min((0..len).filter(|&q| !on(right, q)).count());
        let allowed = (len as f64 * config.fit_max_mismatch).floor() as usize;
        let mut best: Option<(usize, i64, i64, i64, usize)> = None;
        for &(da, db) in &pairs {
            if (db - da).abs() < min_change {
                continue;
            }
            // Mismatches with the first `q` bases on `da` and the rest on `db`.
            let mut cost = (0..len).filter(|&q| !on(db, q)).count();
            for q in 0..len - overhang {
                if !on(da, q) {
                    cost += 1;
                }
                if !on(db, q) {
                    cost -= 1;
                }
                let split = q + 1;
                if split < overhang {
                    continue;
                }
                let at = da + split as i64;
                let rank = (cost, at, db - da, da, split);
                if best.is_none_or(|b| rank < b) {
                    best = Some(rank);
                }
            }
        }
        let Some((cost, at, change, first, split)) = best else {
            continue;
        };
        if cost > allowed || whole < cost + config.asm_hidden_split_margin {
            continue;
        }
        // Left-normalize, so reads that split at different points in a repeat agree.
        let (mut s, mut e) = if change > 0 {
            (at, at + change)
        } else {
            (at, at)
        };
        let mut copy_from = at + change;
        let usable = |p: i64| usize::try_from(p).ok().and_then(|p| window.get(p)).copied();
        if change > 0 {
            while s > 0 && usable(s - 1).is_some() && usable(s - 1) == usable(e - 1) {
                s -= 1;
                e -= 1;
            }
        } else {
            while copy_from > 0
                && usable(copy_from - 1).is_some()
                && usable(copy_from - 1) == usable(s - 1)
            {
                copy_from -= 1;
                s -= 1;
            }
            e = s;
        }
        let key = if change > 0 { (s, e) } else { (s, -change) };
        let vote = votes.entry(key).or_default();
        vote.frags.insert(r.frag);
        if first == left {
            vote.from_left = true;
        } else {
            vote.from_right = true;
        }
        vote.splits.insert(split);
    }
    let sole = votes.len() == 1;
    let independent = |v: &Vote| match (v.splits.first(), v.splits.last()) {
        (Some(a), Some(b)) => b - a >= SEED,
        _ => false,
    };
    votes
        .into_iter()
        .filter(|(_, v)| v.frags.len() >= config.asm_hidden_split_frags)
        .filter(|(_, v)| (v.from_left && v.from_right) || (sole && independent(v)))
        .filter_map(|((s, x), _)| {
            if x > s {
                return Some((lo + s, lo + x, Vec::new()));
            }
            // `x` is the copied length of an insertion at `s`.
            let from = usize::try_from(s - x).ok()?;
            let to = usize::try_from(s).ok()?;
            let alt = window.get(from..to)?.to_vec();
            Some((lo + s, lo + s, alt))
        })
        .collect()
}

/// A tail found elsewhere on the reference is the far side of a junction. The rest are
/// bases the reference lacks: opposing tails at one place are the two ends of an insertion.
fn alleles_from_tails(
    tid: i32,
    contig: &str,
    tails: &BTreeSet<(i64, Side, Vec<u8>)>,
    reference: &dyn RefSource,
    config: &Config,
    library: &Library,
    alleles: &mut BTreeSet<AssembledAllele>,
) -> Result<()> {
    let mut novel: Vec<&(i64, Side, Vec<u8>)> = Vec::new();
    for tail in tails {
        let (pos, side, seq) = tail;
        match place(*pos, *side, seq, contig, reference, config)? {
            Some(p) if p.start <= p.end => {
                alleles.insert(AssembledAllele {
                    tid,
                    start: p.start,
                    end: p.end,
                    alt: Some(Vec::new()),
                    bridging: 0,
                    anchored: false,
                    compared: false,
                    lead: 0,
                    preferring: Vec::new(),
                    context_alt: Vec::new(),
                    context_ref: Vec::new(),
                });
            }
            Some(p) => {
                // Overlapping flanks: the bases between them are present twice.
                let copy = reference.fetch(contig, p.end.max(0) as u64, p.start.max(0) as u64)?;
                alleles.insert(AssembledAllele {
                    tid,
                    start: p.start,
                    end: p.start,
                    alt: Some(copy),
                    bridging: 0,
                    anchored: false,
                    compared: false,
                    lead: 0,
                    preferring: Vec::new(),
                    context_alt: Vec::new(),
                    context_ref: Vec::new(),
                });
            }
            None => novel.push(tail),
        }
    }
    let reach = i64::from(library.read_len);
    for (left_pos, _, left_seq) in novel.iter().copied().filter(|t| t.1 == Side::Left) {
        for (right_pos, _, right_seq) in novel.iter().copied().filter(|t| t.1 == Side::Right) {
            if (left_pos - right_pos).abs() > reach {
                continue;
            }
            let at = (*left_pos).min(*right_pos);
            let joined =
                assemble_insertion(left_seq, right_seq, config.insertion_min_overlap as usize);
            let allele = match joined {
                // The sample has the left flank up to `left_pos`, the joined bases, then
                // the right flank from `right_pos`.
                Some(seq) if left_pos <= right_pos => AssembledAllele {
                    tid,
                    start: *left_pos,
                    end: *right_pos,
                    alt: Some(seq),
                    bridging: 0,
                    anchored: false,
                    compared: false,
                    lead: 0,
                    preferring: Vec::new(),
                    context_alt: Vec::new(),
                    context_ref: Vec::new(),
                },
                Some(seq) => {
                    let mut alt = reference.fetch(
                        contig,
                        (*right_pos).max(0) as u64,
                        (*left_pos).max(0) as u64,
                    )?;
                    alt.extend_from_slice(&seq);
                    AssembledAllele {
                        tid,
                        start: at,
                        end: at,
                        alt: Some(alt),
                        bridging: 0,
                        anchored: false,
                        compared: false,
                        lead: 0,
                        preferring: Vec::new(),
                        context_alt: Vec::new(),
                        context_ref: Vec::new(),
                    }
                }
                None => AssembledAllele {
                    tid,
                    start: at,
                    end: at,
                    alt: None,
                    bridging: 0,
                    anchored: false,
                    compared: false,
                    lead: 0,
                    preferring: Vec::new(),
                    context_alt: Vec::new(),
                    context_ref: Vec::new(),
                },
            };
            alleles.insert(allele);
        }
    }
    Ok(())
}

/// Reverse complement, in place of a read's stored orientation.
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => *other,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::RetainedRead;

    /// A read of `window` lacking `[del, del + 100)`, with `split` bases before the gap.
    /// The aligner placed it whole on the flank that `from_left` names.
    fn split_read(
        window: &[u8],
        del: usize,
        split: usize,
        from_left: bool,
        frag: u32,
    ) -> RetainedRead {
        let first = del - split;
        let mut seq = window[first..del].to_vec();
        seq.extend_from_slice(&window[del + 100..del + 100 + (100 - split)]);
        let start = if from_left { first } else { first + 100 } as i64;
        RetainedRead {
            tid: 0,
            start,
            end: start + 100,
            lead_clip: 0,
            trail_clip: 0,
            seq,
            frag,
        }
    }

    fn proposals(window: &[u8], reads: Vec<RetainedRead>) -> Vec<(i64, i64)> {
        let region = Region {
            tid: 0,
            start: 0,
            end: window.len() as i64,
            reads: (0..reads.len()).collect(),
            rescued: Vec::new(),
            context: Vec::new(),
            alternatives: Vec::new(),
        };
        let evidence = Evidence {
            reads,
            ..Default::default()
        };
        let config = Config {
            asm_hidden_split_frags: 2,
            ..Config::default()
        };
        let mut out: Vec<_> = hidden_split_alleles(&region, &evidence, window, 0, &config)
            .into_iter()
            .map(|(s, e, _)| (s, e))
            .collect();
        out.sort_unstable();
        out
    }

    /// A deletion of `[800, 900)` whose first bases are unlike the bases after it, so
    /// that left-normalizing leaves it in place.
    fn window_with_fixed_deletion() -> Vec<u8> {
        let mut w = random(2_000, 11);
        w[799] = b'A';
        w[899] = b'C';
        w
    }

    /// Paired reads over `seq`, as retained reads placed where they lie on it.
    fn paired_reads(seq: &[u8], step: usize, frag0: u32) -> Vec<RetainedRead> {
        let mut out = Vec::new();
        for (i, at) in (0..seq.len() - 350).step_by(step).enumerate() {
            for begin in [at, at + 200] {
                out.push(RetainedRead {
                    tid: 0,
                    start: begin as i64,
                    end: begin as i64 + 150,
                    lead_clip: 0,
                    trail_clip: 0,
                    seq: seq[begin..begin + 150].to_vec(),
                    frag: frag0 + i as u32,
                });
            }
        }
        out
    }

    fn apply_allele(window: &[u8], a: &AssembledAllele) -> Vec<u8> {
        let mut h = window[..a.start as usize].to_vec();
        h.extend_from_slice(a.alt.as_deref().unwrap());
        h.extend_from_slice(&window[a.end as usize..]);
        h
    }

    fn insertion(at: usize, alt: Vec<u8>) -> AssembledAllele {
        AssembledAllele {
            tid: 0,
            start: at as i64,
            end: at as i64,
            alt: Some(alt),
            bridging: 0,
            anchored: false,
            compared: false,
            lead: 0,
            preferring: Vec::new(),
            context_alt: Vec::new(),
            context_ref: Vec::new(),
        }
    }

    fn compare(
        window: &[u8],
        reads: Vec<RetainedRead>,
        found: Vec<AssembledAllele>,
    ) -> Vec<AssembledAllele> {
        compare_keeping(window, reads, found, Config::default().asm_paths_keep)
    }

    fn compare_keeping(
        window: &[u8],
        reads: Vec<RetainedRead>,
        found: Vec<AssembledAllele>,
        keep: usize,
    ) -> Vec<AssembledAllele> {
        let library = Library {
            median: 350.0,
            sigma: 30.0,
            read_len: 150,
        };
        let region = Region {
            tid: 0,
            start: 900,
            end: 1_100,
            reads: (0..reads.len()).collect(),
            rescued: Vec::new(),
            context: Vec::new(),
            alternatives: Vec::new(),
        };
        let evidence = Evidence {
            reads,
            ..Default::default()
        };
        compare_alleles(
            &region,
            &evidence,
            window,
            window,
            0,
            &[],
            found.into_iter().collect(),
            &Config {
                asm_paths_keep: keep,
                ..Config::default()
            },
            &library,
        )
        .into_iter()
        .collect()
    }

    #[test]
    fn whole_fragments_choose_among_alleles_and_drop_those_they_do_not_need() {
        let window = random(2_000, 60);
        let inserted = random(200, 61);
        let truth = insertion(1_000, inserted.clone());
        let wrong = insertion(1_000, inserted[..100].to_vec());
        let hap = apply_allele(&window, &truth);
        let mut reads = paired_reads(&window, 9, 0);
        reads.extend(paired_reads(&hap, 9, 1_000));
        let found = vec![wrong.clone(), truth.clone()];
        let kept = compare_keeping(&window, reads.clone(), found.clone(), 1);
        let winner: Vec<_> = kept.iter().filter(|a| a.anchored).collect();
        assert_eq!(winner.len(), 1);
        assert_eq!(winner[0].alt, truth.alt);
        assert!(!winner[0].preferring.is_empty());
        assert!(
            kept.iter().all(|a| a.alt.as_ref().unwrap().len() >= 200),
            "{kept:?}"
        );
        // With room for more sizes, the wrong one goes on too, ranked below.
        let kept = compare_keeping(&window, reads, found, 2);
        let lead_of = |alt: &Option<Vec<u8>>| kept.iter().find(|a| &a.alt == alt).unwrap().lead;
        assert_eq!(lead_of(&truth.alt), 0);
        assert!(lead_of(&wrong.alt) < 0);
    }

    #[test]
    fn an_allele_explaining_other_fragments_stays_beside_the_likeliest() {
        let window = random(3_000, 62);
        let first = insertion(1_000, random(200, 63));
        let second = insertion(1_020, random(300, 64));
        let mut reads = paired_reads(&apply_allele(&window, &first), 9, 0);
        reads.extend(paired_reads(&apply_allele(&window, &second), 9, 1_000));
        let kept = compare(&window, reads, vec![first.clone(), second.clone()]);
        assert!(kept.iter().any(|a| a.alt == first.alt), "{kept:?}");
        assert!(kept.iter().any(|a| a.alt == second.alt), "{kept:?}");
        assert_eq!(kept.iter().filter(|a| a.anchored).count(), 1);
    }

    #[test]
    fn an_allele_that_replaces_bases_gets_no_credit_from_whole_fragments() {
        let window = random(2_000, 65);
        let mut alt = window[1_000..1_020].to_vec();
        alt.extend(random(200, 66));
        let mut complex = insertion(1_000, alt);
        complex.end = 1_050;
        let hap = apply_allele(&window, &complex);
        let mut reads = paired_reads(&window, 9, 0);
        reads.extend(paired_reads(&hap, 9, 1_000));
        let kept = compare(&window, reads, vec![complex]);
        assert!(kept.iter().any(|a| a.anchored));
        assert!(kept.iter().all(|a| a.preferring.is_empty()), "{kept:?}");
    }

    #[test]
    fn hidden_split_reads_from_both_flanks_propose_an_allele() {
        let w = window_with_fixed_deletion();
        let reads = vec![
            split_read(&w, 800, 60, true, 1),
            split_read(&w, 800, 40, false, 2),
        ];
        assert_eq!(proposals(&w, reads), [(800, 900)]);
    }

    #[test]
    fn hidden_split_reads_from_one_flank_need_independent_splits() {
        let w = window_with_fixed_deletion();
        let spread = vec![
            split_read(&w, 800, 70, true, 1),
            split_read(&w, 800, 40, true, 2),
        ];
        assert_eq!(proposals(&w, spread), [(800, 900)]);
        let same_place = vec![
            split_read(&w, 800, 40, true, 1),
            split_read(&w, 800, 45, true, 2),
        ];
        assert!(proposals(&w, same_place).is_empty());
    }

    #[test]
    fn a_one_sided_hidden_split_competing_with_another_proposal_is_dropped() {
        let w = window_with_fixed_deletion();
        let other = split_read(&w, 1_300, 50, true, 3);
        let one_sided = vec![
            split_read(&w, 800, 70, true, 1),
            split_read(&w, 800, 40, true, 2),
            other.clone(),
        ];
        assert!(proposals(&w, one_sided).is_empty());
        let two_sided = vec![
            split_read(&w, 800, 70, true, 1),
            split_read(&w, 800, 40, false, 2),
            other,
        ];
        assert_eq!(proposals(&w, two_sided), [(800, 900)]);
    }

    fn replacing(start: usize, end: usize, alt: Vec<u8>) -> AssembledAllele {
        AssembledAllele {
            end: end as i64,
            ..insertion(start, alt)
        }
    }

    fn reduced(
        window: &[u8],
        a: AssembledAllele,
    ) -> (
        Vec<AssembledAllele>,
        Vec<Vec<AnchoredPath>>,
        Vec<AnchoredPath>,
    ) {
        let (alleles, _, carriers, backgrounds) =
            reduced_alleles(vec![a], 0, window, 0, &Config::default());
        (alleles, carriers, backgrounds)
    }

    fn swap(b: &mut u8) {
        *b = if *b == b'A' { b'C' } else { b'A' };
    }

    /// `window` from 400 to 2_400 with small differences, and optionally the bases at 1_500 to
    /// 1_560 gone. The differences are close enough that a read holding them fits nowhere on
    /// the reference.
    fn with_background(window: &[u8], lose: bool) -> Vec<u8> {
        let mut alt = window[400..2_400].to_vec();
        for at in (20..1_980).step_by(30) {
            swap(&mut alt[at]);
        }
        alt.splice(10..10, *b"GT");
        if lose {
            alt.drain(1_102..1_162);
        }
        alt
    }

    #[test]
    fn a_long_replacement_becomes_its_one_structural_edit() {
        let window = random(3_000, 301);
        let mut alt = window[400..2_400].to_vec();
        swap(&mut alt[1_900]);
        alt.drain(1_100..1_160);
        alt.splice(10..10, *b"GT");
        let (alleles, carriers, backgrounds) = reduced(&window, replacing(400, 2_400, alt.clone()));
        assert_eq!(alleles.len(), 1);
        let a = &alleles[0];
        // Equivalent placements of a gap give one haplotype.
        let mut lost = window.clone();
        lost.drain(1_500..1_560);
        assert_eq!(apply_allele(&window, a), lost);
        assert_eq!(a.alt.as_deref(), Some(&[][..]));
        // The whole allele remains as the edit with its small differences, and those
        // differences alone are open to a sample with no event.
        assert_eq!(carriers[0].len(), 1);
        assert_eq!(carriers[0][0].alt, alt);
        assert_eq!(backgrounds.len(), 1);
        assert_eq!(backgrounds[0].alt.len(), 2_002);
    }

    #[test]
    fn an_allele_of_only_small_edits_is_not_a_structural_variant() {
        let window = random(3_000, 302);
        let mut alt = window[400..2_400].to_vec();
        alt.drain(1_000..1_004);
        swap(&mut alt[50]);
        let (alleles, _, backgrounds) = reduced(&window, replacing(400, 2_400, alt));
        assert!(alleles.is_empty());
        assert_eq!(backgrounds.len(), 1);
    }

    #[test]
    fn background_can_exceed_the_budget_even_when_net_loss_does_not() {
        let window = random(5_000, 883);
        let mut background = window[400..4_400].to_vec();
        for at in (20..3_980).step_by(50) {
            if !(1_200..2_000).contains(&at) {
                swap(&mut background[at]);
            }
        }
        let mut alt = background.clone();
        alt.drain(1_200..2_000);
        // The net loss fits the old guard, but gap opening plus background edits
        // exceed the whole-alignment budget. Per-block reduction remains bounded.
        let mut aligner = ContigAligner::new(MAX_REDUCE_SCORE);
        assert!(aligner.end_to_end(&alt, &window[400..4_400]).is_none());
        let (alleles, carriers, backgrounds) = reduced(&window, replacing(400, 4_400, alt.clone()));
        assert_eq!(alleles.len(), 1);
        let mut expected = window.clone();
        expected.drain(1_600..2_400);
        assert_eq!(apply_allele(&window, &alleles[0]), expected);
        assert_eq!(carriers[0][0].alt, alt);
        assert_eq!(backgrounds[0].alt, background);
    }

    #[test]
    fn kilobase_deletions_keep_the_background_competitor() {
        let window = random(5_000, 881);
        let mut background = window[400..4_400].to_vec();
        swap(&mut background[100]);
        swap(&mut background[3_800]);
        let mut alt = background.clone();
        alt.drain(1_200..3_000);
        let mut expected = window.clone();
        expected.drain(1_600..3_400);
        let (alleles, carriers, backgrounds) = reduced(&window, replacing(400, 4_400, alt.clone()));
        assert_eq!(alleles.len(), 1);
        assert_eq!(apply_allele(&window, &alleles[0]), expected);
        assert_eq!(carriers[0][0].alt, alt);
        assert_eq!(backgrounds[0].alt, background);
    }

    #[test]
    fn unrelated_replacements_stay_whole() {
        let window = random(3_000, 303);
        // Beyond the alignment budget.
        let long = replacing(400, 1_400, random(1_100, 304));
        assert_eq!(reduced(&window, long.clone()).0, vec![long]);
        // Within it, but all gaps and mismatches, so nothing here is one copy with background.
        let short = replacing(400, 500, random(170, 305));
        let (alleles, _, backgrounds) = reduced(&window, short.clone());
        assert_eq!(alleles.len(), 1);
        assert_eq!(
            alleles[0].alt.as_ref().unwrap().len() as i64 - (alleles[0].end - alleles[0].start),
            70
        );
        assert!(backgrounds.is_empty());
    }

    /// What reduction does to events truth does not hold: a replaced segment inside a long
    /// allele stays one edit but can lose bases at its edge, two distant edits become two
    /// alleles with no phase, and a sub-SV change beside an SV is not reported.
    #[test]
    fn compound_events_lose_edge_bases_phase_and_small_parts() {
        let window = random(4_000, 306);
        let novel = random(100, 307);
        let mut alt = window[400..3_400].to_vec();
        swap(&mut alt[50]);
        alt.splice(1_000..1_500, novel.iter().copied());
        let (alleles, _, _) = reduced(&window, replacing(400, 3_400, alt));
        assert_eq!(alleles.len(), 1);
        let net =
            alleles[0].alt.as_ref().unwrap().len() as i64 - (alleles[0].end - alleles[0].start);
        assert_eq!(net, -400);
        // The net change is right, but the end of the new bases aligned as mismatches, and
        // those are taken as background: the call holds 80 of 100 bases, and its right
        // breakpoint is 20 off. A known cost of reducing a real replacement.
        assert_eq!(alleles[0].start, 1_400);
        assert_eq!(alleles[0].end, 1_880);
        assert_eq!(alleles[0].alt.as_ref().unwrap().len(), 80);

        let mut two = window[400..3_400].to_vec();
        two.drain(2_000..2_080);
        two.drain(500..600);
        let (alleles, _, _) = reduced(&window, replacing(400, 3_400, two));
        assert_eq!(alleles.len(), 2);

        let mut small_part = window[400..3_400].to_vec();
        small_part.drain(2_000..2_030);
        small_part.drain(500..600);
        let (alleles, _, _) = reduced(&window, replacing(400, 3_400, small_part));
        assert_eq!(alleles.len(), 1);
        assert_eq!(alleles[0].end - alleles[0].start, 100);
    }

    #[test]
    fn reads_of_background_alone_do_not_support_a_gap_found_beside_it() {
        let window = random(3_000, 308);
        let mut sample = window[..400].to_vec();
        sample.extend_from_slice(&with_background(&window, false));
        sample.extend_from_slice(&window[2_400..]);
        let reads = paired_reads(&sample, 6, 0);
        let spurious = replacing(400, 2_400, with_background(&window, true));
        let kept = compare(&window, reads, vec![spurious]);
        assert!(
            kept.iter().all(|a| {
                let net = a.alt.as_ref().map_or(0, Vec::len) as i64 - (a.end - a.start);
                net.abs() < 50
            }),
            "{:?}",
            kept.iter().map(|a| (a.start, a.end)).collect::<Vec<_>>()
        );
    }

    #[test]
    fn reads_of_a_real_edit_among_background_keep_it_as_a_plain_allele() {
        let window = random(3_000, 309);
        let mut sample = window[..400].to_vec();
        sample.extend_from_slice(&with_background(&window, true));
        sample.extend_from_slice(&window[2_400..]);
        let reads = paired_reads(&sample, 6, 0);
        let whole = replacing(400, 2_400, with_background(&window, true));
        let kept = compare(&window, reads, vec![whole]);
        let edit = kept
            .iter()
            .find(|a| a.end - a.start == 60 && a.alt.as_deref() == Some(&[][..]))
            .expect("the edit alone");
        assert!(!edit.preferring.is_empty());
    }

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

    /// Whether `inner` occurs in `seq`, spanning all but its unsupported ends.
    fn covers(contig: &[u8], truth: &[u8], ends: usize) -> bool {
        contig.len() + 2 * ends >= truth.len() && truth.windows(contig.len()).any(|w| w == contig)
    }

    /// A window with one variant applied.
    fn apply(window: &[u8], v: &ContigVariant) -> Vec<u8> {
        let mut out = window[..v.start as usize].to_vec();
        out.extend_from_slice(&v.alt);
        out.extend_from_slice(&window[v.end as usize..]);
        out
    }

    /// Tiled reads over `seq`, at several offsets so each k-mer has support.
    fn tiled(seq: &[u8], len: usize, step: usize) -> Vec<&[u8]> {
        (0..seq.len().saturating_sub(len) + 1)
            .step_by(step)
            .map(|i| &seq[i..i + len])
            .collect()
    }

    #[test]
    fn discordant_pairs_connect_flanks_and_respect_size_and_fragment_budgets() {
        use crate::evidence::{Pair, RetainedRead};
        let read = |start, frag| RetainedRead {
            tid: 0,
            start,
            end: start + 150,
            lead_clip: 0,
            trail_clip: 20,
            seq: vec![b'A'; 150],
            frag,
        };
        let mut e = Evidence {
            reads: vec![read(1000, 1), read(3000, 2)],
            ..Evidence::default()
        };
        let config = Config {
            asm_min_reads: 1,
            ..Config::default()
        };
        let library = Library {
            median: 350.0,
            sigma: 50.0,
            read_len: 150,
        };
        assert_eq!(active_regions(&e, &config, &library).len(), 2);
        e.pairs.push(Pair {
            tid: 0,
            left: 1150,
            right: 3000,
            span: 2150,
            frag: 1,
        });
        let regions = active_regions(&e, &config, &library);
        assert_eq!(regions.len(), 1);
        assert_eq!(regions[0].reads, vec![0, 1]);
        assert_eq!((regions[0].start, regions[0].end), (1000, 3150));
        e.pairs[0].right = 10_000;
        assert_eq!(active_regions(&e, &config, &library).len(), 2);
        e.reads.clear();
        e.pairs = vec![
            Pair {
                tid: 0,
                left: 1150,
                right: 3000,
                span: 2150,
                frag: 1
            };
            3
        ];
        assert!(active_regions(&e, &Config::default(), &library).is_empty());
    }

    #[test]
    fn looped_walk_emits_neither_variants_nor_tails_and_does_not_shadow_valid_walk() {
        let (window, seq) = edited(700, 900, b"");
        let mut contig = Contig { seq, looped: true };
        let mut aligner = ContigAligner::new(Config::default().asm_max_score);
        let mut tried = HashSet::default();
        let strict = Config {
            asm_reject_looped: true,
            ..Config::default()
        };
        assert!(
            eligible_contig_differences(&mut aligner, &contig, &window, &strict, &mut tried)
                .is_none()
        );
        assert!(tried.is_empty());
        assert!(
            eligible_contig_differences(
                &mut aligner,
                &contig,
                &window,
                &Config::default(),
                &mut HashSet::default()
            )
            .is_some()
        );
        contig.looped = false;
        let found = eligible_contig_differences(
            &mut aligner,
            &contig,
            &window,
            &Config::default(),
            &mut tried,
        )
        .expect("a non-looped walk with the same bases remains eligible");
        assert_eq!(found.variants.len(), 1);
        assert_eq!((found.variants[0].start, found.variants[0].end), (700, 900));
        assert!(found.variants[0].alt.is_empty());
        assert!(
            eligible_contig_differences(
                &mut aligner,
                &contig,
                &window,
                &Config::default(),
                &mut tried
            )
            .is_none()
        );
    }

    #[test]
    fn assembly_recovers_a_sequence_longer_than_any_read() {
        let truth = random(600, 1);
        let contigs = assemble(&tiled(&truth, 100, 10), 31, 2, 3, 5000);
        assert!(covers(&contigs[0].seq, &truth, 10));
        assert!(!contigs[0].looped);
    }

    #[test]
    fn assembly_reports_a_k_too_short_for_a_repeat() {
        // A 20 bp unit repeated: a 15-mer recurs, so a walk must stop and say so.
        let unit = random(20, 2);
        let mut truth = random(100, 3);
        for _ in 0..3 {
            truth.extend_from_slice(&unit);
        }
        truth.extend(random(100, 4));
        let short = assemble(&tiled(&truth, 100, 5), 15, 2, 1, 5000);
        assert!(short[0].looped);
        let long = assemble(&tiled(&truth, 100, 5), 61, 2, 1, 5000);
        assert!(!long[0].looped);
        assert!(covers(&long[0].seq, &truth, 5));
    }

    #[test]
    fn longer_kmers_resolve_a_repeat_the_previous_sizes_collapse() {
        let unit = random(100, 21);
        let mut truth = random(120, 22);
        truth.extend_from_slice(&unit);
        truth.extend_from_slice(&unit);
        truth.extend(random(120, 23));
        let reads = tiled(&truth, 150, 5);
        let short = assemble(&reads, 91, 2, 1, 5000);
        assert!(short[0].looped);
        let long = assemble(&reads, 111, 2, 1, 5000);
        assert!(!long[0].looped);
        assert!(covers(&long[0].seq, &truth, 5));
    }

    #[test]
    fn longest_supported_context_resolves_repeats_and_falls_back_to_short_reads() {
        let unit = random(20, 2);
        let mut truth = random(100, 3);
        for _ in 0..3 {
            truth.extend_from_slice(&unit);
        }
        truth.extend(random(100, 4));
        let reads = tiled(&truth, 100, 5);
        let short = assemble(&reads, 15, 2, 1, 5000);
        assert!(short[0].looped);
        let mixed = assemble_longest_context(&reads, &[0, 61, 31, 15, 31], 2, 1, 5000);
        assert!(!mixed[0].looped);
        assert!(covers(&mixed[0].seq, &truth, 5));
        assert!(mixed[0].seq.len() <= 5000);
        assert!(assemble_longest_context(&reads, &[61, 31], 2, 1, 30).is_empty());

        // Reads shorter than the longest k still assemble a nonrepetitive path
        // by falling back to the shorter supported contexts.
        let plain = random(300, 55);
        let short_reads = tiled(&plain, 50, 5);
        let fallback = assemble_longest_context(&short_reads, &[61, 31, 15], 2, 1, 5000);
        assert!(fallback.iter().any(|c| covers(&c.seq, &plain, 5)));
    }

    #[test]
    fn multi_context_graph_budget_fails_closed_before_allocating_maps() {
        let oversized = vec![b'A'; 2_000_032];
        assert!(assemble_longest_context(&[&oversized], &[31], 2, 3, 3_000).is_empty());
        assert!(!assemble_longest_context(&[b"ACGTACGT", b"ACGTACGT"], &[3], 2, 3, 100).is_empty());
    }

    #[test]
    fn the_longest_context_walks_through_a_repeat_short_kmers_collapse() {
        let unit = random(100, 31);
        let mut truth = random(200, 32);
        truth.extend_from_slice(&unit);
        truth.extend_from_slice(&random(40, 33));
        truth.extend_from_slice(&unit);
        truth.extend(random(200, 34));
        let reads = tiled(&truth, 150, 3);
        let contigs = assemble_longest_context(&reads, &[31, 61, 131], 2, 1, 5000);
        assert!(!contigs[0].looped);
        assert!(
            covers(&contigs[0].seq, &truth, 5),
            "{}",
            contigs[0].seq.len()
        );
    }

    #[test]
    fn the_longest_context_falls_back_where_coverage_is_thin() {
        // Reads overlap by 60 bases: too little for 131-mers, enough for 31-mers.
        let truth = random(500, 35);
        let mut reads = Vec::new();
        for at in (0..truth.len() - 150).step_by(90) {
            reads.push(&truth[at..at + 150]);
            reads.push(&truth[at..at + 150]);
        }
        let contigs = assemble_longest_context(&reads, &[31, 131], 2, 1, 5000);
        assert!(contigs[0].seq.len() >= 400, "{}", contigs[0].seq.len());
    }

    #[test]
    fn single_read_kmers_do_not_extend_a_contig() {
        let truth = random(300, 5);
        let mut reads = tiled(&truth, 100, 10);
        let noise = random(100, 6);
        reads.push(&noise);
        let contigs = assemble(&reads, 31, 2, 3, 5000);
        assert_eq!(contigs.len(), 1);
        assert!(covers(&contigs[0].seq, &truth, 10));
    }

    /// A reference, and that reference with `[start, end)` replaced by `alt`.
    fn edited(start: usize, end: usize, alt: &[u8]) -> (Vec<u8>, Vec<u8>) {
        let reference = random(1500, 7);
        let mut contig = reference[300..start].to_vec();
        contig.extend_from_slice(alt);
        contig.extend_from_slice(&reference[end..1200]);
        (reference, contig)
    }

    #[test]
    fn deletion_is_read_from_a_contig() {
        let (window, contig) = edited(700, 900, b"");
        let v = ContigAligner::new(4000).variants(&contig, &window, 50, 20, 30);
        assert_eq!(
            v,
            vec![ContigVariant {
                start: 700,
                end: 900,
                alt: Vec::new(),
            }]
        );
    }

    #[test]
    fn insertion_is_read_from_a_contig() {
        let inserted = random(120, 8);
        let (window, contig) = edited(700, 700, &inserted);
        let v = ContigAligner::new(4000).variants(&contig, &window, 50, 20, 30);
        // A gap can land anywhere its bases allow, so compare the resulting haplotype.
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].start, v[0].end);
        assert_eq!(v[0].alt.len(), inserted.len());
        let applied = apply(&window, &v[0]);
        assert!(applied.windows(contig.len()).any(|w| w == contig));
    }

    #[test]
    fn small_differences_are_not_events() {
        let (window, contig) = edited(700, 720, b"");
        let v = ContigAligner::new(4000).variants(&contig, &window, 50, 20, 30);
        assert!(v.is_empty());
    }

    #[test]
    fn a_tail_with_no_anchor_is_not_an_event() {
        let window = random(1000, 9);
        // The contig runs off into bases the window does not have.
        let mut contig = window[300..500].to_vec();
        contig.extend(random(100, 10));
        let v = ContigAligner::new(4000).differences(&contig, &window, 50, 20, 30);
        assert!(v.variants.is_empty(), "{v:?}");
        assert_eq!(v.tails.len(), 1);
        assert_eq!(v.tails[0].side, Side::Left);
        assert_eq!(v.tails[0].pos, 500);
    }

    #[test]
    fn nearby_gaps_join_into_one_event() {
        // Written directly: 30D, 10 matches, 30D is one 60 bp gain.
        let contig = random(190, 11);
        let window: Vec<u8> = contig[..50]
            .iter()
            .chain(&contig[80..90])
            .chain(&contig[120..])
            .copied()
            .collect();
        let mut ops = vec![b'M'; 50];
        ops.extend(vec![b'D'; 30]);
        ops.extend(vec![b'M'; 10]);
        ops.extend(vec![b'D'; 30]);
        ops.extend(vec![b'M'; 70]);
        let v = differences_of(&ops, &contig, &window, 50, 20, 30).variants;
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].alt.len() as i64 - (v[0].end - v[0].start), 60);
        assert_eq!(apply(&window, &v[0]), contig);
    }

    #[test]
    fn reverse_complement_is_its_own_inverse() {
        let s = b"ACGTTGCAN".to_vec();
        assert_eq!(reverse_complement(&s), b"NTGCAACGT");
        assert_eq!(reverse_complement(&reverse_complement(&s)), s);
    }
}
