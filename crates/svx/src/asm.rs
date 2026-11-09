//! Local assembly at loci seeded by clipped or gapped reads.
//!
//! A locus is a small reference window with unique flanking k-mers. Reads over it build a
//! k-mer graph, and the best-supported paths from the left flank to the right one are
//! candidate haplotypes, along with the reference. Reads then choose the likeliest pair of
//! haplotypes by how many of their k-mers each one holds. Because every path the reads
//! support is offered, a haplotype carrying only the sample's small variants competes with
//! one that adds an SV to them, so small variants do not by themselves favor an SV.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use rustc_hash::{FxHashMap, FxHashSet};

use crate::novel::{ContigKmers, Novelty};

#[derive(Debug, Clone)]
pub struct AsmParams {
    /// Fragments with signal needed to assemble a locus.
    pub min_signal_frags: usize,
    /// Signals this close join one locus.
    pub signal_gap: i64,
    /// Reference added each side of the signal, for anchors.
    pub flank: i64,
    pub max_window: i64,
    pub ks: Vec<usize>,
    pub min_kmer_count: u32,
    pub max_paths: usize,
    pub max_expansions: usize,
    /// Times one k-mer may be expanded across all partial paths.
    pub max_visits: u32,
    /// Longest gain over the window that a path may spell.
    pub max_gain: usize,
    /// Smallest gap, in either sequence, reported as an event.
    pub min_event: i64,
    /// Log-likelihood cost of each haplotype that is not the reference.
    pub hap_prior: f64,
    /// Lowest MAPQ of a read used to assemble and score haplotypes.
    pub min_read_mapq: u8,
    /// Lowest chance a read comes from somewhere other than the locus. A read's own chance
    /// is its MAPQ's, never below this (see `LocusRead::mismap`).
    pub mismap: f64,
    /// Preserve read order across a repeat's entry and exit during graph search.
    pub read_threads: bool,
    /// Bases beyond each window within which the mates of confident anchors are recruited
    /// into it (the insert's reach), or `None` to use only the window's own reads.
    pub recruit_reach: Option<i64>,
    /// Highest MAPQ credited to a recruited mate: its mapping chance is at least that of
    /// a read at this MAPQ, whatever its anchor's.
    pub recruit_cap: u8,
}

/// Phred quality given to a base whose BAM record has none (0xFF).
pub const DEFAULT_QUAL: u8 = 30;
/// Highest phred quality used. Scores much above this are not trusted as calibrated, so a
/// base scored higher counts as this one (the binned qualities here top out at 37).
const QUAL_CAP: u8 = 40;

#[derive(Clone)]
pub struct LocusRead {
    pub seq: Vec<u8>,
    /// Phred base qualities, one per base of `seq`.
    pub qual: Vec<u8>,
    /// Chance this read comes from somewhere other than the locus.
    pub mismap: f64,
    pub frag: u64,
    /// Reference position of the read, or of its placed mate if unmapped.
    pub pos: i64,
    /// Soft clip at a locus end, if any.
    pub clip: Option<Clip>,
    /// Reference position of each base of `seq` where the read is aligned without a gap
    /// there, else -1. Empty for an unaligned read.
    pub ref_pos: Vec<i64>,
    /// Recruited as the mate of a confident anchor (see `main::recruit_mates`). Its placement
    /// may be at another copy of a repeat, so it is not counted as evidence.
    pub recruited: bool,
}

/// Soft-clipped bases of a read at one side of its alignment, in reference orientation.
#[derive(Debug, Clone)]
pub struct Clip {
    /// Clipped on the right, so the bases follow the alignment's end.
    pub right: bool,
    /// Reference position where the alignment ends (right) or starts (left).
    pub junction: i64,
    pub bases: Vec<u8>,
}

#[derive(Debug, Clone)]
pub struct Found {
    pub start: i64,
    pub end: i64,
    pub alt: Vec<u8>,
    pub alt_frags: Vec<u64>,
    pub ref_reads: u32,
    /// Reads spanning the event and any repeat around it, for the alternate and reference.
    pub span: (u32, u32),
    /// Reads near the event that fit no haplotype, as reads from inside a longer allele
    /// than the one assembled would.
    pub unexplained: u32,
    /// Fewest closely fitting reads over any base of the event's haplotype sequence.
    pub bridge: u32,
    pub gt: (u8, u8),
    pub gq: f64,
    pub qual: f64,
    /// Built on a join of clipped sequences.
    pub joined: bool,
    /// Novel solid k-mers of the locus's reads, against the chosen haplotype pair.
    pub novelty: Option<Novelty>,
}

#[derive(Debug, Default, Clone, Copy)]
pub struct AsmCounts {
    pub loci: u64,
    pub assembled: u64,
    pub no_unique_k: u64,
    pub paths: u64,
    pub joins: u64,
    pub events: u64,
    pub thread_checks: u64,
    pub thread_pruned: u64,
    /// Mates recruited into windows (see `main::recruit_mates`).
    pub recruited: u64,
}

/// Loci from signal positions: runs of signals with gaps under `signal_gap`, with enough
/// distinct fragments.
pub fn loci(signals: &mut [(i64, u64)], p: &AsmParams) -> Vec<(i64, i64)> {
    signals.sort_unstable();
    let mut out = Vec::new();
    let mut i = 0;
    while i < signals.len() {
        let mut j = i + 1;
        while j < signals.len() && signals[j].0 - signals[j - 1].0 <= p.signal_gap {
            j += 1;
        }
        let frags: FxHashSet<u64> = signals[i..j].iter().map(|s| s.1).collect();
        if frags.len() >= p.min_signal_frags {
            out.push((signals[i].0, signals[j - 1].0));
        }
        i = j;
    }
    out
}

/// The smallest k with every k-mer of the window unique. Failing that, inside a repeat
/// with copies longer than any k, the largest k whose two end k-mers occur once, since
/// only the anchors must be unique: a cycle through the repeat is how a path spells a
/// different number of copies.
fn unique_k(window: &[u8], ks: &[usize]) -> Option<usize> {
    let all_unique = ks.iter().copied().find(|&k| {
        if window.len() < 2 * k {
            return false;
        }
        let mut seen = FxHashSet::default();
        window.windows(k).all(|w| !w.contains(&b'N') && seen.insert(w))
    });
    all_unique.or_else(|| {
        let &k = ks.last()?;
        if window.len() < 2 * k {
            return None;
        }
        let (first, last) = (&window[..k], &window[window.len() - k..]);
        let once = |end: &[u8]| window.windows(k).filter(|w| *w == end).count() == 1;
        (once(first) && once(last)).then_some(k)
    })
}

struct Node {
    parent: u32,
    base: u8,
    len: u32,
}

fn spell(nodes: &[Node], mut at: u32, first: &[u8]) -> Vec<u8> {
    let mut tail = Vec::new();
    while at != u32::MAX {
        let n = &nodes[at as usize];
        if n.parent == u32::MAX {
            break;
        }
        tail.push(n.base);
        at = n.parent;
    }
    let mut out = first.to_vec();
    out.extend(tail.iter().rev());
    out
}

/// Read occurrences keep their offsets, rather than just contributing k-mer counts.
/// Only repeat merges are threaded: ordinary SNP bubbles are left to genotyping.
struct ReadThreads<'a> {
    reads: &'a [LocusRead],
    occurrences: FxHashMap<&'a [u8], Vec<(usize, usize)>>,
    merges: FxHashSet<Vec<u8>>,
    max_read: usize,
}

impl<'a> ReadThreads<'a> {
    fn new(reads: &'a [LocusRead], window: &[u8], k: usize, weight: &impl Fn(&[u8]) -> f64) -> Self {
        let mut occurrences: FxHashMap<&[u8], Vec<(usize, usize)>> = FxHashMap::default();
        let mut repeated: FxHashSet<Vec<u8>> = FxHashSet::default();
        let mut seen = FxHashSet::default();
        for w in window.windows(k) {
            if !seen.insert(w) {
                repeated.insert(w.to_vec());
            }
        }
        for (r, read) in reads.iter().enumerate() {
            seen.clear();
            for (i, w) in read.seq.windows(k).enumerate() {
                if w.contains(&b'N') {
                    continue;
                }
                occurrences.entry(w).or_default().push((r, i));
                if !seen.insert(w) {
                    repeated.insert(w.to_vec());
                }
            }
        }
        let merges = repeated.into_iter().filter(|w| {
            let mut prev = w.clone();
            prev[1..].copy_from_slice(&w[..k - 1]);
            b"ACGT".iter().filter(|&&b| {
                prev[0] = b;
                weight(&prev) > 0.0
            }).count() > 1
        }).collect();
        Self { reads, occurrences, merges, max_read: reads.iter().map(|r| r.seq.len()).max().unwrap_or(0) }
    }

    /// At a fork, link its choice to each reachable repeat-entry decision. A read must
    /// contain the entire ordered entry-to-exit sequence, which can be much longer than
    /// k. If no read reaches an exit from this history, it is uninformative: keep the
    /// ambiguity rather than imposing a bound on SV length or reference displacement.
    fn allowed(&self, nodes: &[Node], mut at: u32, source: &[u8], k: usize) -> ([bool; 4], usize) {
        let mut suffix = Vec::new();
        while nodes[at as usize].parent != u32::MAX && suffix.len() < self.max_read {
            suffix.push(nodes[at as usize].base);
            at = nodes[at as usize].parent;
        }
        if suffix.len() < self.max_read {
            suffix.extend(source.iter().rev().take(self.max_read - suffix.len()));
        }
        suffix.reverse();
        let mut allowed = [true; 4];
        let mut checks = 0;
        for (entry, w) in suffix.windows(k).enumerate().skip(1) {
            if !self.merges.contains(w) {
                continue;
            }
            // Include the base preceding the merge, so entry and exit are linked.
            let context = &suffix[entry - 1..];
            let mut bases = [false; 4];
            if let Some(hits) = self.occurrences.get(&context[..k]) {
                for &(r, start) in hits {
                    let seq = &self.reads[r].seq;
                    let end = start + context.len();
                    if end < seq.len() && &seq[start..end] == context {
                        if let Some(b) = b"ACGT".iter().position(|&b| b == seq[end]) {
                            bases[b] = true;
                        }
                    }
                }
            }
            if bases.iter().any(|&b| b) {
                checks += 1;
                for b in 0..4 {
                    allowed[b] &= bases[b];
                }
            }
        }
        (allowed, checks)
    }
}

/// Best-supported paths from the window's first k-mer to its last.
fn paths(counts: &FxHashMap<&[u8], u32>, window: &[u8], k: usize, p: &AsmParams,
         reads: &[LocusRead], stats: &mut AsmCounts) -> Vec<Vec<u8>> {
    let source = &window[..k];
    let target = &window[window.len() - k..];
    let reference: FxHashSet<&[u8]> = window.windows(k).collect();
    let weight = |w: &[u8]| -> f64 {
        let n = counts.get(w).copied().unwrap_or(0);
        if n >= p.min_kmer_count {
            f64::from(n)
        } else if reference.contains(w) {
            0.5
        } else {
            0.0
        }
    };
    let threads = p.read_threads.then(|| ReadThreads::new(reads, window, k, &weight));
    let max_len = window.len() + p.max_gain;
    let mut nodes = vec![Node { parent: u32::MAX, base: 0, len: k as u32 }];
    let mut heap: BinaryHeap<(Reverse<u64>, u32, Vec<u8>)> = BinaryHeap::new();
    heap.push((Reverse(0), 0, source.to_vec()));
    let mut visits: FxHashMap<Vec<u8>, u32> = FxHashMap::default();
    let mut out: Vec<Vec<u8>> = Vec::new();
    let mut expansions = 0;
    let mut buf = vec![0u8; k];
    while let Some((Reverse(cost), at, kmer)) = heap.pop() {
        if kmer == target {
            let seq = spell(&nodes, at, source);
            if !out.contains(&seq) {
                out.push(seq);
            }
            if out.len() >= p.max_paths {
                break;
            }
            continue;
        }
        expansions += 1;
        if expansions > p.max_expansions {
            break;
        }
        let v = visits.entry(kmer.clone()).or_default();
        *v += 1;
        if *v > p.max_visits {
            continue;
        }
        let len = nodes[at as usize].len;
        if len as usize >= max_len {
            continue;
        }
        buf[..k - 1].copy_from_slice(&kmer[1..]);
        let mut next = [(0u8, 0.0f64); 4];
        for (i, b) in b"ACGT".iter().enumerate() {
            buf[k - 1] = *b;
            next[i] = (*b, weight(&buf));
        }
        let total: f64 = next.iter().map(|n| n.1).sum();
        if total <= 0.0 {
            continue;
        }
        let allowed = if next.iter().filter(|n| n.1 > 0.0).count() > 1 {
            threads.as_ref().map(|t| {
                let (allowed, checks) = t.allowed(&nodes, at, source, k);
                stats.thread_checks += checks as u64;
                allowed
            }).unwrap_or([true; 4])
        } else { [true; 4] };
        for (i, (b, w)) in next.into_iter().enumerate() {
            if w <= 0.0 {
                continue;
            }
            if !allowed[i] {
                stats.thread_pruned += 1;
                continue;
            }
            buf[k - 1] = b;
            let step = (-(w / total).ln() * 1000.0) as u64 + 1;
            nodes.push(Node { parent: at, base: b, len: len + 1 });
            heap.push((Reverse(cost + step), (nodes.len() - 1) as u32, buf.clone()));
        }
    }
    out
}

/// Gotoh alignment of `hap` to `reference`, as (op, length) runs with ops `M`, `I`
/// (bases only in `hap`) and `D` (bases only in `reference`).
fn align(hap: &[u8], reference: &[u8]) -> Vec<(u8, usize)> {
    const MISMATCH: i32 = 4;
    const OPEN: i32 = 8;
    const EXTEND: i32 = 1;
    const INF: i32 = i32::MAX / 4;
    let (n, m) = (hap.len(), reference.len());
    let w = m + 1;
    // Predecessor matrix for each state: 0 = M, 1 = D, 2 = I.
    let mut from_m = vec![0u8; (n + 1) * w];
    let mut from_d = vec![0u8; (n + 1) * w];
    let mut from_i = vec![0u8; (n + 1) * w];
    let mut pm = vec![INF; w];
    let mut pd = vec![INF; w];
    let mut pi = vec![INF; w];
    pm[0] = 0;
    for j in 1..=m {
        pd[j] = OPEN + EXTEND * j as i32;
        from_d[j] = 1;
    }
    for i in 1..=n {
        let mut cm = vec![INF; w];
        let mut cd = vec![INF; w];
        let mut ci = vec![INF; w];
        ci[0] = OPEN + EXTEND * i as i32;
        from_i[i * w] = 2;
        for j in 1..=m {
            let sub = if hap[i - 1] == reference[j - 1] { 0 } else { MISMATCH };
            let (best, src) = min3(pm[j - 1], pd[j - 1], pi[j - 1]);
            cm[j] = best.saturating_add(sub);
            from_m[i * w + j] = src;
            let (best, src) = min3(cm[j - 1] + OPEN + EXTEND, cd[j - 1] + EXTEND, ci[j - 1] + OPEN + EXTEND);
            cd[j] = best;
            from_d[i * w + j] = src;
            let (best, src) = min3(pm[j] + OPEN + EXTEND, pd[j] + OPEN + EXTEND, pi[j] + EXTEND);
            ci[j] = best;
            from_i[i * w + j] = src;
        }
        pm = cm;
        pd = cd;
        pi = ci;
    }
    let (_, mut state) = min3(pm[m], pd[m], pi[m]);
    let (mut i, mut j) = (n, m);
    let mut ops: Vec<u8> = Vec::with_capacity(n + m);
    while i > 0 || j > 0 {
        let idx = i * w + j;
        match state {
            0 => {
                ops.push(b'M');
                state = from_m[idx];
                i -= 1;
                j -= 1;
            }
            1 => {
                ops.push(b'D');
                state = from_d[idx];
                j -= 1;
            }
            _ => {
                ops.push(b'I');
                state = from_i[idx];
                i -= 1;
            }
        }
    }
    ops.reverse();
    let mut runs: Vec<(u8, usize)> = Vec::new();
    for op in ops {
        match runs.last_mut() {
            Some((o, l)) if *o == op => *l += 1,
            _ => runs.push((op, 1)),
        }
    }
    runs
}

fn min3(m: i32, d: i32, i: i32) -> (i32, u8) {
    if m <= d && m <= i {
        (m, 0)
    } else if d <= i {
        (d, 1)
    } else {
        (i, 2)
    }
}

/// One SV-sized difference of a haplotype from the reference window: reference
/// `[rs, re)` reads as `alt`, which is haplotype `[hs, he)`.
#[derive(Debug, Clone)]
struct Ev {
    rs: usize,
    re: usize,
    alt: Vec<u8>,
    hs: usize,
    he: usize,
}

impl Ev {
    fn net(&self) -> i64 {
        self.alt.len() as i64 - (self.re - self.rs) as i64
    }

    /// The same event, perhaps written at another place in a repeat or beside another
    /// small difference.
    fn same(&self, o: &Ev) -> bool {
        crate::call::similar(self.net(), o.net(), 0.9) && self.rs.abs_diff(o.rs) <= 50
    }
}

/// SV-sized differences of `hap` from `reference`. Gaps separated by fewer than `MERGE`
/// aligned bases are one event.
fn events(hap: &[u8], reference: &[u8], min_event: i64) -> Vec<Ev> {
    let prefix = hap.iter().zip(reference).take_while(|(a, b)| a == b).count();
    let suffix = hap[prefix..]
        .iter()
        .rev()
        .zip(reference[prefix..].iter().rev())
        .take_while(|(a, b)| a == b)
        .count();
    let (h, r) = (&hap[prefix..hap.len() - suffix], &reference[prefix..reference.len() - suffix]);
    if h.len() * r.len() > 6_000_000 {
        return Vec::new();
    }
    const MERGE: usize = 10;
    let mut out = Vec::new();
    let (mut hi, mut ri) = (0usize, 0usize);
    // (ref start, hap start, ref end, hap end, deleted, inserted)
    let mut cur: Option<(usize, usize, usize, usize, usize, usize)> = None;
    let close = |c: Option<(usize, usize, usize, usize, usize, usize)>, out: &mut Vec<_>| {
        if let Some((rs, hs, re, he, d, i)) = c
            && d.max(i) as i64 >= min_event
        {
            out.push(Ev { rs: prefix + rs, re: prefix + re, alt: h[hs..he].to_vec(), hs: prefix + hs, he: prefix + he });
        }
    };
    for (op, len) in align(h, r) {
        match op {
            b'M' => {
                if len >= MERGE {
                    close(cur.take(), &mut out);
                }
                hi += len;
                ri += len;
            }
            b'I' => {
                let c = cur.get_or_insert((ri, hi, ri, hi, 0, 0));
                hi += len;
                c.5 += len;
                (c.2, c.3) = (ri, hi);
            }
            _ => {
                let c = cur.get_or_insert((ri, hi, ri, hi, 0, 0));
                ri += len;
                c.4 += len;
                (c.2, c.3) = (ri, hi);
            }
        }
    }
    close(cur, &mut out);
    // A loss and a gain this close on one haplotype are one event, with their net size: a
    // repeat rearranged in place often aligns as a deletion beside an insertion. Two
    // changes of one sign stay apart, since nearby independent deletions are common.
    const JOIN: usize = 100;
    let mut joined: Vec<Ev> = Vec::new();
    for ev in out {
        if let Some(last) = joined.last_mut()
            && ev.rs <= last.re + JOIN
            && last.net().signum() != ev.net().signum()
        {
            // Bases between them are unchanged, so the haplotype spells them from the reference.
            let mut a = std::mem::take(&mut last.alt);
            a.extend_from_slice(&reference[last.re..ev.rs]);
            a.extend_from_slice(&ev.alt);
            last.alt = a;
            last.re = ev.re;
            last.he = ev.he;
            continue;
        }
        joined.push(ev);
    }
    joined
}

/// Fragments needed at one junction, on each side, for its clipped sequence to count.
const MIN_JUNCTION_FRAGS: usize = 2;

/// Smallest overlap a join may use: the least `o` with `2 n 4^-o` under 1%, where `n` is the
/// search space and the factor 2 covers both strands.
fn min_overlap(n: usize) -> usize {
    ((200.0 * n as f64).ln() / 4f64.ln()).ceil() as usize
}

fn occurrences(hay: &[u8], needle: &[u8]) -> usize {
    hay.windows(needle.len()).filter(|w| *w == needle).count()
}

/// The clipped sequence at one side of the locus: the junction with the most fragments
/// (at least `MIN_JUNCTION_FRAGS`), and the longest clip there if the others agree with it.
/// Right clips all start at the junction, so they agree as prefixes; left clips all end at
/// it, so they agree as suffixes.
fn clip_consensus(reads: &[LocusRead], right: bool) -> Option<(i64, Vec<u8>)> {
    let mut by_junction: FxHashMap<i64, Vec<(&LocusRead, &Clip)>> = FxHashMap::default();
    for r in reads {
        if let Some(c) = r.clip.as_ref().filter(|c| c.right == right) {
            by_junction.entry(c.junction).or_default().push((r, c));
        }
    }
    let frags_of = |v: &[(&LocusRead, &Clip)]| -> usize {
        v.iter().map(|(r, _)| r.frag).collect::<FxHashSet<u64>>().len()
    };
    let (junction, clips) = by_junction
        .iter()
        .filter(|(_, v)| frags_of(v) >= MIN_JUNCTION_FRAGS)
        .max_by_key(|(j, v)| (frags_of(v), Reverse(**j)))?;
    let longest = clips.iter().map(|(_, c)| &c.bases).max_by_key(|b| b.len())?;
    let agree = |b: &[u8]| {
        let n = b.len().min(longest.len());
        let (a, z) = if right {
            (&b[..n], &longest[..n])
        } else {
            (&b[b.len() - n..], &longest[longest.len() - n..])
        };
        a.iter().zip(z).filter(|(x, y)| x != y).count() <= 1 + n / 20
    };
    let frags: FxHashSet<u64> = clips.iter().filter(|(_, c)| agree(&c.bases)).map(|(r, _)| r.frag).collect();
    (frags.len() >= MIN_JUNCTION_FRAGS).then(|| (*junction, longest.clone()))
}

/// A haplotype joining the right-clipped sequence of one junction to the left-clipped
/// sequence of a later junction, through their longest unique exact overlap. The insertion's
/// middle lies in neither clip alone. Returns the haplotype and the overlap's position in it.
fn junction_haplotype(
    reads: &[LocusRead],
    window: &[u8],
    window_start: i64,
    left: &[u8],
    right: &[u8],
) -> Option<(Vec<u8>, (usize, usize))> {
    let (jr, r) = clip_consensus(reads, true)?;
    let (jl, l) = clip_consensus(reads, false)?;
    let ws = window_start;
    let we = window_start + window.len() as i64;
    if jr < ws || jl > we || jl < jr {
        return None;
    }
    let search: Vec<u8> = [left, window, right].concat();
    let max_o = r.len().min(l.len()).checked_sub(1)?;
    // The overlap must be the longest that is unique in the reference around the locus and
    // occurs once in each clip, so that it places the join rather than a repeat copy.
    let o = (min_overlap(search.len())..=max_o).rev().find(|&o| {
        let end = &r[r.len() - o..];
        end == &l[..o] && occurrences(&search, end) == 0 && occurrences(&r, end) == 1 && occurrences(&l, end) == 1
    })?;
    let mut hap = window[..(jr - ws) as usize].to_vec();
    let start = hap.len() + r.len() - o;
    hap.extend_from_slice(&r);
    hap.extend_from_slice(&l[o..]);
    hap.extend_from_slice(&window[(jl - ws) as usize..]);
    Some((hap, (start, start + o)))
}

/// Mismatches on every haplotype at which a read is unexplained.
const UNEXPLAINED_MISMATCHES: u32 = 4;
/// Bases a read must have on each side of a junction to support or contradict it.
const JUNCTION_ANCHOR: i64 = 10;
/// Most haplotypes offered to reads at one locus.
const MAX_HAPLOTYPES: usize = 32;
/// Seed length for placing reads on haplotypes.
const SEED: usize = 16;
/// Mismatches beyond which a read is taken not to come from a haplotype at all.
const MAX_MISMATCHES: u32 = 8;

fn seed_index(hap: &[u8]) -> FxHashMap<&[u8], Vec<u32>> {
    let mut index: FxHashMap<&[u8], Vec<u32>> = FxHashMap::default();
    for (i, w) in hap.windows(SEED).enumerate() {
        index.entry(w).or_default().push(i as u32);
    }
    index
}

/// Log-likelihood cost, against a matching base, of a mismatch at each phred quality:
/// ln(3 (1 - e) / e), where e is the base's error probability. A sequencing error is equally
/// likely to be any of the three other bases, so this is the pair-HMM emission ratio.
fn mismatch_costs() -> [f64; 256] {
    std::array::from_fn(|q| {
        let phred = q.min(usize::from(QUAL_CAP)) as f64;
        // Q0 is no information at all (e = 0.75), so its mismatch costs nothing.
        let e = 10f64.powf(-phred / 10.0).min(0.75);
        (3.0 * (1.0 - e) / e).ln()
    })
}

/// Placement of `read` on `hap` without gaps: the diagonal, over those its seeds hit, whose
/// mismatches cost least, with its mismatch count and cost (`costs` per base quality).
/// A diagonal needs fewer than `MAX_MISMATCHES` mismatches; otherwise the read is unplaced,
/// with an infinite cost. Bases off the haplotype count as mismatches.
fn ungapped_mismatches(
    read: &[u8],
    quals: &[u8],
    hap: &[u8],
    index: &FxHashMap<&[u8], Vec<u32>>,
    costs: &[f64; 256],
) -> (u32, i64, f64) {
    if read.len() < SEED {
        return (MAX_MISMATCHES, i64::MIN, f64::INFINITY);
    }
    let mut votes: FxHashMap<i64, u32> = FxHashMap::default();
    let mut starts: Vec<usize> = (0..=read.len() - SEED).step_by(8).collect();
    starts.push(read.len() - SEED);
    for i in starts {
        if let Some(hits) = index.get(&read[i..i + SEED])
            && hits.len() <= 64
        {
            for &h in hits {
                *votes.entry(i64::from(h) - i as i64).or_default() += 1;
            }
        }
    }
    let mut diagonals: Vec<(u32, i64)> = votes.into_iter().map(|(d, v)| (v, d)).collect();
    diagonals.sort_unstable_by(|a, b| b.cmp(a));
    let mut best = (MAX_MISMATCHES, i64::MIN, f64::INFINITY);
    for &(_, d) in diagonals.iter().take(32) {
        let (mut m, mut c) = (0u32, 0f64);
        for (i, &b) in read.iter().enumerate() {
            let at = d + i as i64;
            if at < 0 || at as usize >= hap.len() || hap[at as usize] != b {
                m += 1;
                c += costs[usize::from(quals[i])];
                if m >= MAX_MISMATCHES || c >= best.2 {
                    break;
                }
            }
        }
        if m < MAX_MISMATCHES && c < best.2 {
            best = (m, d, c);
        }
        if best.2 == 0.0 {
            break;
        }
    }
    best
}

/// Haplotypes at a locus and the SV-sized events of the likeliest pair.
/// `left` and `right` are the reference beyond the window, at least a read long, so that
/// reads extending past the window fit every haplotype equally there.
#[allow(clippy::too_many_arguments)]
pub fn assemble(
    reads: &[LocusRead],
    window: &[u8],
    window_start: i64,
    left: &[u8],
    right: &[u8],
    refk: Option<&ContigKmers>,
    p: &AsmParams,
    counts: &mut AsmCounts,
) -> Vec<Found> {
    counts.loci += 1;
    let debug = std::env::var("SVX_DEBUG").ok().and_then(|v| v.parse::<i64>().ok())
        .is_some_and(|at| at >= window_start && at < window_start + window.len() as i64);
    let Some(k) = unique_k(window, &p.ks) else {
        counts.no_unique_k += 1;
        if debug {
            eprintln!("reason: no unique k in {} bp window", window.len());
        }
        return Vec::new();
    };
    counts.assembled += 1;
    let mut kmers: FxHashMap<&[u8], u32> = FxHashMap::default();
    for r in reads {
        if r.seq.len() < k {
            continue;
        }
        for w in r.seq.windows(k) {
            if !w.contains(&b'N') {
                *kmers.entry(w).or_default() += 1;
            }
        }
    }
    let mut haps: Vec<Vec<u8>> = vec![window.to_vec()];
    // Overlap of each haplotype that joins clipped sequence, where its bridge is read.
    let mut joins: Vec<Option<(usize, usize)>> = vec![None];
    for path in paths(&kmers, window, k, p, reads, counts) {
        if !haps.contains(&path) {
            haps.push(path);
            joins.push(None);
        }
    }
    counts.paths += (haps.len() - 1) as u64;
    if let Some((hap, span)) = junction_haplotype(reads, window, window_start, left, right)
        && !haps.contains(&hap)
    {
        haps.push(hap);
        joins.push(Some(span));
        counts.joins += 1;
    }
    if haps.len() == 1 {
        if debug {
            eprintln!("reason: no path besides the reference (k={k}, {} reads)", reads.len());
        }
        return Vec::new();
    }
    // Events of each haplotype; haplotypes with none add nothing but a background competitor.
    let mut hap_events: Vec<Vec<Ev>> =
        haps.iter().map(|h| events(h, window, p.min_event)).collect();
    // The search may find an SV and the sample's substitutions only on separate paths. A
    // read with both then fits neither well, and the background alone can win. So each
    // event is also offered on each background that differs from the reference only by
    // substitutions outside it.
    let backgrounds: Vec<usize> = (1..haps.len())
        .filter(|&i| hap_events[i].is_empty() && haps[i].len() == window.len())
        .collect();
    let mut combined: Vec<Vec<u8>> = Vec::new();
    for evs in &hap_events {
        for ev in evs {
            for &b in &backgrounds {
                let bg = &haps[b];
                if bg[ev.rs..ev.re] != window[ev.rs..ev.re] {
                    continue;
                }
                let mut h = bg[..ev.rs].to_vec();
                h.extend_from_slice(&ev.alt);
                h.extend_from_slice(&bg[ev.re..]);
                if !haps.contains(&h) && !combined.contains(&h) {
                    combined.push(h);
                }
            }
        }
    }
    for h in combined.into_iter().take(MAX_HAPLOTYPES.saturating_sub(haps.len())) {
        hap_events.push(events(&h, window, p.min_event));
        haps.push(h);
        joins.push(None);
    }
    if hap_events.iter().all(Vec::is_empty) {
        if debug {
            eprintln!("reason: {} paths, none with an SV-sized event (k={k})", haps.len() - 1);
        }
        return Vec::new();
    }
    // Read log likelihoods per haplotype from mismatches on its best ungapped placement.
    // Placement, not k-mer content, is what tells copies of a repeat apart.
    let padded: Vec<Vec<u8>> = haps
        .iter()
        .map(|h| [left, h.as_slice(), right].concat())
        .collect();
    let indexes: Vec<FxHashMap<&[u8], Vec<u32>>> = padded.iter().map(|h| seed_index(h)).collect();
    let costs = mismatch_costs();
    let placed: Vec<Vec<(u32, i64, f64)>> = reads
        .iter()
        .filter(|r| r.seq.len() >= k)
        .map(|r| {
            padded
                .iter()
                .zip(&indexes)
                .map(|(h, index)| ungapped_mismatches(&r.seq, &r.qual, h, index, &costs))
                .collect()
        })
        .collect();
    let lens: Vec<i64> = reads.iter().filter(|r| r.seq.len() >= k).map(|r| r.seq.len() as i64).collect();
    // A read may come from elsewhere, whatever it fits, so no one read can establish a
    // haplotype: its likelihood under each haplotype is at least its mismapping chance, so
    // the most one read can favor one haplotype over another is ln(1 / mismap).
    let mismaps: Vec<f64> = reads.iter().filter(|r| r.seq.len() >= k).map(|r| r.mismap).collect();
    let ll: Vec<Vec<f64>> = placed
        .iter()
        .zip(&mismaps)
        .map(|(row, &mu)| row.iter().map(|&(_, _, c)| ((1.0 - mu) * (-c).exp() + mu).ln()).collect())
        .collect();
    let frags: Vec<u64> = reads.iter().filter(|r| r.seq.len() >= k).map(|r| r.frag).collect();
    let rows_reads: Vec<&LocusRead> = reads.iter().filter(|r| r.seq.len() >= k).collect();
    // SVX_DEBUG=pos prints the locus containing that reference position.
    if let Some(at) = std::env::var("SVX_DEBUG").ok().and_then(|v| v.parse::<i64>().ok())
        && at >= window_start
        && at < window_start + window.len() as i64
    {
        eprintln!("locus {window_start}+{} k={k} reads={} haps={}", window.len(), ll.len(), haps.len());
        for (h, hap) in haps.iter().enumerate() {
            let best = ll
                .iter()
                .filter(|l| (0..haps.len()).all(|o| o == h || l[h] > l[o]))
                .count();
            eprintln!("  hap {h} len {} events {:?} uniquely-best reads {best}", hap.len(),
                hap_events[h].iter().map(|e| (window_start + e.rs as i64, e.re as i64 - e.rs as i64, e.alt.len())).collect::<Vec<_>>());
        }
        for (r, l) in reads.iter().filter(|r| r.seq.len() >= k).zip(&ll).take(400) {
            let s: Vec<String> = l.iter().map(|x| format!("{x:.1}")).collect();
            eprintln!("  read {} {}", s.join(" "), String::from_utf8_lossy(&r.seq));
        }
    }
    let pair_ll = |a: usize, b: usize| -> f64 {
        let prior = -p.hap_prior * (usize::from(a != 0) + usize::from(b != 0 && b != a)) as f64;
        prior
            + ll
                .iter()
                .map(|l| {
                    let (x, y) = (l[a], l[b]);
                    let m = x.max(y);
                    m + (0.5 * ((x - m).exp() + (y - m).exp())).ln()
                })
                .sum::<f64>()
    };
    let mut scored: Vec<(f64, usize, usize)> = Vec::new();
    for a in 0..haps.len() {
        for b in a..haps.len() {
            scored.push((pair_ll(a, b), a, b));
        }
    }
    scored.sort_by(|x, y| y.0.total_cmp(&x.0));
    let (best, a, b) = scored[0];
    let reference = pair_ll(0, 0);
    if std::env::var("SVX_DEBUG").ok().and_then(|v| v.parse::<i64>().ok())
        .is_some_and(|at| at >= window_start && at < window_start + window.len() as i64)
    {
        eprintln!("  pairs: {:?} reference {reference:.1}", &scored[..scored.len().min(5)]);
    }
    let mut out = Vec::new();
    let chosen: Vec<usize> = if a == b { vec![a] } else { vec![a, b] };
    let carries = |i: usize, ev: &Ev| hap_events[i].iter().any(|e| e.same(ev));
    let lead = left.len() as i64;
    // Reads placed on haplotype `h` across `[from, to)` of it, with an anchor each side.
    let spanning = |h: usize, from: usize, to: usize, rows: &[usize]| -> u32 {
        let seq = &padded[h];
        let (a, _) = crate::call::repeat_extent(seq, from, 100);
        let (_, b) = crate::call::repeat_extent(seq, to.min(seq.len()), 100);
        let (a, b) = (a.min(from) as i64 - 10, b.max(to) as i64 + 10);
        rows.iter()
            .filter(|&&r| {
                let (m, d, _) = placed[r][h];
                m <= 2 && d != i64::MIN && d <= a && d + lens[r] >= b
            })
            .count() as u32
    };
    for &h in &chosen {
        for ev in &hap_events[h] {
            let start = window_start + ev.rs as i64;
            if out.iter().any(|f: &Found| (f.start - start).abs() <= 50 && crate::call::similar(f.alt.len() as i64 - (f.end - f.start), ev.net(), 0.9)) {
                continue;
            }
            let carriers: Vec<usize> = (0..haps.len()).filter(|&i| carries(i, ev)).collect();
            let copies = u8::from(carries(a, ev)) + u8::from(carries(b, ev));
            let gt = if copies == 2 { (1, 1) } else { (0, 1) };
            // Genotype quality: the best pair without this genotype.
            let other = scored
                .iter()
                .find(|(_, x, y)| u8::from(carries(*x, ev)) + u8::from(carries(*y, ev)) != copies)
                .map_or(f64::NEG_INFINITY, |s| s.0);
            let mut alt_frags = Vec::new();
            let mut alt_rows = Vec::new();
            let mut ref_rows = Vec::new();
            // A read speaks for an allele only across one of its junctions, with bases each
            // side: a haplotype with several events must not lend one event's reads to
            // another, and reads inside a deleted stretch would otherwise all count for the
            // reference, however many fit the deletion's junction.
            let over = |r: usize, hap: usize, from: usize, to: usize| {
                let (_, d, _) = placed[r][hap];
                let crosses = |at: usize| {
                    let at = lead + at as i64;
                    d <= at - JUNCTION_ANCHOR && d + lens[r] >= at + JUNCTION_ANCHOR
                };
                d != i64::MIN && (crosses(from) || crosses(to))
            };
            for (r, (l, &f)) in ll.iter().zip(&frags).enumerate() {
                // A recruited fragment informs the likelihood above, but is not counted as
                // evidence for or against an allele: support, allele fraction and spanning
                // reads are thresholds set for fragments observed at the locus.
                if rows_reads[r].recruited {
                    continue;
                }
                let with = carriers.iter().map(|&i| l[i]).fold(f64::NEG_INFINITY, f64::max);
                let without = (0..haps.len())
                    .filter(|i| !carriers.contains(i))
                    .map(|i| l[i])
                    .fold(f64::NEG_INFINITY, f64::max);
                if with > without + 1.0 && over(r, h, ev.hs, ev.he) {
                    alt_frags.push(f);
                    alt_rows.push(r);
                } else if without > with + 1.0 && over(r, 0, ev.rs, ev.re) {
                    ref_rows.push(r);
                }
            }
            alt_frags.sort_unstable();
            alt_frags.dedup();
            counts.events += 1;
            let span_alt = spanning(h, lead as usize + ev.hs, lead as usize + ev.he, &alt_rows);
            let unexplained = rows_reads
                .iter()
                .zip(&placed)
                .filter(|(r, row)| {
                    (r.pos - start).abs() <= 200 && row.iter().all(|&(m, _, _)| m >= UNEXPLAINED_MISMATCHES)
                })
                .count() as u32;
            // Every base of the event's haplotype sequence, and k beyond each end, should
            // lie inside some read that fits the haplotype closely. A path joining two
            // pieces of a longer allele at a k-mer they share has a gap here.
            let (from, to) = ((lead as usize + ev.hs).saturating_sub(k), lead as usize + ev.he + k);
            // Clipped reads end inside a join's overlap, so the overlap cannot have a margin
            // beyond the clip; its bases count reads that contain them. Elsewhere a read must
            // reach 10 bases past the base on each side.
            let overlap = joins[h].map(|(s, e)| (lead as usize + s, lead as usize + e));
            let mut cover = vec![0u32; to.saturating_sub(from)];
            for (r, row) in placed.iter().enumerate() {
                let (m, d, _) = row[h];
                if m > 1 || d == i64::MIN {
                    continue;
                }
                let margin = |at: i64| -> bool {
                    let in_overlap = overlap.is_some_and(|(s, e)| s as i64 <= at && at < e as i64);
                    let (a, b) = if in_overlap { (d, d + lens[r]) } else { (d + 10, d + lens[r] - 10) };
                    a <= at && at < b
                };
                for (i, c) in cover.iter_mut().enumerate() {
                    if margin((from + i) as i64) {
                        *c += 1;
                    }
                }
            }
            let bridge = cover.iter().copied().min().unwrap_or(0);
            let span_ref = spanning(0, lead as usize + ev.rs, lead as usize + ev.re, &ref_rows);
            out.push(Found {
                start,
                end: window_start + ev.re as i64,
                alt: ev.alt.clone(),
                alt_frags,
                ref_reads: ref_rows.len() as u32,
                span: (span_alt, span_ref),
                unexplained,
                bridge,
                joined: joins[h].is_some(),
                gt,
                gq: ((best - other) * 10.0 / std::f64::consts::LN_10).min(99.0),
                qual: ((best - reference) * 10.0 / std::f64::consts::LN_10).min(999.0),
                novelty: None,
            });
        }
    }
    // The chosen pair must explain the locus's solid novel k-mers; the same pair holds every
    // event of the locus.
    if let (false, Some(refk)) = (out.is_empty(), refk) {
        let mut pair: Vec<&[u8]> = vec![padded[a].as_slice()];
        if b != a {
            pair.push(padded[b].as_slice());
        }
        let nov = crate::novel::novelty(reads, refk, &pair);
        for f in &mut out {
            f.novelty = Some(nov);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 60) as usize & 3]
            })
            .collect()
    }

    fn params() -> AsmParams {
        AsmParams {
            min_signal_frags: 3,
            signal_gap: 50,
            flank: 100,
            max_window: 1500,
            ks: vec![25, 35, 45, 55, 65],
            min_kmer_count: 2,
            max_paths: 16,
            max_expansions: 50_000,
            max_visits: 3,
            max_gain: 1000,
            min_event: 20,
            hap_prior: 10.0,
            min_read_mapq: 10,
            mismap: 0.02,
            read_threads: true,
            recruit_reach: None,
            recruit_cap: 20,
        }
    }

    fn tile(seq: &[u8], each: usize, frag0: u64) -> Vec<LocusRead> {
        (0..seq.len().saturating_sub(100))
            .step_by(each)
            .enumerate()
            .map(|(i, s)| {
                let seq = seq[s..(s + 100).min(seq.len())].to_vec();
                LocusRead { qual: vec![30; seq.len()], mismap: 0.005, seq, frag: frag0 + i as u64, pos: s as i64, clip: None, ref_pos: Vec::new(), recruited: false }
            })
            .collect()
    }

    fn graph_paths(reads: &[LocusRead], window: &[u8], threaded: bool) -> (Vec<Vec<u8>>, AsmCounts) {
        let k = 25;
        let mut kmers = FxHashMap::default();
        for r in reads {
            for w in r.seq.windows(k) {
                *kmers.entry(w).or_default() += 1;
            }
        }
        let mut p = params();
        p.read_threads = threaded;
        p.max_visits = 32;
        p.max_paths = 32;
        let mut stats = AsmCounts::default();
        (paths(&kmers, window, k, &p, reads, &mut stats), stats)
    }

    #[test]
    fn read_threads_reject_repeat_copy_switch_but_keep_spanning_deletion() {
        let (left, repeat, middle, right) = (random(100, 17), random(50, 23), random(80, 29), random(100, 31));
        let window = [&left[..], &repeat, &middle, &repeat, &right].concat();
        let deletion = [&left[..], &repeat, &right].concat();
        let reads = tile(&window, 2, 0);
        let (baseline, _) = graph_paths(&reads, &window, false);
        assert!(baseline.contains(&deletion), "sequence-only graph should permit the chimeric deletion");
        let (threaded, stats) = graph_paths(&reads, &window, true);
        assert!(threaded.contains(&window));
        assert!(!threaded.contains(&deletion));
        assert!(stats.thread_pruned > 0);
        // A genuine SV has the same large reference jump, but a read now links the
        // repeat entrance with the alternate exit. It must remain traversable.
        let mut mixed = reads;
        mixed.extend(tile(&deletion, 2, 1000));
        let (threaded, _) = graph_paths(&mixed, &window, true);
        assert!(threaded.contains(&window));
        assert!(threaded.contains(&deletion));
    }

    #[test]
    fn read_threads_keep_spanning_insertion_and_unresolved_long_repeat() {
        let (left, repeat, middle, right) = (random(100, 17), random(50, 23), random(30, 29), random(100, 31));
        let window = [&left[..], &repeat, &middle, &repeat, &right].concat();
        let insertion = [&left[..], &repeat, &middle, &repeat, &middle, &repeat, &right].concat();
        let mut reads = tile(&window, 2, 0);
        reads.extend(tile(&insertion, 2, 1000));
        let (threaded, _) = graph_paths(&reads, &window, true);
        assert!(threaded.contains(&insertion));

        // No read spans this repeat. Lack of a thread is uncertainty, not evidence
        // against an SV: do not turn the read length into a maximum permitted jump.
        let repeat = random(140, 41);
        let window = [&left[..], &repeat, &middle, &repeat, &right].concat();
        let deletion = [&left[..], &repeat, &right].concat();
        let (threaded, _) = graph_paths(&tile(&window, 2, 0), &window, true);
        assert!(threaded.contains(&deletion));
    }

    #[test]
    fn heterozygous_deletion_is_assembled_and_genotyped() {
        let window = random(600, 11);
        let mut alt = window[..250].to_vec();
        alt.extend_from_slice(&window[310..]);
        let mut reads = tile(&window, 5, 0);
        reads.extend(tile(&alt, 5, 1000));
        let mut c = AsmCounts::default();
        let found = assemble(&reads, &window, 1000, &[], &[], Some(&ContigKmers::new(window.clone())), &params(), &mut c);
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!((found[0].start, found[0].end), (1250, 1310));
        assert!(found[0].alt.is_empty());
        assert_eq!(found[0].gt, (0, 1));
        assert!(found[0].alt_frags.len() > 10 && found[0].ref_reads > 10);
    }

    #[test]
    fn insertion_with_nearby_snp_and_no_event_snp_alone() {
        let window = random(600, 5);
        let mut snp = window.clone();
        snp[200] = if snp[200] == b'A' { b'C' } else { b'A' };
        // Reads carry only the SNP: no SV is called.
        let mut reads = tile(&window, 5, 0);
        reads.extend(tile(&snp, 5, 1000));
        let mut c = AsmCounts::default();
        assert!(assemble(&reads, &window, 0, &[], &[], Some(&ContigKmers::new(window.clone())), &params(), &mut c).is_empty());
        // SNP plus a 40 bp insertion on one haplotype.
        let mut ins = snp[..300].to_vec();
        ins.extend(random(40, 99));
        ins.extend_from_slice(&snp[300..]);
        let mut reads = tile(&window, 5, 0);
        reads.extend(tile(&ins, 5, 1000));
        let found = assemble(&reads, &window, 0, &[], &[], Some(&ContigKmers::new(window.clone())), &params(), &mut c);
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!(found[0].alt.len() as i64 - (found[0].end - found[0].start), 40);
    }

    #[test]
    fn clipped_halves_join_on_their_overlap() {
        // Right clips carry the insertion's start, left clips its end; they overlap by 11 bp,
        // and no read holds the whole insertion.
        let window = random(300, 21);
        let ins = random(120, 77);
        let (ws, jr) = (1000i64, 150usize);
        let mut reads = Vec::new();
        for (frag, n) in [(1u64, 67usize), (2, 50), (3, 40)] {
            let seq = [&window[jr - 60..jr], &ins[..n]].concat();
            reads.push(LocusRead {
                qual: vec![30; seq.len()],
                mismap: 0.005,
                seq,
                frag,
                pos: ws + jr as i64 - 60,
                clip: Some(Clip { right: true, junction: ws + jr as i64, bases: ins[..n].to_vec() }),
                ref_pos: Vec::new(),
                recruited: false,
            });
        }
        for (frag, s) in [(11u64, 56usize), (12, 70)] {
            let seq = [&ins[s..], &window[jr..jr + 40]].concat();
            reads.push(LocusRead {
                qual: vec![30; seq.len()],
                mismap: 0.005,
                seq,
                frag,
                pos: ws + jr as i64,
                clip: Some(Clip { right: false, junction: ws + jr as i64, bases: ins[s..].to_vec() }),
                ref_pos: Vec::new(),
                recruited: false,
            });
        }
        let (hap, span) = junction_haplotype(&reads, &window, ws, &[], &[]).expect("join");
        assert_eq!(hap, [&window[..jr], &ins[..], &window[jr..]].concat());
        assert_eq!(span, (jr + 67 - 11, jr + 67));
        // A join needs clipped sequence from both sides.
        let mut one_side = reads.clone();
        one_side.retain(|r| r.clip.as_ref().is_some_and(|c| c.right));
        assert!(junction_haplotype(&one_side, &window, ws, &[], &[]).is_none());
    }

    #[test]
    fn alignment_keeps_long_gaps_whole() {
        let r = random(300, 3);
        let mut h = r[..100].to_vec();
        h.extend_from_slice(&r[180..]);
        let ev = events(&h, &r, 20);
        assert_eq!(ev.len(), 1);
        let (s, e, alt) = (&ev[0].rs, &ev[0].re, &ev[0].alt);
        assert_eq!(e - s, 80);
        let mut applied = r[..*s].to_vec();
        applied.extend_from_slice(alt);
        applied.extend_from_slice(&r[*e..]);
        assert_eq!(applied, h);
    }
}
