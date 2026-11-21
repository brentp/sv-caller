//! Candidates from one contig's evidence, their support, genotypes and filters.

use rustc_hash::{FxHashMap, FxHashSet};

use crate::fasta::Fasta;
use crate::novel::Novelty;
use crate::scan::{ContigEvidence, Gap, Pair, Split, BIN};

/// The unexplained-k-mer filter: an assembled call in a tandem repeat is set aside (FILTER
/// `Unexplained`) when its solid novel 31-mers that no chosen haplotype holds (UNX) reach
/// `min_unx`, outnumber those a haplotype holds (EXP), and come from at least `min_ufrag`
/// fragments. `insertions_only` restricts it to insertions.
#[derive(Debug, Clone, Copy)]
pub struct UnxRule {
    pub min_unx: u32,
    pub min_ufrag: u32,
    pub insertions_only: bool,
}

#[derive(Debug, Clone)]
pub struct CallParams {
    pub insert_median: f64,
    pub insert_sigma: f64,
    pub read_len: i64,
    /// Gap observations this far apart, of similar size, are one event.
    pub gap_window: i64,
    /// Smallest ratio of the smaller to the larger size within a gap cluster.
    pub size_similarity: f64,
    /// Split junctions with both ends within this distance are one event.
    pub split_window: i64,
    pub min_support: usize,
    /// Smallest net size to pass.
    pub min_len: i64,
    /// Bases a read must extend past a breakpoint, or a repeat around it, to count as
    /// reference support.
    pub anchor: i64,
    /// Deletions at least this long are long for pair-only support: they need depth.
    pub depth_min_len: i64,
    /// Deletions at least this long have their depth ratio tested against heterozygosity.
    pub depth_test_min_len: i64,
    pub min_pair_only: usize,
    /// Lowest QUAL, the phred-scaled probability of no alternate allele, to pass.
    pub min_qual: f64,
    pub min_allele_fraction: f64,
    /// Support needed as a share of the contig's median depth.
    pub min_support_fraction: f64,
    /// Closely fitting reads needed over every base of an assembled event, as a share of
    /// the contig's median depth.
    pub min_bridge_fraction: f64,
    /// A breakend whose depth exceeds this multiple of the contig's median depth is
    /// `MaxDepth`.
    pub max_depth_factor: f64,
    /// The unexplained-k-mer filter, when enabled (see `UnxRule`).
    pub unx_rule: Option<UnxRule>,
    /// Somatic / low-VAF mode: use GLRT genotyping and disable germline diploid depth-drop filters.
    pub somatic: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Kind {
    Del,
    Ins,
}

#[derive(Debug, Clone)]
pub struct Call {
    pub tid: usize,
    /// Reference `[start, end)` is replaced by `alt`; for an insertion `start == end`.
    pub start: i64,
    pub end: i64,
    /// `None` for an imprecise call, known only by `svlen`.
    pub alt: Option<Vec<u8>>,
    pub svlen: i64,
    pub kind: Kind,
    pub frags: FxHashSet<u64>,
    pub gap_reads: u32,
    pub split_reads: u32,
    pub pairs: u32,
    pub ref_reads: u32,
    /// Reads spanning an assembled event and its repeat, for the alternate and reference.
    pub span: Option<(u32, u32)>,
    /// Reads near an assembled event that fit no haplotype.
    pub unexplained: Option<u32>,
    /// Fewest closely fitting reads over any base of an assembled event.
    pub bridge: Option<u32>,
    pub depth_ratio: Option<f64>,
    pub gt: (u8, u8),
    pub gq: f64,
    pub qual: f64,
    pub filters: Vec<&'static str>,
    /// Allele, genotype and support come from local assembly.
    pub assembled: bool,
    /// Library family of a mobile-element insertion.
    pub family: Option<String>,
    /// A breakpoint lies in a tandem repeat of at least two copies (`in_repeat`).
    pub tr: bool,
    /// Assembled from a join of clipped sequences, whose bridge is checked for gaps only.
    pub joined: bool,
    /// Novel solid read k-mers at the call's locus, against the haplotypes that explain it.
    pub novelty: Option<Novelty>,
    /// Matched-normal `(ref_reads, alt_reads)` support when `--normal-bam` is supplied.
    pub normal_ad: Option<(u32, u32)>,
}

impl Call {
    pub fn new(tid: usize, start: i64, end: i64, alt: Option<Vec<u8>>, svlen: i64) -> Self {
        Self {
            tid,
            start,
            end,
            alt,
            svlen,
            kind: if svlen < 0 { Kind::Del } else { Kind::Ins },
            frags: FxHashSet::default(),
            gap_reads: 0,
            split_reads: 0,
            pairs: 0,
            ref_reads: 0,
            span: None,
            unexplained: None,
            bridge: None,
            depth_ratio: None,
            gt: (0, 0),
            gq: 0.0,
            qual: 0.0,
            filters: Vec::new(),
            assembled: false,
            family: None,
            tr: false,
            joined: false,
            novelty: None,
            normal_ad: None,
        }
    }

    pub fn precise(&self) -> bool {
        self.alt.is_some()
    }
}

fn net(g: &Gap) -> i64 {
    g.alt.len() as i64 - (g.end - g.start)
}

pub fn similar(a: i64, b: i64, min: f64) -> bool {
    a.signum() == b.signum() && (a.abs().min(b.abs()) as f64) >= min * a.abs().max(b.abs()) as f64
}

/// Gap observations grouped by position and size. The representative is the most common
/// exact allele, ties going to the size nearest the cluster's median.
fn gap_calls(tid: usize, gaps: &[Gap], p: &CallParams) -> Vec<Call> {
    let mut order: Vec<usize> = (0..gaps.len()).filter(|&i| net(&gaps[i]) != 0).collect();
    order.sort_by_key(|&i| (gaps[i].start, gaps[i].end));
    let mut clusters: Vec<Vec<usize>> = Vec::new();
    let mut open: Vec<usize> = Vec::new();
    for i in order {
        let g = &gaps[i];
        open.retain(|&c| gaps[clusters[c][0]].start + p.gap_window >= g.start);
        let best = open
            .iter()
            .copied()
            .filter(|&c| similar(net(&gaps[clusters[c][0]]), net(g), p.size_similarity))
            .min_by_key(|&c| (net(&gaps[clusters[c][0]]) - net(g)).abs());
        match best {
            Some(c) => clusters[c].push(i),
            None => {
                open.push(clusters.len());
                clusters.push(vec![i]);
            }
        }
    }
    clusters
        .into_iter()
        .map(|members| {
            let mut sizes: Vec<i64> = members.iter().map(|&i| net(&gaps[i])).collect();
            sizes.sort_unstable();
            let median = sizes[sizes.len() / 2];
            let mut alleles: FxHashMap<(i64, i64, &[u8]), (usize, FxHashSet<u64>)> =
                FxHashMap::default();
            for &i in &members {
                let g = &gaps[i];
                let e = alleles.entry((g.start, g.end, &g.alt)).or_default();
                e.0 += 1;
                e.1.insert(g.frag);
            }
            let (&(start, end, alt), _) = alleles
                .iter()
                .max_by_key(|((s, e, a), (n, _))| {
                    let size = a.len() as i64 - (e - s);
                    (*n, -(size - median).abs(), -*s)
                })
                .expect("cluster is not empty");
            let mut c = Call::new(tid, start, end, Some(alt.to_vec()), alt.len() as i64 - (end - start));
            for &i in &members {
                c.frags.insert(gaps[i].frag);
            }
            c.gap_reads = c.frags.len() as u32;
            c
        })
        .collect()
}

/// Split junctions grouped by both breakpoints.
fn split_calls(tid: usize, splits: &[Split], p: &CallParams) -> Vec<Call> {
    let mut order: Vec<usize> = (0..splits.len()).collect();
    order.sort_by_key(|&i| (splits[i].start, splits[i].end));
    let mut clusters: Vec<Vec<usize>> = Vec::new();
    let mut open: Vec<usize> = Vec::new();
    for i in order {
        let s = &splits[i];
        open.retain(|&c| splits[clusters[c][0]].start + p.split_window >= s.start);
        let found = open.iter().copied().find(|&c| {
            let f = &splits[clusters[c][0]];
            (f.end - s.end).abs() <= p.split_window
        });
        match found {
            Some(c) => clusters[c].push(i),
            None => {
                open.push(clusters.len());
                clusters.push(vec![i]);
            }
        }
    }
    clusters
        .into_iter()
        .map(|members| {
            let mut alleles: FxHashMap<(i64, i64, &[u8]), usize> = FxHashMap::default();
            for &i in &members {
                let s = &splits[i];
                *alleles.entry((s.start, s.end, &s.ins)).or_default() += 1;
            }
            let (&(start, end, ins), _) = alleles
                .iter()
                .max_by_key(|((s, _, a), n)| (**n, -(a.len() as i64), -*s))
                .expect("cluster is not empty");
            let mut c = Call::new(tid, start, end, Some(ins.to_vec()), ins.len() as i64 - (end - start));
            for &i in &members {
                c.frags.insert(splits[i].frag);
            }
            c.split_reads = c.frags.len() as u32;
            c
        })
        .collect()
}

/// Whether a long pair fits a deletion of `[start, end)`.
fn pair_fits(pr: &Pair, start: i64, end: i64, p: &CallParams) -> bool {
    let slack = 30;
    let reach = (p.insert_median + 4.0 * p.insert_sigma) as i64;
    pr.left_end <= start + slack
        && pr.left_end >= start - reach
        && pr.right_start >= end - slack
        && pr.right_start <= end + reach
        && ((pr.tlen - (end - start)) as f64 - p.insert_median).abs() <= 4.0 * p.insert_sigma
}

/// Long pairs grouped where they could all span one deletion, for imprecise calls.
fn pair_calls(tid: usize, pairs: &[&Pair], p: &CallParams) -> Vec<Call> {
    let reach = (p.insert_median + 4.0 * p.insert_sigma) as i64;
    let mut sorted: Vec<&Pair> = pairs.to_vec();
    sorted.sort_by_key(|q| q.left_end);
    let mut clusters: Vec<Vec<&Pair>> = Vec::new();
    for q in sorted {
        let found = clusters.iter_mut().rev().take(8).find(|c| {
            let f = c[0];
            q.left_end - f.left_end <= reach
                && (q.right_start - f.right_start).abs() <= reach
                && ((q.tlen - f.tlen) as f64).abs() <= 3.0 * p.insert_sigma
        });
        match found {
            Some(c) => c.push(q),
            None => clusters.push(vec![q]),
        }
    }
    clusters
        .into_iter()
        .filter_map(|c| {
            let frags: FxHashSet<u64> = c.iter().map(|q| q.frag).collect();
            if frags.len() < p.min_pair_only {
                return None;
            }
            let lo = c.iter().map(|q| q.left_end).max()?;
            let hi = c.iter().map(|q| q.right_start).min()?;
            let mut t: Vec<i64> = c.iter().map(|q| q.tlen).collect();
            t.sort_unstable();
            let size = (t[t.len() / 2] as f64 - p.insert_median).max(1.0) as i64;
            let size = size.min((hi - lo).max(1));
            let start = lo + ((hi - lo) - size).max(0) / 2;
            let mut call = Call::new(tid, start, start + size, None, -size);
            call.pairs = frags.len() as u32;
            call.frags = frags;
            Some(call)
        })
        .collect()
}

/// The widest tandem repeat of at least two copies containing `at` in `seq`, as in
/// sv-caller's `repeat_extent`; `(at, at)` if none.
pub fn repeat_extent(seq: &[u8], at: usize, max_period: usize) -> (usize, usize) {
    const DROP: i32 = 15;
    let mut best = (at.min(seq.len()), at.min(seq.len()));
    if at >= seq.len() {
        return best;
    }
    for period in 1..=max_period.min(seq.len() / 2) {
        let same = |i: usize| seq[i] == seq[i + period] && seq[i] != b'N';
        let (mut score, mut top, mut hi, mut i) = (0i32, 0i32, at, at);
        while i + period < seq.len() && score > top - DROP {
            score += if same(i) { 1 } else { -3 };
            i += 1;
            if score > top {
                top = score;
                hi = i + period;
            }
        }
        let (mut score, mut top, mut lo, mut i) = (0i32, 0i32, at, at);
        while i > 0 && score > top - DROP {
            i -= 1;
            if i + period >= seq.len() {
                continue;
            }
            score += if same(i) { 1 } else { -3 };
            if score > top {
                top = score;
                lo = i;
            }
        }
        let hi = hi.max(at);
        if hi - lo >= 2 * period && hi - lo > best.1 - best.0 {
            best = (lo, hi);
        }
    }
    best
}

/// Reads spanning `[from, to)` with `anchor` bases each side, other than `exclude`.
fn spanning(ev: &ContigEvidence, from: i64, to: i64, anchor: i64, exclude: &FxHashSet<u64>) -> u32 {
    const MAX_READ_SPAN: i64 = 2_000;
    let first = ev.spans.partition_point(|s| s.start < from - anchor - MAX_READ_SPAN);
    ev.spans[first..]
        .iter()
        .take_while(|s| s.start <= from - anchor)
        .filter(|s| s.end >= to + anchor && !exclude.contains(&s.frag))
        .count() as u32
}

/// Binomial genotype likelihoods, flat prior. Returns GT, GQ and QUAL.
pub fn genotype(alt: u32, reference: u32) -> ((u8, u8), f64, f64) {
    let (k, n) = (f64::from(alt), f64::from(alt + reference));
    let ll: Vec<f64> = [0.03, 0.5, 0.97]
        .iter()
        .map(|&f: &f64| k * f.log10() + (n - k) * (1.0 - f).log10())
        .collect();
    let best = (0..3).max_by(|&a, &b| ll[a].total_cmp(&ll[b])).expect("three genotypes");
    let second = (0..3)
        .filter(|&g| g != best)
        .map(|g| ll[g])
        .fold(f64::NEG_INFINITY, f64::max);
    let gq = (10.0 * (ll[best] - second)).min(99.0);
    let total = ll.iter().map(|l| 10f64.powf(l - ll[best])).sum::<f64>();
    let p_ref = 10f64.powf(ll[0] - ll[best]) / total;
    let qual = (-10.0 * p_ref.max(1e-30).log10()).min(999.0);
    let gt = [(0, 0), (0, 1), (1, 1)][best];
    (gt, gq, qual)
}

/// Somatic generalized likelihood-ratio test against a background error rate (`0.5%`),
/// allowing arbitrary subclonal VAF without diploid `0.5` penalty. Returns GT, GQ and QUAL.
pub fn genotype_somatic(alt: u32, reference: u32) -> ((u8, u8), f64, f64) {
    if alt == 0 {
        return ((0, 0), 99.0, 0.0);
    }
    const ERR: f64 = 0.005;
    let (k, n) = (f64::from(alt), f64::from(alt + reference));
    let f_hat = (k / n).clamp(ERR, 0.995);
    let ll_alt = k * f_hat.ln() + (n - k) * (1.0 - f_hat).ln();
    let ll_null = k * ERR.ln() + (n - k) * (1.0 - ERR).ln();
    let qual = (10.0 * (ll_alt - ll_null).max(0.0) / std::f64::consts::LN_10).min(999.0);
    let gt = if qual < 10.0 {
        (0, 0)
    } else if f_hat >= 0.80 {
        (1, 1)
    } else {
        (0, 1)
    };
    (gt, qual.min(99.0), qual)
}

/// Clipped breakpoint evidence that no call explains, reported so that misses can be
/// traced to evidence seen at one end only, or at both ends without an allele.
#[derive(Debug, Clone)]
pub struct Breakend {
    pub tid: usize,
    pub pos: i64,
    /// Fragments clipped on the read's left (sequence missing before the breakpoint) and right.
    pub left: u32,
    pub right: u32,
}

/// Runs of clips with at least `min_support` fragments, more than `clear` bases from any call.
pub fn breakends(ev: &ContigEvidence, calls: &[Call], min_support: usize, clear: i64) -> Vec<Breakend> {
    let mut clips = ev.clip_sides.clone();
    clips.sort_unstable();
    let mut spans: Vec<(i64, i64)> = calls.iter().map(|c| (c.start - clear, c.end + clear)).collect();
    spans.sort_unstable();
    let explained = |at: i64| {
        let i = spans.partition_point(|s| s.0 <= at);
        spans[..i].iter().rev().take(64).any(|s| s.1 >= at)
    };
    let mut out = Vec::new();
    let mut i = 0;
    while i < clips.len() {
        let mut j = i + 1;
        while j < clips.len() && clips[j].0 - clips[j - 1].0 <= 20 {
            j += 1;
        }
        let run = &clips[i..j];
        let left: FxHashSet<u64> = run.iter().filter(|c| c.1).map(|c| c.2).collect();
        let right: FxHashSet<u64> = run.iter().filter(|c| !c.1).map(|c| c.2).collect();
        let all: FxHashSet<u64> = left.union(&right).copied().collect();
        let pos = run[run.len() / 2].0;
        if all.len() >= min_support && !explained(pos) {
            out.push(Breakend { tid: ev.tid, pos, left: left.len() as u32, right: right.len() as u32 });
        }
        i = j;
    }
    out
}

/// Support needed on this contig: the configured minimum, or the depth-scaled one.
pub fn min_support(ev: &ContigEvidence, p: &CallParams) -> usize {
    p.min_support.max((p.min_support_fraction * ev.median_depth()).round() as usize)
}

/// Unfinished calls from gaps, splits and pairs on one contig.
pub fn candidates(ev: &ContigEvidence, p: &CallParams) -> Vec<Call> {
    let mut calls = gap_calls(ev.tid, &ev.gaps, p);
    // Splits that agree with a gap cluster add to it rather than making a second call.
    for s in split_calls(ev.tid, &ev.splits, p) {
        let same = calls.iter_mut().find(|c| {
            c.kind == s.kind
                && (c.start - s.start).abs() <= p.split_window.max(p.gap_window)
                && similar(c.svlen, s.svlen, p.size_similarity)
        });
        match same {
            Some(c) => {
                c.split_reads += s.split_reads;
                c.frags.extend(s.frags);
            }
            None => calls.push(s),
        }
    }
    let mut pairs: Vec<&Pair> = ev.pairs.iter().collect();
    pairs.sort_by_key(|q| q.left_end);
    let reach = (p.insert_median + 4.0 * p.insert_sigma) as i64;
    let mut used: FxHashSet<usize> = FxHashSet::default();
    for c in calls.iter_mut().filter(|c| c.kind == Kind::Del) {
        let first = pairs.partition_point(|q| q.left_end < c.start - reach);
        for (i, pr) in pairs.iter().enumerate().skip(first) {
            if pr.left_end > c.start + 30 {
                break;
            }
            if pair_fits(pr, c.start, c.end, p) {
                used.insert(i);
                if c.frags.insert(pr.frag) {
                    c.pairs += 1;
                }
            }
        }
    }
    let rest: Vec<&Pair> = pairs.iter().enumerate().filter(|(i, _)| !used.contains(i)).map(|(_, q)| *q).collect();
    calls.extend(pair_calls(ev.tid, &rest, p));
    calls
}

/// Standard deviations above the heterozygous depth ratio at which a deletion is unsupported.
const HET_SIGMAS: f64 = 3.0;

/// Spread of mean depth over blocks of a given length, from this contig's own depth. A
/// depth ratio of a block against its flanks carries this spread beyond the true change.
struct DepthNoise {
    /// (log length in bp, coefficient of variation), for a grid of block lengths.
    grid: Vec<(f64, f64)>,
}

impl DepthNoise {
    fn new(ev: &ContigEvidence) -> Self {
        const LENGTHS: [i64; 8] = [200, 500, 1_000, 2_000, 5_000, 10_000, 20_000, 50_000];
        let grid = LENGTHS
            .iter()
            .filter_map(|&len| {
                let bins = (len / BIN) as usize;
                // Blocks with any uncovered bin, such as at a gap, are not counted: their
                // mean is low for reasons that are not noise.
                let sums: Vec<f64> = ev
                    .depth
                    .chunks_exact(bins)
                    .filter(|b| b.iter().all(|&x| x > 0))
                    .map(|b| b.iter().map(|&x| f64::from(x)).sum::<f64>())
                    .collect();
                if sums.len() < 10 {
                    return None;
                }
                let n = sums.len() as f64;
                let mean = sums.iter().sum::<f64>() / n;
                let sd = (sums.iter().map(|s| (s - mean) * (s - mean)).sum::<f64>() / n).sqrt();
                Some(((len as f64).ln(), sd / mean))
            })
            .collect();
        Self { grid }
    }

    /// Coefficient of variation over blocks of `len` bp, interpolated on log length.
    fn cv(&self, len: i64) -> Option<f64> {
        let x = (len as f64).ln();
        let (first, last) = (self.grid.first()?, self.grid.last()?);
        if x <= first.0 {
            return Some(first.1);
        }
        for w in self.grid.windows(2) {
            if x <= w[1].0 {
                let t = (x - w[0].0) / (w[1].0 - w[0].0);
                return Some(w[0].1 + t * (w[1].1 - w[0].1));
            }
        }
        Some(last.1)
    }

    /// Depth ratio above which a deletion of `len` bp, with flanks of `flank` bp, is not
    /// heterozygous: half the depth, plus HET_SIGMAS times the ratio's spread. The ratio is
    /// `inside / mean(flanks)`, whose relative spread is that of the inside block plus half
    /// the variance of the two flanks.
    fn het_limit(&self, len: i64, flank: i64) -> Option<f64> {
        let (cv_in, cv_fl) = (self.cv(len)?, self.cv(flank)?);
        let sigma = 0.5 * (cv_in * cv_in + cv_fl * cv_fl / 2.0).sqrt();
        Some(0.5 + HET_SIGMAS * sigma)
    }
}

/// Reference support and genotypes for calls not from assembly, then filters for all.
pub fn finish(calls: &mut Vec<Call>, ev: &ContigEvidence, contig: &str, fasta: &Fasta, p: &CallParams) {
    // Support needed grows with coverage: a real heterozygous event has about half the
    // reads at its locus, and a handful of misplaced reads should not pass at high depth.
    let min_support = p.min_support.max((p.min_support_fraction * ev.median_depth()).round() as usize);
    // An assembled allele must be read through: a correct one, even heterozygous, has
    // several closely fitting reads over every base. A path joining two pieces of a longer
    // allele does not.
    let median = ev.median_depth();
    let min_bridge = if p.min_bridge_fraction > 0.0 {
        (p.min_bridge_fraction * median).round() as u32
    } else {
        1
    };
    let noise = DepthNoise::new(ev);
    for c in calls.iter_mut() {
        c.tr = in_repeat(fasta, contig, c.start, c.end);
        if !c.assembled {
            // Reads must reach past any tandem repeat around the event to show which allele
            // they carry; inside one, the event's written position is arbitrary.
            let pad = 2_000;
            let lo = (c.start - pad).max(0);
            let window = fasta.fetch(contig, lo, c.end + pad);
            let (a, _) = repeat_extent(&window, (c.start - lo) as usize, 100);
            let (_, b) = repeat_extent(&window, ((c.end - lo) as usize).min(window.len()), 100);
            let (from, to) = ((lo + a as i64).min(c.start), (lo + b as i64).max(c.end));
            c.ref_reads = if to - from + 2 * p.anchor <= p.read_len {
                spanning(ev, from, to, p.anchor, &c.frags)
            } else {
                (spanning(ev, from, from, p.anchor, &c.frags) + spanning(ev, to, to, p.anchor, &c.frags)) / 2
            };
            let (gt, gq, qual) = if p.somatic {
                genotype_somatic(c.frags.len() as u32, c.ref_reads)
            } else {
                genotype(c.frags.len() as u32, c.ref_reads)
            };
            (c.gt, c.gq, c.qual) = (gt, gq, qual);
        }
        let mut depth_limit = None;
        if c.kind == Kind::Del && -c.svlen >= p.depth_test_min_len {
            let len = c.end - c.start;
            let flank = len.min(5_000);
            if let (Some(inside), Some(left), Some(right)) = (
                ev.depth(c.start, c.end),
                ev.depth(c.start - flank, c.start),
                ev.depth(c.end, c.end + flank),
            ) && left + right > 0.0
            {
                c.depth_ratio = Some(inside / (0.5 * (left + right)));
                depth_limit = noise.het_limit(len, flank);
            }
        }
        if c.frags.len() < min_support {
            c.filters.push("LowSupport");
        }
        if c.svlen.abs() < p.min_len {
            c.filters.push("Small");
        }
        if c.gt == (0, 0) {
            c.filters.push("RefGenotype");
        } else if c.qual < p.min_qual {
            c.filters.push("LowQual");
        }
        // Reads that tell the alleles apart should be near half alternate at a
        // heterozygous site; far fewer suggests reads from a similar copy elsewhere.
        let alt = c.frags.len() as f64;
        if alt + f64::from(c.ref_reads) > 0.0 && alt / (alt + f64::from(c.ref_reads)) < p.min_allele_fraction {
            c.filters.push("LowAlleleFraction");
        }
        let needed = if c.joined { 1 } else { min_bridge };
        if c.bridge.is_some_and(|b| b < needed) {
            c.filters.push("Unbridged");
        }
        if !p.somatic && c.depth_ratio.zip(depth_limit).is_some_and(|(r, limit)| r >= limit) {
            c.filters.push("FlatDepth");
        }
        // Depth at a breakend far above the contig's median suggests reads from other copies
        // of the sequence, as Manta checks it (3 times the median by default). One breakend
        // for an insertion, both for a deletion.
        let breakends: &[i64] = if c.kind == Kind::Del { &[c.start, c.end] } else { &[c.start] };
        if breakends
            .iter()
            .any(|&b| ev.depth(b - BIN, b + BIN).is_some_and(|d| d > p.max_depth_factor * median))
        {
            c.filters.push("MaxDepth");
        }
        // Pairs give no breakpoint, so a pair-only deletion needs depth to agree. A long
        // one where depth cannot be measured, as in a segmental duplication, is unproven.
        if !c.precise() {
            let long = -c.svlen >= p.depth_min_len;
            if c.kind == Kind::Del && ((long && c.depth_ratio.is_none()) || (!long && c.pairs < (2 * p.min_pair_only) as u32)) {
                c.filters.push("PairsOnly");
            }
        }
        if p.unx_rule.is_some_and(|rule| unx_rule_hit(c, rule)) {
            c.filters.push("Unexplained");
        }
    }
    calls.sort_by_key(|c| (c.start, c.end, c.svlen));
}

/// Whether an assembled call in a tandem repeat has more solid novel k-mers that no haplotype
/// holds than that holds, and at least `min_unx` of them (see `UnxRule`).
fn unx_rule_hit(c: &Call, rule: UnxRule) -> bool {
    let Some(n) = c.novelty else { return false };
    c.assembled
        && c.tr
        && n.unx >= rule.min_unx
        && n.unx >= n.exp
        && n.ufrag >= rule.min_ufrag
        && (!rule.insertions_only || c.kind == Kind::Ins)
}

/// Whether a breakpoint of a call lies in a tandem repeat of at least two copies, by
/// `repeat_extent` on the reference around it.
pub fn in_repeat(fasta: &Fasta, contig: &str, start: i64, end: i64) -> bool {
    let pad = 2_000;
    let lo = (start - pad).max(0);
    let window = fasta.fetch(contig, lo, end + pad);
    let (a, b) = repeat_extent(&window, ((start - lo) as usize).min(window.len()), 100);
    let (c, d) = repeat_extent(&window, ((end - lo) as usize).min(window.len()), 100);
    b > a || d > c
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn het_depth_limit_is_above_half_and_tightens_with_length() {
        let noise = DepthNoise {
            grid: vec![(200f64.ln(), 0.2), (5_000f64.ln(), 0.09), (50_000f64.ln(), 0.07)],
        };
        let short = noise.het_limit(400, 400).expect("grid");
        let long = noise.het_limit(20_000, 5_000).expect("grid");
        assert!(0.5 < long && long < short && short < 1.0, "{long} {short}");
    }

    #[test]
    fn genotypes_follow_allele_balance() {
        assert_eq!(genotype(0, 30).0, (0, 0));
        assert_eq!(genotype(14, 16).0, (0, 1));
        assert_eq!(genotype(30, 0).0, (1, 1));
        assert!(genotype(14, 16).2 > 50.0);
        // Somatic GLRT accepts 5% and 10% VAF at 100x while rejecting 0% and 1-2% noise.
        assert_eq!(genotype_somatic(0, 100).0, (0, 0));
        assert_eq!(genotype_somatic(2, 98).0, (0, 0));
        let (gt5, _, q5) = genotype_somatic(5, 95);
        assert_eq!(gt5, (0, 1));
        assert!(q5 >= 25.0, "5% VAF at 100x should pass QUAL: {q5}");
        let (gt10, _, q10) = genotype_somatic(10, 90);
        assert_eq!(gt10, (0, 1));
        assert!(q10 >= 80.0, "10% VAF at 100x should have high QUAL: {q10}");
        assert_eq!(genotype_somatic(95, 5).0, (1, 1));
    }

    #[test]
    fn repeat_extent_spans_a_tandem_array() {
        let mut seq = b"GATTACAGCTTGACCGTAGGCT".to_vec();
        seq.extend(b"CAG".repeat(20));
        seq.extend(b"TTGCAAGTCCGATCGGATAC");
        let (a, b) = repeat_extent(&seq, 40, 10);
        assert!(a <= 22 && b >= 82, "{a} {b}");
    }
}
