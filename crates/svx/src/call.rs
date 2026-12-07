//! Candidates from one contig's evidence, their support, genotypes and filters.

use rustc_hash::FxHashSet;

use crate::fasta::Fasta;
use crate::scan::{self, ContigEvidence, Pair, BIN};
use crate::seq;

#[derive(Debug, Clone)]
pub struct CallParams {
    pub insert_median: f64,
    pub insert_sigma: f64,
    pub read_len: i64,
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
    /// Somatic / low-VAF mode: use GLRT genotyping and disable germline diploid depth-drop filters.
    pub somatic: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Kind {
    Del,
    Ins,
    Dup,
    Inv,
    Bnd,
}

/// Which calling path produced a `Call`, used by the unified filter stage instead of
/// reconstructing provenance from flag combinations.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CallOrigin {
    /// Phased local haplotype assembly (`verify_local_cluster`), including stitched overhangs.
    LocalHap,
    /// Opposing assembled overhang pair (`verify_oh_pair`: unknown-length `<INS>` or MEI).
    OhPair,
    /// Split-contig junction deletion (`verify_junction` without `dup_span`).
    Junction,
    /// Overhang split-search tandem duplication (`verify_junction` with `dup_span`).
    SplitDup,
    /// Direct clip-based mobile-element insertion (`mei::calls_from_members`).
    Mei,
    /// Discordant-pair imprecise deletion (`call::candidates`).
    PairOnly,
    /// Intrachromosomal or interchromosomal rearrangement (`rearr`: `DUP`/`INV`/SA-`DEL`/`BND`).
    Rearr,
    /// Bilateral discordant/unmapped-mate anchor + tight clip pile `<INS>` (`disc_mate_ins_calls`).
    DiscMateIns,
}

impl CallOrigin {
    pub fn is_assembled(self) -> bool {
        matches!(self, Self::LocalHap | Self::OhPair | Self::Junction | Self::SplitDup)
    }
}

#[derive(Debug, Clone)]
pub struct BndInfo {
    /// Custom VCF record ID so `MATEID` matches the exact emitted partner record ID.
    pub id: String,
    /// Partner chromosome name.
    pub mate_chrom: String,
    /// Partner 1-based VCF breakpoint position.
    pub mate_pos: i64,
    /// `true` if reference to the left of `start` is retained (`t[...` / `t]...`);
    /// `false` if reference to the right of `start` is retained (`[...t` / `]...t`).
    pub left_side: bool,
    /// `true` if the mate retains reference to the left of `mate_pos` (`]p]`),
    /// `false` if the mate retains reference to the right of `mate_pos` (`[p[`).
    pub mate_left: bool,
    /// Partner record VCF ID.
    pub mate_id: String,
    /// Shared event ID linking both breakend records.
    pub event_id: String,
    /// Optional micro-insertion bases at the junction (oriented on this breakend's strand).
    pub inserted: Vec<u8>,
}

#[derive(Debug, Clone)]
pub struct Call {
    pub tid: usize,
    /// Reference `[start, end)` is replaced by `alt`; for an insertion `start == end`.
    pub start: i64,
    pub end: i64,
    /// `None` for an imprecise or symbolic call (`<DEL>`, `<INS>`, `<DUP>`, `<INV>`, `BND`).
    pub alt: Option<Vec<u8>>,
    pub svlen: i64,
    pub kind: Kind,
    pub origin: CallOrigin,
    pub frags: FxHashSet<u64>,
    /// Finalized support count retained after `release_frags()` drops `frags` between contigs.
    pub support_count: u32,
    pub gap_reads: u32,
    pub split_reads: u32,
    /// Direct `SA:Z` split-read fragments linking both breakends (excludes single-end clip piles).
    pub sa_reads: u32,
    /// Assembled supporting fragments whose primary BWA alignment showed divergence (`bwa_clean_nm >= 4`).
    pub sv_bwa_reads: u32,
    /// Inversion pair/SA orientation bitmask (`1` = FF, `2` = RR, `3` = both).
    pub inv_orient: u8,
    pub pairs: u32,
    /// Subset of `pairs` whose mates showed excessive substitution divergence (`hi_mm`).
    pub hi_mm_pairs: u32,
    pub ref_reads: u32,
    /// Fewest closely fitting reads over any base of an assembled event.
    pub bridge: Option<u32>,
    pub depth_ratio: Option<f64>,
    /// Base-resolution depth ratio of a short assembled deletion, for those below the depth bins.
    pub base_depth_ratio: Option<f64>,
    pub gt: (u8, u8),
    pub gq: f64,
    pub qual: f64,
    /// Unclamped haplotype log-likelihood ratio in Phred (`f64::INFINITY` when not computed by
    /// `LocalHap`), used for monotonic per-read evidence checks without VCF `999.0` clamping.
    pub raw_qual: f64,
    pub filters: Vec<&'static str>,
    /// Allele, genotype and support come from local assembly.
    pub assembled: bool,
    /// Breakpoints refined to single-base precision (e.g. via SA split reads on INV/DUP/BND).
    pub precise_bp: bool,
    /// Breakend partner metadata for `Kind::Bnd`.
    pub bnd: Option<BndInfo>,
    /// Library family of a mobile-element insertion.
    pub family: Option<String>,
    /// A breakpoint lies in a tandem repeat of at least two copies (`in_repeat`).
    pub tr: bool,
    /// Assembled from a join of clipped sequences, whose bridge is checked for gaps only.
    pub joined: bool,
    /// Matched-normal `(ref_reads, alt_reads)` support when `--normal-bam` is supplied.
    pub normal_ad: Option<(u32, u32)>,
    /// Assembled DEL haplotype carries an unlabeled `>= 30 bp` length delta or opposite-sign co-event.
    pub hap_delta_conflict: bool,
    /// Assembled non-TR DEL `>= 250 bp` with one-sided HQ support and flanking homology.
    pub flank_hom_one_sided: bool,
    /// Assembled somatic deletion flagged as a direct-repeat / homology collapse unless rescued by
    /// discordant-pair support (`PE >= 2`) or a real depth drop.
    pub del_collapse_suspect: bool,
    /// Assembled deletion (`>= max(1.5*sigma, read_len)`) whose supporting pairs violate physical
    /// fragment-length conservation (collapsed post-shearing fragment length or absent spanning
    /// deletion pairs).
    pub del_phys_collapsed: bool,
    /// `OhPair` insertion (unknown-length or MEI-upgraded) whose flanking-pair crossing survival
    /// and censored verified-ALT paired-end likelihoods favor `S = 0` over `S = min_len`.
    pub ins_no_contract: bool,
    /// When `Some(pos)`, speculative `OhPair` call must pass contig-wide spanning-pair
    /// contraction/depletion confirmation at `pos`; failing calls are marked `span_unconfirmed`
    /// and filtered as `SpanUnconfirmed` so they remain visible in the VCF and miss funnel.
    pub span_confirm_pos: Option<i64>,
    /// Speculative `OhPair` call failed contig-wide spanning-pair confirmation (`SpanUnconfirmed`).
    pub span_unconfirmed: bool,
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
            origin: CallOrigin::LocalHap,
            frags: FxHashSet::default(),
            support_count: 0,
            gap_reads: 0,
            split_reads: 0,
            sa_reads: 0,
            sv_bwa_reads: 0,
            inv_orient: 0,
            pairs: 0,
            hi_mm_pairs: 0,
            ref_reads: 0,
            bridge: None,
            depth_ratio: None,
            base_depth_ratio: None,
            gt: (0, 0),
            gq: 0.0,
            qual: 0.0,
            raw_qual: f64::INFINITY,
            filters: Vec::new(),
            assembled: false,
            precise_bp: false,
            bnd: None,
            family: None,
            tr: false,
            joined: false,
            normal_ad: None,
            hap_delta_conflict: false,
            flank_hom_one_sided: false,
            del_collapse_suspect: false,
            del_phys_collapsed: false,
            ins_no_contract: false,
            span_confirm_pos: None,
            span_unconfirmed: false,
        }
    }

    /// Supporting fragment count (`frags.len()` before `release_frags()`, `support_count` after).
    pub fn support(&self) -> u32 {
        if !self.frags.is_empty() {
            self.frags.len() as u32
        } else {
            self.support_count
        }
    }

    /// Snapshot `support_count` and drop `frags` once per-contig calling finishes.
    pub fn release_frags(&mut self) {
        self.support_count = self.support();
        self.frags = FxHashSet::default();
    }

    pub fn precise(&self) -> bool {
        self.alt.is_some() || self.precise_bp
    }

    pub fn is_unknown_ins(&self) -> bool {
        self.kind == Kind::Ins && self.alt.is_none() && self.svlen == 0
    }

    pub fn allele_fraction(&self) -> f64 {
        let alt = f64::from(self.support());
        let tot = alt + f64::from(self.ref_reads);
        if tot > 0.0 { alt / tot } else { 0.0 }
    }
}

pub fn similar(a: i64, b: i64, min: f64) -> bool {
    a.signum() == b.signum() && (a.abs().min(b.abs()) as f64) >= min * a.abs().max(b.abs()) as f64
}

/// Long pairs grouped where they could all span one deletion, for imprecise calls.
pub fn candidates(ev: &ContigEvidence, p: &CallParams) -> Vec<Call> {
    let reach = (p.insert_median + 4.0 * p.insert_sigma) as i64;
    let mut sorted: Vec<&Pair> = ev.pairs.iter().collect();
    sorted.sort_unstable_by_key(|q| (q.left_end, q.right_start, q.tlen, q.frag));
    // Track `(pairs, tlen_sum)` per cluster so each new pair is checked against the cluster's
    // running mean `tlen` rather than the extreme leftmost outlier `c[0]`, which is conditioned on
    // the upper insert-size tail and otherwise fragments real deletions at tight insert sigma.
    let mut clusters: Vec<(Vec<&Pair>, i128)> = Vec::new();
    for q in sorted {
        let found = clusters.iter_mut().rev().take(8).find(|(c, tsum)| {
            let f = c[0];
            let mean_tlen = (*tsum as f64) / (c.len() as f64);
            q.left_end - f.left_end <= reach
                && (q.right_start - f.right_start).abs() <= reach
                && ((q.tlen as f64) - mean_tlen).abs() <= 4.5 * p.insert_sigma
        });
        match found {
            Some((c, tsum)) => {
                c.push(q);
                *tsum += i128::from(q.tlen);
            }
            None => clusters.push((vec![q], i128::from(q.tlen))),
        }
    }
    clusters
        .into_iter()
        .filter_map(|(c, _)| {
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
            let mut call = Call::new(ev.tid, start, start + size, None, -size);
            call.origin = CallOrigin::PairOnly;
            call.pairs = frags.len() as u32;
            let hi_mm_frags: FxHashSet<u64> = c.iter().filter(|q| q.hi_mm).map(|q| q.frag).collect();
            call.hi_mm_pairs = hi_mm_frags.len() as u32;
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

/// Binomial genotype likelihoods, flat prior. Returns GT, GQ and QUAL.
pub fn genotype(alt: u32, reference: u32) -> ((u8, u8), f64, f64) {
    let (k, n) = (f64::from(alt), f64::from(alt + reference));
    let ll = [0.03f64, 0.5, 0.97].map(|f| k * f.log10() + (n - k) * (1.0 - f).log10());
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

/// Dispatch to somatic GLRT or diploid binomial genotyping.
pub fn genotype_for(alt: u32, reference: u32, somatic: bool) -> ((u8, u8), f64, f64) {
    if somatic {
        genotype_somatic(alt, reference)
    } else {
        genotype(alt, reference)
    }
}

/// Record matched-normal `(nr, na)` support on `c` and apply `Germline` / `LowNormalDepth` filters.
pub fn apply_normal_filter(c: &mut Call, nr: u32, na: u32) {
    c.normal_ad = Some((nr, na));
    let naf = f64::from(na) / f64::from((na + nr).max(1));
    let ta = f64::from(c.support());
    let taf = ta / (ta + f64::from(c.ref_reads)).max(1.0);
    if na >= 4 || (na >= 2 && naf >= 0.02) || (na >= 1 && (naf >= 0.05 || naf >= 0.25 * taf)) {
        c.filters.push("Germline");
    } else if nr < 3 {
        c.filters.push("LowNormalDepth");
    }
}

/// Support needed on a contig with `median_depth`: the configured minimum, or the depth-scaled one.
pub fn min_support_for(median_depth: f64, p: &CallParams) -> usize {
    p.min_support.max((p.min_support_fraction * median_depth).round() as usize)
}

/// Standard deviations of depth noise a depth ratio must move past before it counts as
/// evidence for or against a copy-number change.
const DEPTH_SIGMAS: f64 = 3.0;

/// Fraction of copies at which a depth test treats an event: half in germline mode (a
/// heterozygous event, the smallest change a germline event can make), or in somatic mode the
/// smallest allele fraction the reads allow (Wilson lower bound at DEPTH_SIGMAS), at most half.
pub fn depth_test_fraction(alt: usize, refr: u32, somatic: bool) -> f64 {
    if !somatic {
        return 0.5;
    }
    let n = (alt + refr as usize) as f64;
    if n == 0.0 {
        return 0.0;
    }
    let (p, z) = (alt as f64 / n, DEPTH_SIGMAS);
    let centre = p + z * z / (2.0 * n);
    let half = z * (p * (1.0 - p) / n + z * z / (4.0 * n * n)).sqrt();
    ((centre - half) / (1.0 + z * z / n)).clamp(0.0, 0.5)
}

/// Spread of the depth ratio `ContigEvidence::depth_ratio` measures, from this contig's own
/// depth: the ratio is taken for blocks of a grid of lengths tiled along the contig, and its
/// spread is the robust relative spread (1.4826 MAD / median). Large-scale changes such as GC
/// bias are shared by a block and its flanks and cancel, as they do for a real call; rare true
/// events and collapsed repeats do not move the median absolute deviation.
pub struct DepthNoise {
    /// (log length in bp, relative spread of the ratio), for a grid of block lengths.
    grid: Vec<(f64, f64)>,
    /// Empirical relative spread for a 100 bp interior against two 300 bp flanks (matching
    /// `base_depth_ratio` for events below the 200-250 bp binned depth threshold).
    base_spread_100: Option<f64>,
}

fn median(v: &mut [f64]) -> f64 {
    let mid = v.len() / 2;
    *v.select_nth_unstable_by(mid, f64::total_cmp).1
}

impl DepthNoise {
    fn measure_spread(sum: &[u64], zeros: &[u32], nb: usize, bins: usize, fl: usize) -> Option<f64> {
        let mut ratios = Vec::new();
        let mut i = fl;
        while i + bins + fl <= nb {
            let (a, b, c, d) = (i - fl, i, i + bins, i + bins + fl);
            // Blocks touching an uncovered bin, such as at a gap, are not counted:
            // their depth is low for reasons that are not noise.
            if zeros[d] == zeros[a] {
                let inside = (sum[c] - sum[b]) as f64 / bins as f64;
                let flank = (sum[b] - sum[a] + sum[d] - sum[c]) as f64 / (2 * fl) as f64;
                ratios.push(inside / flank);
            }
            i += bins;
        }
        if ratios.len() < 10 {
            return None;
        }
        let m = median(&mut ratios);
        let mut dev: Vec<f64> = ratios.iter().map(|r| (r - m).abs()).collect();
        let mad = median(&mut dev);
        (m > 0.0).then(|| 1.4826 * mad / m)
    }

    pub fn new(ev: &ContigEvidence) -> Self {
        const LENGTHS: [i64; 8] = [200, 500, 1_000, 2_000, 5_000, 10_000, 20_000, 50_000];
        // Prefix sums of depth and of uncovered bins, for block means in constant time.
        let mut sum = vec![0u64; ev.depth.len() + 1];
        let mut zeros = vec![0u32; ev.depth.len() + 1];
        for (i, &d) in ev.depth.iter().enumerate() {
            sum[i + 1] = sum[i] + u64::from(d);
            zeros[i + 1] = zeros[i] + u32::from(d == 0);
        }
        let nb = ev.depth.len();
        let grid = LENGTHS
            .iter()
            .filter_map(|&len| {
                let (bins, fl) = ((len / BIN) as usize, (ratio_flank(len) / BIN) as usize);
                Self::measure_spread(&sum, &zeros, nb, bins, fl).map(|s| ((len as f64).ln(), s))
            })
            .collect();
        let base_spread_100 = Self::measure_spread(&sum, &zeros, nb, 1, 3);
        Self { grid, base_spread_100 }
    }

    #[cfg(test)]
    pub fn from_grid(grid: Vec<(f64, f64)>, base_spread_100: Option<f64>) -> Self {
        Self { grid, base_spread_100 }
    }

    /// Relative spread of the depth ratio of a `len`-bp block, interpolated on log length.
    /// `_flank` is the flank length used; the grid is measured with `ratio_flank(len)`.
    fn spread(&self, len: i64, _flank: i64) -> Option<f64> {
        let x = (len.max(1) as f64).ln();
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

    /// Relative spread for base-resolution depth ratios (`< 250 bp`, measured against 300 bp flanks),
    /// interpolating between the 100 bp (300 bp flank) and 200 bp spreads when `len < 200`.
    fn base_spread(&self, len: i64) -> Option<f64> {
        if len >= 200 {
            return self.spread(len, 300);
        }
        let Some(s100) = self.base_spread_100 else {
            return self.spread(len, 300);
        };
        let Some(s200) = self.spread(200, 300) else {
            return Some(s100);
        };
        let x = (len.clamp(100, 200) as f64).ln();
        let (x0, x1) = (100f64.ln(), 200f64.ln());
        let t = (x - x0) / (x1 - x0);
        Some(s100 + t * (s200 - s100))
    }

    pub fn debug_grid(&self) -> Vec<(i64, f64)> {
        [100i64, 200, 500, 1000, 2000, 5000, 20000]
            .iter()
            .map(|&l| (l, self.base_spread(l).unwrap_or(-1.0)))
            .collect()
    }

    /// Whether a depth `ratio` contradicts an event whose expected ratio is `e` (`1 - frac` for
    /// a deletion, `1 + frac` for a duplication) given relative noise `s`.
    ///
    /// Takes the conservative bound between `DEPTH_SIGMAS` standard deviations from `e` (dominates
    /// on short/noisy events so true variants are not rejected by noise) and the likelihood-ratio
    /// harmonic midpoint `2e / (1 + e)` between `e` and `1` (dominates on long/quiet events so a
    /// ratio much closer to `e` than to `1` is not rejected).
    fn contradicted_with_spread(s: f64, ratio: f64, e: f64) -> bool {
        let even = 2.0 * e / (1.0 + e);
        if e < 1.0 {
            ratio >= (e * (1.0 + DEPTH_SIGMAS * s)).max(even)
        } else {
            ratio <= (e / (1.0 + DEPTH_SIGMAS * s)).min(even)
        }
    }

    fn contradicted(&self, len: i64, flank: i64, ratio: f64, e: f64) -> bool {
        self.spread(len, flank)
            .is_some_and(|s| Self::contradicted_with_spread(s, ratio, e))
    }

    /// A depth ratio that contradicts a deletion carried by `frac` of the copies.
    pub fn del_contradicted(&self, len: i64, flank: i64, ratio: f64, frac: f64) -> bool {
        self.contradicted(len, flank, ratio, 1.0 - frac)
    }

    /// Base-resolution deletion depth check for short events (`< 250 bp`, measured with 300 bp
    /// flanks) using the 100..200 bp noise interpolation.
    pub fn base_del_contradicted(&self, len: i64, ratio: f64, frac: f64) -> bool {
        self.base_spread(len)
            .is_some_and(|s| Self::contradicted_with_spread(s, ratio, 1.0 - frac))
    }

    /// A depth ratio that contradicts a duplication carried by `frac` of the copies (germline
    /// `frac = 0.5` tests against `1.5 * (1 - k*sigma)` and the harmonic midpoint `1.2`).
    pub fn dup_contradicted(&self, len: i64, flank: i64, ratio: f64, frac: f64) -> bool {
        self.contradicted(len, flank, ratio, 1.0 + frac)
    }

    /// Depth below that of the flanks by at least `sigmas` standard deviations.
    pub fn loss_shown_sigma(&self, len: i64, flank: i64, ratio: f64, sigmas: f64) -> bool {
        self.spread(len, flank).is_some_and(|s| ratio <= 1.0 - sigmas * s)
    }

    /// Depth clearly below that of the flanks: a copy loss the noise does not explain.
    pub fn loss_shown(&self, len: i64, flank: i64, ratio: f64) -> bool {
        self.loss_shown_sigma(len, flank, ratio, DEPTH_SIGMAS)
    }

    /// Depth above that of the flanks by at least `sigmas` standard deviations.
    pub fn gain_shown_sigma(&self, len: i64, flank: i64, ratio: f64, sigmas: f64) -> bool {
        self.spread(len, flank).is_some_and(|s| ratio >= 1.0 + sigmas * s)
    }

    /// Depth clearly above that of the flanks: a copy gain the noise does not explain.
    pub fn gain_shown(&self, len: i64, flank: i64, ratio: f64) -> bool {
        self.gain_shown_sigma(len, flank, ratio, DEPTH_SIGMAS)
    }
}

/// True if either breakend sits within an assembly `N`-gap (`>= 10` `N`s in ±150 bp) or if a
/// `>= 1 kb` span crosses a substantial interior `N`-gap (e.g., a centromere or scaffold gap).
pub fn spans_n_gap(fasta: &Fasta, contig: &str, start: i64, end: i64) -> bool {
    let has_bp_n = |bp: i64| {
        let s = fasta.fetch(contig, (bp - 150).max(0), bp + 150);
        s.iter().filter(|&&b| b == b'N' || b == b'n').count() >= 10
    };
    if has_bp_n(start) || has_bp_n(end) {
        return true;
    }
    let span = end - start;
    if span < 1_000 {
        return false;
    }
    // Sample up to 32 interior 500-bp windows (O(1) I/O even on multi-Mb spans).
    let win = 500i64.min(span);
    let samples = ((span / win) as usize).clamp(1, 32);
    let step = if samples == 1 {
        0
    } else {
        (span - win) / (samples as i64 - 1)
    };
    let mut n_bases = 0usize;
    let mut tot_bases = 0usize;
    for i in 0..samples {
        let lo = start + (i as i64) * step;
        let s = fasta.fetch(contig, lo, (lo + win).min(end));
        let n_here = s.iter().filter(|&&b| b == b'N' || b == b'n').count();
        if n_here >= 250 {
            return true;
        }
        n_bases += n_here;
        tot_bases += s.len();
    }
    tot_bases > 0 && n_bases * 10 >= tot_bases
}

/// Flank length `ContigEvidence::depth_ratio` uses for an event of `len` bp.
pub fn ratio_flank(len: i64) -> i64 {
    len.min(5_000)
}

/// Annotate tandem-repeat status, reference support, genotypes (for non-assembled calls), and
/// binned `depth_ratio`. All filtering runs later in the single unified `filter` stage.
pub fn annotate_and_genotype(
    calls: &mut [Call],
    ev: &ContigEvidence,
    contig: &str,
    fasta: &Fasta,
    p: &CallParams,
) {
    for c in calls.iter_mut() {
        c.tr = if c.kind == Kind::Bnd {
            in_repeat(fasta, contig, c.start, c.start)
        } else {
            in_repeat(fasta, contig, c.start, c.end)
        };
        if !c.origin.is_assembled() {
            // Reads must reach past any tandem repeat around the event to show which allele
            // they carry; inside one, the event's written position is arbitrary.
            let pad = 2_000;
            if matches!(c.kind, Kind::Inv | Kind::Dup) || (c.kind == Kind::Del && c.end - c.start > 10_000) {
                c.ref_reads = (scan::spanning_count(&ev.spans, c.start, c.start, p.anchor, &c.frags)
                    + scan::spanning_count(&ev.spans, c.end, c.end, p.anchor, &c.frags))
                    / 2;
            } else if c.kind == Kind::Bnd {
                c.ref_reads = scan::spanning_count(&ev.spans, c.start, c.start, p.anchor, &c.frags);
            } else {
                let lo = (c.start - pad).max(0);
                let window = fasta.fetch(contig, lo, c.end + pad);
                let (a, _) = repeat_extent(&window, (c.start - lo) as usize, 100);
                let (_, b) = repeat_extent(&window, ((c.end - lo) as usize).min(window.len()), 100);
                let (from, to) = ((lo + a as i64).min(c.start), (lo + b as i64).max(c.end));
                c.ref_reads = if to - from + 2 * p.anchor <= p.read_len {
                    scan::spanning_count(&ev.spans, from, to, p.anchor, &c.frags)
                } else {
                    (scan::spanning_count(&ev.spans, from, from, p.anchor, &c.frags)
                        + scan::spanning_count(&ev.spans, to, to, p.anchor, &c.frags))
                        / 2
                };
            }
            (c.gt, c.gq, c.qual) = genotype_for(c.frags.len() as u32, c.ref_reads, p.somatic);
        }
        if ((c.kind == Kind::Del && -c.svlen >= p.depth_test_min_len)
            || (c.kind == Kind::Dup && c.svlen >= p.depth_test_min_len))
            && let Some(ratio) = ev.depth_ratio(c.start, c.end)
        {
            c.depth_ratio = Some(ratio);
        }
    }
    calls.sort_by_key(|c| (c.start, c.end, c.svlen));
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

/// Fraction of valid 11-mers in `a` appearing in `b` (`dir_sim`) or `revcomp(b)` (`rc_sim`).
pub fn seq_kmer_sim(a: &[u8], b: &[u8]) -> (f64, f64) {
    const K: usize = 11;
    if a.len() < K || b.len() < K {
        return (0.0, 0.0);
    }
    let sa: FxHashSet<u32> = a.windows(K).filter_map(seq::encode_kmer_u32).collect();
    if sa.is_empty() {
        return (0.0, 0.0);
    }
    let sb: FxHashSet<u32> = b.windows(K).filter_map(seq::encode_kmer_u32).collect();
    let dir_hits = sa.iter().filter(|k| sb.contains(k)).count();
    let rev_b = seq::revcomp(b);
    let srb: FxHashSet<u32> = rev_b.windows(K).filter_map(seq::encode_kmer_u32).collect();
    let rc_hits = sa.iter().filter(|k| srb.contains(k)).count();
    let denom = sa.len() as f64;
    (dir_hits as f64 / denom, rc_hits as f64 / denom)
}

/// Reference 11-mer similarity `(direct, reverse-complement)` between the `±250 bp` windows
/// flanking two intrachromosomal breakends. High direct similarity signals paralogous tandem
/// repeats (Alu/LINE/segdup) that cause false pair-only `DUP`/`DEL` calls; high reverse-complement
/// similarity signals inverted repeats that cause false pair-only `INV` calls.
pub fn breakend_kmer_sim(fasta: &Fasta, contig: &str, bp1: i64, bp2: i64) -> (f64, f64) {
    let s1 = fasta.fetch(contig, (bp1 - 250).max(0), bp1 + 250);
    let s2 = fasta.fetch(contig, (bp2 - 250).max(0), bp2 + 250);
    seq_kmer_sim(&s1, &s2)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn depth_tests_follow_the_noise_and_the_better_fitting_copy_number() {
        let noise = DepthNoise {
            grid: vec![(200f64.ln(), 0.25), (5_000f64.ln(), 0.06), (50_000f64.ln(), 0.05)],
            base_spread_100: Some(0.30),
        };
        // Long, quiet events: depth separates a heterozygous change from none, and the
        // boundary is the harmonic mean of 1 and the expected ratio (2/3 and 1.2).
        assert!(!noise.del_contradicted(20_000, 5_000, 0.55, 0.5));
        assert!(!noise.del_contradicted(20_000, 5_000, 0.62, 0.5));
        assert!(noise.del_contradicted(20_000, 5_000, 0.7, 0.5));
        assert!(!noise.dup_contradicted(20_000, 5_000, 1.3, 0.5));
        assert!(!noise.dup_contradicted(20_000, 5_000, 1.24, 0.5));
        assert!(noise.dup_contradicted(20_000, 5_000, 1.15, 0.5));
        // Short, noisy events: only a ratio well beyond the heterozygous one contradicts.
        assert!(!noise.del_contradicted(200, 200, 0.8, 0.5));
        assert!(noise.del_contradicted(200, 200, 1.0, 0.5));
        // Base-resolution < 200 bp uses the 100 bp spread interpolation.
        assert!(!noise.base_del_contradicted(120, 0.85, 0.5));
        assert!(noise.base_del_contradicted(120, 0.98, 0.5));
        assert!(noise.loss_shown(20_000, 5_000, 0.5) && !noise.loss_shown(200, 200, 0.5));
        assert!(noise.gain_shown(20_000, 5_000, 1.5) && !noise.gain_shown(20_000, 5_000, 1.05));
    }

    #[test]
    fn somatic_depth_fraction_is_a_lower_bound() {
        assert_eq!(depth_test_fraction(10, 10, false), 0.5);
        let f = depth_test_fraction(10, 40, true);
        assert!(0.0 < f && f < 0.2, "{f}");
        assert_eq!(depth_test_fraction(0, 0, true), 0.0);
        assert!(depth_test_fraction(100, 0, true) <= 0.5);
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

    #[test]
    fn seq_kmer_sim_detects_direct_and_inverted_repeats() {
        let a = b"ACGTACTTGCAAGGCTTAGCGTACCGATGCTTAGGCTAGCATCGATCGTTAGCTAGCATC";
        let (dir_same, rc_same) = seq_kmer_sim(a, a);
        assert!(dir_same > 0.99 && rc_same < 0.05, "{dir_same} {rc_same}");
        let rc_a = seq::revcomp(a);
        let (dir_inv, rc_inv) = seq_kmer_sim(a, &rc_a);
        assert!(rc_inv > 0.99 && dir_inv < 0.05, "{dir_inv} {rc_inv}");
    }

    #[test]
    fn pe_del_clustering_does_not_fragment_on_upper_tail_leftmost_pair() {
        let p = CallParams {
            insert_median: 530.0,
            insert_sigma: 115.0,
            read_len: 151,
            min_support: 3,
            min_len: 50,
            anchor: 15,
            depth_min_len: 500,
            depth_test_min_len: 200,
            min_pair_only: 3,
            min_qual: 20.0,
            min_allele_fraction: 0.2,
            min_support_fraction: 0.1,
            min_bridge_fraction: 0.05,
            max_depth_factor: 3.0,
            somatic: true,
        };
        let mut ev = ContigEvidence::default();
        // Synthetic coordinates. The leftmost pair sits at +3.5 sigma (+400 bp above the
        // median) while the remaining pairs span the same 67.5 kb deletion across
        // [-1 sigma, +2 sigma].
        let pairs = [
            (1_000_000, 1_068_206, 68_485, 1u64),
            (1_000_035, 1_067_942, 68_208, 2),
            (1_000_060, 1_067_942, 68_181, 3),
            (1_000_112, 1_067_942, 68_113, 4),
            (1_000_149, 1_067_942, 68_055, 5),
            (1_000_209, 1_067_942, 67_994, 6),
            (1_000_217, 1_067_942, 67_980, 7),
            (1_000_269, 1_067_942, 67_923, 8),
        ];
        for (left_end, right_start, tlen, frag) in pairs {
            ev.pairs.push(Pair { left_end, right_start, tlen, frag, hi_mm: false });
        }
        let calls = candidates(&ev, &p);
        assert_eq!(calls.len(), 1, "expected 1 merged PE deletion cluster, got {}", calls.len());
        assert_eq!(calls[0].pairs, 8);
    }
}
