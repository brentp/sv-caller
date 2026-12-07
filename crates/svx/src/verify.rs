//! Read-level haplotype, overhang-pair, and split-junction verification and genotyping.

use rustc_hash::{FxHashMap, FxHashSet};

use crate::assemble::{self, AsmRead, SmallIndelObs};
use crate::call::{self, Call, CallOrigin, Kind};
use crate::contig::{AlignedContig, CandidateEvent, OhPair};
use crate::early::EarlyConfig;
use crate::fasta::Fasta;
use crate::mei;
use crate::scan;
use crate::seq;

#[inline]
fn norm_cdf(z: f64) -> f64 {
    // Abramowitz & Stegun 7.1.26 approximation to 0.5 * (1 + erf(z / sqrt(2))); max |err| < 1.5e-7.
    let x = z.abs() * std::f64::consts::FRAC_1_SQRT_2;
    let t = 1.0 / (1.0 + 0.3275911 * x);
    let poly = t
        * (0.254829592
            + t * (-0.284496736
                + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
    let erfc_x = poly * (-x * x).exp();
    if z >= 0.0 {
        1.0 - 0.5 * erfc_x
    } else {
        0.5 * erfc_x
    }
}

/// Find the contiguous tandem-repeat interval `[tr_lo, tr_hi]` surrounding `[lo_pos, hi_pos]`
/// using 11-mer self-repetition (period up to 250 bp). Always returns `tr_lo <= lo_pos` and
/// `tr_hi >= hi_pos`.
fn tr_span_wide(fasta: &Fasta, contig: &str, lo_pos: i64, hi_pos: i64) -> (i64, i64) {
    const K: usize = 11;
    const MAX_PERIOD: usize = 250;
    const WIN_PAD: i64 = 500;
    let win_s = (lo_pos - WIN_PAD).max(0);
    let win_e = hi_pos + WIN_PAD;
    let seq_b = fasta.fetch(contig, win_s, win_e);
    let n = seq_b.len();
    if n < K * 2 {
        return (lo_pos, hi_pos);
    }
    let marks = seq::self_homology_mask(&seq_b, MAX_PERIOD);
    let rel_lo = (lo_pos - win_s).clamp(0, (n - 1) as i64) as usize;
    let rel_hi = (hi_pos - win_s).clamp(0, (n - 1) as i64) as usize;
    let seed = (rel_lo.saturating_sub(25)..=(rel_hi + 25).min(n - 1)).find(|&i| marks[i]);
    let Some(seed) = seed else {
        return (lo_pos, hi_pos);
    };
    let mut l = seed;
    while l > 0 && marks[l - 1] {
        l -= 1;
    }
    let mut r = seed;
    while r + 1 < n && marks[r + 1] {
        r += 1;
    }
    if r - l >= 20 {
        ((win_s + l as i64).min(lo_pos), (win_s + r as i64 + 1).max(hi_pos))
    } else {
        (lo_pos, hi_pos)
    }
}

/// Implied physical fragment length of a verified deletion-supporting read pair.
///
/// - When the read lies on one side of `[del_start, del_end)` and its inward mate lies on the
///   opposite side, reference `|TLEN|` includes the deleted span, so `phys = |TLEN| - del_len`.
/// - When the read is soft-clipped at a breakpoint with its mate on the *same* flank (outside
///   the deletion), reference `|TLEN|` ends at the clip point, so `phys = |TLEN| + clip`, where
///   `clip` is the soft clip on the breakpoint-facing end (right for a reverse read on the left
///   flank, left for a forward read on the right flank), not any clip on the outer end.
fn del_alt_phys_len(
    r: &AsmRead,
    del_start: i64,
    del_end: i64,
    del_len: i32,
    rlen: f64,
    mu: f64,
    sig: f64,
) -> Option<i32> {
    if !r.mate_same_chr
        || r.flags & scan::PAIRED == 0
        || r.flags & scan::MATE_UNMAPPED != 0
        || r.mate_pos < 0
    {
        return None;
    }
    let tl = r.tlen.abs();
    let del_len_f = f64::from(del_len);
    let min_tl_ok = (0.15 * rlen) as i32;
    let max_tl_ok = (mu + del_len_f + 6.0 * sig).max(mu * 3.0) as i32;
    if tl <= min_tl_ok || tl >= max_tl_ok {
        return None;
    }
    let rev = r.flags & scan::REVERSE != 0;
    let mrev = r.flags & scan::MATE_REVERSE != 0;
    let mate_slack = (rlen / 3.0).round() as i64;
    let flank_slack = (rlen / 4.0).round() as i64;
    if (!rev && mrev && r.tlen > 0 && r.pos < del_start && r.mate_pos >= del_end - mate_slack)
        || (rev && !mrev && r.tlen < 0 && r.ref_end > del_end && r.mate_pos <= del_start + mate_slack)
    {
        Some(tl - del_len)
    } else if (rev && !mrev && r.tlen < 0 && r.pos < del_start + flank_slack)
        || (!rev && mrev && r.tlen > 0 && r.ref_end > del_end - flank_slack)
    {
        let bp_clip = if rev { r.soft_clips[1] } else { r.soft_clips[0] };
        Some(tl + i32::from(bp_clip))
    } else {
        None
    }
}

/// Empirical insert-size CDF `P(F <= x)` from sorted sampled concordant FR template lengths
/// (linearly interpolated with Laplace smoothing), falling back to `norm_cdf((x - mu) / sig)`
/// when fewer than 100 empirical samples are available (e.g. unit tests).
fn insert_cdf_le(cdf: &[i32], x: f64, mu: f64, sig: f64) -> f64 {
    let n = cdf.len();
    if n < 100 {
        return norm_cdf((x - mu) / sig);
    }
    let nf = n as f64;
    if x <= f64::from(cdf[0]) {
        return 0.5 / (nf + 1.0);
    }
    if x >= f64::from(cdf[n - 1]) {
        return (nf + 0.5) / (nf + 1.0);
    }
    let lo_key = x.floor() as i32;
    let hi_idx = cdf.partition_point(|&v| v <= lo_key);
    let frac = if hi_idx == 0 {
        0.0
    } else if hi_idx >= n {
        nf
    } else {
        let a = f64::from(cdf[hi_idx - 1]);
        let b = f64::from(cdf[hi_idx]);
        let t = if b > a { ((x - a) / (b - a)).clamp(0.0, 1.0) } else { 0.0 };
        (hi_idx as f64) + t
    };
    ((frac + 0.5) / (nf + 1.0)).clamp(1e-6, 1.0 - 1e-6)
}

/// Collect flanking-pair crossing-survival observations `(x, crossed)` around `[tr_lo, tr_hi]`,
/// emitting at most one observation per fragment (`frag`) without left/right or crossing bias:
/// - Even `frag`s are evaluated from the left flank (`!rev`, facing right); odd `frag`s from the
///   right flank (`rev`, facing left), so crossing pairs are never counted twice and non-crossing
///   pairs are not over-represented 2:1.
/// - `x` is capped so `f_reach = x + rlen - 20 <= mu + sig`, keeping conditioning inside the
///   well-sampled core of the insert-size distribution rather than the far right tail.
fn collect_ins_surv_obs(
    reads: &[AsmRead],
    tr_lo: i64,
    tr_hi: i64,
    rlen_i: i64,
    mu: f64,
    sig: f64,
) -> Vec<(f64, bool)> {
    let mut obs = Vec::new();
    if mu <= 0.0 {
        return obs;
    }
    let rlen_f = rlen_i as f64;
    // Cap x so `f_reach = x + rlen - 20 <= mu + sig`.
    let max_x = (mu + sig - rlen_f + 20.0).max(rlen_f - 20.0);
    let max_x_i = max_x.floor() as i64;
    let surv_max_tl = (mu + 4.0 * sig) as i32;
    let mut seen: FxHashSet<u64> = FxHashSet::default();
    for r in reads {
        if r.mapq < HQ_ANCHOR_MAPQ || r.flags & scan::PAIRED == 0 || r.ref_end <= r.pos {
            continue;
        }
        let rev = r.flags & scan::REVERSE != 0;
        let use_left = (r.frag & 1) == 0;
        if use_left && !rev && r.ref_end <= tr_lo + 15 && r.pos >= tr_lo - max_x_i {
            let x = (tr_lo - r.pos) as f64;
            if x >= rlen_f - 20.0 && x <= max_x {
                let mrev = r.flags & scan::MATE_REVERSE != 0;
                let mate_unm = r.flags & scan::MATE_UNMAPPED != 0;
                if !mate_unm
                    && r.mate_same_chr
                    && mrev
                    && r.mate_pos >= tr_hi - 10
                    && r.tlen > 0
                    && r.tlen < surv_max_tl
                {
                    if seen.insert(r.frag) {
                        obs.push((x, true));
                    }
                } else if (mate_unm
                    || !r.mate_same_chr
                    || r.mate_pos >= tr_lo - 20
                    || r.tlen.abs() > surv_max_tl)
                    && seen.insert(r.frag)
                {
                    obs.push((x, false));
                }
            }
        } else if !use_left && rev && r.pos >= tr_hi - 15 && r.ref_end <= tr_hi + max_x_i {
            let x = (r.ref_end - tr_hi) as f64;
            if x >= rlen_f - 20.0 && x <= max_x {
                let mrev = r.flags & scan::MATE_REVERSE != 0;
                let mate_unm = r.flags & scan::MATE_UNMAPPED != 0;
                if !mate_unm
                    && r.mate_same_chr
                    && !mrev
                    && r.mate_pos >= 0
                    && r.mate_pos + rlen_i <= tr_lo + 10
                    && r.tlen < 0
                    && -r.tlen < surv_max_tl
                {
                    if seen.insert(r.frag) {
                        obs.push((x, true));
                    }
                } else if (mate_unm
                    || !r.mate_same_chr
                    || (r.mate_pos >= 0 && r.mate_pos + rlen_i <= tr_hi + 20)
                    || r.tlen.abs() > surv_max_tl)
                    && seen.insert(r.frag)
                {
                    obs.push((x, false));
                }
            }
        }
    }
    obs
}

/// Sampled fragment-length distribution parameters passed to paired-end likelihood checks.
struct InsertDist<'a> {
    cdf: &'a [i32],
    mu: f64,
    sig: f64,
    rlen: f64,
}

/// Flanking-pair crossing-survival Evidence-of-Absence log Bayes factor
/// `ln P(surv_obs | S = 0) - ln P(surv_obs | S = min_s)` evaluated with the empirical insert-size
/// CDF (`insert_cdf_le`).
///
/// Exact conditioning matches `collect_ins_surv_obs`:
/// - Included iff mate reaches at least `tr_lo - 20` (resp. `tr_hi + 20`): `F >= x + rlen - 20`.
/// - Crossed iff mate lands past `tr_hi - 10` (resp. `tr_lo + 10`): `F >= x + tr_w + S + rlen - 10`.
fn ins_surv_eoa(
    surv_obs: &[(f64, bool)],
    dist: &InsertDist<'_>,
    tr_w: f64,
    eff_af: f64,
    min_s: f64,
) -> f64 {
    let ll = |s: f64| -> f64 {
        let mut tot = 0.0f64;
        for &(x, crossed) in surv_obs {
            let f_reach = x + dist.rlen - 20.0;
            let f_cross_ref = x + tr_w + dist.rlen - 10.0;
            let f_cross_alt = x + tr_w + s + dist.rlen - 10.0;
            let p_reach = (1.0 - insert_cdf_le(dist.cdf, f_reach, dist.mu, dist.sig)).max(1e-6);
            let p_ref = ((1.0 - insert_cdf_le(dist.cdf, f_cross_ref, dist.mu, dist.sig)).max(0.0) / p_reach).min(1.0);
            let p_alt = ((1.0 - insert_cdf_le(dist.cdf, f_cross_alt, dist.mu, dist.sig)).max(0.0) / p_reach).min(1.0);
            let p_c = ((1.0 - eff_af) * p_ref + eff_af * p_alt).clamp(1e-6, 1.0 - 1e-6);
            tot += if crossed { p_c.ln() } else { (1.0 - p_c).ln() };
        }
        tot
    };
    ll(0.0) - ll(min_s)
}

pub const PLACE_SEED: usize = 16;
pub const MAX_MISMATCHES: u32 = 8;
pub const JUNCTION_ANCHOR: i64 = 8;
/// Effective MAPQ threshold for counting a BWA-divergent read as high-quality SV support.
const HQ_BWA_MAPQ: u8 = 10;
/// Effective MAPQ threshold for high-quality positional flank anchors and `OhPair` clip anchors.
const HQ_ANCHOR_MAPQ: u8 = 20;
/// Raw primary BWA MAPQ threshold for base-resolution short-deletion depth estimation (excludes
/// mate-rescued `MAPQ < 10` reads whose effective MAPQ is capped at 20).
const BASE_DEPTH_RAW_MAPQ: u8 = 20;
/// Flank offset and width (bp) used by `base_depth_ratio` on each side of `[start, end)`.
const BASE_DEPTH_FLANK_GAP: i64 = 100;
const BASE_DEPTH_FLANK_LEN: i64 = 300;
const BASE_DEPTH_MIN_FLANK_FRAC: f64 = 0.20;
const BASE_DEPTH_MIN_FLANK_ABS: f64 = 3.0;

/// Compute the base-resolution coverage ratio inside `[start, end)` against two flanking 300 bp
/// windows (`[start - 400, start - 100)` and `[end + 100, end + 400)`), using strictly raw
/// `MAPQ >= 20` reads without large CIGAR deletions. Returns `None` when flanking coverage is
/// too thin to measure reliably.
pub fn base_depth_ratio(
    reads: &[AsmRead],
    start: i64,
    end: i64,
    est_median_depth: f64,
) -> Option<f64> {
    if end <= start {
        return None;
    }
    let fl_lo = start - BASE_DEPTH_FLANK_GAP - BASE_DEPTH_FLANK_LEN;
    let fl_hi = start - BASE_DEPTH_FLANK_GAP;
    let fr_lo = end + BASE_DEPTH_FLANK_GAP;
    let fr_hi = end + BASE_DEPTH_FLANK_GAP + BASE_DEPTH_FLANK_LEN;
    let (mut in_b, mut fl_b, mut fr_b) = (0i64, 0i64, 0i64);
    for r in reads {
        if r.mapq < BASE_DEPTH_RAW_MAPQ || r.ref_end <= r.pos || r.has_cigar_del {
            continue;
        }
        if r.ref_end > start && r.pos < end {
            in_b += r.ref_end.min(end) - r.pos.max(start);
        }
        if r.ref_end > fl_lo && r.pos < fl_hi {
            fl_b += r.ref_end.min(fl_hi) - r.pos.max(fl_lo);
        }
        if r.ref_end > fr_lo && r.pos < fr_hi {
            fr_b += r.ref_end.min(fr_hi) - r.pos.max(fr_lo);
        }
    }
    let in_d = in_b as f64 / (end - start).max(1) as f64;
    let fl_d = (fl_b + fr_b) as f64 / (2 * BASE_DEPTH_FLANK_LEN) as f64;
    (fl_d >= (BASE_DEPTH_MIN_FLANK_FRAC * est_median_depth).max(BASE_DEPTH_MIN_FLANK_ABS))
        .then_some(in_d / fl_d)
}

/// Exact haplotype/junction model captured during tumor verification so matched-normal scoring
/// evaluates normal reads against the exact same phased alleles (preserving flanking germline
/// SNPs/small indels and split-duplication micro-insertions).
pub enum NormalModel {
    LocalHap {
        win_lo: i64,
        win_hi: i64,
        alt_hap: Vec<u8>,
        bg_haps: Vec<Vec<u8>>,
        hs: usize,
        he: usize,
        rs: usize,
        re: usize,
    },
    Junction {
        alt_hap: Vec<u8>,
        lref: Vec<u8>,
        rref: Vec<u8>,
        j_from: usize,
        j_to: usize,
        brk_l: i64,
        brk_r: i64,
        is_del: bool,
    },
    OhPair {
        ohp: OhPair,
        bg_haps: Vec<Vec<u8>>,
    },
}

pub type CallModelKey = (Kind, i64, i64, i64);

pub fn place_seed_index(hap: &[u8]) -> FxHashMap<&[u8], Vec<u32>> {
    let mut index: FxHashMap<&[u8], Vec<u32>> = FxHashMap::default();
    if hap.len() < PLACE_SEED {
        return index;
    }
    for (i, w) in hap.windows(PLACE_SEED).enumerate() {
        index.entry(w).or_default().push(i as u32);
    }
    index
}

fn seed_diagonals(read: &[u8], index: &FxHashMap<&[u8], Vec<u32>>) -> Vec<(u32, i64)> {
    let mut votes: FxHashMap<i64, u32> = FxHashMap::default();
    let last = read.len() - PLACE_SEED;
    for i in (0..=last).step_by(8).chain(std::iter::once(last)) {
        if let Some(hits) = index.get(&read[i..i + PLACE_SEED])
            && hits.len() <= 64
        {
            for &h in hits {
                *votes.entry(i64::from(h) - i as i64).or_default() += 1;
            }
        }
    }
    let mut diagonals: Vec<(u32, i64)> = votes.into_iter().map(|(d, v)| (v, d)).collect();
    diagonals.sort_unstable_by(|a, b| b.cmp(a));
    diagonals
}

pub fn ungapped_place(
    read: &[u8],
    quals: &[u8],
    hap: &[u8],
    index: &FxHashMap<&[u8], Vec<u32>>,
    costs: &[f64; 256],
) -> (u32, i64, f64) {
    if read.len() < PLACE_SEED {
        return (MAX_MISMATCHES, i64::MIN, f64::INFINITY);
    }
    let diagonals = seed_diagonals(read, index);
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

/// Stack-allocated ±4 bp banded edit-distance / mismatch-cost alignment of `query` against
/// `target` centered at `t_start`. Tolerates ±1–4 bp homopolymer / poly-A slippage near
/// insertion junctions without heap allocations, and scores reference symmetrically so 1–3 bp
/// indels cannot masquerade as SVs.
fn banded_place_window(
    query: &[u8],
    quals: &[u8],
    target: &[u8],
    t_start: i64,
    costs: &[f64; 256],
) -> (u32, f64) {
    const W: usize = 4;
    const B: usize = 2 * W + 1;
    const GAP_COST: f64 = 6.0;
    const INF_E: u32 = 1_000_000;
    let mut prev = [(0u32, 0.0f64); B];
    let tlen = target.len() as i64;
    for (i, (&qb, &qq)) in query.iter().zip(quals).enumerate() {
        let mut cur = [(INF_E, f64::INFINITY); B];
        let mm_c = costs[usize::from(qq)];
        for b in 0..B {
            let ti = t_start + i as i64 + (b as i64 - W as i64);
            if ti >= 0 && ti < tlen {
                let (pe, pc) = prev[b];
                if pe < INF_E {
                    let (se, sc) = if target[ti as usize] == qb {
                        (0, 0.0)
                    } else {
                        (1, mm_c)
                    };
                    if pc + sc < cur[b].1 {
                        cur[b] = (pe + se, pc + sc);
                    }
                }
            }
            if b + 1 < B && prev[b + 1].0 < INF_E {
                let (ie, ic) = (prev[b + 1].0 + 1, prev[b + 1].1 + GAP_COST);
                if ic < cur[b].1 {
                    cur[b] = (ie, ic);
                }
            }
        }
        for b in 1..B {
            if cur[b - 1].0 < INF_E {
                let (de, dc) = (cur[b - 1].0 + 1, cur[b - 1].1 + GAP_COST);
                if dc < cur[b].1 {
                    cur[b] = (de, dc);
                }
            }
        }
        prev = cur;
    }
    let mut best = (INF_E, f64::INFINITY);
    for &(e, c) in &prev {
        if c < best.1 {
            best = (e, c);
        }
    }
    best
}

/// Place a read onto a one-sided truncated overhang junction haplotype (`hap`), without
/// penalizing read bases extending past the assembled overhang tip. Uses fast ungapped check
/// first and falls back to ±4 bp banded alignment to tolerate homopolymer / poly-A slippage
/// near insertion junctions (scoring `same_flank_ref` symmetrically).
struct JuncTarget<'a> {
    hap: &'a [u8],
    index: &'a FxHashMap<&'a [u8], Vec<u32>>,
    same_flank_ref: &'a [u8],
    junc: i64,
    ref_shift: i64,
    right_truncated: bool,
}

/// Returns `(alt_edits, diag, alt_cost, ref_edits, same_flank_ref_cost)`.
fn ungapped_place_junc(
    read: &[u8],
    quals: &[u8],
    target: &JuncTarget<'_>,
    costs: &[f64; 256],
) -> Option<(u32, i64, f64, u32, f64)> {
    let JuncTarget {
        hap,
        index,
        same_flank_ref,
        junc,
        ref_shift,
        right_truncated,
    } = *target;
    if read.len() < PLACE_SEED || hap.len() < PLACE_SEED {
        return None;
    }
    let diagonals = seed_diagonals(read, index);
    let rlen = read.len() as i64;
    let hlen = hap.len() as i64;
    let mut best: Option<(u32, i64, f64, u32, f64)> = None;
    for (rank, &(_, d)) in diagonals.iter().take(32).enumerate() {
        let ov_lo = (-d).max(0) as usize;
        let ov_hi = (hlen - d).min(rlen).max(0) as usize;
        if ov_hi <= ov_lo {
            continue;
        }
        let h_lo = d + ov_lo as i64;
        let h_hi = d + ov_hi as i64;
        let (ref_ov, oh_ov) = if right_truncated {
            ((junc - h_lo).max(0), (h_hi - junc).max(0))
        } else {
            ((h_hi - junc).max(0), (junc - h_lo).max(0))
        };
        if ref_ov < 15 || oh_ov < 15 {
            continue;
        }
        let (mut m, mut c) = (0u32, 0f64);
        for i in ov_lo..ov_hi {
            let hi = (d + i as i64) as usize;
            if hap[hi] != read[i] {
                m += 1;
                c += costs[usize::from(quals[i])];
                if m > 3 {
                    break;
                }
            }
        }
        if m <= 3 {
            let (e_ref, c_ref) = banded_place_window(
                &read[ov_lo..ov_hi],
                &quals[ov_lo..ov_hi],
                same_flank_ref,
                d + ov_lo as i64 + ref_shift,
                costs,
            );
            if best.is_none_or(|b| c < b.2) {
                best = Some((m, d, c, e_ref, c_ref));
            }
        } else if rank < 6 {
            let (e_alt, c_alt) = banded_place_window(
                &read[ov_lo..ov_hi],
                &quals[ov_lo..ov_hi],
                hap,
                d + ov_lo as i64,
                costs,
            );
            if e_alt <= 4 && best.is_none_or(|b| c_alt < b.2) {
                let (e_ref, c_ref) = banded_place_window(
                    &read[ov_lo..ov_hi],
                    &quals[ov_lo..ov_hi],
                    same_flank_ref,
                    d + ov_lo as i64 + ref_shift,
                    costs,
                );
                best = Some((e_alt, d, c_alt, e_ref, c_ref));
            }
        }
    }
    best
}

/// Prebuilt left/right overhang junction and matched-flank reference sequences for an `OhPair`.
pub struct OhPairJunctions {
    pub left_junc: Vec<u8>,
    pub left_ref: Vec<u8>,
    pub right_junc: Vec<u8>,
    pub right_ref: Vec<u8>,
    pub lj: i64,
    pub rj: i64,
    pub ref_before_len: i64,
    pub r_shift: i64,
}

impl OhPairJunctions {
    /// Build junction/reference sequences for `ohp`. When `min_ref_len` is `Some(flank)`, uses
    /// reference fallback if a flank is `< 40 bp` and extends reference to at least `flank` bp
    /// (tumor verification); when `None`, uses `ohp`'s flanks directly with `+ 60 bp` reference
    /// padding (matched-normal scoring).
    pub fn build(
        ohp: &OhPair,
        contig_name: &str,
        fasta: &Fasta,
        min_ref_len: Option<i64>,
    ) -> Self {
        let (r_flank, l_flank, after_len, before_len) = match min_ref_len {
            Some(flank) => {
                let rf = if ohp.r_flank.len() >= 40 {
                    ohp.r_flank.clone()
                } else {
                    fasta.fetch(contig_name, (ohp.r_brk - flank).max(0), ohp.r_brk)
                };
                let lf = if ohp.l_flank.len() >= 40 {
                    ohp.l_flank.clone()
                } else {
                    fasta.fetch(contig_name, ohp.l_brk, ohp.l_brk + flank)
                };
                (
                    rf,
                    lf,
                    (ohp.r_seq.len() as i64).max(flank),
                    (ohp.l_seq.len() as i64).max(flank),
                )
            }
            None => (
                ohp.r_flank.clone(),
                ohp.l_flank.clone(),
                ohp.r_seq.len() as i64 + 60,
                ohp.l_seq.len() as i64 + 60,
            ),
        };
        let ref_after = fasta.fetch(contig_name, ohp.r_brk, ohp.r_brk + after_len);
        let ref_before = fasta.fetch(contig_name, (ohp.l_brk - before_len).max(0), ohp.l_brk);

        let mut left_junc = Vec::with_capacity(r_flank.len() + ohp.r_seq.len());
        left_junc.extend_from_slice(&r_flank);
        left_junc.extend_from_slice(&ohp.r_seq);

        let mut left_ref = Vec::with_capacity(r_flank.len() + ref_after.len());
        left_ref.extend_from_slice(&r_flank);
        left_ref.extend_from_slice(&ref_after);

        let mut right_junc = Vec::with_capacity(ohp.l_seq.len() + l_flank.len());
        right_junc.extend_from_slice(&ohp.l_seq);
        right_junc.extend_from_slice(&l_flank);

        let mut right_ref = Vec::with_capacity(ref_before.len() + l_flank.len());
        right_ref.extend_from_slice(&ref_before);
        right_ref.extend_from_slice(&l_flank);

        let lj = r_flank.len() as i64;
        let rj = ohp.l_seq.len() as i64;
        let ref_before_len = ref_before.len() as i64;
        Self {
            left_junc,
            left_ref,
            right_junc,
            right_ref,
            lj,
            rj,
            ref_before_len,
            r_shift: ref_before_len - rj,
        }
    }

    pub fn place_left(
        &self,
        r: &AsmRead,
        idx_l: &FxHashMap<&[u8], Vec<u32>>,
        costs: &[f64; 256],
    ) -> Option<(u32, i64, f64, u32, f64)> {
        let target = JuncTarget {
            hap: &self.left_junc,
            index: idx_l,
            same_flank_ref: &self.left_ref,
            junc: self.lj,
            ref_shift: 0,
            right_truncated: true,
        };
        ungapped_place_junc(&r.seq, &r.qual, &target, costs)
    }

    pub fn place_right(
        &self,
        r: &AsmRead,
        idx_r: &FxHashMap<&[u8], Vec<u32>>,
        costs: &[f64; 256],
    ) -> Option<(u32, i64, f64, u32, f64)> {
        let target = JuncTarget {
            hap: &self.right_junc,
            index: idx_r,
            same_flank_ref: &self.right_ref,
            junc: self.rj,
            ref_shift: self.r_shift,
            right_truncated: false,
        };
        ungapped_place_junc(&r.seq, &r.qual, &target, costs)
    }
}

pub struct JunctionRef<'a> {
    pub alt_hap: &'a [u8],
    pub lref: &'a [u8],
    pub rref: &'a [u8],
    pub j_from: usize,
    pub j_to: usize,
    pub flank: i64,
}

pub struct JunctionCounts {
    pub alt_frags: FxHashSet<u64>,
    pub sv_bwa_frags: FxHashSet<u64>,
    pub ref_frags: FxHashSet<u64>,
    pub ref_left_frags: FxHashSet<u64>,
    pub ref_right_frags: FxHashSet<u64>,
}

/// Score reads against a split-contig junction haplotype (`alt_hap`) vs left/right reference
/// breakend windows (`lref`, `rref`, centered at `flank`).
pub fn score_junction_reads<'a>(
    reads: impl Iterator<Item = &'a AsmRead>,
    jref: &JunctionRef<'_>,
    costs: &[f64; 256],
) -> JunctionCounts {
    let JunctionRef { alt_hap, lref, rref, j_from, j_to, flank } = *jref;
    let idx_alt = place_seed_index(alt_hap);
    let idx_l = place_seed_index(lref);
    let idx_r = place_seed_index(rref);
    let mut alt_frags = FxHashSet::default();
    let mut sv_bwa_frags = FxHashSet::default();
    let mut ref_frags = FxHashSet::default();
    let mut ref_left_frags = FxHashSet::default();
    let mut ref_right_frags = FxHashSet::default();
    for r in reads {
        let (ma, da, ca) = ungapped_place(&r.seq, &r.qual, alt_hap, &idx_alt, costs);
        let (_, dl, cl) = ungapped_place(&r.seq, &r.qual, lref, &idx_l, costs);
        let (_, dr, cr) = ungapped_place(&r.seq, &r.qual, rref, &idx_r, costs);
        let cref = cl.min(cr);
        let rlen = r.seq.len() as i64;
        if ma <= 3
            && ca + 2.0 < cref
            && da != i64::MIN
            && da <= j_from as i64 - JUNCTION_ANCHOR
            && da + rlen >= j_to as i64 + JUNCTION_ANCHOR
        {
            alt_frags.insert(r.frag);
            if r.bwa_clean_nm >= 4 {
                sv_bwa_frags.insert(r.frag);
            }
        } else if cref + 2.0 < ca {
            let spans_l = spans_point(dl, rlen, flank);
            let spans_r = spans_point(dr, rlen, flank);
            if spans_l || spans_r {
                ref_frags.insert(r.frag);
                if spans_l {
                    ref_left_frags.insert(r.frag);
                }
                if spans_r {
                    ref_right_frags.insert(r.frag);
                }
            }
        }
    }
    JunctionCounts {
        alt_frags,
        sv_bwa_frags,
        ref_frags,
        ref_left_frags,
        ref_right_frags,
    }
}

#[inline]
pub fn spans_point(d: i64, rlen: i64, at: i64) -> bool {
    d != i64::MIN && d <= at - JUNCTION_ANCHOR && d + rlen >= at + JUNCTION_ANCHOR
}

fn same_ev(a: &CandidateEvent, b: &CandidateEvent) -> bool {
    a.svlen.signum() == b.svlen.signum()
        && call::similar(a.svlen, b.svlen, 0.85)
        && (a.start - b.start).abs() <= 60
}

fn has_flank_homology(ref_hap: &[u8], rs: usize, re: usize, win: usize, min_match: usize) -> bool {
    if rs < win || re + win > ref_hap.len() {
        return false;
    }
    let hl = ref_hap[rs - win..rs]
        .iter()
        .zip(&ref_hap[re - win..re])
        .filter(|(a, b)| a == b)
        .count();
    let hr = ref_hap[rs..rs + win]
        .iter()
        .zip(&ref_hap[re..re + win])
        .filter(|(a, b)| a == b)
        .count();
    hl >= min_match && hr >= min_match
}

/// Embed an `AlignedContig` cleanly into `[win_lo, win_hi)` by snapping its left and right
/// boundaries to exact chain anchor coordinates (ZERO approximate coordinate frame-shifts!).
/// Returns `(window_hap, left_pad_len, contig_q_start, contig_q_end)`.
fn embed_contig_exact(
    ac: &AlignedContig,
    contig_name: &str,
    fasta: &Fasta,
    win_lo: i64,
    win_hi: i64,
) -> Option<(Vec<u8>, usize, usize, usize)> {
    if ac.anchors.is_empty() || ac.ref_end <= win_lo + 40 || ac.ref_start >= win_hi - 40 {
        return None;
    }
    let (q_start, r_start) = if ac.ref_start >= win_lo {
        (0usize, ac.ref_start)
    } else {
        ac.anchors.iter().find_map(|&(aq, ar, alen)| {
            let ar_end = ar + alen as i64;
            (ar_end > win_lo).then(|| {
                let off = (win_lo - ar).max(0) as usize;
                (aq + off, ar + off as i64)
            })
        })?
    };
    let (q_end, r_end) = if ac.ref_end <= win_hi {
        (ac.seq.len(), ac.ref_end)
    } else {
        ac.anchors.iter().rev().find_map(|&(aq, ar, alen)| {
            (ar < win_hi).then(|| {
                let take = (win_hi - ar).min(alen as i64).max(0) as usize;
                (aq + take, ar + take as i64)
            })
        })?
    };
    if q_start >= q_end || r_start >= r_end || q_end > ac.seq.len() {
        return None;
    }
    let lp = if r_start > win_lo {
        fasta.fetch(contig_name, win_lo, r_start)
    } else {
        Vec::new()
    };
    let rp = if r_end < win_hi {
        fasta.fetch(contig_name, r_end, win_hi)
    } else {
        Vec::new()
    };
    let mut hap = Vec::with_capacity(lp.len() + (q_end - q_start) + rp.len());
    hap.extend_from_slice(&lp);
    hap.extend_from_slice(&ac.seq[q_start..q_end]);
    hap.extend_from_slice(&rp);
    Some((hap, lp.len(), q_start, q_end))
}

/// Shared context for verifying candidates within a tile.
pub struct VerifyCtx<'a> {
    pub tid: usize,
    pub contig_name: &'a str,
    pub fasta: &'a Fasta,
    pub reads: &'a [AsmRead],
    pub aligned_contigs: &'a [AlignedContig],
    pub small_indels: &'a [SmallIndelObs],
    pub cfg: &'a EarlyConfig,
    pub est_median_depth: f64,
    pub costs: &'a [f64; 256],
    pub mei_lib: Option<&'a mei::Library>,
}

/// Verify one independent junction (`OhPair`, `>1.5 kb` DEL, or `SplitDup`) candidate.
pub fn verify_junction_cand(
    ctx: &VerifyCtx<'_>,
    cand: &CandidateEvent,
    normal_models_out: &mut Vec<(CallModelKey, NormalModel)>,
) -> Option<Call> {
    if cand.alt.is_none() {
        verify_oh_pair(ctx, cand, normal_models_out)
    } else {
        verify_junction(ctx, cand, normal_models_out)
    }
}

/// Verify and genotype one cluster of nearby candidate events using the ACTUAL assembled
/// contigs (embedded at exact anchor coordinates with zero frame-shift!) plus non-SV
/// assembled background contigs and per-event SV-reverted backgrounds.
pub fn verify_cluster(
    ctx: &VerifyCtx<'_>,
    candidates: &[CandidateEvent],
    normal_models_out: &mut Vec<(CallModelKey, NormalModel)>,
) -> Vec<Call> {
    if candidates.is_empty() {
        return Vec::new();
    }
    let mut out = Vec::new();
    let mut local_cands: Vec<&CandidateEvent> = Vec::new();
    let mut junction_cands: Vec<&CandidateEvent> = Vec::new();

    for c in candidates {
        if c.is_junction() {
            junction_cands.push(c);
        } else {
            local_cands.push(c);
        }
    }

    if !local_cands.is_empty() {
        verify_local_cluster(ctx, &local_cands, &mut out, normal_models_out);
    }
    for cand in junction_cands {
        if let Some(call) = verify_junction_cand(ctx, cand, normal_models_out) {
            out.push(call);
        }
    }
    out
}

type HapEvent = (CandidateEvent, usize, usize, usize, usize);

fn verify_local_cluster(
    ctx: &VerifyCtx<'_>,
    local_cands: &[&CandidateEvent],
    out: &mut Vec<Call>,
    normal_models_out: &mut Vec<(CallModelKey, NormalModel)>,
) {
    let min_s = local_cands.iter().map(|c| c.start).min().unwrap();
    let max_e = local_cands.iter().map(|c| c.end).max().unwrap();
    let pad = 320i64;
    let win_lo = (min_s - pad).max(0);
    let win_hi = max_e + pad;
    let ref_hap = ctx.fasta.fetch(ctx.contig_name, win_lo, win_hi);
    if ref_hap.is_empty() {
        return;
    }
    let mut haps: Vec<Vec<u8>> = vec![ref_hap.clone()];
    let mut hap_evs: Vec<Vec<HapEvent>> = vec![Vec::new()];

    // First add non-SV assembled contigs covering this cluster as SNP/small-indel backgrounds;
    // require near-reference length (<20 bp diff) so a truncated SV contig cannot disguise itself.
    for ac in ctx.aligned_contigs {
        if !ac.events.is_empty() {
            continue;
        }
        if ac.ref_start <= min_s - 40
            && ac.ref_end >= max_e + 40
            && let Some((h, _, _, _)) = embed_contig_exact(ac, ctx.contig_name, ctx.fasta, win_lo, win_hi)
            && h.len().abs_diff(ref_hap.len()) < 20
            && !haps.contains(&h)
            && haps.len() < 8
        {
            haps.push(h);
            hap_evs.push(Vec::new());
        }
    }

    // Also offer consensus BWA-aligned sub-SV small-indel (`4..=(min_len - 5)` bp) background
    // haplotypes supported by >= 3 distinct clean fragments so ungapped placement scores real small
    // indels accurately instead of letting a frame-shifted tandem-repeat SV candidate hijack them.
    add_small_indel_backgrounds(
        ctx.small_indels,
        &ref_hap,
        win_lo,
        min_s,
        max_e,
        &mut haps,
        &mut hap_evs,
    );

    // Next add SV-carrying assembled contigs (exact anchor-snapped, zero frame-shift).
    let mut covered_cands: Vec<bool> = vec![false; local_cands.len()];
    for ac in ctx.aligned_contigs {
        if ac.events.is_empty() {
            continue;
        }
        let Some((h, shift_add, q_start, q_end)) =
            embed_contig_exact(ac, ctx.contig_name, ctx.fasta, win_lo, win_hi)
        else {
            continue;
        };
        let relevant: Vec<&(CandidateEvent, usize, usize)> = ac
            .events
            .iter()
            .filter(|(e, qs, qe)| {
                e.start >= win_lo
                    && e.end <= win_hi
                    && *qs >= q_start
                    && *qe <= q_end
                    && local_cands.iter().any(|c| same_ev(c, e))
            })
            .collect();
        if relevant.is_empty() || haps.len() >= 24 || haps.contains(&h) {
            continue;
        }
        let mut ev_list = Vec::new();
        for (ev, q_hs, q_he) in relevant {
            let hs = *q_hs - q_start + shift_add;
            let he = *q_he - q_start + shift_add;
            let rs = (ev.start - win_lo).max(0) as usize;
            let re = (ev.end - win_lo).max(0) as usize;
            if he <= h.len() && re <= ref_hap.len() {
                for (ci, lc) in local_cands.iter().enumerate() {
                    if same_ev(lc, ev) {
                        covered_cands[ci] = true;
                    }
                }
                ev_list.push((ev.clone(), rs, re, hs, he));
            }
        }
        if !ev_list.is_empty() {
            // For EVERY event on `h`, also offer the exact SV-reverted haplotype so flanking SNPs
            // or companion events cannot inflate support for a false repeat call.
            for (ei, (_, rs, re, hs, he)) in ev_list.iter().enumerate() {
                if *he <= h.len() && *re <= ref_hap.len() && haps.len() < 32 {
                    let mut h_nosv = Vec::with_capacity(h.len() - (he - hs) + (re - rs));
                    h_nosv.extend_from_slice(&h[..*hs]);
                    h_nosv.extend_from_slice(&ref_hap[*rs..*re]);
                    h_nosv.extend_from_slice(&h[*he..]);
                    if !haps.contains(&h_nosv) {
                        let delta = (*re as isize - *rs as isize) - (*he as isize - *hs as isize);
                        let other_evs: Vec<_> = ev_list
                            .iter()
                            .enumerate()
                            .filter(|&(j, _)| j != ei)
                            .filter_map(|(_, (oe, ors, ore, ohs, ohe))| {
                                let (nhs, nhe) = if *ohs >= *he {
                                    ((*ohs as isize + delta) as usize, (*ohe as isize + delta) as usize)
                                } else if *ohe <= *hs {
                                    (*ohs, *ohe)
                                } else {
                                    return None;
                                };
                                (nhe <= h_nosv.len()).then(|| (oe.clone(), *ors, *ore, nhs, nhe))
                            })
                            .collect();
                        haps.push(h_nosv);
                        hap_evs.push(other_evs);
                    }
                }
            }
            haps.push(h);
            hap_evs.push(ev_list);
        }
    }

    // Fallback: splice any uncovered local candidate (e.g. from overhang stitching) onto ref_hap.
    for (ci, c) in local_cands.iter().enumerate() {
        if covered_cands[ci] || haps.len() >= 24 {
            continue;
        }
        let Some(alt) = &c.alt else { continue };
        let rs = (c.start - win_lo) as usize;
        let re = (c.end - win_lo) as usize;
        if re > ref_hap.len() || rs > re {
            continue;
        }
        let mut h = Vec::with_capacity(ref_hap.len() - (re - rs) + alt.len());
        h.extend_from_slice(&ref_hap[..rs]);
        h.extend_from_slice(alt);
        h.extend_from_slice(&ref_hap[re..]);
        if !haps.contains(&h) {
            haps.push(h);
            hap_evs.push(vec![((*c).clone(), rs, re, rs, rs + alt.len())]);
        }
    }

    if haps.len() <= 1 || !hap_evs.iter().any(|e| !e.is_empty()) {
        return;
    }
    let local_reads: Vec<&AsmRead> = ctx
        .reads
        .iter()
        .filter(|r| r.pos + (r.seq.len() as i64) >= win_lo - 100 && r.pos <= win_hi + 100)
        .collect();
    if local_reads.is_empty() {
        return;
    }

    let indexes: Vec<_> = haps.iter().map(|h| place_seed_index(h)).collect();
    let placed: Vec<Vec<(u32, i64, f64)>> = local_reads
        .iter()
        .map(|r| {
            haps.iter()
                .zip(&indexes)
                .map(|(h, idx)| ungapped_place(&r.seq, &r.qual, h, idx, ctx.costs))
                .collect()
        })
        .collect();
    let ll: Vec<Vec<f64>> = placed
        .iter()
        .zip(&local_reads)
        .map(|(row, r)| {
            let mu = assemble::read_mismap(r.eff_mapq, ctx.cfg.mismap);
            row.iter()
                .map(|&(_, _, c)| ((1.0 - mu) * (-c).exp() + mu).ln())
                .collect()
        })
        .collect();

    let hap_cost = |i: usize| -> f64 {
        if i == 0 {
            0.0
        } else if hap_evs[i].is_empty() {
            1.0
        } else {
            ctx.cfg.hap_prior
        }
    };
    let pair_ll = |a: usize, b: usize| -> f64 {
        let prior = -(hap_cost(a) + if b != a { hap_cost(b) } else { 0.0 });
        prior
            + ll.iter()
                .map(|l| {
                    let (x, y) = (l[a], l[b]);
                    let m = x.max(y);
                    m + (0.5 * ((x - m).exp() + (y - m).exp())).ln()
                })
                .sum::<f64>()
    };

    let (best, a, b, best_no_sv, chosen_with_ll, germline_scored) = if ctx.cfg.somatic {
        // 3-component somatic mixture MLE: compete each SV haplotype against the best diploid
        // no-SV background pair so low-VAF somatic SVs survive even adjacent to het germline SNPs.
        let mut bg_best = (pair_ll(0, 0), 0usize, 0usize);
        for (x, evs_x) in hap_evs.iter().enumerate() {
            if !evs_x.is_empty() {
                continue;
            }
            for (y, evs_y) in hap_evs.iter().enumerate().skip(x) {
                if !evs_y.is_empty() {
                    continue;
                }
                let sc = pair_ll(x, y);
                if sc > bg_best.0 {
                    bg_best = (sc, x, y);
                }
            }
        }
        let (bg_score, bg_a, bg_b) = bg_best;
        let bg_r: Vec<f64> = ll
            .iter()
            .map(|l| {
                let (x, y) = (l[bg_a], l[bg_b]);
                let m = x.max(y);
                m + (0.5 * ((x - m).exp() + (y - m).exp())).ln()
            })
            .collect();
        const VAF_GRID: &[f64] = &[0.03, 0.06, 0.12, 0.25, 0.50, 0.85, 0.98];
        let mut winners: Vec<(usize, f64)> = Vec::new();
        for h in 0..haps.len() {
            if hap_evs[h].is_empty() {
                continue;
            }
            let mut best_h = f64::NEG_INFINITY;
            for &f in VAF_GRID {
                let lf = f.ln();
                let l1f = (1.0 - f).ln();
                let sc = -ctx.cfg.hap_prior
                    + ll.iter()
                        .zip(&bg_r)
                        .map(|(l, &br)| {
                            let t1 = l1f + br;
                            let t2 = lf + l[h];
                            let m = t1.max(t2);
                            m + ((t1 - m).exp() + (t2 - m).exp()).ln()
                        })
                        .sum::<f64>();
                if sc > best_h {
                    best_h = sc;
                }
            }
            if best_h > bg_score {
                winners.push((h, best_h));
            }
        }
        winners.sort_by(|x, y| y.1.total_cmp(&x.1));
        let top = winners.first().map_or(bg_score, |w| w.1);
        (
            top,
            bg_a,
            winners.first().map_or(bg_b, |w| w.0),
            bg_score,
            winners,
            Vec::new(),
        )
    } else {
        let mut scored: Vec<(f64, usize, usize)> = Vec::new();
        for a in 0..haps.len() {
            for b in a..haps.len() {
                scored.push((pair_ll(a, b), a, b));
            }
        }
        scored.sort_by(|x, y| y.0.total_cmp(&x.0));
        let (best, a, b) = scored[0];
        let best_no_sv = scored
            .iter()
            .find(|(_, x, y)| hap_evs[*x].is_empty() && hap_evs[*y].is_empty())
            .map_or(pair_ll(0, 0), |s| s.0);
        let chosen: Vec<(usize, f64)> =
            if a == b { vec![(a, best)] } else { vec![(a, best), (b, best)] };
        (best, a, b, best_no_sv, chosen, scored)
    };

    for &(h, h_ll) in &chosen_with_ll {
        for (cand, rs, re, hs, he) in &hap_evs[h] {
            if out.iter().any(|c: &Call| {
                (c.start - cand.start).abs() <= 50 && call::similar(c.svlen, cand.svlen, 0.85)
            }) {
                continue;
            }
            let carries = |hi: usize| hap_evs[hi].iter().any(|(e, _, _, _, _)| same_ev(e, cand));
            let carriers: Vec<usize> = (0..haps.len()).filter(|&i| carries(i)).collect();
            let non_carriers: Vec<usize> = (0..haps.len()).filter(|&i| !carries(i)).collect();
            let copies = u8::from(carries(a)) + u8::from(carries(b));
            let gt_hap = if copies == 2 { (1, 1) } else { (0, 1) };
            let other = germline_scored
                .iter()
                .find(|(_, x, y)| u8::from(carries(*x)) + u8::from(carries(*y)) != copies)
                .map_or(f64::NEG_INFINITY, |s| s.0);
            let over_point = |r: usize, hi: usize, at: usize| {
                spans_point(placed[r][hi].1, local_reads[r].seq.len() as i64, at as i64)
            };
            let over = |r: usize, hi: usize, from: usize, to: usize| {
                over_point(r, hi, from) || over_point(r, hi, to)
            };
            let mut alt_frags: FxHashSet<u64> = FxHashSet::default();
            let mut sv_bwa_frags: FxHashSet<u64> = FxHashSet::default();
            let mut sv_bwa_hq_frags: FxHashSet<u64> = FxHashSet::default();
            let mut ref_frags: FxHashSet<u64> = FxHashSet::default();
            let mut ref_left_frags: FxHashSet<u64> = FxHashSet::default();
            let mut ref_right_frags: FxHashSet<u64> = FxHashSet::default();
            let mut ref_junc_frags: FxHashSet<u64> = FxHashSet::default();
            let mut pos_left_hq = 0usize;
            let mut pos_right_hq = 0usize;
            let mut alt_tlens: Vec<i32> = Vec::new();
            let mut alt_phys: Vec<i32> = Vec::new();
            let mu = ctx.cfg.insert_median;
            let sig = ctx.cfg.insert_sigma;
            let rlen = ctx.cfg.read_length.max(50) as f64;
            let min_phys_del = (1.5 * sig).max(rlen);
            let del_len_f = (-cand.svlen) as f64;
            let max_tl = 2000 + (-cand.svlen).max(0) as i32;
            for (ri, l) in ll.iter().enumerate() {
                let with = carriers.iter().map(|&i| l[i]).fold(f64::NEG_INFINITY, f64::max);
                let without = non_carriers.iter().map(|&i| l[i]).fold(f64::NEG_INFINITY, f64::max);
                if with > without + 1.0 && over(ri, h, *hs, *he) {
                    let r = local_reads[ri];
                    alt_frags.insert(r.frag);
                    if r.bwa_clean_nm >= 4 {
                        sv_bwa_frags.insert(r.frag);
                        if r.eff_mapq >= HQ_BWA_MAPQ {
                            sv_bwa_hq_frags.insert(r.frag);
                        }
                    }
                    if r.pos < cand.start {
                        if r.eff_mapq >= HQ_ANCHOR_MAPQ {
                            pos_left_hq += 1;
                        }
                    } else if r.eff_mapq >= HQ_ANCHOR_MAPQ {
                        pos_right_hq += 1;
                    }
                    let tl = r.tlen.abs();
                    if (50..=max_tl).contains(&tl) {
                        alt_tlens.push(tl);
                    }
                    if mu > 0.0
                        && del_len_f >= min_phys_del
                        && let Some(phys) = del_alt_phys_len(
                            r,
                            cand.start,
                            cand.end,
                            (-cand.svlen) as i32,
                            rlen,
                            mu,
                            sig,
                        )
                    {
                        alt_phys.push(phys);
                    }
                } else {
                    if cand.svlen <= -150 {
                        let (mh, dh, _) = placed[ri][h];
                        if mh <= 2 && spans_point(dh, local_reads[ri].seq.len() as i64, *hs as i64) {
                            ref_junc_frags.insert(local_reads[ri].frag);
                        }
                    }
                    if without > with + 1.0 {
                        let best_nc = non_carriers
                            .iter()
                            .copied()
                            .max_by(|&x, &y| l[x].total_cmp(&l[y]))
                            .unwrap_or(0);
                        let on_l = over_point(ri, best_nc, *rs) || over_point(ri, 0, *rs);
                        let on_r = over_point(ri, best_nc, *re) || over_point(ri, 0, *re);
                        if on_l || on_r {
                            ref_frags.insert(local_reads[ri].frag);
                            if on_l {
                                ref_left_frags.insert(local_reads[ri].frag);
                            }
                            if on_r {
                                ref_right_frags.insert(local_reads[ri].frag);
                            }
                        }
                    }
                }
            }
            let b_from = hs.saturating_sub(25);
            let b_to = (he + 25).min(haps[h].len());
            let mut cover = vec![0u32; b_to.saturating_sub(b_from)];
            for (ri, row) in placed.iter().enumerate() {
                let (m, d, _) = row[h];
                if m > 2 || d == i64::MIN {
                    continue;
                }
                let rseq = &local_reads[ri].seq;
                let rlen = rseq.len() as i64;
                let mut mark = |pos_d: i64| {
                    let lo = if cand.from_join { pos_d } else { pos_d + 8 };
                    let hi = if cand.from_join { pos_d + rlen } else { pos_d + rlen - 8 };
                    let c_lo = (lo - b_from as i64).clamp(0, cover.len() as i64) as usize;
                    let c_hi = (hi - b_from as i64).clamp(0, cover.len() as i64) as usize;
                    for c in &mut cover[c_lo..c_hi] {
                        *c += 1;
                    }
                };
                mark(d);
                if m == 0
                    && rseq.len() >= PLACE_SEED
                    && let Some(hits) = indexes[h].get(&rseq[..PLACE_SEED])
                {
                    for &p in hits.iter().take(16) {
                        let p = p as usize;
                        if p as i64 != d
                            && p + rseq.len() <= haps[h].len()
                            && &haps[h][p..p + rseq.len()] == rseq.as_slice()
                        {
                            mark(p as i64);
                        }
                    }
                }
            }
            let bridge = cover.iter().copied().min().unwrap_or(0);
            let mut call = Call::new(ctx.tid, cand.start, cand.end, cand.alt.clone(), cand.svlen);
            call.origin = CallOrigin::LocalHap;
            call.sv_bwa_reads = sv_bwa_frags.len() as u32;
            if cand.svlen < 0 {
                let ev_sum: i64 = hap_evs[h].iter().map(|(e, _, _, _, _)| e.svlen).sum();
                let unlabeled_delta = (haps[h].len() as i64 - ref_hap.len() as i64) - ev_sum;
                let has_opp = hap_evs[h]
                    .iter()
                    .any(|(e, _, _, _, _)| e.svlen.signum() != cand.svlen.signum());
                if unlabeled_delta.abs() >= 30 || has_opp {
                    call.hap_delta_conflict = true;
                } else {
                    let (ra, rb) = call::repeat_extent(&ref_hap, *rs, 250);
                    let (rc, rd) = call::repeat_extent(&ref_hap, (*re).min(ref_hap.len()), 250);
                    if rb == ra
                        && rd == rc
                        && cand.svlen <= -250
                        && (pos_left_hq == 0 || pos_right_hq == 0)
                        && has_flank_homology(&ref_hap, *rs, *re, 60, 42)
                    {
                        call.flank_hom_one_sided = true;
                    }
                    // Base-resolution depth ratio for germline assembled DELs below the 100 bp
                    // depth bins; tested against DepthNoise in the unified filter stage.
                    if !ctx.cfg.somatic && cand.svlen <= -100 && cand.svlen > -400 {
                        call.base_depth_ratio =
                            base_depth_ratio(ctx.reads, cand.start, cand.end, ctx.est_median_depth);
                    }
                    if ctx.cfg.somatic && cand.svlen <= -150 {
                        let ref_junc_collapse = ref_junc_frags.len() >= 3
                            && ref_junc_frags.len() * 2 >= alt_frags.len();
                        let no_hq_bwa = sv_bwa_hq_frags.len() < 2;
                        let mut tlen_unshifted = false;
                        if cand.svlen <= -200 && alt_tlens.len() >= 4 && ctx.cfg.insert_median > 0.0 {
                            alt_tlens.sort_unstable();
                            let med_tl = f64::from(alt_tlens[alt_tlens.len() / 2]);
                            let p75_tl = f64::from(alt_tlens[(alt_tlens.len() * 3) / 4]);
                            let del_len = (-cand.svlen) as f64;
                            let ins_sig = ctx.cfg.insert_sigma;
                            if med_tl < ctx.cfg.insert_median + 0.25 * del_len
                                && p75_tl < ctx.cfg.insert_median + 0.674 * ins_sig + 0.35 * del_len
                            {
                                tlen_unshifted = true;
                            }
                        }
                        let one_sided_hq = pos_left_hq == 0 || pos_right_hq == 0;
                        let kmer_hom = one_sided_hq
                            && *re >= *rs + 60
                            && call::seq_kmer_sim(
                                &ref_hap[rs.saturating_sub(60)..(*rs + 60).min(ref_hap.len())],
                                &ref_hap[re.saturating_sub(60)..(*re + 60).min(ref_hap.len())],
                            )
                            .0 >= 0.30;
                        let dr_hom = (one_sided_hq && has_flank_homology(&ref_hap, *rs, *re, 50, 35))
                            || kmer_hom;
                        if ref_junc_collapse || no_hq_bwa || tlen_unshifted || dr_hom {
                            call.del_collapse_suspect = true;
                        }
                    }
                    let del_len = del_len_f;
                    let min_span_del = (2.0 * sig).max(rlen);
                    if mu > 0.0
                        && del_len >= min_phys_del
                        && local_reads.iter().any(|r| r.flags & scan::PAIRED != 0)
                    {
                        let min_tl = (mu + (0.5 * del_len).max(1.5 * sig)) as i32;
                        let max_tl = (mu + del_len + 4.0 * sig) as i32;
                        let min_tl_ok = (0.15 * rlen) as i32;
                        let mate_slack = (rlen / 3.0).round() as i64;
                        let mut span_all_frags: FxHashSet<u64> = FxHashSet::default();
                        let mut span_del_frags: FxHashSet<u64> = FxHashSet::default();
                        for r in ctx.reads {
                            if r.eff_mapq < 10
                                || !r.mate_same_chr
                                || r.flags & scan::PAIRED == 0
                                || r.flags & scan::MATE_UNMAPPED != 0
                                || r.mate_pos < 0
                            {
                                continue;
                            }
                            let rev = r.flags & scan::REVERSE != 0;
                            let mrev = r.flags & scan::MATE_REVERSE != 0;
                            let span_tl = if !rev
                                && mrev
                                && r.pos < cand.start - 10
                                && r.mate_pos > cand.end - mate_slack
                                && r.tlen > min_tl_ok
                                && r.tlen <= max_tl
                            {
                                Some(r.tlen)
                            } else if rev
                                && !mrev
                                && r.pos > cand.end - mate_slack
                                && r.mate_pos < cand.start - 10
                                && -r.tlen > min_tl_ok
                                && -r.tlen <= max_tl
                            {
                                Some(-r.tlen)
                            } else {
                                None
                            };
                            if let Some(tl) = span_tl {
                                span_all_frags.insert(r.frag);
                                if tl >= min_tl {
                                    span_del_frags.insert(r.frag);
                                }
                            }
                        }
                        let span_all_pe = span_all_frags.len();
                        let span_del_pe = span_del_frags.len();
                        // A normal REF pair spanning [cand.start - 10, cand.end - mate_slack] is
                        // conditioned on TLEN >= del_len + rlen - mate_slack + 10. Subtract the
                        // expected conditional REF right-tail so high-depth REF background does
                        // not mask `phys_short` on hairpin/loop-out artifacts.
                        let min_span_tl = del_len + rlen - (mate_slack as f64) + 10.0;
                        let p_reach =
                            (1.0 - insert_cdf_le(&ctx.cfg.insert_cdf, min_span_tl, mu, sig))
                                .max(1e-4);
                        let p_hi = (1.0
                            - insert_cdf_le(&ctx.cfg.insert_cdf, f64::from(min_tl), mu, sig))
                        .max(0.0);
                        let exp_bg = (span_all_pe as f64) * (p_hi / p_reach).min(1.0);
                        let excess_span_pe = (span_del_pe as f64 - exp_bg).max(0.0);
                        let span_gap = mu - 2.0 * rlen;
                        let eff_junc_span = (2.0 * (rlen - 2.0 * JUNCTION_ANCHOR as f64)).max(1.0);
                        let exp_pe = if span_gap > 0.0 {
                            (alt_frags.len() as f64) * (span_gap / eff_junc_span).min(2.0)
                        } else {
                            0.0
                        };
                        let phys_short = if alt_phys.len() >= 3 {
                            alt_phys.sort_unstable();
                            let p75 = f64::from(alt_phys[(alt_phys.len() * 3) / 4]);
                            let thresh = if alt_phys.len() >= 4 {
                                mu - sig
                            } else {
                                mu - 1.2 * sig
                            };
                            p75 < thresh
                                && (span_gap <= 0.0
                                    || excess_span_pe < (0.60 * exp_pe).max(4.0))
                        } else {
                            false
                        };
                        let missing_span_pe = span_gap > 0.0
                            && del_len >= min_span_del
                            && (span_del_pe as f64) < 0.25 * exp_pe
                            && span_del_pe <= 3;
                        if phys_short || missing_span_pe {
                            call.del_phys_collapsed = true;
                        }
                    }
                }
            }
            call.assembled = true;
            call.joined = cand.from_join;
            call.frags = alt_frags;
            call.ref_reads = if cand.svlen < 0 && *re > *rs {
                (ref_left_frags.len() + ref_right_frags.len()).div_ceil(2) as u32
            } else {
                ref_frags.len() as u32
            };
            call.bridge = Some(bridge);
            let raw_q = if ctx.cfg.somatic {
                let (gt_som, gq_som, _) =
                    call::genotype_somatic(call.frags.len() as u32, call.ref_reads);
                call.gt = gt_som;
                let rq = ((h_ll - best_no_sv) * 10.0 / std::f64::consts::LN_10).max(0.0);
                call.gq = rq.min(99.0).max(gq_som);
                rq
            } else {
                let (_, gq_bin, _) = call::genotype(call.frags.len() as u32, call.ref_reads);
                call.gt = gt_hap;
                call.gq = ((best - other) * 10.0 / std::f64::consts::LN_10)
                    .min(99.0)
                    .max(gq_bin);
                ((best - best_no_sv) * 10.0 / std::f64::consts::LN_10).max(0.0)
            };
            call.raw_qual = raw_q;
            call.qual = raw_q.min(999.0);
            call.gap_reads = call.frags.len() as u32;
            if ctx.cfg.normal_bam.is_some()
                && !call.hap_delta_conflict
                && !call.flank_hom_one_sided
            {
                let bg_haps: Vec<Vec<u8>> = non_carriers
                    .iter()
                    .copied()
                    .filter(|&i| hap_evs[i].is_empty())
                    .take(8)
                    .map(|i| haps[i].clone())
                    .collect();
                normal_models_out.push((
                    (call.kind, call.start, call.end, call.svlen),
                    NormalModel::LocalHap {
                        win_lo,
                        win_hi,
                        alt_hap: haps[h].clone(),
                        bg_haps,
                        hs: *hs,
                        he: *he,
                        rs: *rs,
                        re: *re,
                    },
                ));
            }
            out.push(call);
        }
    }
}

fn verify_oh_pair(
    ctx: &VerifyCtx<'_>,
    cand: &CandidateEvent,
    normal_models_out: &mut Vec<(CallModelKey, NormalModel)>,
) -> Option<Call> {
    let ohp = cand.oh_pair.as_ref()?;
    let flank = 250i64;
    let oh_min = ohp.r_brk.min(ohp.l_brk);
    let oh_max = ohp.r_brk.max(ohp.l_brk);
    let lo = (oh_min - flank).max(0);
    let hi = oh_max + flank;
    let ref_h = ctx.fasta.fetch(ctx.contig_name, lo, hi);
    if ref_h.len() < 160 {
        return None;
    }
    let juncs = OhPairJunctions::build(ohp, ctx.contig_name, ctx.fasta, Some(flank));
    let idx_ref = place_seed_index(&ref_h);
    let idx_l = place_seed_index(&juncs.left_junc);
    let idx_r = place_seed_index(&juncs.right_junc);
    let idx_lr = place_seed_index(&juncs.left_ref);
    let idx_rr = place_seed_index(&juncs.right_ref);

    let mut bg_haps: Vec<Vec<u8>> = Vec::new();
    for ac in ctx.aligned_contigs {
        if ac.ref_start <= oh_min - 30
            && ac.ref_end >= oh_max + 30
            && !ac.events.iter().any(|(e, _, _)| e.svlen >= 50)
            && let Some((h, _, _, _)) = embed_contig_exact(ac, ctx.contig_name, ctx.fasta, lo, hi)
            && h.len() < ref_h.len() + 50
            && h != ref_h
            && !bg_haps.contains(&h)
            && bg_haps.len() < 4
        {
            bg_haps.push(h);
        }
    }
    for h in small_indel_bg_seqs(ctx.small_indels, &ref_h, lo, oh_min, oh_max, 3) {
        if h != ref_h && !bg_haps.contains(&h) && bg_haps.len() < 7 {
            bg_haps.push(h);
        }
    }
    let bg_idxs: Vec<FxHashMap<&[u8], Vec<u32>>> =
        bg_haps.iter().map(|h| place_seed_index(h)).collect();
    let span_lo = oh_min - lo;
    let span_hi = oh_max - lo;
    let mut left_frags = FxHashSet::default();
    let mut right_frags = FxHashSet::default();
    let mut left_hq = FxHashSet::default();
    let mut right_hq = FxHashSet::default();
    let mut left_ext_n = 0usize;
    let mut right_ext_n = 0usize;
    let mut left_alt_n = 0usize;
    let mut right_alt_n = 0usize;
    let mut alt_sp_tr: Vec<f64> = Vec::new();
    let mut alt_cens_d: Vec<f64> = Vec::new();
    let mut alt_clip_seen: FxHashSet<u64> = FxHashSet::default();
    let mut ref_frags = FxHashSet::default();
    let mut ref_l_frags = FxHashSet::default();
    let mut ref_r_frags = FxHashSet::default();
    let mut brk_frags = FxHashSet::default();
    let mut brk_l_frags = FxHashSet::default();
    let mut brk_r_frags = FxHashSet::default();
    let mut pos_wide_del_pe = 0usize;
    let wide_pair = (ohp.r_brk - ohp.l_brk).abs() >= 120;
    let pos_wide_gap = ohp.l_brk - ohp.r_brk;
    let oh_mid = (oh_min + oh_max) / 2;
    let brk_lo = oh_min - 50;
    let brk_hi = oh_max + 50;

    let mu = ctx.cfg.insert_median;
    let sig = ctx.cfg.insert_sigma;
    let rlen_f = ctx.cfg.read_length.max(50) as f64;
    let rlen_i = ctx.cfg.read_length.max(50);
    let (tr_lo, tr_hi) = if mu > 0.0 {
        tr_span_wide(ctx.fasta, ctx.contig_name, oh_min, oh_max)
    } else {
        (oh_min, oh_max)
    };
    let surv_max_tl = (mu + 4.0 * sig) as i32;
    let min_conc_tl = (rlen_f / 3.0).max(20.0) as i32;
    let pos_wide_del_cut = mu + (0.5 * pos_wide_gap.max(0) as f64).max(3.0 * sig);
    let surv_obs = collect_ins_surv_obs(ctx.reads, tr_lo, tr_hi, rlen_i, mu, sig);

    for r in ctx.reads {
        if r.pos + (r.seq.len() as i64) < lo - 100 || r.pos > hi + 100 {
            continue;
        }
        let rlen = r.seq.len() as i64;
        if pos_wide_gap > 65
            && mu > 0.0
            && r.flags & scan::PAIRED != 0
            && r.flags & scan::MATE_UNMAPPED == 0
            && r.mate_same_chr
            && r.flags & scan::REVERSE == 0
            && r.flags & scan::MATE_REVERSE != 0
            && r.tlen > 0
            && r.pos < ohp.r_brk
            && r.mate_pos + rlen_i > ohp.l_brk
            && f64::from(r.tlen) > pos_wide_del_cut
        {
            pos_wide_del_pe += 1;
        }
        if wide_pair {
            if r.pos <= ohp.r_brk + 50 && r.pos + rlen >= ohp.r_brk - 50 {
                brk_r_frags.insert(r.frag);
            }
            if r.pos <= ohp.l_brk + 50 && r.pos + rlen >= ohp.l_brk - 50 {
                brk_l_frags.insert(r.frag);
            }
        } else if r.pos <= brk_hi && r.pos + rlen >= brk_lo {
            brk_frags.insert(r.frag);
        }
        let (mr, dr, cr) = ungapped_place(&r.seq, &r.qual, &ref_h, &idx_ref, ctx.costs);
        let lhit = juncs.place_left(r, &idx_l, ctx.costs);
        let rhit = juncs.place_right(r, &idx_r, ctx.costs);
        let left_cand = r.bwa_clean_nm == 255
            && lhit.is_some_and(|(el, _, cl, el_ref, cl_ref)| el + 3 <= el_ref && cl + 4.0 < cl_ref);
        let right_cand = r.bwa_clean_nm == 255
            && rhit.is_some_and(|(er, _, crr, er_ref, crr_ref)| er + 3 <= er_ref && crr + 4.0 < crr_ref);
        let (mut bg_m, mut bg_c) = (mr, cr);
        if left_cand || right_cand {
            let min_cand_c = match (left_cand, right_cand) {
                (true, true) => lhit.unwrap().2.min(rhit.unwrap().2),
                (true, false) => lhit.unwrap().2,
                (false, true) => rhit.unwrap().2,
                (false, false) => unreachable!(),
            };
            if !(bg_m <= 3 && bg_c <= min_cand_c + 2.0) {
                for (bh, bidx) in bg_haps.iter().zip(&bg_idxs) {
                    let (mb, _, cb) = ungapped_place(&r.seq, &r.qual, bh, bidx, ctx.costs);
                    if cb < bg_c {
                        bg_m = mb;
                        bg_c = cb;
                        if bg_m <= 3 && bg_c <= min_cand_c + 2.0 {
                            break;
                        }
                    }
                }
            }
        }
        let left_ok = left_cand && lhit.is_some_and(|(_, _, cl, _, _)| !(bg_m <= 3 && bg_c <= cl + 2.0));
        let right_ok =
            right_cand && rhit.is_some_and(|(_, _, crr, _, _)| !(bg_m <= 3 && bg_c <= crr + 2.0));
        let mut is_alt = false;
        let mut is_left_alt = false;
        let hq = r.eff_mapq >= HQ_ANCHOR_MAPQ && r.has_sv_clip;
        if left_ok && (!right_ok || lhit.unwrap().2 <= rhit.unwrap().2) {
            left_frags.insert(r.frag);
            if hq {
                left_hq.insert(r.frag);
            }
            left_alt_n += 1;
            if r.pos < ohp.l_brk - 10 {
                left_ext_n += 1;
            }
            is_alt = true;
            is_left_alt = true;
        } else if right_ok {
            right_frags.insert(r.frag);
            if hq {
                right_hq.insert(r.frag);
            }
            right_alt_n += 1;
            if r.ref_end > ohp.r_brk + 10 {
                right_ext_n += 1;
            }
            is_alt = true;
        }
        if is_alt && r.flags & scan::PAIRED != 0 {
            let mate_unm = r.flags & scan::MATE_UNMAPPED != 0;
            let rev = r.flags & scan::REVERSE != 0;
            let mrev = r.flags & scan::MATE_REVERSE != 0;
            let atl = r.tlen.abs();
            let is_merged = r.seq.len() as i64 > ctx.cfg.read_length + 4;
            let facing_ins = (is_left_alt && !rev) || (!is_left_alt && rev);
            // Exact partition of all facing paired ALT fragments (deduplicated per fragment):
            // either the mate crossed past `[tr_lo, tr_hi]` (contributes exact spanning `|TLEN|`
            // to `alt_sp_tr`) or it did not (contributes censoring threshold `c_i` to `alt_cens_d`,
            // with `F < c_i + S`).
            if (facing_ins || is_merged) && alt_clip_seen.insert(r.frag) {
                let crossed = if is_merged {
                    atl > min_conc_tl && atl < surv_max_tl
                } else {
                    !mate_unm
                        && r.mate_same_chr
                        && r.mate_pos >= 0
                        && atl > min_conc_tl
                        && atl < surv_max_tl
                        && ((is_left_alt && mrev && r.tlen > 0 && r.mate_pos >= tr_hi - 10)
                            || (!is_left_alt
                                && !mrev
                                && r.tlen < 0
                                && r.mate_pos + rlen_i <= tr_lo + 10))
                };
                if crossed {
                    alt_sp_tr.push(f64::from(atl));
                } else if facing_ins {
                    let cens_c = if is_left_alt {
                        ((tr_hi - 10 - r.pos).max(0) as f64 + rlen_f).max(rlen_f)
                    } else {
                        ((r.ref_end - (tr_lo + 10)).max(0) as f64 + rlen_f).max(rlen_f)
                    };
                    alt_cens_d.push(cens_c);
                }
            }
        }
        if !is_alt {
            let alt_best = lhit
                .map_or(f64::INFINITY, |x| x.2)
                .min(rhit.map_or(f64::INFINITY, |x| x.2));
            let spans_ref_h = !wide_pair
                && mr <= 3
                && cr + 2.0 < alt_best
                && dr != i64::MIN
                && dr <= span_lo - 10
                && dr + rlen >= span_hi + 10;
            let (mlr, dlr, clr) = ungapped_place(&r.seq, &r.qual, &juncs.left_ref, &idx_lr, ctx.costs);
            let sp_l = mlr <= 3
                && clr + 2.0 < alt_best
                && dlr != i64::MIN
                && dlr <= juncs.lj - 10
                && dlr + rlen >= juncs.lj + 10;
            let (mrr, drr, crr) = ungapped_place(&r.seq, &r.qual, &juncs.right_ref, &idx_rr, ctx.costs);
            let sp_r = mrr <= 3
                && crr + 2.0 < alt_best
                && drr != i64::MIN
                && drr <= juncs.ref_before_len - 10
                && drr + rlen >= juncs.ref_before_len + 10;
            if sp_l {
                ref_l_frags.insert(r.frag);
            }
            if sp_r {
                ref_r_frags.insert(r.frag);
            }
            if spans_ref_h || sp_l || sp_r {
                ref_frags.insert(r.frag);
            }
        }
    }

    let brk_n = if wide_pair {
        (brk_l_frags.len() + brk_r_frags.len()).div_ceil(2)
    } else {
        brk_frags.len()
    };
    let min_side =
        ((0.5 * ctx.cfg.min_support_fraction * ctx.est_median_depth).floor() as usize).max(2);
    let pos_wide_del_reject = if pos_wide_gap > 65 && mu > 0.0 {
        let tail_p = (1.0 - insert_cdf_le(&ctx.cfg.insert_cdf, pos_wide_del_cut, mu, sig)).max(1e-3);
        let exp_span = ctx.est_median_depth * (mu - 40.0).max(rlen_f) / (2.0 * rlen_f);
        let exp_tail = exp_span * tail_p;
        let min_del_pe = (exp_tail + 3.0 * exp_tail.sqrt().max(1.0))
            .ceil()
            .max((0.10 * ctx.est_median_depth).round())
            .max(3.0) as usize;
        pos_wide_del_pe >= min_del_pe
    } else {
        false
    };
    if left_frags.len() < min_side
        || right_frags.len() < min_side
        || left_hq.is_empty()
        || right_hq.is_empty()
        || pos_wide_del_reject
    {
        return None;
    }
    if ohp.r_brk - ohp.l_brk > 25 && left_alt_n > 0 && right_alt_n > 0 {
        let l_ext_f = left_ext_n as f64 / left_alt_n as f64;
        let r_ext_f = right_ext_n as f64 / right_alt_n as f64;
        if l_ext_f < 0.20
            && r_ext_f < 0.20
            && !call::in_repeat(ctx.fasta, ctx.contig_name, ohp.l_brk, ohp.r_brk)
        {
            return None;
        }
    }
    let mut sup = left_frags;
    sup.extend(right_frags);
    let min_brk_frac = (ctx.cfg.min_allele_fraction * 0.5).clamp(0.015, 0.125);
    if (sup.len() as f64) < min_brk_frac * (brk_n as f64) {
        return None;
    }
    let (call_alt, call_len, call_fam) =
        if let Some(lib) = ctx.mei_lib
            && let Some((fam, mut seq)) = mei::place_overhang_pair(&ohp.r_seq, &ohp.l_seq, lib)
        {
            if ohp.r_brk > ohp.l_brk && ohp.r_brk - ohp.l_brk <= 30 {
                let mut tsd = ctx.fasta.fetch(ctx.contig_name, ohp.l_brk, ohp.r_brk);
                tsd.extend_from_slice(&seq);
                seq = tsd;
            }
            let len = seq.len() as i64;
            ((!ctx.cfg.mei_symbolic).then_some(seq), len, Some(fam))
        } else {
            (None, 0, None)
        };
    let mut call = Call::new(ctx.tid, cand.start, cand.end, call_alt, call_len);
    call.kind = Kind::Ins;
    call.origin = CallOrigin::OhPair;
    call.assembled = true;
    call.joined = true;
    call.family = call_fam;
    call.span_confirm_pos = (ohp.needs_span_confirm && call.family.is_none()).then_some(oh_mid);
    call.split_reads = sup.len() as u32;
    call.frags = sup;
    call.ref_reads = if wide_pair {
        (ref_l_frags.len() + ref_r_frags.len()).div_ceil(2) as u32
    } else {
        ref_frags.len() as u32
    };
    // Evidence-of-Absence paired-end Bayes factor (`ln P(data | S=0) - ln P(data | S=min_len)`):
    // tests H0 (S=0) directly against H1 (S=min_len) on all `OhPair` insertions (including
    // MEI-upgraded calls, where genuine MEIs have unmapped/interchromosomal censored mates
    // pushing strongly toward S > 0) using fragment-deduplicated flanking-pair crossing survival
    // (capped at `f_reach <= mu + sig`) and a matched-distribution censored likelihood on facing
    // verified ALT fragments, both evaluated from the same empirical insert-size CDF.
    if mu > 0.0 && alt_sp_tr.len() + alt_cens_d.len() >= 4 {
        let min_s = ctx.cfg.min_len.max(50) as f64;
        let tr_w = (tr_hi - tr_lo).max(0) as f64;
        let tot_ad = call.frags.len() + call.ref_reads as usize;
        let af = if tot_ad > 0 {
            call.frags.len() as f64 / tot_ad as f64
        } else {
            0.5
        };
        let eff_af = af.clamp(0.03, 1.0);
        let cdf = &ctx.cfg.insert_cdf;
        let bin_h = (0.25 * sig).max(15.0);
        // Match `insert_cdf_le`'s Laplace tail smoothing (`0.5 / (n + 1)`) so a fragment crossing
        // past `cdf[n - 1]` under `S = min_s` cannot create a ~4.8-nat artificial floor cliff.
        let bin_floor = if cdf.len() >= 100 {
            0.5 / (cdf.len() as f64 + 1.0)
        } else {
            1e-6
        };
        let ll_clip = |s: f64| -> f64 {
            let mut tot = 0.0f64;
            for &t in &alt_sp_tr {
                let x = t + s;
                let p_hi = insert_cdf_le(cdf, x + bin_h, mu, sig);
                let p_lo = insert_cdf_le(cdf, x - bin_h, mu, sig);
                tot += (p_hi - p_lo).max(bin_floor).ln();
            }
            for &c_i in &alt_cens_d {
                let p = insert_cdf_le(cdf, c_i + s, mu, sig).max(bin_floor);
                tot += p.ln();
            }
            tot
        };
        let eoa_c = ll_clip(0.0) - ll_clip(min_s);
        let dist = InsertDist { cdf, mu, sig, rlen: rlen_f };
        let eoa_s = (surv_obs.len() >= 10)
            .then(|| ins_surv_eoa(&surv_obs, &dist, tr_w, eff_af, min_s));
        if eoa_s.is_some_and(|es| es > 0.0 && eoa_c > 0.0 && es + eoa_c > 2.5)
            || (eoa_c > 4.0 && eoa_s.unwrap_or(0.0) >= -0.5)
        {
            call.ins_no_contract = true;
        }
    }
    (call.gt, call.gq, call.qual) =
        call::genotype_for(call.frags.len() as u32, call.ref_reads, ctx.cfg.somatic);
    if ctx.cfg.normal_bam.is_some() {
        normal_models_out.push((
            (call.kind, call.start, call.end, call.svlen),
            NormalModel::OhPair {
                ohp: ohp.clone(),
                bg_haps,
            },
        ));
    }
    Some(call)
}

fn verify_junction(
    ctx: &VerifyCtx<'_>,
    cand: &CandidateEvent,
    normal_models_out: &mut Vec<(CallModelKey, NormalModel)>,
) -> Option<Call> {
    let alt = cand.alt.as_ref()?;
    let flank = 250i64;
    let (lref, rref, alt_hap, j_from, j_to, brk_l, brk_r) = if let Some((ds, de)) = cand.dup_span {
        let lref = ctx.fasta.fetch(ctx.contig_name, (ds - flank).max(0), ds + flank);
        let rref = ctx.fasta.fetch(ctx.contig_name, (de - flank).max(0), de + flank);
        let left_of_j = ctx.fasta.fetch(ctx.contig_name, (de - flank).max(0), de);
        let right_of_j = ctx.fasta.fetch(ctx.contig_name, ds, ds + flank);
        let micro = alt.len().saturating_sub((de - ds) as usize);
        let micro_seq = &alt[alt.len() - micro..];
        let mut ah = Vec::with_capacity(left_of_j.len() + micro_seq.len() + right_of_j.len());
        ah.extend_from_slice(&left_of_j);
        ah.extend_from_slice(micro_seq);
        ah.extend_from_slice(&right_of_j);
        (lref, rref, ah, left_of_j.len(), left_of_j.len() + micro_seq.len(), ds, de)
    } else {
        let lref = ctx.fasta.fetch(ctx.contig_name, (cand.start - flank).max(0), cand.start + flank);
        let rref = ctx.fasta.fetch(ctx.contig_name, (cand.end - flank).max(0), cand.end + flank);
        let lpart = ctx.fasta.fetch(ctx.contig_name, (cand.start - flank).max(0), cand.start);
        let rpart = ctx.fasta.fetch(ctx.contig_name, cand.end, cand.end + flank);
        let mut ah = Vec::with_capacity(lpart.len() + alt.len() + rpart.len());
        ah.extend_from_slice(&lpart);
        ah.extend_from_slice(alt);
        ah.extend_from_slice(&rpart);
        (lref, rref, ah, lpart.len(), lpart.len() + alt.len(), cand.start, cand.end)
    };
    if alt_hap.len() < 160 {
        return None;
    }
    let near_reads = ctx.reads.iter().filter(|r| {
        let r_end = r.pos + r.seq.len() as i64;
        (r_end >= brk_l - flank && r.pos <= brk_l + flank)
            || (r_end >= brk_r - flank && r.pos <= brk_r + flank)
    });
    let jref = JunctionRef { alt_hap: &alt_hap, lref: &lref, rref: &rref, j_from, j_to, flank };
    let jc = score_junction_reads(near_reads, &jref, ctx.costs);

    let mut call = if let Some((ds, de)) = cand.dup_span
        && de - ds >= 1_000
    {
        let mut c = Call::new(ctx.tid, ds.max(1), de, None, de - ds);
        c.kind = Kind::Dup;
        c.precise_bp = true;
        c
    } else {
        Call::new(ctx.tid, cand.start, cand.end, Some(alt.clone()), cand.svlen)
    };
    call.origin = if cand.dup_span.is_some() {
        CallOrigin::SplitDup
    } else {
        CallOrigin::Junction
    };
    call.sv_bwa_reads = jc.sv_bwa_frags.len() as u32;
    call.assembled = true;
    call.split_reads = jc.alt_frags.len() as u32;
    call.frags = jc.alt_frags;
    call.ref_reads = if (brk_r - brk_l).abs() > 0 {
        (jc.ref_left_frags.len() + jc.ref_right_frags.len()).div_ceil(2) as u32
    } else {
        jc.ref_frags.len() as u32
    };
    (call.gt, call.gq, call.qual) =
        call::genotype_for(call.frags.len() as u32, call.ref_reads, ctx.cfg.somatic);
    if ctx.cfg.normal_bam.is_some() {
        normal_models_out.push((
            (call.kind, call.start, call.end, call.svlen),
            NormalModel::Junction {
                alt_hap,
                lref,
                rref,
                j_from,
                j_to,
                brk_l,
                brk_r,
                is_del: cand.dup_span.is_none(),
            },
        ));
    }
    Some(call)
}

fn small_indel_bg_seqs(
    small_indels: &[SmallIndelObs],
    ref_hap: &[u8],
    win_lo: i64,
    min_s: i64,
    max_e: i64,
    max_bg: usize,
) -> Vec<Vec<u8>> {
    if small_indels.is_empty() || max_bg == 0 {
        return Vec::new();
    }
    let mut by_indel: FxHashMap<(i64, u16, &[u8]), FxHashSet<u64>> = FxHashMap::default();
    for obs in small_indels {
        if obs.pos >= min_s - 40 && obs.pos <= max_e + 40 {
            by_indel
                .entry((obs.pos, obs.del_len, obs.ins_seq.as_slice()))
                .or_default()
                .insert(obs.frag);
        }
    }
    let mut ranked: Vec<(usize, i64, u16, &[u8])> = by_indel
        .into_iter()
        .filter_map(|((pos, del_len, ins_seq), frags)| {
            (frags.len() >= 3).then_some((frags.len(), pos, del_len, ins_seq))
        })
        .collect();
    ranked.sort_unstable_by(|a, b| {
        b.0.cmp(&a.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
            .then_with(|| a.3.cmp(b.3))
    });
    let mut out = Vec::new();
    for &(_, pos, del_len, ins_seq) in ranked.iter().take(max_bg) {
        if pos <= win_lo + 20 {
            continue;
        }
        let rel = (pos - win_lo) as usize;
        let del = del_len as usize;
        if rel + del + 20 > ref_hap.len() {
            continue;
        }
        let mut h = Vec::with_capacity(ref_hap.len() - del + ins_seq.len());
        h.extend_from_slice(&ref_hap[..rel]);
        h.extend_from_slice(ins_seq);
        h.extend_from_slice(&ref_hap[rel + del..]);
        out.push(h);
    }
    out
}

fn add_small_indel_backgrounds(
    small_indels: &[SmallIndelObs],
    ref_hap: &[u8],
    win_lo: i64,
    min_s: i64,
    max_e: i64,
    haps: &mut Vec<Vec<u8>>,
    hap_evs: &mut Vec<Vec<HapEvent>>,
) {
    for h in small_indel_bg_seqs(small_indels, ref_hap, win_lo, min_s, max_e, 3) {
        if !haps.contains(&h) && haps.len() < 11 {
            haps.push(h);
            hap_evs.push(Vec::new());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_indel_backgrounds_require_three_distinct_frags_and_splice_exactly() {
        let mut ref_hap = Vec::with_capacity(300);
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        for _ in 0..300 {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1);
            ref_hap.push(b"ACGT"[(x >> 62) as usize]);
        }
        let win_lo = 1000i64;
        let obs = vec![
            // 3 distinct frags for a 12 bp deletion at pos 1150 -> accepted.
            SmallIndelObs { pos: 1150, del_len: 12, ins_seq: Vec::new(), frag: 1 },
            SmallIndelObs { pos: 1150, del_len: 12, ins_seq: Vec::new(), frag: 2 },
            SmallIndelObs { pos: 1150, del_len: 12, ins_seq: Vec::new(), frag: 3 },
            // 3 reads but only 2 distinct frags for a 6 bp insertion -> rejected.
            SmallIndelObs { pos: 1160, del_len: 0, ins_seq: b"GATTAC".to_vec(), frag: 10 },
            SmallIndelObs { pos: 1160, del_len: 0, ins_seq: b"GATTAC".to_vec(), frag: 10 },
            SmallIndelObs { pos: 1160, del_len: 0, ins_seq: b"GATTAC".to_vec(), frag: 11 },
            // 3 distinct frags for an 8 bp insertion at pos 1140 -> accepted.
            SmallIndelObs { pos: 1140, del_len: 0, ins_seq: b"CGTACGTA".to_vec(), frag: 20 },
            SmallIndelObs { pos: 1140, del_len: 0, ins_seq: b"CGTACGTA".to_vec(), frag: 21 },
            SmallIndelObs { pos: 1140, del_len: 0, ins_seq: b"CGTACGTA".to_vec(), frag: 22 },
        ];
        let mut haps = vec![ref_hap.clone()];
        let mut hap_evs = vec![Vec::new()];
        add_small_indel_backgrounds(&obs, &ref_hap, win_lo, 1130, 1200, &mut haps, &mut hap_evs);
        assert_eq!(haps.len(), 3, "expected ref + 2 consensus small-indel backgrounds");
        assert!(hap_evs.iter().all(|e| e.is_empty()));

        let mut expected_ins = Vec::new();
        expected_ins.extend_from_slice(&ref_hap[..140]);
        expected_ins.extend_from_slice(b"CGTACGTA");
        expected_ins.extend_from_slice(&ref_hap[140..]);
        let mut expected_del = Vec::new();
        expected_del.extend_from_slice(&ref_hap[..150]);
        expected_del.extend_from_slice(&ref_hap[162..]);
        assert!(haps.contains(&expected_ins));
        assert!(haps.contains(&expected_del));

        // Verify ungapped_place places a read spanning the 12 bp deletion with 0 mismatches on the
        // small-indel background vs many mismatches on ref_hap.
        let read = expected_del[80..230].to_vec();
        let qual = vec![30u8; read.len()];
        let costs = crate::seq::mismatch_costs();
        let (m_ref, _, _) = ungapped_place(&read, &qual, &ref_hap, &place_seed_index(&ref_hap), &costs);
        let (m_bg, _, _) =
            ungapped_place(&read, &qual, &expected_del, &place_seed_index(&expected_del), &costs);
        assert_eq!(m_bg, 0);
        assert!(
            m_ref >= MAX_MISMATCHES,
            "expected ungapped placement on ref_hap to saturate MAX_MISMATCHES ({MAX_MISMATCHES}), got {m_ref}"
        );
    }

    #[test]
    fn norm_cdf_matches_standard_quantiles() {
        assert!((norm_cdf(0.0) - 0.5).abs() < 1e-6);
        assert!((norm_cdf(1.959_964) - 0.975).abs() < 1e-5);
        assert!((norm_cdf(-1.959_964) - 0.025).abs() < 1e-5);
        assert!((norm_cdf(3.0) - 0.998_650_1).abs() < 1e-5);
        assert!((norm_cdf(-3.0) - 0.001_349_9).abs() < 1e-5);
    }

    #[test]
    fn del_alt_phys_len_routes_all_four_split_geometries_correctly() {
        let mk = |pos: i64, ref_end: i64, flags: u16, tlen: i32, mate_pos: i64, soft_clips: [u16; 2]| AsmRead {
            seq: vec![b'A'; 150],
            qual: vec![30; 150],
            frag: 1,
            pos,
            ref_end,
            mapq: 60,
            eff_mapq: 60,
            flags,
            bwa_clean_nm: 255,
            has_sv_clip: true,
            has_cigar_del: false,
            tlen,
            mate_pos,
            mate_same_chr: true,
            soft_clips,
        };
        // Real 400 bp deletion at [10_000, 10_400), true physical fragment length = 520 bp.
        let (ds, de, dl) = (10_000, 10_400, 400);
        // 1. Forward read left of DEL, mate right of DEL (TLEN = 520 + 400 = 920) -> 920 - 400 = 520.
        let fwd_across = mk(9_900, 10_000, scan::PAIRED | scan::MATE_REVERSE, 920, 10_670, [0, 0]);
        assert_eq!(del_alt_phys_len(&fwd_across, ds, de, dl, 150.0, 520.0, 100.0), Some(520));
        // 2. Reverse read left of DEL, right-clipped at del_start (clip=50), mate upstream (TLEN = -470):
        //    must NOT subtract del_len! Physical length = 470 + 50 = 520. The 70 bp clip on the
        //    outer (left) end must not be used.
        let rev_same_left = mk(9_900, 10_000, scan::PAIRED | scan::REVERSE, -470, 9_530, [70, 50]);
        assert_eq!(del_alt_phys_len(&rev_same_left, ds, de, dl, 150.0, 520.0, 100.0), Some(520));
        // 3. Reverse read right of DEL, mate left of DEL (TLEN = -920) -> 920 - 400 = 520.
        let rev_across = mk(10_400, 10_500, scan::PAIRED | scan::REVERSE, -920, 9_580, [0, 0]);
        assert_eq!(del_alt_phys_len(&rev_across, ds, de, dl, 150.0, 520.0, 100.0), Some(520));
        // 4. Forward read right of DEL, left-clipped at del_end (clip=50), mate downstream (TLEN = +470):
        //    must NOT subtract del_len! Physical length = 470 + 50 = 520. The 70 bp clip on the
        //    outer (right) end must not be used.
        let fwd_same_right = mk(10_400, 10_500, scan::PAIRED | scan::MATE_REVERSE, 470, 10_720, [50, 70]);
        assert_eq!(del_alt_phys_len(&fwd_same_right, ds, de, dl, 150.0, 520.0, 100.0), Some(520));
    }

    #[test]
    fn ins_surv_eoa_paired_end_simulation_deduplicates_and_uses_empirical_cdf() {
        // Simulate full paired-end fragments (both fwd and rev AsmReads) from a right-skewed
        // log-normal-like empirical fragment distribution around a repeat [10_000, 10_040),
        // exercising `collect_ins_surv_obs` + `ins_surv_eoa` end-to-end.
        let (tr_lo, tr_hi, rlen) = (10_000i64, 10_040i64, 150i64);
        let tr_w = (tr_hi - tr_lo) as f64;
        // Generate 2,000 right-skewed empirical fragment lengths (shifted Erlang-4).
        fn next_u01(rng: &mut u64) -> f64 {
            *rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((*rng >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
        }
        fn sample_frag_len(rng: &mut u64) -> i32 {
            let mut s = 0.0;
            for _ in 0..4 {
                s -= next_u01(rng).clamp(1e-9, 1.0 - 1e-9).ln();
            }
            (220.0 + 75.0 * s).round().clamp(160.0, 1800.0) as i32
        }
        let mut rng = 0x1234_5678_9abc_def0u64;
        let mut cdf: Vec<i32> = (0..2_000).map(|_| sample_frag_len(&mut rng)).collect();
        cdf.sort_unstable();
        let mu = f64::from(cdf[cdf.len() / 2]);
        let mut devs: Vec<f64> = cdf.iter().map(|&v| (f64::from(v) - mu).abs()).collect();
        devs.sort_by(f64::total_cmp);
        let sig = 1.4826 * devs[devs.len() / 2];

        let mut sim_reads = |true_s: i64, af: f64| -> Vec<AsmRead> {
            let mut reads = Vec::new();
            // Uniformly tile fragment start positions across [tr_lo - 900, tr_hi + 200).
            for (frag, start) in (1u64..).zip((tr_lo - 900..tr_hi + 200).step_by(2)) {
                let fl = i64::from(sample_frag_len(&mut rng));
                let is_alt = next_u01(&mut rng) < af;
                let s = if is_alt { true_s } else { 0 };
                // Map haplotype coordinates `[start, start + rlen)` and `[start + fl - rlen, start + fl)`
                // back to reference coordinates around an insertion of length `s` at `tr_lo`.
                let map_to_ref = |hap_pos: i64| -> Option<i64> {
                    if hap_pos < tr_lo {
                        Some(hap_pos)
                    } else if hap_pos >= tr_lo + s {
                        Some(hap_pos - s)
                    } else {
                        None // falls inside inserted sequence -> unmapped
                    }
                };
                let ref_r1_start = map_to_ref(start);
                let ref_r2_start = map_to_ref(start + fl - rlen);
                if let Some(lp) = ref_r1_start
                    && lp + rlen <= tr_lo
                {
                    let (mflags, mpos, tl) = match ref_r2_start {
                        Some(mp) => (
                            scan::PAIRED | scan::MATE_REVERSE,
                            mp,
                            (mp + rlen - lp) as i32,
                        ),
                        None => (scan::PAIRED | scan::MATE_UNMAPPED, -1, 0),
                    };
                    reads.push(AsmRead {
                        seq: vec![b'A'; rlen as usize],
                        qual: vec![30; rlen as usize],
                        frag,
                        pos: lp,
                        ref_end: lp + rlen,
                        mapq: 60,
                        eff_mapq: 60,
                        flags: mflags,
                        bwa_clean_nm: 0,
                        has_sv_clip: false,
                        has_cigar_del: false,
                        tlen: tl,
                        mate_pos: mpos,
                        mate_same_chr: ref_r2_start.is_some(),
                        soft_clips: [0, 0],
                    });
                }
                if let Some(mp) = ref_r2_start
                    && mp >= tr_hi
                {
                    let (mflags, lpos, tl) = match ref_r1_start {
                        Some(lp) => (scan::PAIRED | scan::REVERSE, lp, -((mp + rlen - lp) as i32)),
                        None => (scan::PAIRED | scan::REVERSE | scan::MATE_UNMAPPED, -1, 0),
                    };
                    reads.push(AsmRead {
                        seq: vec![b'A'; rlen as usize],
                        qual: vec![30; rlen as usize],
                        frag,
                        pos: mp,
                        ref_end: mp + rlen,
                        mapq: 60,
                        eff_mapq: 60,
                        flags: mflags,
                        bwa_clean_nm: 0,
                        has_sv_clip: false,
                        has_cigar_del: false,
                        tlen: tl,
                        mate_pos: lpos,
                        mate_same_chr: ref_r1_start.is_some(),
                        soft_clips: [0, 0],
                    });
                }
            }
            reads
        };

        let r_null = sim_reads(0, 0.5);
        let obs_null = collect_ins_surv_obs(&r_null, tr_lo, tr_hi, rlen, mu, sig);
        let r_ins50 = sim_reads(50, 0.5);
        let obs_ins50 = collect_ins_surv_obs(&r_ins50, tr_lo, tr_hi, rlen, mu, sig);
        let r_ins150 = sim_reads(150, 0.5);
        let obs_ins150 = collect_ins_surv_obs(&r_ins150, tr_lo, tr_hi, rlen, mu, sig);

        assert!(obs_null.len() >= 50);
        // Verify x cap: every observation satisfies `x + rlen - 20 <= mu + sig`.
        assert!(obs_null.iter().all(|&(x, _)| x + (rlen as f64) - 20.0 <= mu + sig + 1e-6));
        let dist = InsertDist { cdf: &cdf, mu, sig, rlen: rlen as f64 };
        assert!(ins_surv_eoa(&obs_null, &dist, tr_w, 0.5, 50.0) > 0.5);
        assert!(ins_surv_eoa(&obs_ins50, &dist, tr_w, 0.5, 50.0) < -0.5);
        assert!(ins_surv_eoa(&obs_ins150, &dist, tr_w, 0.5, 50.0) < -3.0);
    }
}
