//! Large tandem duplication (`DUP`), inversion (`INV`), and interchromosomal breakend (`BND`)
//! detection from reciprocally MAPQ-verified discordant pairs, `SA` split alignments, and
//! tight directional soft-clip piles, plus matched-normal somatic verification.

use std::path::Path;

use rustc_hash::{FxHashMap, FxHashSet};

use crate::aln::{self, AlnReader};
use crate::call::{self, BndInfo, Call, CallOrigin, CallParams, Kind};
use crate::fasta::Fasta;
use crate::scan::{self, ContigEvidence, Span, BIN};
use crate::seq;

/// Maximum genomic span for intrachromosomal DEL/DUP/INV discordant pairs.
pub const MAX_INTRA_SPAN: i64 = 10_000_000;

/// Minimum mate separation for outward-facing `RF` pairs (avoids short-insert read-through).
pub const MIN_RF_SEP: i64 = 300;

#[derive(Clone, Copy, Debug)]
pub struct InterRead {
    pub tid: u32,
    pub pos: i64,
    pub ref_end: i64,
    pub is_rev: bool,
    pub mate_tid: u32,
    pub mate_pos: i64,
    pub mate_rev: bool,
    pub frag: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct SaSplit {
    pub tid1: u32,
    pub bp1: i64,
    pub left1: bool,
    pub tid2: u32,
    pub bp2: i64,
    pub left2: bool,
    pub frag: u64,
}

/// Compact per-contig rearrangement summary retained across contigs for cross-contig `BND`
/// calling after freeing full `ContigEvidence`.
pub struct ContigBndData {
    pub tid: usize,
    pub median_depth: f64,
    pub downsample_keep: Option<u64>,
    pub inter_reads: Vec<InterRead>,
    pub inter_sa: Vec<SaSplit>,
}

/// Parse an ASCII CIGAR string (e.g. from `SA:Z`) into `(op, len)` pairs.
fn parse_cigar_str(s: &str) -> Vec<(u8, u32)> {
    let mut ops = Vec::new();
    let mut num = 0u32;
    for b in s.bytes() {
        if b.is_ascii_digit() {
            num = num.saturating_mul(10).saturating_add(u32::from(b - b'0'));
        } else {
            if num > 0 {
                ops.push((b, num));
                num = 0;
            }
        }
    }
    ops
}

type SegGeom = (i64, i64, (i64, bool), (i64, bool));

/// Map a CIGAR + strand into template-orientation query span `[q_start, q_end)` and
/// genomic breakpoint endpoints `(left_q_end_bp, left_q_end_left_side)` and
/// `(right_q_end_bp, right_q_end_left_side)`.
fn segment_geom(pos: i64, ops: &[(u8, u32)], is_rev: bool) -> Option<SegGeom> {
    let mut lead_clip = 0i64;
    let mut trail_clip = 0i64;
    let mut q_aligned = 0i64;
    let mut ref_len = 0i64;
    let mut seen_aln = false;
    for &(op, len) in ops {
        let l = i64::from(len);
        match op {
            b'S' | b'H' => {
                if !seen_aln {
                    lead_clip += l;
                } else {
                    trail_clip += l;
                }
            }
            b'M' | b'=' | b'X' => {
                seen_aln = true;
                q_aligned += l;
                ref_len += l;
            }
            b'I' => {
                seen_aln = true;
                q_aligned += l;
            }
            b'D' | b'N' => {
                seen_aln = true;
                ref_len += l;
            }
            _ => {}
        }
    }
    if q_aligned < 25 || ref_len < 20 {
        return None;
    }
    let ref_end = pos + ref_len;
    if !is_rev {
        let qs = lead_clip;
        let qe = qs + q_aligned;
        // Left read end -> genomic `pos` (keeps right side, left_side = false)
        // Right read end -> genomic `ref_end` (keeps left side, left_side = true)
        Some((qs, qe, (pos, false), (ref_end, true)))
    } else {
        let qs = trail_clip;
        let qe = qs + q_aligned;
        // Left read end -> genomic `ref_end` (keeps left side, left_side = true)
        // Right read end -> genomic `pos` (keeps right side, left_side = false)
        Some((qs, qe, (ref_end, true), (pos, false)))
    }
}

/// Extract canonicalized `SA:Z` split-read junctions from a primary alignment (`mapq >= 20`).
pub fn parse_sa_splits(
    tid: u32,
    pos: i64,
    ops: &[(u8, u32)],
    is_rev: bool,
    sa_str: &str,
    contig_ids: &FxHashMap<String, u32>,
    frag: u64,
) -> Vec<SaSplit> {
    let Some((p_qs, p_qe, p_l, p_r)) = segment_geom(pos, ops, is_rev) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for entry in sa_str.split(';') {
        if entry.is_empty() {
            continue;
        }
        let mut fields = entry.split(',');
        let (Some(rname), Some(pos_s), Some(strand_s), Some(cigar_s), Some(mq_s)) = (
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
        ) else {
            continue;
        };
        let Ok(sa_mq) = mq_s.parse::<u8>() else { continue };
        if sa_mq < 20 {
            continue;
        }
        let Some(&sa_tid) = contig_ids.get(rname) else {
            continue;
        };
        let Ok(sa_pos1) = pos_s.parse::<i64>() else { continue };
        let sa_pos = sa_pos1 - 1;
        let sa_rev = strand_s == "-";
        let sa_ops = parse_cigar_str(cigar_s);
        let Some((s_qs, s_qe, s_l, s_r)) = segment_geom(sa_pos, &sa_ops, sa_rev) else {
            continue;
        };
        // Determine which segment precedes the other on the read (adjacent in query coords).
        let junc = if p_qs < s_qs && (s_qs - p_qe).abs() <= 40 {
            Some((tid, p_r.0, p_r.1, sa_tid, s_l.0, s_l.1))
        } else if s_qs < p_qs && (p_qs - s_qe).abs() <= 40 {
            Some((sa_tid, s_r.0, s_r.1, tid, p_l.0, p_l.1))
        } else {
            None
        };
        let Some((t1, b1, l1, t2, b2, l2)) = junc else {
            continue;
        };
        // Skip trivial near-collinear splits (< 150 bp) on the same strand.
        if t1 == t2 && l1 != l2 && (b2 - b1).abs() < 150 {
            continue;
        }
        if t1 == t2 && (b2 - b1).abs() > MAX_INTRA_SPAN {
            continue;
        }
        let (tid1, bp1, left1, tid2, bp2, left2) = if (t1, b1) <= (t2, b2) {
            (t1, b1, l1, t2, b2, l2)
        } else {
            (t2, b2, l2, t1, b1, l1)
        };
        out.push(SaSplit { tid1, bp1, left1, tid2, bp2, left2, frag });
    }
    out
}

/// Find the strongest tight soft-clip pile matching `want_right` within `[lo, hi]`, returning
/// `(n_frags, bp, frags)` when `n_frags >= min_clips`.
fn best_clip_pile(
    clip_sites: &[(i64, bool, u64)],
    lo: i64,
    hi: i64,
    want_right: bool,
    prefer_pos: i64,
    min_clips: usize,
) -> Option<(usize, i64, Vec<u64>)> {
    if clip_sites.is_empty() || hi < lo {
        return None;
    }
    let idx0 = clip_sites.partition_point(|c| c.0 < lo);
    let mut pts: Vec<(i64, u64)> = Vec::new();
    for &(cp, is_right, frag) in &clip_sites[idx0..] {
        if cp > hi {
            break;
        }
        if is_right == want_right {
            pts.push((cp, frag));
        }
    }
    if pts.len() < min_clips {
        return None;
    }
    let mut best: Option<(usize, i64, Vec<u64>)> = None;
    let mut seen_pos = i64::MIN;
    for &(p, _) in &pts {
        if p == seen_pos {
            continue;
        }
        seen_pos = p;
        let mut frags: FxHashSet<u64> = FxHashSet::default();
        for &(q, f) in &pts {
            if (q - p).abs() <= 3 {
                frags.insert(f);
            }
        }
        let n = frags.len();
        if n < min_clips {
            continue;
        }
        let better = match &best {
            None => true,
            Some((bn, bp, _)) => n > *bn || (n == *bn && (p - prefer_pos).abs() < (*bp - prefer_pos).abs()),
        };
        if better {
            best = Some((n, p, frags.into_iter().collect()));
        }
    }
    best
}

fn has_n_gap(fasta: &Fasta, chrom: &str, pos: i64) -> bool {
    let seq = fasta.fetch(chrom, (pos - 200).max(0), pos + 200);
    if seq.is_empty() {
        return true;
    }
    let mid = seq.len() / 2;
    if seq[mid] == b'N' {
        return true;
    }
    seq.iter().filter(|&&b| b == b'N').count() >= 10
}

fn mappable_depths_ok(mq20: f64, low: f64, med: f64, somatic: bool) -> bool {
    let max_tot = if somatic { 20.0 * med } else { 2.8 * med };
    let max_low_frac = if somatic && mq20 + low > 2.8 * med { 0.35 } else { 0.50 };
    mq20 >= 0.30 * med && (mq20 + low) <= max_tot && low <= max_low_frac * mq20
}

fn breakend_mappable_ok(ev_depth: &[u32], low_mq_depth: &[u32], pos: i64, med: f64, somatic: bool) -> bool {
    if med < 4.0 {
        return false;
    }
    let mq20 = seq::mean_depth(ev_depth, pos - 150, pos + 150);
    let low = seq::mean_depth(low_mq_depth, pos - 150, pos + 150);
    mappable_depths_ok(mq20, low, med, somatic)
}

fn breakend_mappable_map_ok(bins: &FxHashMap<usize, (u32, u32)>, pos: i64, med: f64, somatic: bool) -> bool {
    if med < 4.0 {
        return false;
    }
    let lo = ((pos - 150).max(0) / BIN) as usize;
    let hi = (((pos + 150).max(0)) / BIN) as usize + 1;
    let mut mq20_sum = 0u64;
    let mut low_sum = 0u64;
    for b in lo..hi {
        if let Some(&(m, l)) = bins.get(&b) {
            mq20_sum += u64::from(m);
            low_sum += u64::from(l);
        }
    }
    let denom = ((hi - lo) as f64) * (BIN as f64);
    mappable_depths_ok(mq20_sum as f64 / denom, low_sum as f64 / denom, med, somatic)
}

/// Per-contig cache populated in a single batched pass over merged surviving BND windows.
#[derive(Default)]
struct BndWindowCache {
    depth_bins: FxHashMap<usize, (u32, u32)>,
    clips: Vec<(i64, bool, u64)>,
    spans: Vec<Span>,
}

/// Fetch BIN-aligned depth, directional soft clips, and spanning reads across all surviving
/// BND windows on one contig in a single `query_each` pass per merged window.
fn fetch_bnd_contig_windows(
    reader: &mut AlnReader,
    header: &noodles_sam::Header,
    chrom: &str,
    contig_len: i64,
    downsample_keep: Option<u64>,
    windows: &mut [(i64, i64)],
) -> std::io::Result<BndWindowCache> {
    if windows.is_empty() || contig_len <= 0 {
        return Ok(BndWindowCache::default());
    }
    // Snap each window to BIN boundaries and clamp to `[0, contig_len]`.
    let mut snapped: Vec<(i64, i64)> = windows
        .iter()
        .filter_map(|&(lo, hi)| {
            let blo = (lo.max(0) / BIN) * BIN;
            let bhi = ((hi.max(0) / BIN) + 1) * BIN;
            let w_lo = blo.clamp(0, contig_len);
            let w_hi = bhi.clamp(0, contig_len);
            (w_hi > w_lo).then_some((w_lo, w_hi))
        })
        .collect();
    if snapped.is_empty() {
        return Ok(BndWindowCache::default());
    }
    snapped.sort_unstable();
    let mut merged: Vec<(i64, i64)> = Vec::new();
    for (w_lo, w_hi) in snapped {
        if let Some(last) = merged.last_mut()
            && w_lo <= last.1 + 4_000
        {
            last.1 = last.1.max(w_hi);
        } else {
            merged.push((w_lo, w_hi));
        }
    }

    let mut cache = BndWindowCache::default();
    let mut prev_hi = i64::MIN;
    for (w_lo, w_hi) in merged {
        let q_lo = w_lo + 1;
        let q_hi = (w_hi + 1).min(contig_len).max(q_lo);
        let region: noodles_core::Region = format!("{chrom}:{q_lo}-{q_hi}")
            .parse()
            .map_err(|e| std::io::Error::other(format!("{e:?}")))?;
        reader.query_each(header, &region, |rec| {
            let flags = u16::from(rec.flags()?);
            if flags
                & (scan::UNMAPPED
                    | scan::SECONDARY
                    | scan::SUPPLEMENTARY
                    | scan::DUPLICATE
                    | scan::QC_FAIL)
                != 0
            {
                return Ok(());
            }
            let Some(start) = rec.alignment_start().transpose()? else {
                return Ok(());
            };
            let mut cached_frag: Option<u64> = None;
            if downsample_keep.is_some() {
                let frag = rec.name().map_or_else(
                    || scan::frag_id(&[]),
                    |n| scan::frag_id(AsRef::<[u8]>::as_ref(n)),
                );
                if !crate::early::keep_downsampled_frag(frag, downsample_keep) {
                    return Ok(());
                }
                cached_frag = Some(frag);
            }
            let pos = usize::from(start) as i64 - 1;
            let mapq = rec.mapping_quality().transpose()?.map_or(255, u8::from);
            let ops = aln::cigar_ops(rec)?;

            let mut r = pos;
            let mut non_h_count = 0usize;
            let mut first_non_h: Option<(u8, u32)> = None;
            let mut last_non_h: Option<(u8, u32)> = None;
            for &(op, len) in &ops {
                match op {
                    b'M' | b'=' | b'X' => {
                        let s = r.max(w_lo);
                        let e = (r + i64::from(len)).min(w_hi);
                        let mut p = s;
                        while p < e {
                            let b = (p / BIN) as usize;
                            let next = ((b as i64 + 1) * BIN).min(e);
                            let entry = cache.depth_bins.entry(b).or_default();
                            if mapq >= 20 {
                                entry.0 = entry.0.saturating_add((next - p) as u32);
                            } else {
                                entry.1 = entry.1.saturating_add((next - p) as u32);
                            }
                            p = next;
                        }
                        r += i64::from(len);
                    }
                    b'D' | b'N' => {
                        r += i64::from(len);
                    }
                    _ => {}
                }
                if op != b'H' {
                    if first_non_h.is_none() {
                        first_non_h = Some((op, len));
                    }
                    last_non_h = Some((op, len));
                    non_h_count += 1;
                }
            }
            let ref_end = r;
            if mapq < 20 {
                return Ok(());
            }
            let frag = cached_frag.unwrap_or_else(|| {
                rec.name().map_or_else(
                    || scan::frag_id(&[]),
                    |n| scan::frag_id(AsRef::<[u8]>::as_ref(n)),
                )
            });
            if pos >= prev_hi && pos <= w_hi && ref_end >= w_lo {
                cache.spans.push(Span { start: pos, end: ref_end, frag });
            }
            let l_clip_len = match first_non_h {
                Some((b'S', l)) => l,
                _ => 0,
            };
            let r_clip_len = if non_h_count > 1 {
                match last_non_h {
                    Some((b'S', l)) => l,
                    _ => 0,
                }
            } else {
                0
            };
            if l_clip_len >= 12 || r_clip_len >= 12 {
                let seq_len = rec.sequence().len();
                if l_clip_len >= 12 && seq_len >= l_clip_len as usize && pos >= w_lo && pos <= w_hi
                {
                    cache.clips.push((pos, false, frag));
                }
                if r_clip_len >= 12
                    && seq_len >= r_clip_len as usize
                    && ref_end >= w_lo
                    && ref_end <= w_hi
                {
                    cache.clips.push((ref_end, true, frag));
                }
            }
            Ok(())
        })?;
        prev_hi = w_hi;
    }
    cache.clips.sort_unstable_by_key(|c| c.0);
    cache.spans.sort_unstable_by_key(|s| (s.start, s.end));
    Ok(cache)
}

/// A cluster of discordant pairs and/or `SA` split reads with a single orientation `(left1, left2)`.
#[derive(Clone)]
struct JuncCluster {
    bp1: i64,
    bp2: i64,
    p1_min: i64,
    p1_max: i64,
    p2_min: i64,
    p2_max: i64,
    left1: bool,
    left2: bool,
    pe_frags: FxHashSet<u64>,
    sa_frags: FxHashSet<u64>,
    sa_coords: FxHashMap<(i64, i64), usize>,
}

impl JuncCluster {
    fn from_pe(p1: i64, p2: i64, left1: bool, left2: bool, frag: u64) -> Self {
        let mut pe_frags = FxHashSet::default();
        pe_frags.insert(frag);
        Self {
            bp1: p1,
            bp2: p2,
            p1_min: p1,
            p1_max: p1,
            p2_min: p2,
            p2_max: p2,
            left1,
            left2,
            pe_frags,
            sa_frags: FxHashSet::default(),
            sa_coords: FxHashMap::default(),
        }
    }

    fn from_sa(bp1: i64, bp2: i64, left1: bool, left2: bool, frag: u64) -> Self {
        let mut sa_frags = FxHashSet::default();
        sa_frags.insert(frag);
        let mut sa_coords = FxHashMap::default();
        sa_coords.insert((bp1, bp2), 1);
        Self {
            bp1,
            bp2,
            p1_min: bp1,
            p1_max: bp1,
            p2_min: bp2,
            p2_max: bp2,
            left1,
            left2,
            pe_frags: FxHashSet::default(),
            sa_frags,
            sa_coords,
        }
    }

    fn add_pe(&mut self, p1: i64, p2: i64, frag: u64) {
        self.p1_min = self.p1_min.min(p1);
        self.p1_max = self.p1_max.max(p1);
        self.p2_min = self.p2_min.min(p2);
        self.p2_max = self.p2_max.max(p2);
        self.bp1 = if self.left1 { self.p1_max } else { self.p1_min };
        self.bp2 = if self.left2 { self.p2_max } else { self.p2_min };
        self.pe_frags.insert(frag);
    }

    fn add_sa(&mut self, bp1: i64, bp2: i64, frag: u64) {
        self.sa_frags.insert(frag);
        *self.sa_coords.entry((bp1, bp2)).or_default() += 1;
        if let Some((&(b1, b2), _)) = self.sa_coords.iter().max_by_key(|&(_, &n)| n) {
            self.bp1 = b1;
            self.bp2 = b2;
        }
    }

    fn total_frags(&self) -> FxHashSet<u64> {
        let mut f = self.pe_frags.clone();
        f.extend(&self.sa_frags);
        f
    }
}

fn cluster_oriented_pairs(
    mut pairs: Vec<(i64, i64, u64)>,
    sa_splits: &[SaSplit],
    left1: bool,
    left2: bool,
    reach: i64,
) -> Vec<JuncCluster> {
    pairs.sort_unstable_by_key(|&(p1, p2, _)| (p1, p2));
    let mut clusters: Vec<JuncCluster> = Vec::new();
    for (p1, p2, frag) in pairs {
        let found = clusters.iter_mut().rev().take(24).find(|c| {
            p1 - c.p1_max <= reach
                && p1 - c.p1_min <= 2 * reach
                && (p2 - c.p2_min).abs() <= 2 * reach
                && (p2 - c.p2_max).abs() <= 2 * reach
                && p2 >= c.p2_min - reach
                && p2 <= c.p2_max + reach
        });
        match found {
            Some(c) => c.add_pe(p1, p2, frag),
            None => clusters.push(JuncCluster::from_pe(p1, p2, left1, left2, frag)),
        }
    }
    // Attach matching SA splits or form new SA-seeded clusters (handles small 100-500 bp INVs/DUPs).
    for s in sa_splits {
        if s.left1 != left1 || s.left2 != left2 {
            continue;
        }
        let fit1 = |c: &JuncCluster| {
            if left1 {
                s.bp1 >= c.p1_max - 30 && s.bp1 <= c.p1_max + reach
            } else {
                s.bp1 <= c.p1_min + 30 && s.bp1 >= c.p1_min - reach
            }
        };
        let fit2 = |c: &JuncCluster| {
            if left2 {
                s.bp2 >= c.p2_max - 30 && s.bp2 <= c.p2_max + reach
            } else {
                s.bp2 <= c.p2_min + 30 && s.bp2 >= c.p2_min - reach
            }
        };
        let found = clusters.iter_mut().find(|c| {
            if !c.sa_coords.is_empty() {
                (s.bp1 - c.bp1).abs() <= 30 && (s.bp2 - c.bp2).abs() <= 30
            } else {
                fit1(c) && fit2(c)
            }
        });
        match found {
            Some(c) => c.add_sa(s.bp1, s.bp2, s.frag),
            None => clusters.push(JuncCluster::from_sa(s.bp1, s.bp2, left1, left2, s.frag)),
        }
    }
    clusters
}

fn refine_cluster_bps(
    c: &JuncCluster,
    clip_sites: &[(i64, bool, u64)],
    reach: i64,
) -> (i64, i64, bool, u32) {
    if let Some((&(b1, b2), _)) = c.sa_coords.iter().max_by_key(|&(_, &n)| n) {
        return (b1, b2, true, c.sa_frags.len() as u32);
    }
    let edge1 = if c.left1 { c.p1_max } else { c.p1_min };
    let edge2 = if c.left2 { c.p2_max } else { c.p2_min };
    let (lo1, hi1) = if c.left1 {
        (edge1 - 25, edge1 + reach)
    } else {
        (edge1 - reach, edge1 + 25)
    };
    let (lo2, hi2) = if c.left2 {
        (edge2 - 25, edge2 + reach)
    } else {
        (edge2 - reach, edge2 + 25)
    };
    let pile1 = best_clip_pile(clip_sites, lo1, hi1, c.left1, edge1, 2);
    let pile2 = best_clip_pile(clip_sites, lo2, hi2, c.left2, edge2, 2);
    // When there is no SA split linking bp1 <-> bp2, refine breakend coordinates from local
    // soft-clip piles without inflating fragment support / SR or marking the call PRECISE.
    let bp1 = pile1.as_ref().map_or(edge1, |(_, p, _)| *p);
    let bp2 = pile2.as_ref().map_or(edge2, |(_, p, _)| *p);
    (bp1, bp2, false, 0)
}

/// Detect intrachromosomal inversions (`INV`) and large tandem duplications (`DUP`) on one contig.
#[allow(clippy::too_many_arguments)]
pub fn call_intra(
    tid: usize,
    chrom: &str,
    fasta: &Fasta,
    ev: &ContigEvidence,
    low_mq_depth: &[u32],
    clip_sites: &[(i64, bool, u64)],
    rf_pairs: Vec<(i64, i64, u64)>,
    ff_pairs: Vec<(i64, i64, u64)>,
    rr_pairs: Vec<(i64, i64, u64)>,
    local_sa: &[SaSplit],
    existing: &[Call],
    p: &CallParams,
) -> Vec<Call> {
    let med = ev.median_depth();
    if med < 4.0 {
        return Vec::new();
    }
    let reach = (p.insert_median + 4.0 * p.insert_sigma).max(400.0) as i64;
    let eff_min_sup = call::min_support_for(med, p);
    let min_sr_sup = if p.somatic { p.min_support.max(4) } else { eff_min_sup.max(4) };
    let min_pe_only = if p.somatic { p.min_support.max(5) } else { eff_min_sup.max(5) };

    let mut out: Vec<Call> = Vec::new();

    // 1. Large tandem duplications (`DUP`, orientation: left1=false at start, left2=true at end).
    let dup_clusters = cluster_oriented_pairs(rf_pairs, local_sa, false, true, reach);
    for c in dup_clusters {
        let (bp1, bp2, precise, sr) = refine_cluster_bps(&c, clip_sites, reach);
        let svlen = bp2 - bp1;
        if !(500..=MAX_INTRA_SPAN).contains(&svlen) {
            continue;
        }
        let frags = c.total_frags();
        let n_pe = c.pe_frags.len();
        let n_sa = c.sa_frags.len();
        let n_tot = frags.len();
        if n_sa >= 2 {
            if n_tot < min_sr_sup || (n_pe < 2 && n_sa < min_sr_sup) || (svlen >= 1_000 && n_pe == 0) {
                continue;
            }
        } else if precise {
            if n_pe < min_sr_sup.max(4) || n_tot < min_sr_sup {
                continue;
            }
        } else {
            if n_pe < min_pe_only {
                continue;
            }
            if (c.p1_max - c.p1_min) > reach || (c.p2_max - c.p2_min) > reach {
                continue;
            }
        }
        if !breakend_mappable_ok(&ev.depth, low_mq_depth, bp1, med, p.somatic)
            || !breakend_mappable_ok(&ev.depth, low_mq_depth, bp2, med, p.somatic)
            || has_n_gap(fasta, chrom, bp1)
            || has_n_gap(fasta, chrom, bp2)
        {
            continue;
        }
        // Skip if already resolved as a PASS INS/DUP by local assembly at the same coordinates.
        let already = existing.iter().any(|e| {
            e.filters.is_empty()
                && matches!(e.kind, Kind::Ins | Kind::Dup)
                && (e.start - bp1).abs() <= 500
                && call::similar(e.svlen.abs(), svlen, 0.80)
        });
        if already {
            continue;
        }
        let mut call = Call::new(tid, bp1.max(1), bp2, None, svlen);
        call.kind = Kind::Dup;
        call.origin = CallOrigin::Rearr;
        call.precise_bp = precise;
        call.pairs = n_pe as u32;
        call.split_reads = sr;
        call.sa_reads = n_sa as u32;
        call.frags = frags;
        out.push(call);
    }
    // Suppress imprecise pair-only DUP clusters shadowed by a precise SA-supported DUP in the
    // same `call_intra` pass.
    let precise_dups: Vec<(i64, i64)> = out
        .iter()
        .filter(|c| c.kind == Kind::Dup && c.sa_reads >= 2)
        .map(|c| (c.start, c.end))
        .collect();
    if !precise_dups.is_empty() {
        out.retain(|c| {
            if c.kind != Kind::Dup || c.sa_reads > 0 {
                return true;
            }
            !precise_dups.iter().any(|&(ps, pe)| {
                let ovl = (c.end.min(pe) - c.start.max(ps)).max(0);
                let min_len = (c.end - c.start).min(pe - ps).max(1);
                (c.start - ps).abs() <= 1_000 || ovl * 2 >= min_len
            })
        });
    }

    // 2. Inversions (`INV`, `FF` = (true, true) and `RR` = (false, false)).
    let ff_clusters = cluster_oriented_pairs(ff_pairs, local_sa, true, true, reach);
    let rr_clusters = cluster_oriented_pairs(rr_pairs, local_sa, false, false, reach);

    struct InvCand {
        bp1: i64,
        bp2: i64,
        precise: bool,
        pe: usize,
        sa: usize,
        sr: u32,
        frags: FxHashSet<u64>,
        p1_span: i64,
        p2_span: i64,
        both_orient: bool,
        orient_mask: u8,
    }

    let mut inv_cands: Vec<InvCand> = Vec::new();
    for c in ff_clusters {
        let (bp1, bp2, precise, sr) = refine_cluster_bps(&c, clip_sites, reach);
        if bp2 - bp1 < 150 || bp2 - bp1 > MAX_INTRA_SPAN {
            continue;
        }
        inv_cands.push(InvCand {
            bp1,
            bp2,
            precise,
            pe: c.pe_frags.len(),
            sa: c.sa_frags.len(),
            sr,
            frags: c.total_frags(),
            p1_span: c.p1_max - c.p1_min,
            p2_span: c.p2_max - c.p2_min,
            both_orient: false,
            orient_mask: 1,
        });
    }
    for c in rr_clusters {
        let (bp1, bp2, precise, sr) = refine_cluster_bps(&c, clip_sites, reach);
        if bp2 - bp1 < 150 || bp2 - bp1 > MAX_INTRA_SPAN {
            continue;
        }
        let frags = c.total_frags();
        // Merge reciprocal FF + RR into a single balanced INV call when both breakpoints align.
        if let Some(m) = inv_cands
            .iter_mut()
            .find(|x| (x.bp1 - bp1).abs() <= 2 * reach && (x.bp2 - bp2).abs() <= 2 * reach)
        {
            if precise && !m.precise {
                m.bp1 = bp1;
                m.bp2 = bp2;
                m.precise = true;
            }
            m.pe += c.pe_frags.len();
            m.sa += c.sa_frags.len();
            m.sr += sr;
            m.frags.extend(frags);
            m.both_orient = true;
            m.orient_mask |= 2;
        } else {
            inv_cands.push(InvCand {
                bp1,
                bp2,
                precise,
                pe: c.pe_frags.len(),
                sa: c.sa_frags.len(),
                sr,
                frags,
                p1_span: c.p1_max - c.p1_min,
                p2_span: c.p2_max - c.p2_min,
                both_orient: false,
                orient_mask: 2,
            });
        }
    }

    for ic in inv_cands {
        let svlen = ic.bp2 - ic.bp1;
        if svlen < p.min_len.max(150) {
            continue;
        }
        let n_tot = ic.frags.len();
        if ic.sa >= 2 {
            if n_tot < min_sr_sup || (ic.pe < 2 && ic.sa < min_sr_sup) || (svlen >= 1_500 && ic.pe == 0) {
                continue;
            }
        } else if ic.precise {
            if ic.pe < min_sr_sup.max(4) || n_tot < min_sr_sup {
                continue;
            }
        } else {
            let need_pe = if ic.both_orient {
                min_sr_sup.max(6)
            } else {
                min_pe_only.max(10)
            };
            if ic.pe < need_pe {
                continue;
            }
            if ic.p1_span > reach || ic.p2_span > reach {
                continue;
            }
        }
        if !breakend_mappable_ok(&ev.depth, low_mq_depth, ic.bp1, med, p.somatic)
            || !breakend_mappable_ok(&ev.depth, low_mq_depth, ic.bp2, med, p.somatic)
            || has_n_gap(fasta, chrom, ic.bp1)
            || has_n_gap(fasta, chrom, ic.bp2)
        {
            continue;
        }
        let mut call = Call::new(tid, ic.bp1.max(1), ic.bp2, None, svlen);
        call.kind = Kind::Inv;
        call.origin = CallOrigin::Rearr;
        call.precise_bp = ic.precise;
        call.pairs = ic.pe as u32;
        call.split_reads = ic.sr;
        call.sa_reads = ic.sa as u32;
        call.inv_orient = ic.orient_mask;
        call.frags = ic.frags;
        out.push(call);
    }

    // 3. Large SA-split deletions (`> 500 bp` up to `10 Mb`) not already covered by assembly/PE.
    let del_sa: Vec<SaSplit> = local_sa
        .iter()
        .copied()
        .filter(|s| s.left1 && !s.left2 && s.bp2 - s.bp1 >= 500)
        .collect();
    if !del_sa.is_empty() {
        let del_clusters = cluster_oriented_pairs(Vec::new(), &del_sa, true, false, reach);
        for c in del_clusters {
            if c.sa_frags.len() < min_sr_sup {
                continue;
            }
            let Some((&(bp1, bp2), _)) = c.sa_coords.iter().max_by_key(|&(_, &n)| n) else {
                continue;
            };
            let svlen = bp2 - bp1;
            if !(500..=MAX_INTRA_SPAN).contains(&svlen) {
                continue;
            }
            if !breakend_mappable_ok(&ev.depth, low_mq_depth, bp1, med, p.somatic)
                || !breakend_mappable_ok(&ev.depth, low_mq_depth, bp2, med, p.somatic)
            {
                continue;
            }
            let already = existing.iter().any(|e| {
                e.kind == Kind::Del && (e.start - bp1).abs() <= 500 && (e.end - bp2).abs() <= 500
            });
            if already {
                continue;
            }
            let mut call = Call::new(tid, bp1.max(1), bp2, None, -svlen);
            call.kind = Kind::Del;
            call.origin = CallOrigin::Rearr;
            call.precise_bp = true;
            call.split_reads = c.sa_frags.len() as u32;
            call.sa_reads = c.sa_frags.len() as u32;
            call.frags = c.sa_frags;
            out.push(call);
        }
    }

    out
}

/// Filter one contig's interchromosomal reads down to local clusters of `>= 2` reads with
/// identical `(mate_tid, is_rev, mate_rev)` within `1_500 bp` on both ends.
fn filter_bnd_reads(mut inter_reads: Vec<InterRead>) -> Vec<InterRead> {
    inter_reads.sort_unstable_by_key(|r| (r.mate_tid, r.is_rev, r.mate_rev, r.pos));
    let mut keep = vec![false; inter_reads.len()];
    let mut i = 0usize;
    while i < inter_reads.len() {
        let mut j = i + 1;
        while j < inter_reads.len()
            && inter_reads[j].mate_tid == inter_reads[i].mate_tid
            && inter_reads[j].is_rev == inter_reads[i].is_rev
            && inter_reads[j].mate_rev == inter_reads[i].mate_rev
            && inter_reads[j].pos - inter_reads[j - 1].pos <= 1_500
        {
            j += 1;
        }
        if j - i >= 2 {
            // Confirm at least 2 reads in this local window also point within 2 kb on mate_tid.
            for a in i..j {
                let mut mate_close = 0usize;
                for b in i..j {
                    if (inter_reads[a].mate_pos - inter_reads[b].mate_pos).abs() <= 2_000 {
                        mate_close += 1;
                        if mate_close >= 2 {
                            break;
                        }
                    }
                }
                if mate_close >= 2 {
                    keep[a] = true;
                }
            }
        }
        i = j;
    }
    inter_reads
        .into_iter()
        .zip(keep)
        .filter_map(|(r, k)| k.then_some(r))
        .collect()
}

/// Retain only clustered interchromosomal reads and SA splits for cross-contig BND calling.
/// Clips, local depth bins, and spanning reference reads are fetched lazily in `call_bnd`
/// only for the handful of clusters that pass reciprocal mate and support filters.
pub fn summarize_contig_bnd(
    tid: usize,
    median_depth: f64,
    downsample_keep: Option<u64>,
    inter_reads: Vec<InterRead>,
    inter_sa: Vec<SaSplit>,
) -> ContigBndData {
    let kept = filter_bnd_reads(inter_reads);
    ContigBndData {
        tid,
        median_depth,
        downsample_keep,
        inter_reads: kept,
        inter_sa,
    }
}

/// Pair interchromosomal reads across all processed contigs (reciprocally verifying mate MAPQ >= 20),
/// refine breakpoints via `SA` splits or directional clip piles, score against reference spans,
/// and return paired VCFv4.2 `BND` `Call` records `(tid, Call)` for both partner chromosomes.
pub fn call_bnd(
    contig_data: &[ContigBndData],
    contigs: &[(String, u64)],
    fasta: &Fasta,
    reader: &mut AlnReader,
    header: &noodles_sam::Header,
    shared_repo: Option<&aln::RefRepo>,
    p: &CallParams,
) -> std::io::Result<Vec<(usize, Call)>> {
    if contig_data.len() < 2 {
        return Ok(Vec::new());
    }
    let by_tid: FxHashMap<usize, &ContigBndData> = contig_data.iter().map(|d| (d.tid, d)).collect();
    // Index all kept interchromosomal reads by `(frag, tid, pos)` for reciprocal MAPQ>=20 verification.
    let mut read_index: FxHashMap<(u64, u32, i64), (i64, bool)> = FxHashMap::default();
    for d in contig_data {
        for r in &d.inter_reads {
            read_index.insert((r.frag, r.tid, r.pos), (r.ref_end, r.is_rev));
        }
    }

    // Group verified pairs by `(tid1, tid2, left1, left2)` with `tid1 < tid2`.
    type PairKey = (u32, u32, bool, bool);
    let mut by_key: FxHashMap<PairKey, Vec<(i64, i64, u64)>> = FxHashMap::default();
    for d in contig_data {
        for r in &d.inter_reads {
            if r.tid >= r.mate_tid {
                continue;
            }
            let Some(&(m_end, m_rev)) = read_index.get(&(r.frag, r.mate_tid, r.mate_pos)) else {
                continue;
            };
            let left1 = !r.is_rev;
            let left2 = !m_rev;
            let p1 = if left1 { r.ref_end } else { r.pos };
            let p2 = if left2 { m_end } else { r.mate_pos };
            by_key.entry((r.tid, r.mate_tid, left1, left2)).or_default().push((p1, p2, r.frag));
        }
    }

    // Collect cross-contig SA splits grouped by `(tid1, tid2, left1, left2)`.
    let mut sa_by_key: FxHashMap<PairKey, Vec<SaSplit>> = FxHashMap::default();
    for d in contig_data {
        for &s in &d.inter_sa {
            if s.tid1 < s.tid2 {
                sa_by_key.entry((s.tid1, s.tid2, s.left1, s.left2)).or_default().push(s);
            }
        }
    }

    let mut all_keys: FxHashSet<PairKey> = by_key.keys().copied().collect();
    all_keys.extend(sa_by_key.keys().copied());
    let mut sorted_keys: Vec<PairKey> = all_keys.into_iter().collect();
    sorted_keys.sort_unstable();

    let reach = (p.insert_median + 4.0 * p.insert_sigma).max(400.0) as i64;
    struct BndCand {
        t1: u32,
        t2: u32,
        left1: bool,
        left2: bool,
        med1: f64,
        med2: f64,
        eff_min: usize,
        min_sr_sup: usize,
        min_pe_only: usize,
        sa_bp: Option<(i64, i64)>,
        c: JuncCluster,
    }

    // Pass 1 (in-memory): cluster pairs/SAs, pre-filter below minimum support, and collect the
    // exact windows needed per contig so each contig is queried once in a single batched pass.
    let mut candidates: Vec<BndCand> = Vec::new();
    let mut windows_by_tid: FxHashMap<usize, Vec<(i64, i64)>> = FxHashMap::default();
    let pad = 150i64.max(p.anchor + 1);
    for key in sorted_keys {
        let (t1, t2, left1, left2) = key;
        let (Some(&d1), Some(&d2)) = (by_tid.get(&(t1 as usize)), by_tid.get(&(t2 as usize))) else {
            continue;
        };
        let med1 = d1.median_depth;
        let med2 = d2.median_depth;
        if med1 < 4.0 || med2 < 4.0 {
            continue;
        }
        let eff_med = med1.min(med2);
        let eff_min = p.min_support.max((p.min_support_fraction * eff_med).round() as usize);
        let min_sr_sup = if p.somatic { p.min_support.max(4) } else { eff_min.max(4) };
        let min_pe_only = if p.somatic { p.min_support.max(5) } else { eff_min.max(6) };

        let chrom1_str = &contigs[t1 as usize].0;
        let chrom2_str = &contigs[t2 as usize].0;
        let pairs = by_key.remove(&key).unwrap_or_default();
        let sas = sa_by_key.get(&key).map_or(&[][..], |v| v.as_slice());
        let clusters = cluster_oriented_pairs(pairs, sas, left1, left2, reach);

        for c in clusters {
            let n_pe = c.pe_frags.len();
            let n_sa = c.sa_frags.len();
            if n_sa >= 2 {
                if n_pe == 0 || (n_pe < 2 && n_sa < min_sr_sup) {
                    continue;
                }
            } else if n_pe < min_sr_sup.max(4) {
                continue;
            }
            let sa_bp = c.sa_coords.iter().max_by_key(|&(_, &n)| n).map(|(&bp, _)| bp);
            let (w1, w2) = if let Some((b1, b2)) = sa_bp {
                if has_n_gap(fasta, chrom1_str, b1) || has_n_gap(fasta, chrom2_str, b2) {
                    continue;
                }
                ((b1 - pad, b1 + pad), (b2 - pad, b2 + pad))
            } else {
                let e1 = if left1 { c.p1_max } else { c.p1_min };
                let e2 = if left2 { c.p2_max } else { c.p2_min };
                let (lo1, hi1) = if left1 { (e1 - 25, e1 + reach) } else { (e1 - reach, e1 + 25) };
                let (lo2, hi2) = if left2 { (e2 - 25, e2 + reach) } else { (e2 - reach, e2 + 25) };
                ((lo1 - pad, hi1 + pad), (lo2 - pad, hi2 + pad))
            };
            windows_by_tid.entry(t1 as usize).or_default().push(w1);
            windows_by_tid.entry(t2 as usize).or_default().push(w2);
            candidates.push(BndCand {
                t1,
                t2,
                left1,
                left2,
                med1,
                med2,
                eff_min,
                min_sr_sup,
                min_pe_only,
                sa_bp,
                c,
            });
        }
    }

    if candidates.is_empty() {
        return Ok(Vec::new());
    }

    // Pass 2: fetch depth bins, clips, and spans grouped by contig (one query pass per merged
    // window, clearing CRAM `shared_repo` once per contig so each chromosome FASTA loads once).
    let mut sorted_tids: Vec<usize> = windows_by_tid.keys().copied().collect();
    sorted_tids.sort_unstable();
    let mut cache_by_tid: FxHashMap<usize, BndWindowCache> = FxHashMap::default();
    for tid in sorted_tids {
        if let Some(repo) = shared_repo {
            repo.clear();
        }
        let (chrom, clen) = (&contigs[tid].0, contigs[tid].1 as i64);
        let ds_keep = by_tid.get(&tid).and_then(|d| d.downsample_keep);
        let mut wins = windows_by_tid.remove(&tid).unwrap_or_default();
        let cache = fetch_bnd_contig_windows(reader, header, chrom, clen, ds_keep, &mut wins)?;
        cache_by_tid.insert(tid, cache);
    }
    if let Some(repo) = shared_repo {
        repo.clear();
    }

    // Pass 3 (in-memory): refine breakpoints, check mappability/N-gaps, genotype, and emit BNDs.
    let mut out: Vec<(usize, Call)> = Vec::new();
    let mut bnd_idx = 0usize;
    for cand in candidates {
        let BndCand {
            t1,
            t2,
            left1,
            left2,
            med1,
            med2,
            eff_min,
            min_sr_sup,
            min_pe_only,
            sa_bp,
            c,
        } = cand;
        let (Some(cache1), Some(cache2)) =
            (cache_by_tid.get(&(t1 as usize)), cache_by_tid.get(&(t2 as usize)))
        else {
            continue;
        };
        let chrom1_str = &contigs[t1 as usize].0;
        let chrom2_str = &contigs[t2 as usize].0;
        let n_pe = c.pe_frags.len();
        let n_sa = c.sa_frags.len();

        let (bp1, bp2, precise, sr, clip_frags) = if let Some((b1, b2)) = sa_bp {
            (b1, b2, true, c.sa_frags.len() as u32, Vec::new())
        } else {
            let e1 = if left1 { c.p1_max } else { c.p1_min };
            let e2 = if left2 { c.p2_max } else { c.p2_min };
            let (lo1, hi1) = if left1 { (e1 - 25, e1 + reach) } else { (e1 - reach, e1 + 25) };
            let (lo2, hi2) = if left2 { (e2 - 25, e2 + reach) } else { (e2 - reach, e2 + 25) };
            let p1 = best_clip_pile(&cache1.clips, lo1, hi1, left1, e1, 2);
            let p2 = best_clip_pile(&cache2.clips, lo2, hi2, left2, e2, 2);
            let mut ex = Vec::new();
            let mut sr_c = 0u32;
            let b1 = match &p1 {
                Some((n, pos, fs)) => {
                    sr_c += *n as u32;
                    ex.extend_from_slice(fs);
                    *pos
                }
                None => e1,
            };
            let b2 = match &p2 {
                Some((n, pos, fs)) => {
                    sr_c += *n as u32;
                    ex.extend_from_slice(fs);
                    *pos
                }
                None => e2,
            };
            (b1, b2, p1.is_some() && p2.is_some(), sr_c, ex)
        };

        let mut frags = c.total_frags();
        frags.extend(clip_frags);
        let n_tot = frags.len();
        if n_sa >= 2 {
            if n_tot < min_sr_sup || n_pe == 0 || (n_pe < 2 && n_sa < min_sr_sup) {
                continue;
            }
        } else if precise {
            if n_pe < min_sr_sup.max(4) || n_tot < min_sr_sup {
                continue;
            }
        } else {
            if n_pe < min_pe_only {
                continue;
            }
            if (c.p1_max - c.p1_min) > reach || (c.p2_max - c.p2_min) > reach {
                continue;
            }
        }
        if has_n_gap(fasta, chrom1_str, bp1)
            || has_n_gap(fasta, chrom2_str, bp2)
            || !breakend_mappable_map_ok(&cache1.depth_bins, bp1, med1, p.somatic)
            || !breakend_mappable_map_ok(&cache2.depth_bins, bp2, med2, p.somatic)
        {
            continue;
        }

        let ref1 = scan::spanning_count(&cache1.spans, bp1, bp1, p.anchor, &frags);
        let ref2 = scan::spanning_count(&cache2.spans, bp2, bp2, p.anchor, &frags);
        let ref_reads = (ref1 + ref2) / 2;
        let (gt, gq, qual) = call::genotype_for(n_tot as u32, ref_reads, p.somatic);
        let filters = crate::filter::bnd_filters(n_tot, ref_reads, gt, qual, eff_min, p);
        if !filters.is_empty() {
            continue;
        }

        let chrom1 = &contigs[t1 as usize].0;
        let chrom2 = &contigs[t2 as usize].0;
        let pos1 = bp1.max(1);
        let pos2 = bp2.max(1);
        let id1 = format!("svx_bnd_{bnd_idx}_1");
        let id2 = format!("svx_bnd_{bnd_idx}_2");
        let event_id = format!("svx_bnd_{bnd_idx}");
        bnd_idx += 1;

        let make_bnd = |tid: usize, pos: i64, chrom: &str, frags: FxHashSet<u64>, info: BndInfo| {
            let mut c = Call::new(tid, pos, pos, None, 0);
            c.kind = Kind::Bnd;
            c.origin = CallOrigin::Rearr;
            c.precise_bp = precise;
            c.pairs = n_pe as u32;
            c.split_reads = sr;
            c.sa_reads = n_sa as u32;
            c.ref_reads = ref_reads;
            c.frags = frags;
            c.gt = gt;
            c.gq = gq;
            c.qual = qual;
            c.tr = call::in_repeat(fasta, chrom, pos, pos);
            c.bnd = Some(info);
            c
        };
        let c1 = make_bnd(
            t1 as usize,
            pos1,
            chrom1,
            frags.clone(),
            BndInfo {
                id: id1.clone(),
                mate_chrom: chrom2.clone(),
                mate_pos: pos2,
                left_side: left1,
                mate_left: left2,
                mate_id: id2.clone(),
                event_id: event_id.clone(),
                inserted: Vec::new(),
            },
        );
        let c2 = make_bnd(
            t2 as usize,
            pos2,
            chrom2,
            frags,
            BndInfo {
                id: id2,
                mate_chrom: chrom1.clone(),
                mate_pos: pos1,
                left_side: left2,
                mate_left: left1,
                mate_id: id1,
                event_id,
                inserted: Vec::new(),
            },
        );
        out.push((t1 as usize, c1));
        out.push((t2 as usize, c2));
    }
    Ok(out)
}

/// Check matched-normal support for a passing `INV`, `DUP`, or `BND` call across both breakends
/// (`chrom1:bp1` and `chrom2:bp2`), returning `(norm_ref_frags, norm_alt_frags)`.
#[allow(clippy::too_many_arguments)]
pub fn score_rearr_in_normal(
    reader: &mut AlnReader,
    header: &noodles_sam::Header,
    chrom1: &str,
    len1: i64,
    bp1: i64,
    chrom2: &str,
    len2: i64,
    bp2: i64,
    kind: Kind,
    bnd_orient: Option<(bool, bool)>,
    reach: i64,
) -> std::io::Result<(u32, u32)> {
    let tid_of = |name: &str| -> Option<usize> {
        header
            .reference_sequences()
            .get_index_of(name.as_bytes())
    };
    let (Some(tid1), Some(tid2)) = (tid_of(chrom1), tid_of(chrom2)) else {
        return Ok((0, 0));
    };

    let mut alt_frags: FxHashSet<u64> = FxHashSet::default();
    let mut ref_frags: FxHashSet<u64> = FxHashSet::default();
    // Track directional soft-clips per end `(left_clip_frags, right_clip_frags)` separately so
    // an unrelated repeat/homopolymer clip pile at only ONE breakend never triggers `Germline`.
    let mut clips_end1: (FxHashSet<u64>, FxHashSet<u64>) = (FxHashSet::default(), FxHashSet::default());
    let mut clips_end2: (FxHashSet<u64>, FxHashSet<u64>) = (FxHashSet::default(), FxHashSet::default());

    let mut scan_end = |reader: &mut AlnReader,
                        chrom: &str,
                        clen: i64,
                        bp: i64,
                        partner_chrom: &str,
                        partner_tid: usize,
                        partner_bp: i64,
                        is_first_end: bool,
                        end_clips: &mut (FxHashSet<u64>, FxHashSet<u64>)|
     -> std::io::Result<()> {
        let q_lo = (bp - reach - 200).max(0);
        let q_hi = (bp + reach + 200).min(clen);
        if q_hi <= q_lo {
            return Ok(());
        }
        let region: noodles_core::Region = format!("{chrom}:{}-{}", q_lo + 1, q_hi)
            .parse()
            .map_err(|e| std::io::Error::other(format!("{e:?}")))?;
        reader.query_each(header, &region, |rec| {
            let flags = u16::from(rec.flags()?);
            if flags & (scan::UNMAPPED | scan::SECONDARY | scan::SUPPLEMENTARY | scan::DUPLICATE | scan::QC_FAIL) != 0 {
                return Ok(());
            }
            let Some(start) = rec.alignment_start().transpose()? else {
                return Ok(());
            };
            let pos = usize::from(start) as i64 - 1;
            let mapq = rec.mapping_quality().transpose()?.map_or(255, u8::from);
            let name: Vec<u8> = rec.name().map_or(Vec::new(), |n| AsRef::<[u8]>::as_ref(n).to_vec());
            let frag = scan::frag_id(&name);
            let ops = aln::cigar_ops(rec)?;
            let mut r = pos;
            let mut max_clip = 0u32;
            let non_h: Vec<(u8, u32)> = ops.iter().copied().filter(|&(op, _)| op != b'H').collect();
            for &(op, len) in &ops {
                match op {
                    b'M' | b'=' | b'X' | b'D' | b'N' => r += i64::from(len),
                    b'S' => max_clip = max_clip.max(len),
                    _ => {}
                }
            }
            let ref_end = r;
            if mapq >= 10 {
                if let Some(&(b'S', len)) = non_h.first()
                    && len >= 12
                    && (pos - bp).abs() <= 12
                {
                    end_clips.0.insert(frag);
                }
                if let Some(&(b'S', len)) = non_h.last()
                    && len >= 12
                    && non_h.len() > 1
                    && (ref_end - bp).abs() <= 12
                {
                    end_clips.1.insert(frag);
                }
                // Check SA split linking directly to the partner breakend.
                if let Some(sa_str) = aln::sa_tag(rec)? {
                    for entry in sa_str.split(';') {
                        let mut f = entry.split(',');
                        if let (Some(rn), Some(ps)) = (f.next(), f.next())
                            && rn == partner_chrom
                            && let Ok(p1) = ps.parse::<i64>()
                            && (p1 - 1 - partner_bp).abs() <= 200
                        {
                            alt_frags.insert(frag);
                            break;
                        }
                    }
                }
            }
            if flags & scan::PAIRED != 0 && flags & scan::MATE_UNMAPPED == 0 {
                let mtid = rec.mate_reference_sequence_id(header).transpose()?;
                let mpos = rec
                    .mate_alignment_start()
                    .transpose()?
                    .map(|s| usize::from(s) as i64 - 1);
                if let (Some(mt), Some(mp)) = (mtid, mpos)
                    && mt == partner_tid
                    && (mp - partner_bp).abs() <= reach + 300
                {
                    let rev = flags & scan::REVERSE != 0;
                    let mrev = flags & scan::MATE_REVERSE != 0;
                    let orient_ok = match kind {
                        Kind::Inv => rev == mrev,
                        Kind::Dup => {
                            if is_first_end {
                                rev && !mrev && mp > pos + MIN_RF_SEP
                            } else {
                                !rev && mrev && pos > mp + MIN_RF_SEP
                            }
                        }
                        Kind::Bnd => {
                            if let Some((l1, l2)) = bnd_orient {
                                if is_first_end {
                                    rev != l1 && mrev != l2
                                } else {
                                    rev != l2 && mrev != l1
                                }
                            } else {
                                true
                            }
                        }
                        _ => false,
                    };
                    if orient_ok {
                        alt_frags.insert(frag);
                    }
                }
            }
            if mapq >= 20 && max_clip < 8 && pos <= bp - 15 && ref_end >= bp + 15 {
                ref_frags.insert(frag);
            }
            Ok(())
        })
    };

    scan_end(reader, chrom1, len1, bp1, chrom2, tid2, bp2, true, &mut clips_end1)?;
    scan_end(reader, chrom2, len2, bp2, chrom1, tid1, bp1, false, &mut clips_end2)?;
    // Only count normal directional clips when BOTH breakends show >= 2 clips on the expected side.
    let bilateral_clips: Vec<u64> = match kind {
        Kind::Dup => {
            if clips_end1.0.len() >= 2 && clips_end2.1.len() >= 2 {
                let n = clips_end1.0.len().min(clips_end2.1.len());
                clips_end1.0.iter().copied().take(n).collect()
            } else {
                Vec::new()
            }
        }
        Kind::Inv => {
            let ff = clips_end1.1.len().min(clips_end2.1.len());
            let rr = clips_end1.0.len().min(clips_end2.0.len());
            if ff >= 2 && ff >= rr {
                clips_end1.1.iter().copied().take(ff).collect()
            } else if rr >= 2 {
                clips_end1.0.iter().copied().take(rr).collect()
            } else {
                Vec::new()
            }
        }
        Kind::Bnd => {
            if let Some((l1, l2)) = bnd_orient {
                let s1 = if l1 { &clips_end1.1 } else { &clips_end1.0 };
                let s2 = if l2 { &clips_end2.1 } else { &clips_end2.0 };
                if s1.len() >= 2 && s2.len() >= 2 {
                    s1.iter().copied().take(s1.len().min(s2.len())).collect()
                } else {
                    Vec::new()
                }
            } else {
                Vec::new()
            }
        }
        _ => Vec::new(),
    };
    alt_frags.extend(bilateral_clips);
    for f in &alt_frags {
        ref_frags.remove(f);
    }
    Ok((ref_frags.len() as u32 / 2, alt_frags.len() as u32))
}

/// Filter paired interchromosomal `BND` calls against `--normal-bam` in-place.
pub fn filter_bnds_with_normal(
    bnds: &mut [(usize, Call)],
    contigs: &[(String, u64)],
    normal_bam: &Path,
    shared_repo: Option<&crate::aln::RefRepo>,
    reference: &Path,
    reach: i64,
) -> std::io::Result<()> {
    if bnds.is_empty() {
        return Ok(());
    }
    let mut reader = AlnReader::open_with_shared_repo(normal_bam, shared_repo.cloned(), reference)?;
    let header = reader.read_header()?;
    // BND calls are emitted in adjacent pairs `(c1, c2)` sharing `event_id`.
    let mut i = 0usize;
    while i + 1 < bnds.len() {
        let same_ev = bnds[i]
            .1
            .bnd
            .as_ref()
            .zip(bnds[i + 1].1.bnd.as_ref())
            .is_some_and(|(a, b)| a.event_id == b.event_id);
        if !same_ev {
            i += 1;
            continue;
        }
        if !bnds[i].1.filters.is_empty() {
            i += 2;
            continue;
        }
        let t1 = bnds[i].0;
        let t2 = bnds[i + 1].0;
        let (chrom1, len1) = (&contigs[t1].0, contigs[t1].1 as i64);
        let (chrom2, len2) = (&contigs[t2].0, contigs[t2].1 as i64);
        let bp1 = bnds[i].1.start;
        let bp2 = bnds[i + 1].1.start;
        let orient = bnds[i].1.bnd.as_ref().map(|b| (b.left_side, b.mate_left));
        let (nr, na) = score_rearr_in_normal(
            &mut reader,
            &header,
            chrom1,
            len1,
            bp1,
            chrom2,
            len2,
            bp2,
            Kind::Bnd,
            orient,
            reach,
        )?;
        for k in [i, i + 1] {
            call::apply_normal_filter(&mut bnds[k].1, nr, na);
        }
        i += 2;
    }
    Ok(())
}

/// Suppress paired-end-only (`!assembled && sa_reads == 0`) rearrangement calls that are
/// transitively explained by two other passing junctions bridged across a short (`<= max_bridge`)
/// intervening reference segment with compatible breakend orientations (e.g., chromothripsis,
/// templated insertions, and fold-back inversions where paired-end inserts span across a short
/// chained segment).
pub fn filter_transitive_shadows(
    calls_by_tid: &mut FxHashMap<usize, Vec<Call>>,
    contig_ids: &FxHashMap<String, u32>,
    max_bridge: i64,
) {
    #[derive(Clone, Copy)]
    struct End {
        tid: u32,
        pos: i64,
        left: bool,
    }
    struct Edge {
        /// Unique identifier for the logical call (`(tid, idx)` for intra, `event_id` hash for BND).
        owner_tid: usize,
        owner_idx: usize,
        bnd_event: Option<String>,
        e1: End,
        e2: End,
        direct: bool,
    }

    let mut edges: Vec<Edge> = Vec::new();
    let mut seen_bnd: FxHashSet<String> = FxHashSet::default();
    let mut tids: Vec<usize> = calls_by_tid.keys().copied().collect();
    tids.sort_unstable();
    for tid in tids {
        let Some(calls) = calls_by_tid.get(&tid) else { continue };
        for (idx, c) in calls.iter().enumerate() {
            if !c.filters.is_empty() {
                continue;
            }
            let direct = c.assembled || c.sa_reads > 0;
            match c.kind {
                Kind::Del => {
                    if c.end > c.start {
                        edges.push(Edge {
                            owner_tid: tid,
                            owner_idx: idx,
                            bnd_event: None,
                            e1: End { tid: tid as u32, pos: c.start, left: true },
                            e2: End { tid: tid as u32, pos: c.end, left: false },
                            direct,
                        });
                    }
                }
                Kind::Dup => {
                    if c.end > c.start {
                        edges.push(Edge {
                            owner_tid: tid,
                            owner_idx: idx,
                            bnd_event: None,
                            e1: End { tid: tid as u32, pos: c.start, left: false },
                            e2: End { tid: tid as u32, pos: c.end, left: true },
                            direct,
                        });
                    }
                }
                Kind::Inv => {
                    if c.end > c.start {
                        let mask = if c.inv_orient == 0 { 3 } else { c.inv_orient };
                        if mask & 1 != 0 {
                            edges.push(Edge {
                                owner_tid: tid,
                                owner_idx: idx,
                                bnd_event: None,
                                e1: End { tid: tid as u32, pos: c.start, left: true },
                                e2: End { tid: tid as u32, pos: c.end, left: true },
                                direct,
                            });
                        }
                        if mask & 2 != 0 {
                            edges.push(Edge {
                                owner_tid: tid,
                                owner_idx: idx,
                                bnd_event: None,
                                e1: End { tid: tid as u32, pos: c.start, left: false },
                                e2: End { tid: tid as u32, pos: c.end, left: false },
                                direct,
                            });
                        }
                    }
                }
                Kind::Bnd => {
                    if let Some(b) = &c.bnd
                        && seen_bnd.insert(b.event_id.clone())
                        && let Some(&mtid) = contig_ids.get(&b.mate_chrom)
                    {
                        edges.push(Edge {
                            owner_tid: tid,
                            owner_idx: idx,
                            bnd_event: Some(b.event_id.clone()),
                            e1: End { tid: tid as u32, pos: c.start, left: b.left_side },
                            e2: End { tid: mtid, pos: b.mate_pos, left: b.mate_left },
                            direct,
                        });
                    }
                }
                Kind::Ins => {}
            }
        }
    }
    if edges.len() < 3 {
        return;
    }

    let end_matches = |a: End, b: End, tol: i64| -> bool {
        a.tid == b.tid && a.left == b.left && (a.pos - b.pos).abs() <= tol
    };
    let can_bridge = |m1: End, m2: End| -> Option<i64> {
        if m1.tid != m2.tid || m1.left == m2.left {
            return None;
        }
        let span = if !m1.left && m2.left {
            m2.pos - m1.pos
        } else {
            m1.pos - m2.pos
        };
        (-30..=max_bridge).contains(&span).then_some(span.max(0))
    };
    let same_call = |a: &Edge, b: &Edge| -> bool {
        match (&a.bnd_event, &b.bnd_event) {
            (Some(ea), Some(eb)) => ea == eb,
            (None, None) => a.owner_tid == b.owner_tid && a.owner_idx == b.owner_idx,
            _ => false,
        }
    };

    let tol = 500i64;
    let mut shadow_intra: Vec<(usize, usize)> = Vec::new();
    let mut shadow_bnds: FxHashSet<String> = FxHashSet::default();

    for cand in &edges {
        if cand.direct {
            continue;
        }
        let cand_intra_span = if cand.e1.tid == cand.e2.tid {
            Some((cand.e2.pos - cand.e1.pos).abs())
        } else {
            None
        };
        let mut explained = false;
        'outer: for j1 in &edges {
            if same_call(cand, j1) {
                continue;
            }
            // Check which end of j1 matches cand.e1; the other end of j1 is m1.
            let m1_list = [
                end_matches(j1.e1, cand.e1, tol).then_some(j1.e2),
                end_matches(j1.e2, cand.e1, tol).then_some(j1.e1),
            ];
            for m1 in m1_list.into_iter().flatten() {
                for j2 in &edges {
                    if same_call(cand, j2) || same_call(j1, j2) {
                        continue;
                    }
                    let m2_list = [
                        end_matches(j2.e1, cand.e2, tol).then_some(j2.e2),
                        end_matches(j2.e2, cand.e2, tol).then_some(j2.e1),
                    ];
                    for m2 in m2_list.into_iter().flatten() {
                        if let Some(seg_len) = can_bridge(m1, m2) {
                            if let Some(cspan) = cand_intra_span
                                && seg_len >= cspan
                            {
                                continue;
                            }
                            explained = true;
                            break 'outer;
                        }
                    }
                }
            }
        }
        if explained {
            if let Some(ev) = &cand.bnd_event {
                shadow_bnds.insert(ev.clone());
            } else {
                shadow_intra.push((cand.owner_tid, cand.owner_idx));
            }
        }
    }

    for (tid, idx) in shadow_intra {
        if let Some(list) = calls_by_tid.get_mut(&tid)
            && let Some(c) = list.get_mut(idx)
            && !c.filters.contains(&"Transitive")
        {
            c.filters.push("Transitive");
        }
    }
    if !shadow_bnds.is_empty() {
        for list in calls_by_tid.values_mut() {
            for c in list.iter_mut() {
                if let Some(b) = &c.bnd
                    && shadow_bnds.contains(&b.event_id)
                    && !c.filters.contains(&"Transitive")
                {
                    c.filters.push("Transitive");
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sa_split_geometry_handles_del_dup_inv_and_bnd() {
        let mut cids = FxHashMap::default();
        cids.insert("chr1".to_owned(), 0u32);
        cids.insert("chr10".to_owned(), 1u32);

        // DEL: primary fwd [100,180) 80M70S, SA fwd chr1:1001 80S70M -> (180, T) <-> (1000, F)
        let del = parse_sa_splits(0, 100, &[(b'M', 80), (b'S', 70)], false, "chr1,1001,+,80S70M,60,0;", &cids, 1);
        assert_eq!(del.len(), 1);
        assert_eq!((del[0].bp1, del[0].left1, del[0].bp2, del[0].left2), (180, true, 1000, false));

        // DUP: primary fwd [1000,1080) 80M70S, SA fwd chr1:101 80S70M -> canonical (100, F) <-> (1080, T)
        let dup = parse_sa_splits(0, 1000, &[(b'M', 80), (b'S', 70)], false, "chr1,101,+,80S70M,60,0;", &cids, 2);
        assert_eq!(dup.len(), 1);
        assert_eq!((dup[0].bp1, dup[0].left1, dup[0].bp2, dup[0].left2), (100, false, 1080, true));

        // INV FF: primary fwd [100,180) 80M70S, SA rev chr1:501 70M80S -> (180, T) <-> (570, T)
        let inv_ff = parse_sa_splits(0, 100, &[(b'M', 80), (b'S', 70)], false, "chr1,501,-,70M80S,60,0;", &cids, 3);
        assert_eq!(inv_ff.len(), 1);
        assert_eq!((inv_ff[0].bp1, inv_ff[0].left1, inv_ff[0].bp2, inv_ff[0].left2), (180, true, 570, true));

        // BND: primary fwd chr1:100 80M70S, SA rev chr10:501 70M80S -> chr1:180(T) <-> chr10:570(T)
        let bnd = parse_sa_splits(0, 100, &[(b'M', 80), (b'S', 70)], false, "chr10,501,-,70M80S,60,0;", &cids, 4);
        assert_eq!(bnd.len(), 1);
        assert_eq!(
            (bnd[0].tid1, bnd[0].bp1, bnd[0].left1, bnd[0].tid2, bnd[0].bp2, bnd[0].left2),
            (0, 180, true, 1, 570, true)
        );
    }

    #[test]
    fn vcf_bnd_brackets_match_all_four_orientations() {
        let fmt_alt = |t: char, mate: &str, left_side: bool, mate_left: bool| -> String {
            let br = if mate_left { ']' } else { '[' };
            if left_side {
                format!("{t}{br}{mate}{br}")
            } else {
                format!("{br}{mate}{br}{t}")
            }
        };
        assert_eq!(fmt_alt('G', "chr2:100000", true, false), "G[chr2:100000[");
        assert_eq!(fmt_alt('T', "chr3:200000", false, true), "]chr3:200000]T");
        assert_eq!(fmt_alt('T', "chr4:300000", true, true), "T]chr4:300000]");
        assert_eq!(fmt_alt('T', "chr5:400000", false, false), "[chr5:400000[T");
    }

    #[test]
    fn cluster_and_refine_inv_and_dup_from_pe_and_clips() {
        let reach = 800;
        // 6 FF pairs supporting an inversion between 10_000 and 25_000
        let ff_pairs: Vec<(i64, i64, u64)> = (0..6)
            .map(|i| (9_850 + i * 20, 24_860 + i * 20, 100 + i as u64))
            .collect();
        let clusters = cluster_oriented_pairs(ff_pairs, &[], true, true, reach);
        assert_eq!(clusters.len(), 1);
        let mut clips = vec![
            (10_000, true, 201),
            (10_000, true, 202),
            (10_001, true, 203),
            (25_000, true, 204),
            (25_000, true, 205),
        ];
        clips.sort_unstable_by_key(|c| c.0);
        let (bp1, bp2, precise, sr) = refine_cluster_bps(&clusters[0], &clips, reach);
        assert!(!precise);
        assert_eq!((bp1, bp2), (10_000, 25_000));
        assert_eq!(sr, 0);

        // 5 RF pairs supporting a tandem DUP [30_000, 50_000]
        let rf_pairs: Vec<(i64, i64, u64)> = (0..5)
            .map(|i| (30_050 + i * 20, 49_850 + i * 20, 300 + i as u64))
            .collect();
        let dclusters = cluster_oriented_pairs(rf_pairs, &[], false, true, reach);
        assert_eq!(dclusters.len(), 1);
        let mut dclips = vec![
            (30_000, false, 401),
            (30_000, false, 402),
            (50_000, true, 403),
            (50_000, true, 404),
        ];
        dclips.sort_unstable_by_key(|c| c.0);
        let (db1, db2, dprec, dsr) = refine_cluster_bps(&dclusters[0], &dclips, reach);
        assert!(!dprec);
        assert_eq!((db1, db2), (30_000, 50_000));
        assert_eq!(dsr, 0);
    }

    #[test]
    fn transitive_shadow_filter_catches_chained_pe_shadows_and_keeps_primaries() {
        let mut cids = FxHashMap::default();
        cids.insert("chrA".to_owned(), 0u32);
        cids.insert("chrB".to_owned(), 1u32);
        cids.insert("chrC".to_owned(), 2u32);
        cids.insert("chrD".to_owned(), 3u32);

        let mk_bnd = |t1: usize, p1: i64, l1: bool, mc: &str, p2: i64, l2: bool, eid: &str, sa: u32| -> Call {
            let mut c = Call::new(t1, p1, p1, None, 0);
            c.kind = Kind::Bnd;
            c.sa_reads = sa;
            c.bnd = Some(BndInfo {
                id: format!("{eid}_1"),
                mate_chrom: mc.to_owned(),
                mate_pos: p2,
                left_side: l1,
                mate_left: l2,
                mate_id: format!("{eid}_2"),
                event_id: eid.to_owned(),
                inserted: Vec::new(),
            });
            c
        };

        // Synthetic coordinates throughout.
        let mut by_tid: FxHashMap<usize, Vec<Call>> = FxHashMap::default();
        // Case 1: BND(chrA:5000000 -- chrC:4732737, sa=9) + DEL(chrC:2000000..4732670)
        // shadows PE-only BND(chrA:5000000 -- chrC:2000074, sa=0) across a 74 bp segment.
        by_tid.entry(0).or_default().push(mk_bnd(0, 5_000_000, true, "chrC", 4_732_737, true, "e_prim", 9));
        by_tid.entry(2).or_default().push(mk_bnd(2, 4_732_737, true, "chrA", 5_000_000, true, "e_prim", 9));
        by_tid.entry(0).or_default().push(mk_bnd(0, 5_000_000, true, "chrC", 2_000_074, true, "e_shad", 0));
        by_tid.entry(2).or_default().push(mk_bnd(2, 2_000_074, true, "chrA", 5_000_000, true, "e_shad", 0));
        let del_c = Call::new(2, 2_000_000, 4_732_670, None, -2_732_670);
        by_tid.entry(2).or_default().push(del_c);

        // Case 2: a templated 124 bp chrB insertion between chrD:3000000 and chrD:3004546
        // shadows PE-only DEL(chrD:3000000..3004546).
        by_tid.entry(3).or_default().push(mk_bnd(3, 3_000_000, true, "chrB", 1_000_124, true, "e_t1", 10));
        by_tid.entry(1).or_default().push(mk_bnd(1, 1_000_124, true, "chrD", 3_000_000, true, "e_t1", 10));
        by_tid.entry(3).or_default().push(mk_bnd(3, 3_004_546, false, "chrB", 1_000_000, false, "e_t2", 10));
        by_tid.entry(1).or_default().push(mk_bnd(1, 1_000_000, false, "chrD", 3_004_546, false, "e_t2", 10));
        let shad_del = Call::new(3, 3_000_000, 3_004_546, None, -4_546);
        by_tid.entry(3).or_default().push(shad_del);

        // Direct SA-supported BND at same locus must NOT be filtered even if transitively reachable.
        by_tid.entry(0).or_default().push(mk_bnd(0, 5_000_000, true, "chrC", 2_000_074, true, "e_dir", 12));

        filter_transitive_shadows(&mut by_tid, &cids, 900);

        assert!(by_tid[&0][0].filters.is_empty(), "primary BND must pass");
        assert!(by_tid[&0][1].filters.contains(&"Transitive"), "shadow BND must be filtered");
        assert!(by_tid[&2][1].filters.contains(&"Transitive"), "shadow BND mate must be filtered");
        assert!(by_tid[&2][2].filters.is_empty(), "primary DEL must pass");
        assert!(by_tid[&3][2].filters.contains(&"Transitive"), "shadow templated-ins DEL must be filtered");
        assert!(by_tid[&0][2].filters.is_empty(), "direct SA-supported BND must not be filtered");
    }
}
