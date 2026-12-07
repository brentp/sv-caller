//! Early-assembly short-read SV calling pipeline:
//! 1. Stream reads in overlapping genomic tiles (parallelized by 500 kb chunks).
//! 2. Pair/merge overlapping reads, error-correct, and run multi-k DBG assembly (`assemble`).
//! 3. Align contigs to reference, split-search overhangs, and stitch insertions (`contig`).
//! 4. Verify and genotype clusters on phased assembled haplotypes (`verify`).
//! 5. Supplement with MEI, discordant-pair, INV/DUP/BND, and bilateral discordant-mate INS calls,
//!    apply depth/repeat/normal filters (`normal`), and write sorted VCF output.

use std::fs::File;
use std::io::BufWriter;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use rustc_hash::{FxHashMap, FxHashSet};

use crate::aln::{self, AlnReader};
use crate::assemble::{self, AsmRead, RawRead, SmallIndelObs, TileStats, DEFAULT_QUAL};
use crate::call::{self, Call, CallOrigin, CallParams, Kind};
use crate::contig::{self, AlignedContig, CandidateEvent, Overhang};
use crate::fasta::Fasta;
use crate::filter::{self, ContigFilterCtx};
use crate::mei;
use crate::normal;
use crate::rearr::{self, ContigBndData, InterRead, SaSplit, MAX_INTRA_SPAN, MIN_RF_SEP};
use crate::scan::{self, ContigEvidence, Pair as ScanPair, Span as ScanSpan, BIN};
use crate::seq;
use crate::vcf;
use crate::verify::{self, CallModelKey, NormalModel, VerifyCtx};

const TILE_SIZE: i64 = 4_000;
const TILE_STEP: i64 = 3_000;
const TILE_PAD: i64 = 450;
const CHUNK_SIZE: i64 = 500_000;
const LOCAL_REF_PAD: i64 = 2_000;

const fn parse_compile_depth(s: Option<&str>, default: u64) -> f64 {
    let Some(s) = s else {
        return default as f64;
    };
    let bytes = s.as_bytes();
    assert!(!bytes.is_empty(), "SVX_MAX_DEPTH must be a positive integer");
    let mut val = 0u64;
    let mut i = 0;
    while i < bytes.len() {
        let b = bytes[i];
        assert!(b >= b'0' && b <= b'9', "SVX_MAX_DEPTH must be a positive integer");
        val = val * 10 + (b - b'0') as u64;
        i += 1;
    }
    assert!(val > 0, "SVX_MAX_DEPTH must be greater than 0");
    val as f64
}

/// Compile-time per-tile assembly depth ceiling (`x`, default `2000`; override at build time
/// with `SVX_MAX_DEPTH=<N>`). Tiles above `(6.0 * est_median_depth).max(200.0).min(MAX_TILE_DEPTH)`
/// skip local DBG assembly.
pub const MAX_TILE_DEPTH: f64 = parse_compile_depth(option_env!("SVX_MAX_DEPTH"), 2_000);
/// Ultra-high-copy contigs whose sampled median depth exceeds `MAX_TILE_DEPTH` (default 2,000x;
/// e.g. mitochondrial, viral, or extreme-copy sequences) are deterministically fragment-hash
/// downsampled to `DOWNSAMPLE_TARGET_DEPTH` (500x, or `0.5 * MAX_TILE_DEPTH` when configured
/// lower) so paired-end mates stay together, runtime stays bounded, and tiles remain well below
/// `MAX_TILE_DEPTH`.
const DOWNSAMPLE_TARGET_DEPTH: f64 = if MAX_TILE_DEPTH <= 500.0 {
    MAX_TILE_DEPTH * 0.5
} else {
    500.0
};
const DOWNSAMPLE_MOD: u64 = 100_000;

#[inline]
pub(crate) fn keep_downsampled_frag(frag: u64, keep_thresh: Option<u64>) -> bool {
    keep_thresh.is_none_or(|t| (frag % DOWNSAMPLE_MOD) < t)
}

#[derive(Debug, Clone)]
pub struct EarlyConfig {
    pub bam: PathBuf,
    pub normal_bam: Option<PathBuf>,
    pub reference: PathBuf,
    pub out: PathBuf,
    pub region: Option<String>,
    pub sample: String,
    pub threads: usize,
    pub insert_median: f64,
    pub insert_sigma: f64,
    /// Sorted empirical concordant FR template lengths sampled from the BAM/CRAM (up to 4,096
    /// values) for non-parametric tail CDF evaluation in paired-end verification.
    pub insert_cdf: Vec<i32>,
    pub read_length: i64,
    pub min_len: i64,
    pub min_support: usize,
    pub min_allele_fraction: f64,
    pub min_support_fraction: f64,
    pub min_bridge_fraction: f64,
    pub hap_prior: f64,
    pub mismap: f64,
    pub somatic: bool,
    pub mei_library: Option<PathBuf>,
    pub no_mei: bool,
    pub mei_symbolic: bool,
    pub all_tiles: bool,
    pub emit_unknown_ins: bool,
}

impl EarlyConfig {
    pub(crate) fn to_call_params(&self, insert_median: f64, insert_sigma: f64, read_len: i64) -> CallParams {
        CallParams {
            insert_median,
            insert_sigma,
            read_len,
            min_support: self.min_support,
            min_len: self.min_len,
            anchor: 20,
            depth_min_len: 1_000,
            depth_test_min_len: 200,
            min_pair_only: 3,
            min_qual: 20.0,
            min_allele_fraction: self.min_allele_fraction,
            min_support_fraction: self.min_support_fraction,
            min_bridge_fraction: self.min_bridge_fraction,
            max_depth_factor: 3.0,
            somatic: self.somatic,
        }
    }

    fn resolved_library(&self, fallback_insert: Option<(f64, f64)>, fallback_rlen: Option<i64>) -> (f64, f64, i64) {
        let ins_med = if self.insert_median > 0.0 {
            self.insert_median
        } else {
            fallback_insert.map_or(380.0, |(m, _)| m)
        };
        let ins_sig = if self.insert_sigma > 0.0 {
            self.insert_sigma
        } else {
            fallback_insert.map_or(165.0, |(_, s)| s)
        };
        let rlen = if self.read_length > 0 {
            self.read_length
        } else {
            fallback_rlen.unwrap_or(151)
        };
        (ins_med, ins_sig, rlen)
    }
}

/// Decoded primary alignment fields shared by tumor chunk streaming and normal-BAM scoring.
pub struct DecodedRecord {
    pub flags: u16,
    pub unmapped: bool,
    pub pos: i64,
    pub mapq: u8,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub name: Vec<u8>,
    pub frag: u64,
    pub tlen: i32,
}

pub fn decode_primary_record(
    rec: &dyn noodles_sam::alignment::Record,
) -> std::io::Result<Option<DecodedRecord>> {
    let flags = u16::from(rec.flags()?);
    if flags & (scan::SECONDARY | scan::SUPPLEMENTARY | scan::DUPLICATE | scan::QC_FAIL) != 0 {
        return Ok(None);
    }
    let unmapped = flags & scan::UNMAPPED != 0;
    if unmapped && (flags & scan::MATE_UNMAPPED != 0) {
        return Ok(None);
    }
    let Some(start) = rec.alignment_start().transpose()? else {
        return Ok(None);
    };
    let pos = usize::from(start) as i64 - 1;
    let mapq = rec.mapping_quality().transpose()?.map_or(255, u8::from);
    let mut seq: Vec<u8> = rec.sequence().iter().map(|b| b.to_ascii_uppercase()).collect();
    let mut qual: Vec<u8> = rec
        .quality_scores()
        .iter()
        .map(|q| q.map(|v| if v == 0xff { DEFAULT_QUAL } else { v }))
        .collect::<std::io::Result<Vec<u8>>>()?;
    if qual.len() != seq.len() {
        qual = vec![DEFAULT_QUAL; seq.len()];
    }
    if unmapped && flags & scan::MATE_REVERSE == 0 {
        seq = seq::revcomp(&seq);
        qual.reverse();
    }
    let name: Vec<u8> = rec.name().map_or(Vec::new(), |n| AsRef::<[u8]>::as_ref(n).to_vec());
    let frag = scan::frag_id(&name);
    let tlen = rec.template_length()?;
    Ok(Some(DecodedRecord {
        flags,
        unmapped,
        pos,
        mapq,
        seq,
        qual,
        name,
        frag,
        tlen,
    }))
}

pub fn matches_del_pair(
    left_end: i64,
    right_start: i64,
    tlen: i64,
    start: i64,
    end: i64,
    reach: i64,
    cfg: &EarlyConfig,
) -> bool {
    left_end <= start + 30
        && right_start >= end - 30
        && right_start <= end + reach
        && ((tlen - (end - start)) as f64 - cfg.insert_median).abs() <= 4.0 * cfg.insert_sigma
}

pub fn matches_rf_pair(p1: i64, p2: i64, start: i64, end: i64, reach: i64) -> bool {
    p1 >= start - 30 && p1 <= start + reach && p2 <= end + 30 && p2 >= end - reach
}

#[derive(Clone, Copy)]
pub(crate) struct InsAnchor {
    pub(crate) pos: i64,
    pub(crate) right_facing: bool,
    pub(crate) mate_tid: i32,
    pub(crate) mate_bin: i32,
    pub(crate) frag: u64,
}

#[derive(Clone, Copy)]
struct InsClipSite {
    pos: i64,
    ref_start: i64,
    ref_end: i64,
    is_right: bool,
    has_other_clip: bool,
    frag: u64,
    probe: [u8; 12],
}

/// Per-chunk depth and concordant spanning-pair bin accumulations.
///
/// Uses flat O(1) chunk-indexed arrays and a difference array for spanning pairs on standard
/// chunks (`<= 50_000` bins = 5 Mb, ~80 KB per 500 kb chunk), falling back to sparse hash maps
/// only for giant sparse centromere CRAM chunks.
struct ChunkDepthMaps {
    base_bin: usize,
    flat: bool,
    mq20_vec: Vec<u32>,
    low_mq_vec: Vec<u32>,
    span_diff_cnt: Vec<i32>,
    span_diff_tl: Vec<i64>,
    mq20_map: FxHashMap<usize, u32>,
    low_mq_map: FxHashMap<usize, u32>,
    span_map: FxHashMap<usize, (u32, u64)>,
}

impl ChunkDepthMaps {
    fn new(chunk_start: i64, chunk_end: i64, max_conc_tl: i64) -> Self {
        const MAX_FLAT_BINS: usize = 50_000;
        let base_bin = (chunk_start.max(0) / BIN) as usize;
        let end_bin = ((chunk_end.max(chunk_start) + BIN - 1) / BIN) as usize;
        let n_bins = end_bin.saturating_sub(base_bin).max(1);
        let extra = ((max_conc_tl.max(0) + BIN) / BIN) as usize + 2;
        if n_bins <= MAX_FLAT_BINS {
            Self {
                base_bin,
                flat: true,
                mq20_vec: vec![0; n_bins],
                low_mq_vec: vec![0; n_bins],
                span_diff_cnt: vec![0; n_bins + extra + 1],
                span_diff_tl: vec![0; n_bins + extra + 1],
                mq20_map: FxHashMap::default(),
                low_mq_map: FxHashMap::default(),
                span_map: FxHashMap::default(),
            }
        } else {
            Self {
                base_bin,
                flat: false,
                mq20_vec: Vec::new(),
                low_mq_vec: Vec::new(),
                span_diff_cnt: Vec::new(),
                span_diff_tl: Vec::new(),
                mq20_map: FxHashMap::default(),
                low_mq_map: FxHashMap::default(),
                span_map: FxHashMap::default(),
            }
        }
    }

    fn add_span(&mut self, start: i64, end: i64, mapq: u8, chunk_start: i64, chunk_end: i64) {
        if start < chunk_start || start >= chunk_end {
            return;
        }
        let from = start.max(chunk_start);
        let to = end.min(chunk_end);
        let mut p = from;
        if self.flat {
            let target = if mapq >= 20 { &mut self.mq20_vec } else { &mut self.low_mq_vec };
            while p < to {
                let b = (p / BIN) as usize;
                let next = ((b as i64 + 1) * BIN).min(to);
                if let Some(slot) = b.checked_sub(self.base_bin).and_then(|i| target.get_mut(i)) {
                    *slot = slot.saturating_add((next - p) as u32);
                }
                p = next;
            }
        } else {
            let target = if mapq >= 20 { &mut self.mq20_map } else { &mut self.low_mq_map };
            while p < to {
                let b = (p / BIN) as usize;
                let next = ((b as i64 + 1) * BIN).min(to);
                *target.entry(b).or_default() += (next - p) as u32;
                p = next;
            }
        }
    }

    fn add_concordant_span(&mut self, rpos: i64, tlen: i64) {
        // Count a fragment in bin `b` iff `[rpos + 20, rpos + tlen - 20]` covers the bin midpoint
        // `b * BIN + BIN / 2`, matching an exact point-crossing query without bin-edge overcounting.
        let from = rpos + 20;
        let to = rpos + tlen - 20;
        if to < from || to < BIN / 2 {
            return;
        }
        let b0 = ((from + BIN / 2 - 1).max(0) / BIN) as usize;
        let b1 = ((to - BIN / 2) / BIN) as usize;
        if b1 < b0 {
            return;
        }
        if self.flat {
            let max_idx = self.span_diff_cnt.len().saturating_sub(2);
            let i0 = b0.saturating_sub(self.base_bin);
            if i0 > max_idx {
                return;
            }
            let i1 = b1.saturating_sub(self.base_bin).min(max_idx);
            self.span_diff_cnt[i0] += 1;
            self.span_diff_cnt[i1 + 1] -= 1;
            self.span_diff_tl[i0] += tlen;
            self.span_diff_tl[i1 + 1] -= tlen;
        } else {
            let tl = tlen as u64;
            for b in b0..=b1 {
                let e = self.span_map.entry(b).or_insert((0, 0));
                e.0 = e.0.saturating_add(1);
                e.1 = e.1.saturating_add(tl);
            }
        }
    }

    fn into_bins(self) -> ChunkDepthBins {
        if self.flat {
            let base = self.base_bin;
            let mq20 = self
                .mq20_vec
                .into_iter()
                .enumerate()
                .filter_map(|(i, v)| (v > 0).then_some((base + i, v)))
                .collect();
            let low_mq = self
                .low_mq_vec
                .into_iter()
                .enumerate()
                .filter_map(|(i, v)| (v > 0).then_some((base + i, v)))
                .collect();
            let mut span = Vec::new();
            let mut cur_cnt = 0i32;
            let mut cur_tl = 0i64;
            let n = self.span_diff_cnt.len().saturating_sub(1);
            for i in 0..n {
                cur_cnt += self.span_diff_cnt[i];
                cur_tl += self.span_diff_tl[i];
                if cur_cnt > 0 {
                    span.push((base + i, (cur_cnt as u32, cur_tl.max(0) as u64)));
                }
            }
            ChunkDepthBins { mq20, low_mq, span }
        } else {
            ChunkDepthBins {
                mq20: self.mq20_map.into_iter().collect(),
                low_mq: self.low_mq_map.into_iter().collect(),
                span: self.span_map.into_iter().collect(),
            }
        }
    }
}

struct ChunkDepthBins {
    mq20: Vec<(usize, u32)>,
    low_mq: Vec<(usize, u32)>,
    span: Vec<(usize, (u32, u64))>,
}

/// Soft-clip and discordant-mate anchor signals for bilateral unknown-length `<INS>` calling.
#[derive(Default)]
struct InsSignals {
    clips: Vec<InsClipSite>,
    anchors: Vec<InsAnchor>,
}

impl InsSignals {
    fn extend(&mut self, other: InsSignals) {
        self.clips.extend(other.clips);
        self.anchors.extend(other.anchors);
    }
}

/// Discordant-pair, clip-site, and SA-split rearrangement signals gathered from one chunk.
#[derive(Default)]
struct ChunkRearrSignals {
    clip_sites: Vec<(i64, bool, u64)>,
    /// Potential discordant inward-left reads (left_end, mate_pos, tlen, frag, hi_mm) to verify mate MAPQ >= 20.
    disc_left: Vec<(i64, i64, i64, u64, bool)>,
    /// All MAPQ >= 20 reverse reads with |tlen| > discordant_lim: (frag, pos, hi_mm) for mate verification without MQ tags.
    disc_right_ok: Vec<(u64, i64, bool)>,
    /// Outward-facing RF reads (pos, mate_pos, frag) and right-mate verification (frag, pos, ref_end).
    rf_left: Vec<(i64, i64, u64)>,
    rf_right_ok: Vec<(u64, i64, i64)>,
    /// Same-strand FF reads (ref_end, mate_pos, frag) and right-mate verification (frag, pos, ref_end).
    inv_ff_left: Vec<(i64, i64, u64)>,
    inv_ff_right_ok: Vec<(u64, i64, i64)>,
    /// Same-strand RR reads (pos, mate_pos, frag) and right-mate verification (frag, pos).
    inv_rr_left: Vec<(i64, i64, u64)>,
    inv_rr_right_ok: Vec<(u64, i64)>,
    /// High-MAPQ interchromosomal paired reads for cross-contig BND calling.
    inter_reads: Vec<InterRead>,
    /// Intrachromosomal SA split junctions.
    local_sa: Vec<SaSplit>,
    /// Interchromosomal SA split junctions.
    inter_sa: Vec<SaSplit>,
}

/// Contig-wide rearrangement accumulator across chunks, resolving reciprocal mate-MAPQ checks.
#[derive(Default)]
struct ContigRearrAccum {
    clip_sites: Vec<(i64, bool, u64)>,
    disc_left: Vec<(i64, i64, i64, u64, bool)>,
    disc_right_map: FxHashMap<(u64, i64), bool>,
    rf_left: Vec<(i64, i64, u64)>,
    rf_right_map: FxHashMap<(u64, i64), i64>,
    inv_ff_left: Vec<(i64, i64, u64)>,
    inv_ff_right_map: FxHashMap<(u64, i64), i64>,
    inv_rr_left: Vec<(i64, i64, u64)>,
    inv_rr_right_set: FxHashSet<(u64, i64)>,
    inter_reads: Vec<InterRead>,
    local_sa: Vec<SaSplit>,
    inter_sa: Vec<SaSplit>,
}

struct FinalizedRearr {
    clip_sites: Vec<(i64, bool, u64)>,
    rf_pairs: Vec<(i64, i64, u64)>,
    ff_pairs: Vec<(i64, i64, u64)>,
    rr_pairs: Vec<(i64, i64, u64)>,
    inter_reads: Vec<InterRead>,
    local_sa: Vec<SaSplit>,
    inter_sa: Vec<SaSplit>,
}

impl ContigRearrAccum {
    fn merge(&mut self, chunk: ChunkRearrSignals) {
        self.clip_sites.extend(chunk.clip_sites);
        self.disc_left.extend(chunk.disc_left);
        for (f, p, hi_mm) in chunk.disc_right_ok {
            self.disc_right_map.insert((f, p), hi_mm);
        }
        self.rf_left.extend(chunk.rf_left);
        for (f, p, re) in chunk.rf_right_ok {
            self.rf_right_map.insert((f, p), re);
        }
        self.inv_ff_left.extend(chunk.inv_ff_left);
        for (f, p, re) in chunk.inv_ff_right_ok {
            self.inv_ff_right_map.insert((f, p), re);
        }
        self.inv_rr_left.extend(chunk.inv_rr_left);
        self.inv_rr_right_set.extend(chunk.inv_rr_right_ok);
        self.inter_reads.extend(chunk.inter_reads);
        self.local_sa.extend(chunk.local_sa);
        self.inter_sa.extend(chunk.inter_sa);
    }

    fn finalize(mut self, ev: &mut ContigEvidence) -> FinalizedRearr {
        for (left_end, right_start, tlen, frag, l_hi_mm) in self.disc_left {
            if let Some(&r_hi_mm) = self.disc_right_map.get(&(frag, right_start)) {
                ev.pairs.push(ScanPair {
                    left_end,
                    right_start,
                    tlen,
                    frag,
                    hi_mm: l_hi_mm || r_hi_mm,
                });
            }
        }
        drop(self.disc_right_map);
        let rf_pairs: Vec<(i64, i64, u64)> = self
            .rf_left
            .into_iter()
            .filter_map(|(pos, mpos, frag)| {
                self.rf_right_map.get(&(frag, mpos)).map(|&m_end| (pos, m_end, frag))
            })
            .collect();
        drop(self.rf_right_map);
        let ff_pairs: Vec<(i64, i64, u64)> = self
            .inv_ff_left
            .into_iter()
            .filter_map(|(ref_end, mpos, frag)| {
                self.inv_ff_right_map.get(&(frag, mpos)).map(|&m_end| (ref_end, m_end, frag))
            })
            .collect();
        drop(self.inv_ff_right_map);
        let rr_pairs: Vec<(i64, i64, u64)> = self
            .inv_rr_left
            .into_iter()
            .filter(|&(_, mpos, frag)| self.inv_rr_right_set.contains(&(frag, mpos)))
            .collect();
        drop(self.inv_rr_right_set);
        self.clip_sites.sort_unstable_by_key(|c| c.0);
        FinalizedRearr {
            clip_sites: self.clip_sites,
            rf_pairs,
            ff_pairs,
            rr_pairs,
            inter_reads: self.inter_reads,
            local_sa: self.local_sa,
            inter_sa: self.inter_sa,
        }
    }
}

struct ChunkEvidence {
    depth: ChunkDepthBins,
    mei_members: Vec<mei::Member>,
    ins: InsSignals,
    rearr: ChunkRearrSignals,
}

struct ChunkOut {
    calls: Vec<Call>,
    normal_models: Vec<(CallModelKey, NormalModel)>,
    evidence: ChunkEvidence,
}

struct ChunkCtx<'a> {
    fasta: &'a Fasta,
    contig_name: &'a str,
    tid: usize,
    contig_ids: &'a FxHashMap<String, u32>,
    contig_len: i64,
    cfg: &'a EarlyConfig,
    est_median_depth: f64,
    downsample_keep: Option<u64>,
    mei_lib: Option<&'a mei::Library>,
    stats: &'a TileStats,
}

/// Record clips, discordant pairs, insertion anchors, and SA splits for an owned MAPQ >= 20 read.
#[allow(clippy::too_many_arguments)]
fn record_owned_mapped_signals(
    rec: &dyn noodles_sam::alignment::Record,
    ctx: &ChunkCtx<'_>,
    dec: &DecodedRecord,
    ops: &[(u8, u32)],
    ref_end: i64,
    tlen: i64,
    mate_tid_opt: Option<usize>,
    same_chr: bool,
    discordant_lim: i64,
    disc_hi_mm: bool,
    mei_members: &mut Vec<mei::Member>,
    ins: &mut InsSignals,
    rearr: &mut ChunkRearrSignals,
) -> std::io::Result<()> {
    const FIRST_SEGMENT: u16 = 0x40;

    let non_h: Vec<(u8, u32)> = ops.iter().copied().filter(|&(op, _)| op != b'H').collect();
    let l_clip_len = match non_h.first() {
        Some(&(b'S', l)) => l,
        _ => 0,
    };
    let r_clip_len = if non_h.len() > 1 {
        match non_h.last() {
            Some(&(b'S', l)) => l,
            _ => 0,
        }
    } else {
        0
    };
    if l_clip_len >= 12
        && let Some(cseq) = dec.seq.get(..l_clip_len as usize)
    {
        rearr.clip_sites.push((dec.pos, false, dec.frag));
        if cseq.len() >= 12 {
            let mut probe = [0u8; 12];
            probe.copy_from_slice(&cseq[cseq.len() - 12..]);
            ins.clips.push(InsClipSite {
                pos: dec.pos,
                ref_start: dec.pos,
                ref_end,
                is_right: false,
                has_other_clip: r_clip_len >= 10,
                frag: dec.frag,
                probe,
            });
        }
        let is_tail = cseq.iter().rev().take(14).filter(|&&b| b == b'A').count() >= 10;
        if (l_clip_len >= 20 || is_tail)
            && let Some(lib) = ctx.mei_lib
            && let Some(m) = mei::classify_clip(dec.pos, false, cseq, dec.frag, lib)
        {
            mei_members.push(m);
        }
    }
    if r_clip_len >= 12 && dec.seq.len() >= r_clip_len as usize {
        rearr.clip_sites.push((ref_end, true, dec.frag));
        let cseq = &dec.seq[dec.seq.len() - r_clip_len as usize..];
        if cseq.len() >= 12 {
            let mut probe = [0u8; 12];
            probe.copy_from_slice(&cseq[..12]);
            ins.clips.push(InsClipSite {
                pos: ref_end,
                ref_start: dec.pos,
                ref_end,
                is_right: true,
                has_other_clip: l_clip_len >= 10,
                frag: dec.frag,
                probe,
            });
        }
        let is_tail = cseq.iter().take(14).filter(|&&b| b == b'T').count() >= 10;
        if (r_clip_len >= 20 || is_tail)
            && let Some(lib) = ctx.mei_lib
            && let Some(m) = mei::classify_clip(ref_end, true, cseq, dec.frag, lib)
        {
            mei_members.push(m);
        }
    }

    if dec.flags & scan::PAIRED != 0 {
        let mate_unmapped = dec.flags & scan::MATE_UNMAPPED != 0;
        if mate_unmapped || !same_chr || tlen.abs() > 5_000 {
            let (mtid, mbin) = if mate_unmapped {
                (-1, -1)
            } else {
                let mt = mate_tid_opt.map_or(-1, |id| id as i32);
                let mb = rec
                    .mate_alignment_start()
                    .transpose()?
                    .map_or(-1, |s| ((usize::from(s) as i64 - 1) / 2_000) as i32);
                (mt, mb)
            };
            let right_facing = dec.flags & scan::REVERSE == 0;
            ins.anchors.push(InsAnchor {
                pos: if right_facing { ref_end } else { dec.pos },
                right_facing,
                mate_tid: mtid,
                mate_bin: mbin,
                frag: dec.frag,
            });
        }

        if !mate_unmapped
            && let Some(mstart) = rec.mate_alignment_start().transpose()?
        {
            let rev = dec.flags & scan::REVERSE != 0;
            let mate_rev = dec.flags & scan::MATE_REVERSE != 0;
            let mpos = usize::from(mstart) as i64 - 1;
            if same_chr {
                if !rev && mate_rev && tlen > discordant_lim && tlen <= MAX_INTRA_SPAN {
                    rearr.disc_left.push((ref_end, mpos, tlen, dec.frag, disc_hi_mm));
                } else if rev && !mate_rev && (-tlen) > discordant_lim && (-tlen) <= MAX_INTRA_SPAN {
                    rearr.disc_right_ok.push((dec.frag, dec.pos, disc_hi_mm));
                }
                if rev && !mate_rev && mpos > dec.pos + MIN_RF_SEP && mpos - dec.pos <= MAX_INTRA_SPAN {
                    rearr.rf_left.push((dec.pos, mpos, dec.frag));
                } else if !rev && mate_rev && dec.pos > mpos + MIN_RF_SEP && dec.pos - mpos <= MAX_INTRA_SPAN {
                    rearr.rf_right_ok.push((dec.frag, dec.pos, ref_end));
                }
                if !rev && !mate_rev {
                    if (mpos > dec.pos && mpos - dec.pos <= MAX_INTRA_SPAN)
                        || (mpos == dec.pos && dec.flags & FIRST_SEGMENT != 0)
                    {
                        rearr.inv_ff_left.push((ref_end, mpos, dec.frag));
                    } else if (dec.pos > mpos && dec.pos - mpos <= MAX_INTRA_SPAN)
                        || (dec.pos == mpos && dec.flags & FIRST_SEGMENT == 0)
                    {
                        rearr.inv_ff_right_ok.push((dec.frag, dec.pos, ref_end));
                    }
                }
                if rev && mate_rev {
                    if (mpos > dec.pos && mpos - dec.pos <= MAX_INTRA_SPAN)
                        || (mpos == dec.pos && dec.flags & FIRST_SEGMENT != 0)
                    {
                        rearr.inv_rr_left.push((dec.pos, mpos, dec.frag));
                    } else if (dec.pos > mpos && dec.pos - mpos <= MAX_INTRA_SPAN)
                        || (dec.pos == mpos && dec.flags & FIRST_SEGMENT == 0)
                    {
                        rearr.inv_rr_right_ok.push((dec.frag, dec.pos));
                    }
                }
            } else if let Some(mtid) = mate_tid_opt {
                rearr.inter_reads.push(InterRead {
                    tid: ctx.tid as u32,
                    pos: dec.pos,
                    ref_end,
                    is_rev: rev,
                    mate_tid: mtid as u32,
                    mate_pos: mpos,
                    mate_rev,
                    frag: dec.frag,
                });
            }
        }
    }

    if let Some(sa_str) = aln::sa_tag(rec)? {
        let rev = dec.flags & scan::REVERSE != 0;
        for sp in rearr::parse_sa_splits(
            ctx.tid as u32,
            dec.pos,
            ops,
            rev,
            &sa_str,
            ctx.contig_ids,
            dec.frag,
        ) {
            if sp.tid1 == sp.tid2 {
                rearr.local_sa.push(sp);
            } else {
                rearr.inter_sa.push(sp);
            }
        }
    }
    Ok(())
}

/// Stream primary alignments in one padded chunk through a sliding tile window (~5 kb in RAM
/// instead of buffering 500 kb–18 Mb of `RawRead`s), assembling tiles on the fly while
/// collecting chunk-level SV evidence.
fn process_chunk(
    reader: &mut AlnReader,
    header: &noodles_sam::Header,
    ctx: &ChunkCtx<'_>,
    chunk_start: i64,
    chunk_end: i64,
) -> std::io::Result<ChunkOut> {
    let fetch_lo = (chunk_start - TILE_PAD - 200).max(0);
    let fetch_hi = (chunk_end + TILE_SIZE + TILE_PAD + 200).min(ctx.contig_len);
    let region: noodles_core::Region = format!("{}:{}-{}", ctx.contig_name, fetch_lo + 1, fetch_hi)
        .parse()
        .map_err(|e| std::io::Error::other(format!("{e:?}")))?;

    let mut win_reads: std::collections::VecDeque<RawRead> = std::collections::VecDeque::with_capacity(2048);
    let mut win_small_indels: Vec<SmallIndelObs> = Vec::new();
    debug_assert!(ctx.cfg.insert_median > 0.0, "resolved insert_median must be positive");
    let max_conc_tl = (ctx.cfg.insert_median + 4.0 * ctx.cfg.insert_sigma.max(25.0)).round() as i64;
    let mut depth = ChunkDepthMaps::new(chunk_start, chunk_end, max_conc_tl);
    let mut mei_members: Vec<mei::Member> = Vec::new();
    let mut ins = InsSignals::default();
    let mut rearr = ChunkRearrSignals::default();
    let mut chunk_calls: Vec<Call> = Vec::new();
    let mut chunk_normal_models: Vec<(CallModelKey, NormalModel)> = Vec::new();
    let costs = seq::mismatch_costs();
    let mut t_start = chunk_start;
    let discordant_lim = (ctx.cfg.insert_median + 4.0 * ctx.cfg.insert_sigma) as i64;
    let signal_disc_lim = (ctx.cfg.insert_median + 4.5 * ctx.cfg.insert_sigma) as i64;
    let is_cram = reader.is_cram();
    let cram_chunk_wide = fetch_hi - fetch_lo > 2_000_000;
    let mut cram_ref_lo = (fetch_lo - 500).max(0);
    let mut cram_ref: Option<Vec<u8>> = None;

    let flush_tiles = |incoming_pos: Option<i64>,
                       t_start: &mut i64,
                       win_reads: &mut std::collections::VecDeque<RawRead>,
                       win_small_indels: &mut Vec<SmallIndelObs>,
                       chunk_calls: &mut Vec<Call>,
                       chunk_normal_models: &mut Vec<(CallModelKey, NormalModel)>| {
        while *t_start < chunk_end {
            let t_end = (*t_start + TILE_SIZE).min(ctx.contig_len);
            let lo = (*t_start - TILE_PAD).max(0);
            let hi = (t_end + TILE_PAD).min(ctx.contig_len);
            // Stop once incoming reads could still land at `pos <= hi` (needed for both tile
            // reads `pos < hi` and `small_indels` `ipos <= hi`).
            if let Some(p) = incoming_pos
                && p <= hi
            {
                break;
            }
            while win_reads.front().is_some_and(|r| r.pos < lo - 400) {
                win_reads.pop_front();
            }
            if win_reads.is_empty() {
                if let Some(p) = incoming_pos {
                    // Fast-forward over empty gaps inside wide sparse CRAM chunks.
                    let target = p - TILE_SIZE - TILE_PAD;
                    if target > *t_start {
                        let steps = ((target - *t_start) / TILE_STEP).max(1);
                        *t_start += steps * TILE_STEP;
                        continue;
                    }
                    break;
                } else {
                    break;
                }
            }
            if win_reads.front().is_some_and(|r| r.pos >= hi) {
                let first_pos = win_reads.front().unwrap().pos;
                let target = first_pos - TILE_SIZE - TILE_PAD;
                if target > *t_start {
                    let steps = ((target - *t_start) / TILE_STEP).max(1);
                    *t_start += steps * TILE_STEP;
                    continue;
                }
            }
            if !win_small_indels.is_empty() {
                win_small_indels.retain(|x| x.pos >= lo);
            }
            assemble_one_tile(
                ctx,
                *t_start,
                chunk_start,
                chunk_end,
                win_reads,
                win_small_indels,
                &costs,
                chunk_calls,
                chunk_normal_models,
            );
            *t_start += TILE_STEP;
        }
    };

    reader.query_each(header, &region, |rec| {
        let Some(dec) = decode_primary_record(rec)? else {
            return Ok(());
        };
        if !keep_downsampled_frag(dec.frag, ctx.downsample_keep) {
            return Ok(());
        }
        flush_tiles(
            Some(dec.pos),
            &mut t_start,
            &mut win_reads,
            &mut win_small_indels,
            &mut chunk_calls,
            &mut chunk_normal_models,
        );
        let mut ref_end = dec.pos + dec.seq.len() as i64;
        let mut has_signal = dec.unmapped;
        let mut has_left_clip = false;
        let mut has_right_clip = false;
        let mut left_clip_len: u16 = 0;
        let mut right_clip_len: u16 = 0;
        let mut has_indel = false;
        let mut bwa_clean_nm: u8 = 255;
        let mut has_sv_clip = dec.unmapped;
        let mut has_cigar_del = false;
        let mut read_clip_len: u16 = 0;
        let mut mate_pos: i64 = -1;
        let mut mate_same_chr = false;
        let owned = dec.pos >= chunk_start && dec.pos < chunk_end;

        if !dec.unmapped {
            let mut r = dec.pos;
            let mut q = 0usize;
            let mut max_clip = 0u32;
            let mut max_indel = 0u32;
            let mut ind_sum = 0u32;
            let mut aligned_bases = 0u32;
            let max_small_indel = ctx.cfg.min_len.saturating_sub(5).max(4) as u32;
            let mut small_cand: Option<(i64, u16, usize, usize)> = None;
            let mut small_cand_many = false;
            let ops = aln::cigar_ops(rec)?;
            let last = ops.len().saturating_sub(1);
            for (i, &(op, len)) in ops.iter().enumerate() {
                match op {
                    b'M' | b'=' | b'X' => {
                        depth.add_span(r, r + i64::from(len), dec.mapq, chunk_start, chunk_end);
                        aligned_bases = aligned_bases.saturating_add(len);
                        r += i64::from(len);
                        q += len as usize;
                    }
                    b'D' | b'N' => {
                        if op == b'D' {
                            max_indel = max_indel.max(len);
                            ind_sum = ind_sum.saturating_add(len);
                            if (4..=max_small_indel).contains(&len)
                                && q >= 20
                                && dec.seq.len().saturating_sub(q) >= 20
                            {
                                if small_cand.is_none() {
                                    small_cand = Some((r, len as u16, 0, 0));
                                } else {
                                    small_cand_many = true;
                                }
                            }
                            if len >= 15 {
                                has_cigar_del = true;
                            }
                            if len >= 5 {
                                has_signal = true;
                                has_indel = true;
                            }
                        }
                        r += i64::from(len);
                    }
                    b'I' => {
                        max_indel = max_indel.max(len);
                        ind_sum = ind_sum.saturating_add(len);
                        let q_end = q + len as usize;
                        if (4..=max_small_indel).contains(&len)
                            && q >= 20
                            && dec.seq.len().saturating_sub(q_end) >= 20
                            && q_end <= dec.seq.len()
                        {
                            if small_cand.is_none() {
                                small_cand = Some((r, 0, q, q_end));
                            } else {
                                small_cand_many = true;
                            }
                        }
                        if len >= 5 {
                            has_signal = true;
                            has_indel = true;
                        }
                        q = q_end;
                    }
                    b'S' => {
                        max_clip = max_clip.max(len);
                        let at_left = i == 0 || (i == 1 && ops[0].0 == b'H');
                        let at_right = i == last || (i + 1 == last && ops[last].0 == b'H');
                        if len >= 10 && (at_left || at_right) {
                            let qs = dec.qual.get(q..q + len as usize).unwrap_or(&[]);
                            let mean = if qs.is_empty() {
                                0.0
                            } else {
                                qs.iter().map(|&x| f64::from(x)).sum::<f64>() / qs.len() as f64
                            };
                            if mean >= 18.0 {
                                has_signal = true;
                                let cl = len.min(u32::from(u16::MAX)) as u16;
                                if at_left {
                                    has_left_clip = true;
                                    left_clip_len = cl;
                                }
                                if at_right {
                                    has_right_clip = true;
                                    right_clip_len = cl;
                                }
                            }
                        }
                        q += len as usize;
                    }
                    _ => {}
                }
            }
            ref_end = r;
            read_clip_len = max_clip.min(u32::from(u16::MAX)) as u16;
            if max_clip >= 12 || max_indel >= 30 {
                has_sv_clip = true;
            }
            let tlen = i64::from(dec.tlen);
            let mate_tid_opt = rec.mate_reference_sequence_id(header).transpose()?;
            let same_chr = mate_tid_opt == rec.reference_sequence_id(header).transpose()?;
            mate_same_chr = same_chr;
            if dec.flags & scan::PAIRED != 0 && dec.flags & scan::MATE_UNMAPPED == 0 {
                mate_pos = rec
                    .mate_alignment_start()
                    .transpose()?
                    .map_or(-1, |s| usize::from(s) as i64 - 1);
            }
            if owned
                && dec.mapq >= 20
                && dec.flags & scan::PAIRED != 0
                && dec.flags & scan::MATE_UNMAPPED == 0
                && same_chr
                && dec.flags & scan::REVERSE == 0
                && dec.flags & scan::MATE_REVERSE != 0
                && tlen > ctx.cfg.read_length.max(50)
                && tlen < max_conc_tl
            {
                depth.add_concordant_span(dec.pos, tlen);
            }
            let need_small = small_cand.is_some() && !small_cand_many;
            let need_clean_nm = dec.mapq >= 20 && max_clip < 8 && (max_indel < 12 || need_small);
            let need_disc_nm = owned
                && dec.mapq >= 20
                && dec.flags & scan::PAIRED != 0
                && dec.flags & scan::MATE_UNMAPPED == 0
                && same_chr
                && tlen.abs() > discordant_lim
                && tlen.abs() <= MAX_INTRA_SPAN;
            let mut disc_hi_mm = false;
            if need_clean_nm || need_disc_nm {
                let nm = match aln::edit_distance(rec)? {
                    Some(n) => Some(n),
                    None if is_cram => {
                        let need_fetch = match &cram_ref {
                            None => true,
                            Some(buf) => {
                                dec.pos < cram_ref_lo
                                    || ref_end > cram_ref_lo + buf.len() as i64
                            }
                        };
                        if need_fetch {
                            if cram_chunk_wide {
                                cram_ref_lo = (dec.pos - 1_000).max(0);
                                let cram_ref_hi =
                                    (ref_end.max(dec.pos + 256_000) + 1_000).min(ctx.contig_len);
                                cram_ref = Some(ctx.fasta.fetch(
                                    ctx.contig_name,
                                    cram_ref_lo,
                                    cram_ref_hi,
                                ));
                            } else {
                                cram_ref = Some(ctx.fasta.fetch(
                                    ctx.contig_name,
                                    cram_ref_lo,
                                    (fetch_hi + 500).min(ctx.contig_len),
                                ));
                            }
                        }
                        let cref = cram_ref.as_deref().unwrap();
                        Some(aln::compute_nm(dec.pos, &ops, &dec.seq, cref, cram_ref_lo))
                    }
                    None => None,
                };
                if let Some(n) = nm {
                    if need_clean_nm {
                        if max_indel < 12 {
                            bwa_clean_nm = n.clamp(0, 254) as u8;
                        }
                        if need_small
                            && n <= i64::from(ind_sum) + 2
                            && let Some((ipos, del_len, q_lo, q_hi)) = small_cand
                        {
                            win_small_indels.push(SmallIndelObs {
                                pos: ipos,
                                del_len,
                                ins_seq: dec.seq[q_lo..q_hi].to_vec(),
                                frag: dec.frag,
                            });
                        }
                    }
                    if need_disc_nm {
                        let mm = (n - i64::from(ind_sum)).max(0);
                        disc_hi_mm = mm >= 6 && mm * 20 >= i64::from(aligned_bases.max(1));
                    }
                }
            }
            if owned && dec.mapq >= 20 {
                record_owned_mapped_signals(
                    rec,
                    ctx,
                    &dec,
                    &ops,
                    ref_end,
                    tlen,
                    mate_tid_opt,
                    same_chr,
                    discordant_lim,
                    disc_hi_mm,
                    &mut mei_members,
                    &mut ins,
                    &mut rearr,
                )?;
            }
            if tlen.abs() > signal_disc_lim || dec.flags & scan::MATE_UNMAPPED != 0 || !same_chr {
                has_signal = true;
            }
        }
        if t_start < chunk_end {
            win_reads.push_back(RawRead {
                frag: dec.frag,
                name: dec.name,
                seq: dec.seq,
                qual: dec.qual,
                pos: dec.pos,
                ref_end,
                mapq: dec.mapq,
                flags: dec.flags,
                has_signal,
                has_left_clip,
                has_right_clip,
                has_indel,
                unmapped: dec.unmapped,
                bwa_clean_nm,
                has_sv_clip,
                has_cigar_del,
                tlen: dec.tlen,
                mate_pos,
                mate_same_chr,
                clip_len: read_clip_len,
                left_clip_len,
                right_clip_len,
            });
        }
        Ok(())
    })?;

    flush_tiles(
        None,
        &mut t_start,
        &mut win_reads,
        &mut win_small_indels,
        &mut chunk_calls,
        &mut chunk_normal_models,
    );
    Ok(ChunkOut {
        calls: chunk_calls,
        normal_models: chunk_normal_models,
        evidence: ChunkEvidence {
            depth: depth.into_bins(),
            mei_members,
            ins,
            rearr,
        },
    })
}

/// Assemble one active tile, align non-reference contigs, split-search overhangs, and stitch joins.
fn collect_tile_candidates(
    ctx: &ChunkCtx<'_>,
    tile_raw: &[&RawRead],
    asm_reads: &[AsmRead],
    local_ref: &[u8],
    ref_lo: i64,
    approx_depth: f64,
) -> (Vec<AlignedContig>, Vec<CandidateEvent>) {
    let ref_index = contig::build_ref_seed_index(local_ref);
    // Solid k-mers: seen by at least a quarter of the fragments the caller needs to report
    // an allele (`min_support_for`, which scales with depth in germline mode), and never
    // fewer than 2. A tile far above the contig's median depth is a collapsed repeat, so it
    // needs one more. Both bounds are relative to depth, with no fixed coverage breakpoints.
    let min_frags = ctx
        .cfg
        .min_support
        .max((ctx.cfg.min_support_fraction * ctx.est_median_depth).round() as usize);
    let collapse_factor = if ctx.cfg.somatic { 2.0 } else { 1.8 };
    let base_solid = min_frags.div_ceil(4).max(2);
    let min_solid =
        if approx_depth > collapse_factor * ctx.est_median_depth { base_solid + 1 } else { base_solid } as u32;
    let (contigs, hub_contigs, cycle_contigs) = assemble::assemble_tile(
        asm_reads,
        min_solid,
        ctx.cfg.somatic,
        local_ref,
        &ref_index,
        ctx.stats,
    );
    let mut next_cid = 1u32;
    let clip_min_frags = if ctx.cfg.somatic {
        ((0.5 * ctx.cfg.min_allele_fraction * ctx.est_median_depth).floor() as usize).max(3)
    } else {
        ((0.5 * ctx.cfg.min_support_fraction * ctx.est_median_depth).floor() as usize).max(3)
    };
    let clip_max_frags = (2.5 * ctx.est_median_depth)
        .round()
        .max((clip_min_frags * 4) as f64) as usize;
    let clip_overhangs = if ctx.cfg.emit_unknown_ins {
        contig::extract_clip_overhangs(
            tile_raw,
            local_ref,
            ref_lo,
            &mut next_cid,
            clip_min_frags,
            clip_max_frags,
        )
    } else {
        Vec::new()
    };
    if contigs.is_empty()
        && hub_contigs.is_empty()
        && cycle_contigs.is_empty()
        && clip_overhangs.is_empty()
    {
        return (Vec::new(), Vec::new());
    }

    let mut aligned_contigs: Vec<AlignedContig> = Vec::new();
    let mut candidates: Vec<CandidateEvent> = Vec::new();
    let mut overhangs: Vec<Overhang> = Vec::new();

    for (cseq, cov) in &contigs {
        if contig::is_exact_substring(cseq, local_ref, &ref_index) {
            continue;
        }
        ctx.stats.contigs_nonref.fetch_add(1, Ordering::Relaxed);
        let chain = contig::chain_contig(cseq, local_ref, &ref_index);
        let cid = next_cid;
        next_cid += 1;
        if let Some(ac) =
            contig::align_contig_from_chain(cseq, *cov, local_ref, ref_lo, &chain, cid, &mut overhangs)
        {
            for (ev, _, _) in &ac.events {
                candidates.push(ev.clone());
            }
            aligned_contigs.push(ac);
        }
    }
    let mut hub_overhangs: Vec<Overhang> = Vec::new();
    if ctx.cfg.emit_unknown_ins {
        for (cseq, cov) in &hub_contigs {
            if contig::is_exact_substring(cseq, local_ref, &ref_index) {
                continue;
            }
            let chain = contig::chain_contig(cseq, local_ref, &ref_index);
            let cid = next_cid;
            next_cid += 1;
            let _ = contig::align_contig_from_chain(
                cseq,
                *cov,
                local_ref,
                ref_lo,
                &chain,
                cid,
                &mut hub_overhangs,
            );
        }
    }
    let mut cycle_overhangs: Vec<Overhang> = Vec::new();
    for (cseq, cov) in &cycle_contigs {
        let chain = contig::chain_contig(cseq, local_ref, &ref_index);
        let cid = next_cid;
        next_cid += 1;
        let _ = contig::align_contig_from_chain(
            cseq,
            *cov,
            local_ref,
            ref_lo,
            &chain,
            cid,
            &mut cycle_overhangs,
        );
    }
    let oh_min_cov = if ctx.cfg.somatic { 1.8f32 } else { 2.5f32 };
    let mut oh_consumed = vec![false; overhangs.len()];
    for (oi, oh) in overhangs.iter().enumerate() {
        if let Some(ev) = contig::split_search_overhang(oh, ctx.contig_name, ctx.fasta, oh_min_cov) {
            if ev.dup_span.is_some() {
                ctx.stats.split_dup_candidates.fetch_add(1, Ordering::Relaxed);
            } else {
                ctx.stats.split_del_candidates.fetch_add(1, Ordering::Relaxed);
            }
            oh_consumed[oi] = true;
            candidates.push(ev);
        }
    }
    for oh in &cycle_overhangs {
        if let Some(ev) = contig::split_search_overhang(oh, ctx.contig_name, ctx.fasta, oh_min_cov)
            && let Some((ds, de)) = ev.dup_span
            && !contig::is_adjacent_tandem_copy(ctx.contig_name, ctx.fasta, ds, de)
        {
            ctx.stats.split_dup_candidates.fetch_add(1, Ordering::Relaxed);
            candidates.push(ev);
        }
    }
    debug_assert!(ctx.cfg.insert_median > 0.0, "resolved insert_median must be positive");
    let rlen_f = ctx.cfg.read_length.max(50) as f64;
    let wide_tr_max = (2.0 * ctx.cfg.insert_median).round().max(4.0 * rlen_f) as i64;
    let joined = contig::stitch_overhangs(
        &contig::OverhangSets {
            dbg: &overhangs,
            consumed: &oh_consumed,
            hub: &hub_overhangs,
            cycle: &cycle_overhangs,
            clip: &clip_overhangs,
            wide_tr_max,
        },
        local_ref,
        ref_lo,
        ctx.cfg.emit_unknown_ins,
        ctx.cfg.somatic,
    );
    let mut local_resolved = Vec::new();
    for ev in &joined {
        if let Some(ohp) = &ev.oh_pair
            && !ohp.needs_span_confirm
        {
            local_resolved.extend(contig::resolve_oh_pair_locally(
                ohp, asm_reads, local_ref, ref_lo,
            ));
        }
    }
    ctx.stats
        .join_candidates
        .fetch_add((joined.len() + local_resolved.len()) as u64, Ordering::Relaxed);
    candidates.extend(joined);
    candidates.extend(local_resolved);

    (aligned_contigs, candidates)
}

/// Assemble and verify one tile `[t_start, t_start + TILE_SIZE)` from the live sliding window.
#[allow(clippy::too_many_arguments)]
fn assemble_one_tile(
    ctx: &ChunkCtx<'_>,
    t_start: i64,
    chunk_start: i64,
    chunk_end: i64,
    win_reads: &std::collections::VecDeque<RawRead>,
    win_small_indels: &mut [SmallIndelObs],
    costs: &[f64; 256],
    chunk_calls: &mut Vec<Call>,
    chunk_normal_models: &mut Vec<(CallModelKey, NormalModel)>,
) {
    let t_end = (t_start + TILE_SIZE).min(ctx.contig_len);
    let lo = (t_start - TILE_PAD).max(0);
    let hi = (t_end + TILE_PAD).min(ctx.contig_len);
    ctx.stats.tiles_total.fetch_add(1, Ordering::Relaxed);
    let mut tile_raw: Vec<&RawRead> = Vec::with_capacity(256);
    for r in win_reads {
        if r.pos >= hi {
            break;
        }
        if r.ref_end >= lo {
            tile_raw.push(r);
        }
    }
    if tile_raw.len() < 8 {
        return;
    }
    let max_depth = (6.0 * ctx.est_median_depth).max(200.0).min(MAX_TILE_DEPTH);
    let tile_span = (hi - lo).max(1) as f64;
    // Lossless pre-merge guard: mate merging can shrink total bases by at most 2x, and every
    // mapped read with `mapq >= 10` survives `prepare_tile_reads`, so any tile whose mapped
    // `mapq >= 10` raw depth already exceeds `2 * max_depth` is guaranteed to exceed `max_depth`.
    let raw_mq10_bases: usize = tile_raw
        .iter()
        .filter(|r| !r.unmapped && r.mapq >= 10)
        .map(|r| r.seq.len())
        .sum();
    if (raw_mq10_bases as f64) / tile_span > 2.0 * max_depth {
        return;
    }
    let ref_lo = (t_start - LOCAL_REF_PAD).max(0);
    let ref_hi = (t_end + LOCAL_REF_PAD).min(ctx.contig_len);
    let local_ref = ctx.fasta.fetch(ctx.contig_name, ref_lo, ref_hi);
    if local_ref.is_empty() {
        return;
    }
    let (asm_reads, has_activity) =
        assemble::prepare_tile_reads(&tile_raw, &local_ref, ctx.cfg.all_tiles, ctx.stats);
    if !ctx.cfg.all_tiles && !has_activity {
        return;
    }
    ctx.stats.tiles_active.fetch_add(1, Ordering::Relaxed);
    let approx_depth = (asm_reads.iter().map(|r| r.seq.len()).sum::<usize>() as f64) / tile_span;
    if approx_depth > max_depth {
        return;
    }

    let (aligned_contigs, mut candidates) =
        collect_tile_candidates(ctx, &tile_raw, &asm_reads, &local_ref, ref_lo, approx_depth);
    let core_lo = (t_start - 100).max(chunk_start);
    let core_hi = (t_start + TILE_STEP + 100).min(chunk_end);
    candidates.retain(|c| c.start >= core_lo && c.start < core_hi);
    if !candidates.is_empty() {
        ctx.stats.raw_candidates.fetch_add(candidates.len() as u64, Ordering::Relaxed);
        // Partition local haplotype candidates from independent junction / `OhPair` candidates
        // BEFORE clustering so an adjacent `OhPair` or split-junction call can never bridge two
        // unrelated `LocalHap` clusters together.
        let mut local_cands: Vec<CandidateEvent> = Vec::new();
        let mut junction_cands: Vec<CandidateEvent> = Vec::new();
        for cand in candidates {
            if cand.alt.is_none() || (cand.end - cand.start) > 1_500 || cand.dup_span.is_some() {
                junction_cands.push(cand);
            } else {
                local_cands.push(cand);
            }
        }
        local_cands.sort_by_key(|c| (c.start, c.end, c.svlen));
        let mut clusters: Vec<Vec<CandidateEvent>> = Vec::new();
        for cand in local_cands {
            if let Some(last) = clusters.last_mut()
                && cand.start <= last.iter().map(|x| x.end).max().unwrap() + 250
            {
                if !last
                    .iter()
                    .any(|x| x.start == cand.start && x.end == cand.end && x.alt == cand.alt)
                {
                    last.push(cand);
                }
            } else {
                clusters.push(vec![cand]);
            }
        }
        let raw_verify = assemble::build_verify_reads(&tile_raw);
        win_small_indels.sort_unstable_by_key(|x| x.pos);
        let si_lo = win_small_indels.partition_point(|x| x.pos < lo);
        let si_end = win_small_indels.partition_point(|x| x.pos <= hi);
        let tile_si = &win_small_indels[si_lo..si_end];
        let vctx = VerifyCtx {
            tid: ctx.tid,
            contig_name: ctx.contig_name,
            fasta: ctx.fasta,
            reads: &raw_verify,
            aligned_contigs: &aligned_contigs,
            small_indels: tile_si,
            cfg: ctx.cfg,
            est_median_depth: ctx.est_median_depth,
            costs,
            mei_lib: ctx.mei_lib,
        };
        let mut dedup_junctions: Vec<CandidateEvent> = Vec::with_capacity(junction_cands.len());
        for cand in junction_cands {
            let dup = dedup_junctions.iter().any(|x| {
                x.start == cand.start
                    && x.end == cand.end
                    && x.alt == cand.alt
                    && match (&x.oh_pair, &cand.oh_pair) {
                        (Some(a), Some(b)) => a.l_brk == b.l_brk && a.r_brk == b.r_brk,
                        (None, None) => true,
                        _ => false,
                    }
            });
            if !dup {
                dedup_junctions.push(cand);
            }
        }
        for cluster in clusters {
            chunk_calls.extend(verify::verify_cluster(&vctx, &cluster, chunk_normal_models));
        }
        for cand in dedup_junctions {
            chunk_calls.extend(verify::verify_cluster(&vctx, &[cand], chunk_normal_models));
        }
    }
}

fn parse_region(spec: &str, contig_len: i64) -> (String, i64, i64) {
    if let Some((chrom, coords)) = spec.split_once(':')
        && let Some((s, e)) = coords.split_once('-')
    {
        let s = s.replace(',', "").parse::<i64>().unwrap_or(1).max(1) - 1;
        let e = e.replace(',', "").parse::<i64>().unwrap_or(contig_len).min(contig_len);
        return (chrom.to_owned(), s, e);
    }
    (spec.to_owned(), 0, contig_len)
}

type SampledBamStats = (f64, Option<(f64, f64)>, Option<i64>, Vec<i32>);

/// Quickly sample up to 24 evenly-spaced 4 kb windows across `[reg_start, reg_end)` to estimate
/// chromosome/region median depth, insert-size distribution, and read length before assembly,
/// and verify that aligned reads carry the required `NM` tag.
fn sample_bam_stats(
    reader: &mut AlnReader,
    header: &noodles_sam::Header,
    path: &Path,
    tid: usize,
    chrom: &str,
    reg_start: i64,
    reg_end: i64,
) -> std::io::Result<SampledBamStats> {
    let span = (reg_end - reg_start).max(1);
    let win_len = 4_000i64.min(span);
    let windows: Vec<(i64, i64)> = if let Some(sparse_wins) =
        reader.cram_sparse_sample_windows(tid, reg_start, reg_end, win_len, 24, CHUNK_SIZE)
    {
        sparse_wins
    } else {
        let n_wins = if span <= win_len { 1 } else { 24.min((span / win_len) as usize) };
        (0..n_wins)
            .map(|wi| {
                let ws = if n_wins == 1 {
                    reg_start
                } else {
                    reg_start + ((span - win_len) * wi as i64) / (n_wins as i64 - 1)
                };
                (ws, (ws + win_len).min(reg_end))
            })
            .collect()
    };
    let mut depths: Vec<f64> = Vec::with_capacity(windows.len());
    let mut tlens: Vec<i64> = Vec::new();
    let mut rlens: Vec<i64> = Vec::new();
    let mut mapped_checked = 0usize;
    let mut nm_present = 0usize;
    for (ws, we) in windows {
        let region: noodles_core::Region = format!("{chrom}:{}-{}", ws + 1, we)
            .parse()
            .map_err(|e| std::io::Error::other(format!("{e:?}")))?;
        let mut bases = 0usize;
        reader.query_each(header, &region, |rec| {
            let flags = u16::from(rec.flags()?);
            if flags & (scan::UNMAPPED | scan::SECONDARY | scan::SUPPLEMENTARY | scan::DUPLICATE | scan::QC_FAIL) != 0 {
                return Ok(());
            }
            if mapped_checked < 200 {
                mapped_checked += 1;
                if aln::edit_distance(rec)?.is_some() {
                    nm_present += 1;
                }
            }
            let rlen = rec.sequence().len();
            bases += rlen;
            if rlens.len() < 4096 {
                rlens.push(rlen as i64);
            }
            let mapq = rec.mapping_quality().transpose()?.map_or(255, u8::from);
            if mapq >= 20
                && flags & scan::PAIRED != 0
                && flags & scan::REVERSE == 0
                && flags & scan::MATE_REVERSE != 0
                && tlens.len() < 4096
            {
                let tl = i64::from(rec.template_length()?);
                if (50..=2_000).contains(&tl) {
                    tlens.push(tl);
                }
            }
            Ok(())
        })?;
        let d = bases as f64 / (we - ws).max(1) as f64;
        if d >= 0.5 {
            depths.push(d);
        }
    }
    if !reader.is_cram() && mapped_checked >= 20 && nm_present == 0 {
        return Err(std::io::Error::other(format!(
            "alignment file {} has no NM tags on mapped reads (checked {mapped_checked} reads); svx requires NM tags (e.g. from bwa mem, minimap2, or `samtools calmd`)",
            path.display()
        )));
    }
    depths.sort_by(f64::total_cmp);
    let est_depth = if depths.is_empty() { 30.0 } else { depths[depths.len() / 2] };
    let (est_insert, est_cdf) = if tlens.len() >= 100 {
        tlens.sort_unstable();
        let med = tlens[tlens.len() / 2] as f64;
        let mut devs: Vec<f64> = tlens.iter().map(|&t| (t as f64 - med).abs()).collect();
        devs.sort_by(f64::total_cmp);
        let sigma = (1.4826 * devs[devs.len() / 2]).max(25.0);
        let cdf: Vec<i32> = tlens.iter().map(|&t| t as i32).collect();
        (Some((med, sigma)), cdf)
    } else {
        (None, Vec::new())
    };
    let est_rlen = if !rlens.is_empty() {
        rlens.sort_unstable();
        Some(rlens[rlens.len() / 2])
    } else {
        None
    };
    Ok((est_depth, est_insert, est_rlen, est_cdf))
}

pub fn run(cfg: EarlyConfig) -> std::io::Result<()> {
    let started = Instant::now();
    let fasta = Fasta::open(&cfg.reference)?;
    let shared_repo = if let Some(r) = AlnReader::open_shared_repo(&cfg.bam, &cfg.reference)? {
        Some(r)
    } else if let Some(nb) = &cfg.normal_bam {
        AlnReader::open_shared_repo(nb, &cfg.reference)?
    } else {
        None
    };
    let mut reader = AlnReader::open_with_shared_repo(&cfg.bam, shared_repo.clone(), &cfg.reference)?;
    let header = reader.read_header()?;
    let contigs: Vec<(String, u64)> = header
        .reference_sequences()
        .iter()
        .map(|(n, rs)| (n.to_string(), usize::from(rs.length()) as u64))
        .collect();

    let mei_lib = if cfg.no_mei {
        None
    } else if let Some(path) = &cfg.mei_library {
        Some(mei::Library::load(path)?)
    } else {
        Some(mei::Library::human())
    };

    let targets: Vec<(usize, String, i64, i64, i64)> = if let Some(ref region) = cfg.region {
        let target_chrom = region.split(':').next().unwrap_or(region);
        let (tid, contig_len) = contigs
            .iter()
            .enumerate()
            .find(|(_, (n, _))| n == target_chrom)
            .map(|(i, (_, l))| (i, *l as i64))
            .ok_or_else(|| std::io::Error::other(format!("contig not found in BAM/CRAM: {target_chrom}")))?;
        if !fasta.has_contig(target_chrom) {
            return Err(std::io::Error::other(format!(
                "contig not found in reference FASTA: {target_chrom}"
            )));
        }
        let (chrom, reg_start, reg_end) = parse_region(region, contig_len);
        vec![(tid, chrom, reg_start, reg_end, contig_len)]
    } else {
        let mut list = Vec::new();
        for (tid, (name, len)) in contigs.iter().enumerate() {
            let contig_len = *len as i64;
            if contig_len <= 0 || !fasta.has_contig(name) {
                continue;
            }
            let r: noodles_core::Region = format!("{name}:1-{contig_len}")
                .parse()
                .map_err(|e| std::io::Error::other(format!("{e:?}")))?;
            if !reader.has_records(&header, &r)? {
                continue;
            }
            list.push((tid, name.clone(), 0, contig_len, contig_len));
        }
        list
    };

    let contig_ids: FxHashMap<String, u32> = contigs
        .iter()
        .enumerate()
        .map(|(i, (n, _))| (n.clone(), i as u32))
        .collect();

    let mut fallback_insert: Option<(f64, f64)> = None;
    let mut fallback_rlen: Option<i64> = None;
    let mut fallback_cdf: Vec<i32> = Vec::new();
    let mut calls_by_tid: FxHashMap<usize, Vec<Call>> = FxHashMap::default();
    let mut bnd_data_all: Vec<ContigBndData> = Vec::new();

    for (tid, chrom, reg_start, reg_end, contig_len) in &targets {
        let (calls, bnd_data) = run_region(
            &cfg,
            &fasta,
            shared_repo.as_ref(),
            &mut reader,
            &header,
            mei_lib.as_ref(),
            *tid,
            chrom,
            &contig_ids,
            *reg_start,
            *reg_end,
            *contig_len,
            &mut fallback_insert,
            &mut fallback_rlen,
            &mut fallback_cdf,
        )?;
        calls_by_tid.entry(*tid).or_default().extend(calls);
        if targets.len() >= 2 {
            bnd_data_all.push(bnd_data);
        }
        if let Some(repo) = &shared_repo {
            repo.clear();
        }
        #[cfg(all(target_os = "linux", target_env = "gnu"))]
        {
            unsafe extern "C" {
                fn malloc_trim(pad: usize) -> std::ffi::c_int;
            }
            // Return freed contig buffers/arenas to the OS between chromosomes.
            unsafe {
                malloc_trim(0);
            }
        }
    }

    let (ins_med, ins_sig, rlen) = cfg.resolved_library(fallback_insert, fallback_rlen);

    // Call interchromosomal translocations (`BND`) across all processed contigs.
    let mut bnd_pass_events = 0usize;
    if targets.len() >= 2 {
        let bnd_params = cfg.to_call_params(ins_med, ins_sig, rlen);
        let mut bnd_calls = rearr::call_bnd(
            &bnd_data_all,
            &contigs,
            &fasta,
            &mut reader,
            &header,
            shared_repo.as_ref(),
            &bnd_params,
        )?;
        if let Some(repo) = &shared_repo {
            repo.clear();
        }
        if let Some(normal_bam) = &cfg.normal_bam {
            let reach = (ins_med + 4.0 * ins_sig).max(400.0) as i64;
            rearr::filter_bnds_with_normal(
                &mut bnd_calls,
                &contigs,
                normal_bam,
                shared_repo.as_ref(),
                &cfg.reference,
                reach,
            )?;
            if let Some(repo) = &shared_repo {
                repo.clear();
            }
        }
        bnd_pass_events = bnd_calls.iter().filter(|(_, c)| c.filters.is_empty()).count() / 2;
        let mut bnd_bps_by_tid: FxHashMap<usize, Vec<i64>> = FxHashMap::default();
        for (tid, c) in bnd_calls {
            if c.filters.is_empty() {
                bnd_bps_by_tid.entry(tid).or_default().push(c.start);
            }
            calls_by_tid.entry(tid).or_default().push(c);
        }
        for (tid, bps) in bnd_bps_by_tid {
            if let Some(list) = calls_by_tid.get_mut(&tid) {
                list.retain(|c| {
                    !(c.kind == Kind::Ins
                        && c.alt.is_none()
                        && c.svlen == 0
                        && bps.iter().any(|&p| (p - c.start).abs() <= 300))
                });
            }
        }
    }

    let max_bridge = (ins_med + 3.0 * ins_sig).clamp(400.0, 1_500.0) as i64;
    rearr::filter_transitive_shadows(&mut calls_by_tid, &contig_ids, max_bridge);

    let mut w = BufWriter::new(File::create(&cfg.out)?);
    vcf::header(&mut w, &contigs, &cfg.sample)?;
    let mut call_id = 0usize;
    let mut total_calls = 0usize;
    let mut total_pass = 0usize;
    let mut written_tids: FxHashSet<usize> = FxHashSet::default();

    for (tid, chrom, _, _, _) in &targets {
        if !written_tids.insert(*tid) {
            continue;
        }
        let Some(mut calls) = calls_by_tid.remove(tid) else {
            continue;
        };
        calls.sort_by_cached_key(|c| (c.tid, vcf::emitted_pos(c, chrom, &fasta), c.end));
        total_calls += calls.len();
        total_pass += calls.iter().filter(|c| c.filters.is_empty()).count();
        for c in &calls {
            vcf::record(&mut w, c, chrom, &fasta, call_id)?;
            call_id += 1;
        }
    }

    if targets.len() > 1 {
        eprintln!(
            "[{:>6.1}s] svx done ({} contigs, {bnd_pass_events} PASS BND events): wrote {total_calls} calls ({total_pass} PASS)",
            started.elapsed().as_secs_f64(),
            targets.len(),
        );
    }
    Ok(())
}

struct ContigAccum {
    calls: Vec<Call>,
    normal_models: FxHashMap<CallModelKey, NormalModel>,
    ev: ContigEvidence,
    low_mq_depth: Vec<u32>,
    span_cnt: Vec<u32>,
    span_tlen_sum: Vec<u64>,
    mei_members: Vec<mei::Member>,
    ins: InsSignals,
    rearr: ContigRearrAccum,
    err: Option<std::io::Error>,
}

impl ContigAccum {
    fn new(tid: usize, max_bin: usize) -> Self {
        let mut ev = ContigEvidence { tid, ..Default::default() };
        ev.depth.resize(max_bin, 0);
        Self {
            calls: Vec::new(),
            normal_models: FxHashMap::default(),
            ev,
            low_mq_depth: vec![0; max_bin],
            span_cnt: vec![0; max_bin],
            span_tlen_sum: vec![0; max_bin],
            mei_members: Vec::new(),
            ins: InsSignals::default(),
            rearr: ContigRearrAccum::default(),
            err: None,
        }
    }

    fn merge(&mut self, co: ChunkOut) {
        self.calls.extend(co.calls);
        for (key, model) in co.normal_models {
            self.normal_models.entry(key).or_insert(model);
        }
        for (b, v) in co.evidence.depth.mq20 {
            if b < self.ev.depth.len() {
                self.ev.depth[b] = self.ev.depth[b].saturating_add(v);
            }
        }
        for (b, v) in co.evidence.depth.low_mq {
            if b < self.low_mq_depth.len() {
                self.low_mq_depth[b] = self.low_mq_depth[b].saturating_add(v);
            }
        }
        for (b, (cnt, tsum)) in co.evidence.depth.span {
            if b < self.span_cnt.len() {
                self.span_cnt[b] = self.span_cnt[b].saturating_add(cnt);
                self.span_tlen_sum[b] = self.span_tlen_sum[b].saturating_add(tsum);
            }
        }
        self.mei_members.extend(co.evidence.mei_members);
        self.ins.extend(co.evidence.ins);
        self.rearr.merge(co.evidence.rearr);
    }
}

/// Fetch `MAPQ >= 20` primary read spans ONLY over the merged breakpoint windows actually
/// queried by `annotate_and_genotype` for direct calls, avoiding storing a `Span` for every
/// read on the chromosome (which otherwise takes 1–8 GB on `chr1`). Parallelizes across
/// `cfg.threads` when multiple merged windows are present.
#[allow(clippy::too_many_arguments)]
fn fetch_spans_for_windows(
    cfg: &EarlyConfig,
    shared_repo: Option<&aln::RefRepo>,
    reader: &mut AlnReader,
    header: &noodles_sam::Header,
    chrom: &str,
    reg_start: i64,
    reg_end: i64,
    downsample_keep: Option<u64>,
    windows: &mut Vec<(i64, i64)>,
) -> std::io::Result<Vec<ScanSpan>> {
    windows.retain(|&(a, b)| b > a);
    if windows.is_empty() {
        return Ok(Vec::new());
    }
    windows.sort_unstable();
    let mut merged: Vec<(i64, i64)> = Vec::new();
    for &(a, b) in windows.iter() {
        if let Some(last) = merged.last_mut()
            && a <= last.1 + 4_000
        {
            last.1 = last.1.max(b);
        } else {
            merged.push((a, b));
        }
    }
    let fetch_one = |rdr: &mut AlnReader,
                     hdr: &noodles_sam::Header,
                     w_lo: i64,
                     w_hi: i64,
                     prev_hi: i64,
                     out: &mut Vec<ScanSpan>|
     -> std::io::Result<()> {
        let region: noodles_core::Region = format!("{chrom}:{}-{}", w_lo + 1, w_hi.max(w_lo + 1))
            .parse()
            .map_err(|e| std::io::Error::other(format!("{e:?}")))?;
        rdr.query_each(hdr, &region, |rec| {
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
            let mapq = rec.mapping_quality().transpose()?.map_or(255, u8::from);
            if mapq < 20 {
                return Ok(());
            }
            let Some(start) = rec.alignment_start().transpose()? else {
                return Ok(());
            };
            let pos = usize::from(start) as i64 - 1;
            if pos < reg_start || pos >= reg_end || pos < prev_hi {
                return Ok(());
            }
            let mut ref_end = pos;
            for (op, len) in aln::cigar_ops(rec)? {
                if matches!(op, b'M' | b'=' | b'X' | b'D' | b'N') {
                    ref_end += i64::from(len);
                }
            }
            let frag = rec
                .name()
                .map_or_else(|| scan::frag_id(&[]), |n| scan::frag_id(AsRef::<[u8]>::as_ref(n)));
            if !keep_downsampled_frag(frag, downsample_keep) {
                return Ok(());
            }
            out.push(ScanSpan { start: pos, end: ref_end, frag });
            Ok(())
        })
    };

    let n_threads = cfg.threads.max(1).min(merged.len());
    let mut spans: Vec<ScanSpan> = if n_threads <= 1 || merged.len() < 4 {
        let mut out = Vec::new();
        for (i, &(w_lo, w_hi)) in merged.iter().enumerate() {
            let prev_hi = if i == 0 { i64::MIN } else { merged[i - 1].1 };
            fetch_one(reader, header, w_lo, w_hi, prev_hi, &mut out)?;
        }
        out
    } else {
        let next_idx = std::sync::atomic::AtomicUsize::new(0);
        let merged_ref = &merged;
        let out_mu: std::sync::Mutex<Result<Vec<ScanSpan>, std::io::Error>> =
            std::sync::Mutex::new(Ok(Vec::new()));
        std::thread::scope(|scope| {
            for _ in 0..n_threads {
                scope.spawn(|| {
                    let mut t_reader = match AlnReader::open_with_shared_repo(
                        &cfg.bam,
                        shared_repo.cloned(),
                        &cfg.reference,
                    ) {
                        Ok(r) => r,
                        Err(e) => {
                            let mut g = out_mu.lock().unwrap();
                            if g.is_ok() {
                                *g = Err(e);
                            }
                            return;
                        }
                    };
                    let t_header = match t_reader.read_header() {
                        Ok(h) => h,
                        Err(e) => {
                            let mut g = out_mu.lock().unwrap();
                            if g.is_ok() {
                                *g = Err(e);
                            }
                            return;
                        }
                    };
                    let mut local = Vec::new();
                    loop {
                        let i = next_idx.fetch_add(1, Ordering::Relaxed);
                        if i >= merged_ref.len() {
                            break;
                        }
                        let (w_lo, w_hi) = merged_ref[i];
                        let prev_hi = if i == 0 { i64::MIN } else { merged_ref[i - 1].1 };
                        if let Err(e) =
                            fetch_one(&mut t_reader, &t_header, w_lo, w_hi, prev_hi, &mut local)
                        {
                            let mut g = out_mu.lock().unwrap();
                            if g.is_ok() {
                                *g = Err(e);
                            }
                            return;
                        }
                    }
                    let mut g = out_mu.lock().unwrap();
                    if let Ok(all) = g.as_mut() {
                        all.extend(local);
                    }
                });
            }
        });
        out_mu.into_inner().unwrap()?
    };
    spans.sort_unstable_by_key(|s| (s.start, s.end));
    Ok(spans)
}

#[allow(clippy::too_many_arguments)]
fn run_region(
    base_cfg: &EarlyConfig,
    fasta: &Fasta,
    shared_repo: Option<&aln::RefRepo>,
    reader: &mut AlnReader,
    header: &noodles_sam::Header,
    mei_lib: Option<&mei::Library>,
    tid: usize,
    chrom: &str,
    contig_ids: &FxHashMap<String, u32>,
    reg_start: i64,
    reg_end: i64,
    contig_len: i64,
    fallback_insert: &mut Option<(f64, f64)>,
    fallback_rlen: &mut Option<i64>,
    fallback_cdf: &mut Vec<i32>,
) -> std::io::Result<(Vec<Call>, ContigBndData)> {
    let started = Instant::now();
    let prof = std::env::var_os("SVX_PROFILE").is_some();
    let mut cfg = base_cfg.clone();
    let (raw_est_median_depth, est_insert, est_rlen, est_cdf) =
        sample_bam_stats(reader, header, &cfg.bam, tid, chrom, reg_start, reg_end)?;
    let (est_median_depth, downsample_keep) = if raw_est_median_depth > MAX_TILE_DEPTH {
        let thresh = ((DOWNSAMPLE_TARGET_DEPTH / raw_est_median_depth) * DOWNSAMPLE_MOD as f64)
            .round()
            .clamp(1.0, (DOWNSAMPLE_MOD - 1) as f64) as u64;
        (DOWNSAMPLE_TARGET_DEPTH, Some(thresh))
    } else {
        (raw_est_median_depth, None)
    };
    let t_stats = started.elapsed().as_secs_f64();
    if let Some(ins) = est_insert {
        *fallback_insert = Some(ins);
    }
    if let Some(rl) = est_rlen {
        *fallback_rlen = Some(rl);
    }
    if !est_cdf.is_empty() {
        *fallback_cdf = est_cdf.clone();
    }
    let (ins_med, ins_sig, rlen) =
        cfg.resolved_library(est_insert.or(*fallback_insert), est_rlen.or(*fallback_rlen));
    cfg.insert_median = ins_med;
    cfg.insert_sigma = ins_sig;
    cfg.insert_cdf = if !est_cdf.is_empty() { est_cdf } else { fallback_cdf.clone() };
    cfg.read_length = rlen;

    let chunks: Vec<(i64, i64)> = if let Some(cram_chunks) =
        reader.cram_chunks(tid, reg_start, reg_end, CHUNK_SIZE, TILE_SIZE + TILE_PAD + 200)
    {
        cram_chunks
    } else {
        let mut list = Vec::new();
        let mut s = reg_start;
        while s < reg_end {
            let e = (s + CHUNK_SIZE).min(reg_end);
            list.push((s, e));
            s = e;
        }
        list
    };
    let n_threads = cfg.threads.max(1).min(chunks.len().max(1));
    let stats = TileStats::default();
    let next_chunk = AtomicU64::new(0);
    let aborted = std::sync::atomic::AtomicBool::new(false);
    let max_bin = (contig_len / BIN) as usize + 1;
    let accum = std::sync::Mutex::new(ContigAccum::new(tid, max_bin));

    let chunk_ctx = ChunkCtx {
        fasta,
        contig_name: chrom,
        tid,
        contig_ids,
        contig_len,
        cfg: &cfg,
        est_median_depth,
        downsample_keep,
        mei_lib,
        stats: &stats,
    };

    let thread_finish_secs = std::sync::Mutex::new(Vec::<(f64, usize, i64)>::new());
    std::thread::scope(|scope| {
        for _ in 0..n_threads {
            scope.spawn(|| {
                let mut t_reader = match AlnReader::open_with_shared_repo(
                    &cfg.bam,
                    shared_repo.cloned(),
                    &cfg.reference,
                ) {
                    Ok(r) => r,
                    Err(e) => {
                        let mut acc = accum.lock().unwrap();
                        if acc.err.is_none() {
                            acc.err = Some(e);
                        }
                        aborted.store(true, Ordering::Relaxed);
                        return;
                    }
                };
                let t_header = match t_reader.read_header() {
                    Ok(h) => h,
                    Err(e) => {
                        let mut acc = accum.lock().unwrap();
                        if acc.err.is_none() {
                            acc.err = Some(e);
                        }
                        aborted.store(true, Ordering::Relaxed);
                        return;
                    }
                };
                let mut n_done = 0usize;
                let mut max_chunk_span = 0i64;
                loop {
                    if aborted.load(Ordering::Relaxed) {
                        break;
                    }
                    let idx = next_chunk.fetch_add(1, Ordering::Relaxed) as usize;
                    if idx >= chunks.len() {
                        break;
                    }
                    let (cs, ce) = chunks[idx];
                    n_done += 1;
                    max_chunk_span = max_chunk_span.max(ce - cs);
                    match process_chunk(&mut t_reader, &t_header, &chunk_ctx, cs, ce) {
                        Ok(co) => {
                            accum.lock().unwrap().merge(co);
                        }
                        Err(e) => {
                            let mut acc = accum.lock().unwrap();
                            if acc.err.is_none() {
                                acc.err = Some(e);
                            }
                            aborted.store(true, Ordering::Relaxed);
                            break;
                        }
                    }
                }
                if prof {
                    thread_finish_secs
                        .lock()
                        .unwrap()
                        .push((started.elapsed().as_secs_f64(), n_done, max_chunk_span));
                }
            });
        }
    });
    let t_chunks = started.elapsed().as_secs_f64();

    let acc = accum.into_inner().unwrap();
    if let Some(e) = acc.err {
        return Err(e);
    }
    let ContigAccum {
        calls: mut all_calls,
        normal_models: normal_model_map,
        mut ev,
        low_mq_depth,
        span_cnt,
        span_tlen_sum,
        mei_members,
        ins: mut ins_signals,
        rearr: rearr_accum,
        err: _,
    } = acc;
    let rearr = rearr_accum.finalize(&mut ev);
    let t_finalize = started.elapsed().as_secs_f64();
    let median_depth = ev.median_depth();

    // Mark speculative `OhPair` insertions that fail contig-wide spanning-pair confirmation as
    // `span_unconfirmed` (filtered as `SpanUnconfirmed` in `filter::apply_contig_filters`) so they
    // remain visible in the VCF and miss funnel without ever winning deduplication over a
    // confirmed call.
    let mut oh_span_unconf = 0usize;
    if !span_cnt.is_empty() {
        for c in &mut all_calls {
            if let Some(pos) = c.span_confirm_pos
                && !span_confirmed(pos, &span_cnt, &span_tlen_sum, &ev.depth, median_depth, &cfg)
            {
                c.span_unconfirmed = true;
                oh_span_unconf += 1;
            }
        }
    }

    all_calls.sort_by(|a, b| {
        a.start
            .cmp(&b.start)
            .then_with(|| a.span_unconfirmed.cmp(&b.span_unconfirmed))
            .then_with(|| b.qual.total_cmp(&a.qual))
            .then_with(|| b.frags.len().cmp(&a.frags.len()))
    });
    let mut dedup_calls: Vec<Call> = Vec::new();
    for c in all_calls {
        let dup = dedup_calls.iter_mut().rev().take(16).find(|o| {
            o.kind == c.kind
                && (o.start - c.start).abs() <= 150
                && (o.end - c.end).abs() <= 150
                && (o.svlen == c.svlen || (o.svlen != 0 && c.svlen != 0 && call::similar(o.svlen, c.svlen, 0.85)))
        });
        if let Some(o) = dup {
            let c_better = (o.span_unconfirmed && !c.span_unconfirmed)
                || (o.span_unconfirmed == c.span_unconfirmed
                    && (c.frags.len() > o.frags.len()
                        || (c.frags.len() == o.frags.len() && c.qual > o.qual)));
            if c_better {
                *o = c;
            }
        } else {
            dedup_calls.push(c);
        }
    }

    // Attach fitting spanning discordant pairs (`ev.pairs`) to assembled deletions >= 500 bp.
    if !ev.pairs.is_empty() {
        ev.pairs
            .sort_unstable_by_key(|p| (p.left_end, p.right_start, p.tlen, p.frag));
        let reach = (cfg.insert_median + 4.0 * cfg.insert_sigma) as i64;
        for c in &mut dedup_calls {
            if c.kind != Kind::Del || -c.svlen < 500 {
                continue;
            }
            let lo = ev.pairs.partition_point(|p| p.left_end < c.start - reach);
            let mut pe_frags: FxHashSet<u64> = FxHashSet::default();
            for pr in &ev.pairs[lo..] {
                if pr.left_end > c.start + 30 {
                    break;
                }
                if matches_del_pair(pr.left_end, pr.right_start, pr.tlen, c.start, c.end, reach, &cfg) {
                    pe_frags.insert(pr.frag);
                    c.frags.insert(pr.frag);
                }
            }
            if !pe_frags.is_empty() {
                c.pairs = pe_frags.len() as u32;
                if c.origin != CallOrigin::LocalHap {
                    (c.gt, c.gq, c.qual) =
                        call::genotype_for(c.frags.len() as u32, c.ref_reads, cfg.somatic);
                }
            }
        }
    }
    // Attach fitting outward-facing `RF` pairs to assembled large tandem duplications (`DUP >= 500 bp`).
    if !rearr.rf_pairs.is_empty() {
        let reach = (cfg.insert_median + 4.0 * cfg.insert_sigma).max(400.0) as i64;
        for c in &mut dedup_calls {
            if c.kind != Kind::Dup || c.svlen < 500 {
                continue;
            }
            let mut pe_frags: FxHashSet<u64> = FxHashSet::default();
            for &(p1, p2, frag) in &rearr.rf_pairs {
                if matches_rf_pair(p1, p2, c.start, c.end, reach) {
                    pe_frags.insert(frag);
                    c.frags.insert(frag);
                }
            }
            if !pe_frags.is_empty() {
                c.pairs = pe_frags.len() as u32;
                (c.gt, c.gq, c.qual) =
                    call::genotype_for(c.frags.len() as u32, c.ref_reads, cfg.somatic);
            }
        }
    }

    let call_params = cfg.to_call_params(cfg.insert_median, cfg.insert_sigma, cfg.read_length);
    let noise = call::DepthNoise::new(&ev);
    if std::env::var_os("SVX_DEBUG_NOISE").is_some() {
        eprintln!("NOISE {chrom} {:?}", noise.debug_grid());
    }
    let mut iu_anchors: Vec<InsAnchor> = ins_signals
        .anchors
        .iter()
        .copied()
        .filter(|a| a.mate_tid != tid as i32)
        .collect();
    iu_anchors.sort_unstable_by_key(|a| a.pos);

    {
        let fctx = ContigFilterCtx {
            chrom,
            fasta,
            ev: &ev,
            noise: &noise,
            low_mq_depth: &low_mq_depth,
            median_depth,
            iu_anchors: &iu_anchors,
            params: &call_params,
            cfg: &cfg,
        };
        call::annotate_and_genotype(&mut dedup_calls, &ev, chrom, fasta, &call_params);
        filter::apply_contig_filters(&mut dedup_calls, &fctx);
    }
    let t_filter_asm = started.elapsed().as_secs_f64();

    // Supplement with MEI, pair-only DEL, large DUP/INV, and bilateral discordant-mate <INS>.
    let mut direct_calls = match mei_lib {
        Some(lib) => mei::calls_from_members(tid, chrom, mei_members, lib, fasta, cfg.mei_symbolic, None),
        None => {
            drop(mei_members);
            Vec::new()
        }
    };
    direct_calls.extend(call::candidates(&ev, &call_params));
    direct_calls.extend(rearr::call_intra(
        tid,
        chrom,
        fasta,
        &ev,
        &low_mq_depth,
        &rearr.clip_sites,
        rearr.rf_pairs,
        rearr.ff_pairs,
        rearr.rr_pairs,
        &rearr.local_sa,
        &dedup_calls,
        &call_params,
    ));
    let mut disc_span_unconf = 0usize;
    if cfg.emit_unknown_ins {
        let (disc_calls, n_rej) = disc_mate_ins_calls(
            tid,
            chrom,
            fasta,
            &ev,
            &low_mq_depth,
            &span_cnt,
            &span_tlen_sum,
            median_depth,
            &ins_signals.anchors,
            &mut ins_signals.clips,
            &dedup_calls,
            &cfg,
        );
        disc_span_unconf = n_rej;
        direct_calls.extend(disc_calls);
    }
    // Free per-contig anchor/clip/span buffers before targeted breakpoint span fetch.
    drop(ins_signals);
    drop(span_cnt);
    drop(span_tlen_sum);

    let mut span_windows: Vec<(i64, i64)> = Vec::new();
    const SPAN_PAD: i64 = 4_100;
    for c in &direct_calls {
        if !c.origin.is_assembled() {
            span_windows.push(((c.start - SPAN_PAD).max(reg_start), (c.start + SPAN_PAD).min(reg_end)));
            if c.end != c.start {
                span_windows.push(((c.end - SPAN_PAD).max(reg_start), (c.end + SPAN_PAD).min(reg_end)));
            }
        }
    }
    let t_direct_call = started.elapsed().as_secs_f64();
    let n_span_wins = span_windows.len();
    ev.spans = fetch_spans_for_windows(
        &cfg,
        shared_repo,
        reader,
        header,
        chrom,
        reg_start,
        reg_end,
        downsample_keep,
        &mut span_windows,
    )?;
    let t_fetch_spans = started.elapsed().as_secs_f64();
    let n_spans = ev.spans.len();
    {
        let fctx = ContigFilterCtx {
            chrom,
            fasta,
            ev: &ev,
            noise: &noise,
            low_mq_depth: &low_mq_depth,
            median_depth,
            iu_anchors: &iu_anchors,
            params: &call_params,
            cfg: &cfg,
        };
        call::annotate_and_genotype(&mut direct_calls, &ev, chrom, fasta, &call_params);
        filter::apply_contig_filters(&mut direct_calls, &fctx);
    }

    let mut added_direct = 0usize;
    for d in direct_calls {
        let already = dedup_calls.iter().any(|a| {
            if a.kind != d.kind {
                return false;
            }
            if d.svlen == 0 {
                a.filters.is_empty() && (a.start - d.start).abs() <= 250
            } else if matches!(d.kind, Kind::Del | Kind::Dup | Kind::Inv) {
                let both_close = (a.start - d.start).abs() <= 500 && (a.end - d.end).abs() <= 500;
                let same_event_ovl = a.start - 200 <= d.end
                    && d.start - 200 <= a.end
                    && a.svlen != 0
                    && call::similar(a.svlen, d.svlen, 0.70);
                both_close || same_event_ovl
            } else {
                !a.span_unconfirmed
                    && a.start - 200 <= d.end
                    && d.start - 200 <= a.end
                    && a.svlen != 0
                    && (a.filters.is_empty() || call::similar(a.svlen, d.svlen, 0.7))
            }
        });
        if !already {
            if d.filters.is_empty() {
                added_direct += 1;
            }
            dedup_calls.push(d);
        }
    }

    let resolved_ins: Vec<i64> = dedup_calls
        .iter()
        .filter(|c| c.filters.is_empty() && c.kind == Kind::Ins && c.svlen > 0)
        .map(|c| c.start)
        .collect();
    let rearr_bps: Vec<i64> = dedup_calls
        .iter()
        .filter(|c| c.filters.is_empty() && matches!(c.kind, Kind::Inv | Kind::Dup))
        .flat_map(|c| [c.start, c.end])
        .collect();
    dedup_calls.retain(|c| {
        if c.is_unknown_ins() {
            !resolved_ins.iter().any(|&p| (p - c.start).abs() <= 250)
                && !rearr_bps.iter().any(|&p| (p - c.start).abs() <= 300)
        } else {
            true
        }
    });

    if let Some(normal_bam) = &cfg.normal_bam {
        let costs = seq::mismatch_costs();
        normal::filter_calls_with_normal(
            &mut dedup_calls,
            &normal_model_map,
            normal_bam,
            shared_repo,
            chrom,
            contig_len,
            fasta,
            &cfg,
            &costs,
        )?;
    }
    let bnd_data = rearr::summarize_contig_bnd(
        tid,
        median_depth,
        downsample_keep,
        rearr.inter_reads,
        rearr.inter_sa,
    );
    for c in &mut dedup_calls {
        c.release_frags();
    }
    let t_done = started.elapsed().as_secs_f64();
    if prof {
        let mut fins = thread_finish_secs.into_inner().unwrap();
        fins.sort_by(|a, b| a.0.total_cmp(&b.0));
        let t_first = fins.first().map_or(0.0, |x| x.0);
        let t_last = fins.last().map_or(0.0, |x| x.0);
        eprintln!(
            "PROFILE {chrom}: stats={t_stats:.2}s chunks={:.2}s (first={t_first:.2}s last={t_last:.2}s gap={:.2}s, n_chunks={}) finalize={:.2}s filter_asm={:.2}s direct_call={:.2}s fetch_spans={:.2}s (wins={n_span_wins} spans={n_spans}) tail={:.2}s total={t_done:.2}s",
            t_chunks - t_stats,
            t_last - t_first,
            chunks.len(),
            t_finalize - t_chunks,
            t_filter_asm - t_finalize,
            t_direct_call - t_filter_asm,
            t_fetch_spans - t_direct_call,
            t_done - t_fetch_spans,
        );
    }

    let pass = dedup_calls.iter().filter(|c| c.filters.is_empty()).count();
    let pairs_seen = stats.pairs_seen.load(Ordering::Relaxed);
    let pairs_merged = stats.pairs_merged.load(Ordering::Relaxed);
    let ds_note = if downsample_keep.is_some() {
        format!(" [downsampled from {raw_est_median_depth:.0}x]")
    } else {
        String::new()
    };
    eprintln!(
        "[{:>6.1}s] {chrom}:{}-{} ({n_threads}t, median_depth={:.1}x{ds_note}, ins={:.0}+/-{:.0}, rlen={}): tiles {}/{} (fast_ref {}), merged {}/{} ({:.1}%), ec_fixes {}, nonref_contigs {}, cands {} (del {}, dup {}, join {}, direct_pass {}, span_unconf {}/{}), calls {} ({} PASS)",
        started.elapsed().as_secs_f64(),
        reg_start + 1,
        reg_end,
        median_depth,
        cfg.insert_median,
        cfg.insert_sigma,
        cfg.read_length,
        stats.tiles_active.load(Ordering::Relaxed),
        stats.tiles_total.load(Ordering::Relaxed),
        stats.tiles_fast_ref.load(Ordering::Relaxed),
        pairs_merged,
        pairs_seen,
        100.0 * pairs_merged as f64 / pairs_seen.max(1) as f64,
        stats.bases_corrected.load(Ordering::Relaxed),
        stats.contigs_nonref.load(Ordering::Relaxed),
        stats.raw_candidates.load(Ordering::Relaxed),
        stats.split_del_candidates.load(Ordering::Relaxed),
        stats.split_dup_candidates.load(Ordering::Relaxed),
        stats.join_candidates.load(Ordering::Relaxed),
        added_direct,
        oh_span_unconf,
        disc_span_unconf,
        dedup_calls.len(),
        pass,
    );
    Ok((dedup_calls, bnd_data))
}

/// Confirm a speculative insertion breakpoint using the contig-wide concordant spanning-pair
/// profile and local MAPQ>=20 base depth.
///
/// Compares the bin at `at` against a 5-bin flank window on each side placed at
/// `±ceil((insert_median + 3*insert_sigma)/BIN)` (far enough that flank pairs never span `at` and
/// robust to single-bin SVs or dropouts). Accepts either:
/// 1. Depth-adjusted Poisson spanning-pair depletion (`n_at` significantly below
///    `flank_n * min(1, d_at / flank_d)`), confirming both heterozygous and homozygous large
///    insertions while rejecting fragment-level GC/G-quadruplex dropouts where depth and spanning
///    pairs fall together; or
/// 2. Statistically significant insert-size contraction (`tl_shift <= -min_len` and `<= -3 * SE`)
///    with relative spanning depletion (`span_ratio / dr < 0.85`).
///
/// In `--somatic` mode this gate intentionally confirms clonal/germline tumor-only insertions
/// (`AF >= ~0.5`); low-VAF subclonal somatic events are served by the ungated primary assembly
/// and classic bilateral Pass-1 paths.
fn span_confirmed(
    at: i64,
    span_cnt: &[u32],
    span_tlen_sum: &[u64],
    mq20_depth: &[u32],
    median_depth: f64,
    cfg: &EarlyConfig,
) -> bool {
    const FLANK_HALF_WINS: usize = 5;
    debug_assert!(cfg.insert_median > 0.0, "resolved insert_median must be positive");
    let mu = cfg.insert_median;
    if span_cnt.is_empty() {
        return true;
    }
    let b_at = (at.max(0) / BIN) as usize;
    if b_at >= span_cnt.len() {
        return false;
    }
    let sig = cfg.insert_sigma.max(20.0);
    let rlen = cfg.read_length.max(50) as f64;
    let flank_bins = ((mu + 3.0 * sig) / BIN as f64).ceil().max(2.0) as usize;

    let mut f_cnts: Vec<f64> = Vec::with_capacity(2 * FLANK_HALF_WINS);
    let mut f_deps: Vec<f64> = Vec::with_capacity(2 * FLANK_HALF_WINS);
    let mut f_means: Vec<f64> = Vec::with_capacity(2 * FLANK_HALF_WINS);
    let mut push_bin = |b: usize| {
        let c = span_cnt[b];
        f_cnts.push(f64::from(c));
        if let Some(&d) = mq20_depth.get(b) {
            f_deps.push(f64::from(d));
        }
        if c > 0 {
            f_means.push(span_tlen_sum[b] as f64 / f64::from(c));
        }
    };
    let mut n_sides = 0.0f64;
    if b_at >= flank_bins {
        let lo = b_at.saturating_sub(flank_bins + FLANK_HALF_WINS - 1);
        let hi = b_at - flank_bins;
        for b in lo..=hi {
            push_bin(b);
        }
        n_sides += 1.0;
    }
    if b_at + flank_bins < span_cnt.len() {
        let lo = b_at + flank_bins;
        let hi = (lo + FLANK_HALF_WINS - 1).min(span_cnt.len() - 1);
        for b in lo..=hi {
            push_bin(b);
        }
        n_sides += 1.0;
    }
    if f_cnts.is_empty() {
        return false;
    }
    let median_of = |v: &mut [f64]| -> f64 {
        v.sort_unstable_by(f64::total_cmp);
        let m = v.len();
        if m % 2 == 1 { v[m / 2] } else { 0.5 * (v[m / 2 - 1] + v[m / 2]) }
    };
    let flank_n = median_of(&mut f_cnts);
    let med = median_depth.max(8.0);
    let exp_span = med * (mu - 40.0).max(rlen) / (2.0 * rlen);
    let min_flank_n = (0.25 * exp_span).max(4.0);
    if flank_n < min_flank_n {
        return false;
    }

    // Local base-depth retention `dr = min(1, d_at / flank_d)` separates real insertion spanning
    // depletion from fragment-level GC/G-quadruplex dropouts where depth and spanning pairs fall
    // proportionally together.
    let dr = if !f_deps.is_empty() {
        let flank_d = median_of(&mut f_deps);
        let d_lo = b_at.saturating_sub(1);
        let d_hi = (b_at + 1).min(mq20_depth.len().saturating_sub(1));
        let d_sum: u64 = (d_lo..=d_hi)
            .filter_map(|b| mq20_depth.get(b).copied().map(u64::from))
            .sum();
        let d_cnt = (d_hi - d_lo + 1).max(1) as f64;
        let d_at = d_sum as f64 / d_cnt;
        if flank_d > 0.0 { (d_at / flank_d).min(1.0) } else { 1.0 }
    } else {
        1.0
    };

    let n_at = span_cnt[b_at];
    let n_at_f = f64::from(n_at);
    let span_ratio = n_at_f / flank_n;
    let e_adj = flank_n * dr;
    if e_adj >= min_flank_n
        && n_at_f < e_adj
        && (n_at_f - e_adj) / e_adj.sqrt() <= -2.75
        && span_ratio < 0.60
    {
        return true;
    }
    let min_at = (0.10 * exp_span).round().max(3.0) as u32;
    if n_at >= min_at && !f_means.is_empty() && dr > 0.0 {
        let mean_flank = median_of(&mut f_means);
        let mean_at = span_tlen_sum[b_at] as f64 / n_at_f;
        let tl_shift = mean_at - mean_flank;
        // One independent spanning sample per flank side (separated by >= 2*(mu + 3*sig)),
        // avoiding double-counting fragments across adjacent 100 bp flank bins.
        let indep_flank_pairs = (n_sides * flank_n).max(1.0);
        let se = sig * (1.0 / n_at_f + 1.0 / indep_flank_pairs).sqrt();
        tl_shift <= -(cfg.min_len.max(50) as f64)
            && tl_shift <= -3.0 * se
            && span_ratio < 0.80
            && (span_ratio / dr) < 0.85
    } else {
        false
    }
}

/// Detect symbolic unknown-length `<INS>` events from bilateral inward-facing discordant or
/// unmapped mate anchors paired with tight soft-clip piles.
///
/// Pass 1 pairs isolated single-linkage bilateral anchor clusters with bilateral tight clip piles.
/// Pass 2 sweeps clip-peak-centered windows (`reach = insert_median + 2.5 * insert_sigma`) to
/// rescue clusters fragmented by chaining or unilateral clips, gated by contig-wide spanning-pair
/// confirmation (`span_confirmed`).
#[allow(clippy::too_many_arguments)]
fn disc_mate_ins_calls(
    tid: usize,
    chrom: &str,
    fasta: &Fasta,
    ev: &ContigEvidence,
    low_mq_depth: &[u32],
    span_cnt: &[u32],
    span_tlen_sum: &[u64],
    med: f64,
    anchors: &[InsAnchor],
    ins_clips: &mut [InsClipSite],
    existing: &[Call],
    cfg: &EarlyConfig,
) -> (Vec<Call>, usize) {
    if anchors.is_empty() || ins_clips.is_empty() || med < 4.0 {
        return (Vec::new(), 0);
    }
    let classic_min_side: usize = if cfg.somatic {
        ((0.08 * med).round() as usize).max(cfg.min_support.max(6))
    } else {
        (0.28 * med).round().max(4.0) as usize
    };
    let min_side_bilat: usize = if cfg.somatic {
        ((0.06 * med).round() as usize).max(cfg.min_support.max(5))
    } else {
        (0.16 * med).round().max(4.0) as usize
    };
    let min_side_unilat: usize = if cfg.somatic {
        ((0.10 * med).round() as usize).max(cfg.min_support.max(8))
    } else {
        (0.28 * med).round().max(6.0) as usize
    };
    let min_clip_pile: usize = if cfg.somatic {
        2
    } else {
        (0.06 * med).round().max(2.0) as usize
    };
    let min_uni_clip: usize = if cfg.somatic {
        min_clip_pile.max(4)
    } else {
        min_clip_pile.max(3)
    };
    debug_assert!(cfg.insert_median > 0.0, "resolved insert_median must be positive");
    let rlen_f = cfg.read_length.max(50) as f64;
    let reach: i64 = (cfg.insert_median + 2.5 * cfg.insert_sigma.max(25.0))
        .round()
        .max(2.0 * rlen_f) as i64;

    let mut fwd: Vec<InsAnchor> = anchors.iter().copied().filter(|a| a.right_facing).collect();
    let mut rev: Vec<InsAnchor> = anchors.iter().copied().filter(|a| !a.right_facing).collect();
    if fwd.len() < min_side_bilat || rev.len() < min_side_bilat {
        return (Vec::new(), 0);
    }
    fwd.sort_unstable_by_key(|a| a.pos);
    rev.sort_unstable_by_key(|a| a.pos);
    ins_clips.sort_unstable_by_key(|c| c.pos);

    let modal_bin = |slice: &[InsAnchor]| -> Option<((i32, i32), f64)> {
        let mut counts: FxHashMap<(i32, i32), usize> = FxHashMap::default();
        for a in slice {
            if a.mate_tid >= 0 {
                *counts.entry((a.mate_tid, a.mate_bin)).or_default() += 1;
            }
        }
        counts
            .into_iter()
            .max_by_key(|&(_, n)| n)
            .map(|(k, n)| (k, n as f64 / slice.len().max(1) as f64))
    };

    let tight_pile = |pts: &[InsClipSite]| -> Option<(usize, i64, Vec<u64>, Vec<InsClipSite>)> {
        if pts.is_empty() {
            return None;
        }
        let mut best: Option<(usize, i64, Vec<u64>, Vec<InsClipSite>)> = None;
        for c in pts {
            let p = c.pos;
            let mut frags: FxHashSet<u64> = FxHashSet::default();
            let mut members: Vec<InsClipSite> = Vec::new();
            for &q in pts {
                if (q.pos - p).abs() <= 5 {
                    frags.insert(q.frag);
                    members.push(q);
                }
            }
            let n = frags.len();
            if best.as_ref().is_none_or(|b| n > b.0) {
                best = Some((n, p, frags.into_iter().collect(), members));
            }
        }
        best
    };

    let modal_bin_rejected = |fc: &[InsAnchor], rc: &[InsAnchor], same_bin_max: f64| -> bool {
        if let (Some((fb, ff)), Some((rb, rf))) = (modal_bin(fc), modal_bin(rc)) {
            (fb == rb && ff >= same_bin_max && rf >= same_bin_max)
                || (fb.0 != rb.0 && (ff >= 0.70 || rf >= 0.70))
        } else {
            false
        }
    };

    let depth_ok = |mq20_d: f64, low_d: f64| -> bool {
        mq20_d >= 0.45 * med && mq20_d + low_d <= 2.4 * med && low_d <= 0.45 * mq20_d
    };

    let bilat_clip_geom_ok = |pos_r: i64, pos_l: i64, r_mem: &[InsClipSite], l_mem: &[InsClipSite]| -> bool {
        if pos_r - pos_l <= 25 || r_mem.is_empty() || l_mem.is_empty() {
            return true;
        }
        let l_ext_f = l_mem.iter().filter(|c| c.ref_end > pos_r + 10).count() as f64 / l_mem.len() as f64;
        let r_ext_f = r_mem.iter().filter(|c| c.ref_start < pos_l - 10).count() as f64 / r_mem.len() as f64;
        let dbl_f = (l_mem.iter().filter(|c| c.has_other_clip).count()
            + r_mem.iter().filter(|c| c.has_other_clip).count()) as f64
            / (l_mem.len() + r_mem.len()) as f64;
        !(l_ext_f < 0.20 && r_ext_f < 0.20 && (dbl_f >= 0.30 || !call::in_repeat(fasta, chrom, pos_l, pos_r)))
    };

    let collect_clips_near = |center: i64| -> (Vec<InsClipSite>, Vec<InsClipSite>) {
        let (c_lo, c_hi) = (center - 80, center + 80);
        let idx0 = ins_clips.partition_point(|c| c.pos < c_lo);
        let mut r_pts = Vec::new();
        let mut l_pts = Vec::new();
        for &c in &ins_clips[idx0..] {
            if c.pos > c_hi {
                break;
            }
            if c.is_right {
                r_pts.push(c);
            } else {
                l_pts.push(c);
            }
        }
        (r_pts, l_pts)
    };

    // Shared breakpoint validation and call builder used by both Pass 1 and Pass 2.
    let finalize_site = |at: i64,
                         f_frags: &FxHashSet<u64>,
                         r_frags: &FxHashSet<u64>,
                         rf_clips: &[u64],
                         lf_clips: &[u64],
                         r_mem: &[InsClipSite],
                         l_mem: &[InsClipSite],
                         nr_clip: usize,
                         nl_clip: usize,
                         out: &[Call]|
     -> Option<Call> {
        let ref_win = fasta.fetch(chrom, (at - 200).max(0), at + 200);
        let tot_c = r_mem.len() + l_mem.len();
        let in_ref_n = r_mem
            .iter()
            .chain(l_mem.iter())
            .filter(|c| ref_win.windows(12).any(|w| w == c.probe))
            .count();
        if tot_c > 0 && in_ref_n * 100 >= tot_c * 60 {
            return None;
        }
        let bin_at = (at.max(0) / BIN) as usize;
        let at_mq20 = f64::from(ev.depth.get(bin_at).copied().unwrap_or(0)) / BIN as f64;
        let at_low = f64::from(low_mq_depth.get(bin_at).copied().unwrap_or(0)) / BIN as f64;
        if !depth_ok(at_mq20, at_low) {
            return None;
        }
        let suppressed = existing.iter().any(|c| {
            (c.kind == Kind::Ins && c.filters.is_empty() && (c.start - at).abs() <= 250)
                || (c.kind == Kind::Del
                    && c.filters.is_empty()
                    && c.start - 500 <= at
                    && at <= c.end + 500)
                || (c.assembled && c.filters.contains(&"Small") && (c.start - at).abs() <= 150)
        });
        if suppressed || out.iter().any(|o| (o.start - at).abs() <= 250) {
            return None;
        }
        let pe_frags: FxHashSet<u64> = f_frags.union(r_frags).copied().collect();
        let clip_frags: FxHashSet<u64> = rf_clips.iter().chain(lf_clips.iter()).copied().collect();
        let ovl = pe_frags.intersection(&clip_frags).count();
        if ovl * 100 >= (f_frags.len() + r_frags.len()) * 65 {
            return None;
        }
        let mut frags = pe_frags;
        frags.extend(clip_frags);
        let mut call = Call::new(tid, at, at, None, 0);
        call.kind = Kind::Ins;
        call.origin = CallOrigin::DiscMateIns;
        call.pairs = (f_frags.len() + r_frags.len()) as u32;
        call.split_reads = (nr_clip + nl_clip) as u32;
        call.frags = frags;
        Some(call)
    };

    // Pass 1: isolated single-linkage bilateral anchor clusters with bilateral clip piles.
    let cluster = |pts: &[InsAnchor]| -> Vec<(usize, usize)> {
        let mut res: Vec<(usize, usize)> = Vec::new();
        let mut i = 0;
        while i < pts.len() {
            let mut j = i + 1;
            while j < pts.len() && pts[j].pos - pts[j - 1].pos <= 250 {
                j += 1;
            }
            if j - i >= classic_min_side && pts[j - 1].pos - pts[i].pos <= 1_000 {
                res.push((i, j));
            }
            i = j;
        }
        res
    };
    let f_clusters = cluster(&fwd);
    let r_clusters = cluster(&rev);
    let mut out: Vec<Call> = Vec::new();
    let mut r_cur = 0usize;
    for &(fi, fj) in &f_clusters {
        let fc = &fwd[fi..fj];
        let fe = fc[fc.len() - 1].pos;
        while r_cur < r_clusters.len() && rev[r_clusters[r_cur].0].pos < fe - 200 {
            r_cur += 1;
        }
        let mut k = r_cur;
        while k < r_clusters.len() && rev[r_clusters[k].0].pos <= fe + 100 {
            let (ri, rj) = r_clusters[k];
            let rc = &rev[ri..rj];
            let rs = rc[0].pos;
            k += 1;

            let f_frags: FxHashSet<u64> = fc.iter().map(|a| a.frag).collect();
            let r_frags: FxHashSet<u64> = rc.iter().map(|a| a.frag).collect();
            if f_frags.len() < classic_min_side || r_frags.len() < classic_min_side {
                continue;
            }
            let f_iu = fc.iter().filter(|a| a.mate_tid != tid as i32).count();
            let r_iu = rc.iter().filter(|a| a.mate_tid != tid as i32).count();
            if f_iu * 2 < fc.len() || r_iu * 2 < rc.len() {
                continue;
            }
            if modal_bin_rejected(fc, rc, 0.35) {
                continue;
            }
            let brk = (fe + rs) / 2;
            let mq20_d = seq::mean_depth(&ev.depth, brk - 100, brk + 100);
            let low_d = seq::mean_depth(low_mq_depth, brk - 100, brk + 100);
            if !depth_ok(mq20_d, low_d) {
                continue;
            }
            let (r_pts, l_pts) = collect_clips_near(brk);
            let Some((nr_clip, pos_r, rf_clips, r_mem)) = tight_pile(&r_pts) else {
                continue;
            };
            let Some((nl_clip, pos_l, lf_clips, l_mem)) = tight_pile(&l_pts) else {
                continue;
            };
            if nr_clip < min_clip_pile
                || nl_clip < min_clip_pile
                || !bilat_clip_geom_ok(pos_r, pos_l, &r_mem, &l_mem)
            {
                continue;
            }
            let at = (pos_r + pos_l) / 2;
            if let Some(call) = finalize_site(
                at, &f_frags, &r_frags, &rf_clips, &lf_clips, &r_mem, &l_mem, nr_clip, nl_clip, &out,
            ) {
                out.push(call);
            }
        }
    }

    // Pass 2: breakpoint-centered window sweep gated by contig-wide spanning-pair confirmation.
    if span_cnt.is_empty() {
        return (out, 0);
    }
    let mut span_rejected = 0usize;
    let mut cand_peaks: Vec<(usize, i64)> = Vec::new();
    let mut ci = 0usize;
    while ci < ins_clips.len() {
        let mut cj = ci + 1;
        while cj < ins_clips.len()
            && ins_clips[cj].pos - ins_clips[cj - 1].pos <= 120
            && ins_clips[cj].pos - ins_clips[ci].pos <= 250
        {
            cj += 1;
        }
        if cj - ci >= min_clip_pile {
            let slice = &ins_clips[ci..cj];
            if let Some((n, p, _, _)) = tight_pile(slice)
                && n >= min_clip_pile
            {
                cand_peaks.push((n, p));
            }
        }
        ci = cj;
    }
    cand_peaks.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

    for (_, peak_pos) in cand_peaks {
        if out.iter().any(|o| (o.start - peak_pos).abs() <= 250) {
            continue;
        }
        let fi = fwd.partition_point(|a| a.pos < peak_pos - reach);
        let fj = fwd.partition_point(|a| a.pos <= peak_pos + 60);
        let ri = rev.partition_point(|a| a.pos < peak_pos - 60);
        let rj = rev.partition_point(|a| a.pos <= peak_pos + reach);
        if fj - fi < min_side_bilat || rj - ri < min_side_bilat {
            continue;
        }
        let fc = &fwd[fi..fj];
        let rc = &rev[ri..rj];
        let f_frags: FxHashSet<u64> = fc.iter().map(|a| a.frag).collect();
        let r_frags: FxHashSet<u64> = rc.iter().map(|a| a.frag).collect();
        if f_frags.len() < min_side_bilat || r_frags.len() < min_side_bilat {
            continue;
        }
        let f_iu = fc.iter().filter(|a| a.mate_tid != tid as i32).count();
        let r_iu = rc.iter().filter(|a| a.mate_tid != tid as i32).count();
        if f_iu * 2 < fc.len() || r_iu * 2 < rc.len() {
            continue;
        }
        // Deliberate exception to Pass 1's 0.35 same-bin ceiling: Pass 2 relaxes the ceiling to
        // 0.65 so genuine templated/dispersed insertions copied from a single donor locus are not
        // rejected when mates from both flanks map to that donor bin. Paralog/translocation
        // artifacts that share this pattern are gated downstream by `span_confirmed` (validated
        // with 0 extra HG002 null-split FPs).
        if modal_bin_rejected(fc, rc, 0.65) {
            continue;
        }
        let mq20_d = seq::mean_depth(&ev.depth, peak_pos - 100, peak_pos + 100);
        let low_d = seq::mean_depth(low_mq_depth, peak_pos - 100, peak_pos + 100);
        if !depth_ok(mq20_d, low_d) {
            continue;
        }

        let (r_pts, l_pts) = collect_clips_near(peak_pos);
        let r_pile = tight_pile(&r_pts);
        let l_pile = tight_pile(&l_pts);
        let nr_clip = r_pile.as_ref().map_or(0, |x| x.0);
        let nl_clip = l_pile.as_ref().map_or(0, |x| x.0);
        let bilat_clips = nr_clip >= min_clip_pile && nl_clip >= min_clip_pile;
        let unilat_clips = !bilat_clips && (nr_clip >= min_uni_clip || nl_clip >= min_uni_clip);
        if !bilat_clips && !unilat_clips {
            continue;
        }
        if unilat_clips
            && (f_frags.len() < min_side_unilat
                || r_frags.len() < min_side_unilat
                || f_iu * 4 < fc.len() * 3
                || r_iu * 4 < rc.len() * 3)
        {
            continue;
        }

        let (at, rf_clips, lf_clips, r_mem, l_mem) = if bilat_clips {
            let (_, pos_r, rfc, rm) = r_pile.unwrap();
            let (_, pos_l, lfc, lm) = l_pile.unwrap();
            if !bilat_clip_geom_ok(pos_r, pos_l, &rm, &lm) {
                continue;
            }
            (pos_r.min(pos_l), rfc, lfc, rm, lm)
        } else if nr_clip >= nl_clip {
            let (_, pos_r, rfc, rm) = r_pile.unwrap();
            (pos_r, rfc, Vec::new(), rm, Vec::new())
        } else {
            let (_, pos_l, lfc, lm) = l_pile.unwrap();
            (pos_l, Vec::new(), lfc, Vec::new(), lm)
        };

        if let Some(call) = finalize_site(
            at, &f_frags, &r_frags, &rf_clips, &lf_clips, &r_mem, &l_mem, nr_clip, nl_clip, &out,
        ) {
            if span_confirmed(at, span_cnt, span_tlen_sum, &ev.depth, med, cfg) {
                out.push(call);
            } else {
                span_rejected += 1;
            }
        }
    }
    (out, span_rejected)
}

#[cfg(test)]
mod tests {
    use std::io::Write;
    use std::path::PathBuf;

    use super::{disc_mate_ins_calls, EarlyConfig, InsAnchor, InsClipSite};
    use crate::assemble::{assemble_tile, merge_pair, AsmRead, RawRead, TileStats};
    use crate::call::{Call, CallOrigin, Kind};
    use crate::contig::{align_contig_from_chain, build_ref_seed_index, chain_contig};
    use crate::fasta::Fasta;
    use crate::scan::{ContigEvidence, BIN};

    fn random(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 60) as usize & 3]
            })
            .collect()
    }

    fn mk_raw(seq: Vec<u8>, qual: Vec<u8>, pos: i64, ref_end: i64) -> RawRead {
        RawRead {
            frag: 1,
            name: b"r1".to_vec(),
            seq,
            qual,
            pos,
            ref_end,
            mapq: 60,
            flags: 0,
            has_signal: false,
            has_left_clip: false,
            has_right_clip: false,
            has_indel: false,
            unmapped: false,
            bwa_clean_nm: 255,
            has_sv_clip: true,
            has_cigar_del: false,
            tlen: 0,
            mate_pos: -1,
            mate_same_chr: false,
            clip_len: 0,
            left_clip_len: 0,
            right_clip_len: 0,
        }
    }

    #[test]
    fn merge_pair_merges_unique_and_rejects_tandem_repeat() {
        let frag = random(240, 101);
        let r1 = mk_raw(frag[..150].to_vec(), vec![30; 150], 0, 150);
        let mut r2_seq = frag[90..240].to_vec();
        r2_seq[10] = if r2_seq[10] == b'A' { b'C' } else { b'A' };
        let mut r2_qual = vec![30; 150];
        r2_qual[10] = 5;
        let r2 = mk_raw(r2_seq, r2_qual, 90, 240);
        let (merged, _) = merge_pair(&r1, &r2, &[]).expect("unique overlap should merge");
        assert_eq!(merged, frag);

        let unit = b"ACGTAC";
        let rep: Vec<u8> = unit.iter().copied().cycle().take(180).collect();
        let rr1 = mk_raw([&random(80, 7)[..], &rep[..70]].concat(), vec![30; 150], 0, 150);
        let rr2 = mk_raw([&rep[..70], &random(80, 9)[..]].concat(), vec![30; 150], 80, 230);
        assert!(merge_pair(&rr1, &rr2, &[]).is_none(), "repetitive overlap must not merge");

        let copy = random(96, 55);
        let c1 = mk_raw([&random(54, 1)[..], &copy[..]].concat(), vec![30; 150], 0, 150);
        let c2 = mk_raw([&copy[..], &random(54, 2)[..]].concat(), vec![30; 150], 150, 300);
        assert!(merge_pair(&c1, &c2, &[]).is_none(), "non-overlapping 2-copy repeat pair must not collapse");
    }

    #[test]
    fn multi_k_assembles_deletion_and_insertion_and_aligns() {
        let reference = random(1500, 42);
        let mut del_hap = reference[..700].to_vec();
        del_hap.extend_from_slice(&reference[780..]);
        let ins_seq = random(90, 99);
        let mut ins_hap = reference[..700].to_vec();
        ins_hap.extend_from_slice(&ins_seq);
        ins_hap.extend_from_slice(&reference[700..]);

        let tile_reads = |hap: &[u8], frag0: u64| -> Vec<AsmRead> {
            (0..hap.len().saturating_sub(150))
                .step_by(8)
                .enumerate()
                .map(|(i, p)| {
                    let seq = hap[p..p + 150].to_vec();
                    let slen = seq.len() as i64;
                    AsmRead {
                        frag: frag0 + i as u64,
                        qual: vec![30; seq.len()],
                        seq,
                        pos: p as i64,
                        ref_end: p as i64 + slen,
                        mapq: 60,
                        eff_mapq: 60,
                        flags: 0,
                        bwa_clean_nm: 255,
                        has_sv_clip: true,
                        has_cigar_del: false,
                        tlen: 0,
                        mate_pos: -1,
                        mate_same_chr: false,
                        clip_len: 0,
                    }
                })
                .collect()
        };

        let idx = build_ref_seed_index(&reference);
        let mut reads = tile_reads(&reference, 1);
        reads.extend(tile_reads(&del_hap, 10_000));
        let stats = TileStats::default();
        let (contigs, _, _) = assemble_tile(&reads, 2, false, &reference, &idx, &stats);
        let mut evs = Vec::new();
        let mut ohs = Vec::new();
        for (c, cov) in &contigs {
            let chain = chain_contig(c, &reference, &idx);
            if let Some(ac) = align_contig_from_chain(c, *cov, &reference, 0, &chain, 1, &mut ohs) {
                evs.extend(ac.events.into_iter().map(|(e, _, _)| e));
            }
        }
        assert!(
            evs.iter().any(|e| e.start == 700 && e.end == 780 && e.svlen == -80),
            "expected -80 DEL at 700..780, got {evs:?}"
        );

        let mut reads = tile_reads(&reference, 1);
        reads.extend(tile_reads(&ins_hap, 20_000));
        let (contigs, _, _) = assemble_tile(&reads, 2, false, &reference, &idx, &stats);
        let mut evs = Vec::new();
        let mut ohs = Vec::new();
        for (c, cov) in &contigs {
            let chain = chain_contig(c, &reference, &idx);
            if let Some(ac) = align_contig_from_chain(c, *cov, &reference, 0, &chain, 1, &mut ohs) {
                evs.extend(ac.events.into_iter().map(|(e, _, _)| e));
            }
        }
        assert!(
            evs.iter().any(|e| e.start == 700 && e.end == 700 && e.svlen == 90 && e.alt.as_deref() == Some(ins_seq.as_slice())),
            "expected +90 INS at 700, got {evs:?}"
        );
    }

    #[test]
    fn merged_reads_resolve_tandem_repeat_deletion() {
        let left = random(400, 11);
        let unit = random(40, 22);
        let right = random(400, 33);
        let mut ref_hap = left.clone();
        for _ in 0..4 {
            ref_hap.extend_from_slice(&unit);
        }
        ref_hap.extend_from_slice(&right);

        let mut alt_hap = left.clone();
        for _ in 0..2 {
            alt_hap.extend_from_slice(&unit);
        }
        alt_hap.extend_from_slice(&right);

        let tile_merged = |hap: &[u8], frag0: u64| -> Vec<AsmRead> {
            (0..hap.len().saturating_sub(230))
                .step_by(12)
                .enumerate()
                .map(|(i, p)| {
                    let seq = hap[p..p + 230].to_vec();
                    let slen = seq.len() as i64;
                    AsmRead {
                        frag: frag0 + i as u64,
                        qual: vec![35; seq.len()],
                        seq,
                        pos: p as i64,
                        ref_end: p as i64 + slen,
                        mapq: 60,
                        eff_mapq: 60,
                        flags: 0,
                        bwa_clean_nm: 255,
                        has_sv_clip: true,
                        has_cigar_del: false,
                        tlen: 0,
                        mate_pos: -1,
                        mate_same_chr: false,
                        clip_len: 0,
                    }
                })
                .collect()
        };
        let idx = build_ref_seed_index(&ref_hap);
        let mut reads = tile_merged(&ref_hap, 1);
        reads.extend(tile_merged(&alt_hap, 10_000));
        let stats = TileStats::default();
        let (contigs, _, _) = assemble_tile(&reads, 2, false, &ref_hap, &idx, &stats);
        let mut evs = Vec::new();
        let mut ohs = Vec::new();
        for (c, cov) in &contigs {
            let chain = chain_contig(c, &ref_hap, &idx);
            if let Some(ac) = align_contig_from_chain(c, *cov, &ref_hap, 0, &chain, 1, &mut ohs) {
                evs.extend(ac.events.into_iter().map(|(e, _, _)| e));
            }
        }
        assert!(
            evs.iter().any(|e| e.svlen == -80 && (e.start - 400).abs() <= 120),
            "expected -80 TR DEL, got {evs:?}"
        );
    }

    #[test]
    fn chain_contig_bridges_dense_tandem_repeat_anchor_cloud() {
        let left = random(500, 101);
        let unit = random(20, 202);
        let right = random(500, 303);
        let mut ref_hap = left.clone();
        for _ in 0..18 {
            ref_hap.extend_from_slice(&unit);
        }
        ref_hap.extend_from_slice(&right);

        let mut alt_hap = left.clone();
        for _ in 0..30 {
            alt_hap.extend_from_slice(&unit);
        }
        alt_hap.extend_from_slice(&right);

        let idx = build_ref_seed_index(&ref_hap);
        let chain = chain_contig(&alt_hap, &ref_hap, &idx);
        let mut ohs = Vec::new();
        let ac = align_contig_from_chain(&alt_hap, 15.0, &ref_hap, 0, &chain, 1, &mut ohs)
            .expect("contig should align across dense repeat");
        assert!(
            ac.events.iter().any(|(e, _, _)| e.svlen == 240),
            "expected +240 TR INS, got {:?}",
            ac.events
        );
    }

    fn test_fasta(seq: &[u8], tag: &str) -> (Fasta, PathBuf) {
        let dir = std::env::temp_dir().join(format!("svx_early_test_{}_{tag}", std::process::id()));
        let _ = std::fs::create_dir_all(&dir);
        let fa_path = dir.join("ref.fa");
        let fai_path = dir.join("ref.fa.fai");
        let mut f = std::fs::File::create(&fa_path).unwrap();
        writeln!(f, ">chr1").unwrap();
        f.write_all(seq).unwrap();
        writeln!(f).unwrap();
        let mut fai = std::fs::File::create(&fai_path).unwrap();
        writeln!(fai, "chr1\t{}\t6\t{}\t{}", seq.len(), seq.len(), seq.len() + 1).unwrap();
        (Fasta::open(&fa_path).unwrap(), dir)
    }

    fn test_early_cfg(somatic: bool) -> EarlyConfig {
        EarlyConfig {
            bam: PathBuf::new(),
            normal_bam: None,
            reference: PathBuf::new(),
            out: PathBuf::new(),
            region: None,
            sample: "TEST".into(),
            threads: 1,
            insert_median: 400.0,
            insert_sigma: 80.0,
            insert_cdf: Vec::new(),
            read_length: 151,
            min_len: 50,
            min_support: 3,
            min_allele_fraction: if somatic { 0.03 } else { 0.25 },
            min_support_fraction: if somatic { 0.0 } else { 0.15 },
            min_bridge_fraction: if somatic { 0.0 } else { 0.10 },
            hap_prior: 10.0,
            mismap: 1e-6,
            somatic,
            mei_library: None,
            no_mei: true,
            mei_symbolic: false,
            all_tiles: false,
            emit_unknown_ins: true,
        }
    }

    fn mk_disc_ins_fixture(
        site: i64,
        n_anchors: usize,
        n_clips: usize,
        probe: [u8; 12],
        same_mate_bin: bool,
    ) -> (Vec<InsAnchor>, Vec<InsClipSite>) {
        let mut anchors = Vec::new();
        for i in 0..n_anchors {
            // Dispersed interchromosomal/unmapped mates unless `same_mate_bin` simulates a translocation.
            let (mtid, mbin) = if same_mate_bin {
                (2, 50)
            } else if i % 2 == 0 {
                (-1, -1)
            } else {
                (1 + (i as i32 % 5), 10 + i as i32 * 3)
            };
            anchors.push(InsAnchor {
                pos: site - 120 + (i as i64) * 10,
                right_facing: true,
                mate_tid: mtid,
                mate_bin: mbin,
                frag: 1_000 + i as u64,
            });
            anchors.push(InsAnchor {
                pos: site + 10 + (i as i64) * 10,
                right_facing: false,
                mate_tid: mtid,
                mate_bin: if same_mate_bin { mbin } else { mbin + 100 },
                frag: 2_000 + i as u64,
            });
        }
        let mut clips = Vec::new();
        for i in 0..n_clips {
            clips.push(InsClipSite {
                pos: site,
                ref_start: site - 120,
                ref_end: site,
                is_right: true,
                has_other_clip: false,
                frag: 3_000 + i as u64,
                probe,
            });
            clips.push(InsClipSite {
                pos: site + 4,
                ref_start: site + 4,
                ref_end: site + 124,
                is_right: false,
                has_other_clip: false,
                frag: 4_000 + i as u64,
                probe,
            });
        }
        (anchors, clips)
    }

    #[test]
    fn disc_mate_ins_calls_emits_bilateral_event_and_rejects_artifacts() {
        let ref_seq = random(6_000, 777);
        let (fasta, tmpdir) = test_fasta(&ref_seq, "disc_ins");
        let cfg = test_early_cfg(false);
        let site = 3_000i64;
        let med = 30.0f64;
        let mut ev = ContigEvidence {
            tid: 0,
            depth: vec![(med as u32) * BIN as u32; 60],
            ..Default::default()
        };
        let low_mq_ok = vec![0u32; 60];
        let novel_probe = *b"AAAAAAAAAAAA";
        assert!(
            !ref_seq[2800..3200].windows(12).any(|w| w == novel_probe),
            "test probe must not appear in local reference"
        );

        // 1. Happy path: bilateral dispersed anchors + tight bilateral novel clip piles -> 1 <INS>.
        let (anchors, mut clips) = mk_disc_ins_fixture(site, 10, 4, novel_probe, false);
        let (calls, _) = disc_mate_ins_calls(0, "chr1", &fasta, &ev, &low_mq_ok, &[], &[], med, &anchors, &mut clips, &[], &cfg);
        assert_eq!(calls.len(), 1, "expected 1 DiscMateIns call, got {}", calls.len());
        let c = &calls[0];
        assert_eq!(c.kind, Kind::Ins);
        assert_eq!(c.origin, CallOrigin::DiscMateIns);
        assert_eq!(c.svlen, 0);
        assert!(c.alt.is_none());
        assert!((c.start - site).abs() <= 5);
        assert_eq!(c.pairs, 20);
        assert_eq!(c.split_reads, 8);

        // 2. Translocation rejection: mates clustered in the same remote (mate_tid, mate_bin).
        let (trans_anchors, mut trans_clips) = mk_disc_ins_fixture(site, 10, 4, novel_probe, true);
        let (calls, _) = disc_mate_ins_calls(
            0, "chr1", &fasta, &ev, &low_mq_ok, &[], &[], med, &trans_anchors, &mut trans_clips, &[], &cfg,
        );
        assert!(calls.is_empty(), "clustered translocation mates must be rejected");

        // 3. Reference-matching clip probe rejection (`in_ref_n >= 60%`).
        let mut ref_probe = [0u8; 12];
        ref_probe.copy_from_slice(&ref_seq[site as usize + 40..site as usize + 52]);
        let (ref_anchors, mut ref_clips) = mk_disc_ins_fixture(site, 10, 4, ref_probe, false);
        let (calls, _) = disc_mate_ins_calls(
            0, "chr1", &fasta, &ev, &low_mq_ok, &[], &[], med, &ref_anchors, &mut ref_clips, &[], &cfg,
        );
        assert!(calls.is_empty(), "reference-matching clip probes must be rejected");

        // 4. Suppressed by an existing PASS insertion or deletion nearby.
        let mut existing_ins = Call::new(0, site + 50, site + 50, Some(vec![b'A'; 120]), 120);
        existing_ins.kind = Kind::Ins;
        let (_, mut clips_sup) = mk_disc_ins_fixture(site, 10, 4, novel_probe, false);
        let (calls, _) = disc_mate_ins_calls(
            0, "chr1", &fasta, &ev, &low_mq_ok, &[], &[], med, &anchors, &mut clips_sup, &[existing_ins], &cfg,
        );
        assert!(calls.is_empty(), "nearby PASS INS must suppress DiscMateIns");

        let mut existing_del = Call::new(0, site - 100, site + 200, None, -300);
        existing_del.kind = Kind::Del;
        let (_, mut clips_sup_del) = mk_disc_ins_fixture(site, 10, 4, novel_probe, false);
        let (calls, _) = disc_mate_ins_calls(
            0, "chr1", &fasta, &ev, &low_mq_ok, &[], &[], med, &anchors, &mut clips_sup_del, &[existing_del], &cfg,
        );
        assert!(calls.is_empty(), "nearby PASS DEL must suppress DiscMateIns");

        // 5. Rejected in low-mappability / excess-depth loci.
        let mut high_low_mq = vec![0u32; 60];
        high_low_mq[28..=32].fill(20u32 * BIN as u32);
        let (_, mut clips_lmq) = mk_disc_ins_fixture(site, 10, 4, novel_probe, false);
        let (calls, _) = disc_mate_ins_calls(
            0, "chr1", &fasta, &ev, &high_low_mq, &[], &[], med, &anchors, &mut clips_lmq, &[], &cfg,
        );
        assert!(calls.is_empty(), "high low-MAPQ fraction must be rejected");

        ev.depth[28..=32].fill(90u32 * BIN as u32);
        let (_, mut clips_hi) = mk_disc_ins_fixture(site, 10, 4, novel_probe, false);
        let (calls, _) = disc_mate_ins_calls(
            0, "chr1", &fasta, &ev, &low_mq_ok, &[], &[], med, &anchors, &mut clips_hi, &[], &cfg,
        );
        assert!(calls.is_empty(), "excess depth (> 2.4x median) must be rejected");

        let _ = std::fs::remove_dir_all(&tmpdir);
    }

    #[test]
    fn span_confirmed_handles_het_depletion_dropouts_and_corrupted_flank_bins() {
        let mut cfg = test_early_cfg(false);
        cfg.insert_median = 400.0;
        cfg.insert_sigma = 100.0;
        cfg.read_length = 150;
        let med = 30.0f64;
        let n_bins = 60usize;
        let b_at = 30usize;
        let at = (b_at as i64) * BIN + 50;

        let base_cnt = vec![40u32; n_bins];
        let base_tl = vec![40u64 * 460; n_bins];
        let base_dep = vec![30u32 * BIN as u32; n_bins];

        // 1. Null site (0 bp) -> rejected.
        assert!(!super::span_confirmed(at, &base_cnt, &base_tl, &base_dep, med, &cfg));

        // 2. Homozygous large insertion (spanning depleted, depth intact) -> confirmed.
        let mut cnt = base_cnt.clone();
        let mut tl = base_tl.clone();
        cnt[b_at] = 2;
        tl[b_at] = 2 * 460;
        assert!(super::span_confirmed(at, &cnt, &tl, &base_dep, med, &cfg));

        // 3. Heterozygous large insertion (~50% spanning depletion, normal depth) -> confirmed.
        cnt[b_at] = 20;
        tl[b_at] = 20 * 460;
        assert!(super::span_confirmed(at, &cnt, &tl, &base_dep, med, &cfg));

        // 4. Fragment-level GC/G-quadruplex dropout (spanning AND depth both drop to 40%) -> rejected.
        cnt[b_at] = 16;
        tl[b_at] = 16 * 460;
        let mut dep_drop = base_dep.clone();
        for d in &mut dep_drop[b_at - 1..=b_at + 1] {
            *d = 12 * BIN as u32;
        }
        assert!(!super::span_confirmed(at, &cnt, &tl, &dep_drop, med, &cfg));

        // 5. Medium insertion with contracted TLEN (sr = 0.65, shift = -140 bp) -> confirmed,
        //    even if one flank bin on each side is corrupted to 0 by a nearby SV/dropout.
        let mut cnt_med = base_cnt.clone();
        let mut tl_med = base_tl.clone();
        cnt_med[b_at] = 26;
        tl_med[b_at] = 26 * 320;
        cnt_med[b_at - 7] = 0;
        tl_med[b_at - 7] = 0;
        cnt_med[b_at + 7] = 0;
        tl_med[b_at + 7] = 0;
        assert!(super::span_confirmed(at, &cnt_med, &tl_med, &base_dep, med, &cfg));
    }
}
