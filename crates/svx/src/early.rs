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
use crate::assemble::{self, RawRead, SmallIndelObs, TileStats, DEFAULT_QUAL};
use crate::call::{self, Call, CallParams, Kind};
use crate::contig::{self, AlignedContig, CandidateEvent, Overhang};
use crate::fasta::Fasta;
use crate::mei;
use crate::normal;
use crate::rearr::{self, ContigBndData, InterRead, SaSplit, MAX_INTRA_SPAN, MIN_RF_SEP};
use crate::scan::{self, Clip as ScanClip, ContigEvidence, Pair as ScanPair, Span as ScanSpan, BIN};
use crate::seq;
use crate::vcf;
use crate::verify::{self, CallModelKey, NormalModel, VerifyCtx};

const TILE_SIZE: i64 = 4_000;
const TILE_STEP: i64 = 3_000;
const TILE_PAD: i64 = 450;
const CHUNK_SIZE: i64 = 500_000;
const LOCAL_REF_PAD: i64 = 2_000;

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
    fn to_call_params(&self, insert_median: f64, insert_sigma: f64, read_len: i64) -> CallParams {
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
struct InsAnchor {
    pos: i64,
    right_facing: bool,
    mate_tid: i32,
    mate_bin: i32,
    frag: u64,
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

struct ChunkOut {
    calls: Vec<Call>,
    normal_models: Vec<(CallModelKey, NormalModel)>,
    depth_bins: Vec<(usize, u32)>,
    low_mq_depth_bins: Vec<(usize, u32)>,
    clips: Vec<ScanClip>,
    clip_sites: Vec<(i64, bool, u64)>,
    ins_clips: Vec<InsClipSite>,
    ins_anchors: Vec<InsAnchor>,
    spans: Vec<ScanSpan>,
    /// Potential discordant inward-left reads (left_end, mate_pos, tlen, frag) to verify mate MAPQ >= 20.
    disc_left: Vec<(i64, i64, i64, u64)>,
    /// All MAPQ >= 20 reverse reads with |tlen| > discordant_lim: (frag, pos) for mate verification without MQ tags.
    disc_right_ok: Vec<(u64, i64)>,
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

struct ChunkCtx<'a> {
    fasta: &'a Fasta,
    contig_name: &'a str,
    tid: usize,
    contig_ids: &'a FxHashMap<String, u32>,
    contig_len: i64,
    cfg: &'a EarlyConfig,
    est_median_depth: f64,
    mei_lib: Option<&'a mei::Library>,
    stats: &'a TileStats,
}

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

    let mut reads: Vec<RawRead> = Vec::new();
    let mut chunk_small_indels: Vec<SmallIndelObs> = Vec::new();
    let mut depth_bins: FxHashMap<usize, u32> = FxHashMap::default();
    let mut low_mq_depth_bins: FxHashMap<usize, u32> = FxHashMap::default();
    let mut chunk_clips: Vec<ScanClip> = Vec::new();
    let mut chunk_clip_sites: Vec<(i64, bool, u64)> = Vec::new();
    let mut chunk_ins_clips: Vec<InsClipSite> = Vec::new();
    let mut chunk_ins_anchors: Vec<InsAnchor> = Vec::new();
    let mut chunk_spans: Vec<ScanSpan> = Vec::new();
    let mut disc_left: Vec<(i64, i64, i64, u64)> = Vec::new();
    let mut disc_right_ok: Vec<(u64, i64)> = Vec::new();
    let mut rf_left: Vec<(i64, i64, u64)> = Vec::new();
    let mut rf_right_ok: Vec<(u64, i64, i64)> = Vec::new();
    let mut inv_ff_left: Vec<(i64, i64, u64)> = Vec::new();
    let mut inv_ff_right_ok: Vec<(u64, i64, i64)> = Vec::new();
    let mut inv_rr_left: Vec<(i64, i64, u64)> = Vec::new();
    let mut inv_rr_right_ok: Vec<(u64, i64)> = Vec::new();
    let mut inter_reads: Vec<InterRead> = Vec::new();
    let mut local_sa: Vec<SaSplit> = Vec::new();
    let mut inter_sa: Vec<SaSplit> = Vec::new();
    const FIRST_SEGMENT: u16 = 0x40;
    let discordant_lim = (ctx.cfg.insert_median + 4.0 * ctx.cfg.insert_sigma) as i64;
    let signal_disc_lim = (ctx.cfg.insert_median + 4.5 * ctx.cfg.insert_sigma) as i64;
    let is_cram = reader.is_cram();
    let cram_chunk_wide = fetch_hi - fetch_lo > 2_000_000;
    let mut cram_ref_lo = (fetch_lo - 500).max(0);
    let mut cram_ref: Option<Vec<u8>> = None;

    reader.query_each(header, &region, |rec| {
        let Some(dec) = decode_primary_record(rec)? else {
            return Ok(());
        };
        let mut ref_end = dec.pos + dec.seq.len() as i64;
        let mut has_signal = dec.unmapped;
        let mut has_left_clip = false;
        let mut has_right_clip = false;
        let mut has_indel = false;
        let mut bwa_clean_nm: u8 = 255;
        let mut has_sv_clip = dec.unmapped;
        let mut has_cigar_del = false;
        let owned = dec.pos >= chunk_start && dec.pos < chunk_end;

        if !dec.unmapped {
            let mut r = dec.pos;
            let mut q = 0usize;
            let mut max_clip = 0u32;
            let mut max_indel = 0u32;
            let mut ind_sum = 0u32;
            let mut small_cand: Option<(i64, u16, usize, usize)> = None;
            let mut small_cand_many = false;
            let ops = aln::cigar_ops(rec)?;
            let last = ops.len().saturating_sub(1);
            for (i, &(op, len)) in ops.iter().enumerate() {
                match op {
                    b'M' | b'=' | b'X' => {
                        if r >= chunk_start && r < chunk_end {
                            let from = r.max(chunk_start);
                            let to = (r + i64::from(len)).min(chunk_end);
                            let target_bins = if dec.mapq >= 20 {
                                &mut depth_bins
                            } else {
                                &mut low_mq_depth_bins
                            };
                            let mut p = from;
                            while p < to {
                                let b = (p / BIN) as usize;
                                let next = ((b as i64 + 1) * BIN).min(to);
                                *target_bins.entry(b).or_default() += (next - p) as u32;
                                p = next;
                            }
                        }
                        r += i64::from(len);
                        q += len as usize;
                    }
                    b'D' | b'N' => {
                        if op == b'D' {
                            max_indel = max_indel.max(len);
                            ind_sum = ind_sum.saturating_add(len);
                            if (4..=28).contains(&len)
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
                        if (4..=28).contains(&len)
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
                        if len >= 10 && (i == 0 || i == last) {
                            let qs = dec.qual.get(q..q + len as usize).unwrap_or(&[]);
                            let mean = if qs.is_empty() {
                                0.0
                            } else {
                                qs.iter().map(|&x| f64::from(x)).sum::<f64>() / qs.len() as f64
                            };
                            if mean >= 18.0 {
                                has_signal = true;
                                if i == 0 {
                                    has_left_clip = true;
                                }
                                if i == last {
                                    has_right_clip = true;
                                }
                            }
                        }
                        q += len as usize;
                    }
                    _ => {}
                }
            }
            ref_end = r;
            if max_clip >= 12 || max_indel >= 30 {
                has_sv_clip = true;
            }
            let need_small = small_cand.is_some() && !small_cand_many;
            if dec.mapq >= 20 && max_clip < 8 && (max_indel < 12 || need_small) {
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
                    if max_indel < 12 {
                        bwa_clean_nm = n.clamp(0, 254) as u8;
                    }
                    if need_small
                        && n <= i64::from(ind_sum) + 2
                        && let Some((ipos, del_len, q_lo, q_hi)) = small_cand
                    {
                        chunk_small_indels.push(SmallIndelObs {
                            pos: ipos,
                            del_len,
                            ins_seq: dec.seq[q_lo..q_hi].to_vec(),
                            frag: dec.frag,
                        });
                    }
                }
            }
            if owned && dec.mapq >= 20 {
                chunk_spans.push(ScanSpan {
                    start: dec.pos,
                    end: ref_end,
                    frag: dec.frag,
                });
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
                    chunk_clip_sites.push((dec.pos, false, dec.frag));
                    if cseq.len() >= 12 {
                        let mut probe = [0u8; 12];
                        probe.copy_from_slice(&cseq[cseq.len() - 12..]);
                        chunk_ins_clips.push(InsClipSite {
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
                    if l_clip_len >= 20 || is_tail {
                        chunk_clips.push(ScanClip {
                            pos: dec.pos,
                            right: false,
                            seq: cseq.to_vec(),
                            frag: dec.frag,
                        });
                    }
                }
                if r_clip_len >= 12 && dec.seq.len() >= r_clip_len as usize {
                    chunk_clip_sites.push((ref_end, true, dec.frag));
                    let cseq = &dec.seq[dec.seq.len() - r_clip_len as usize..];
                    if cseq.len() >= 12 {
                        let mut probe = [0u8; 12];
                        probe.copy_from_slice(&cseq[..12]);
                        chunk_ins_clips.push(InsClipSite {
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
                    if r_clip_len >= 20 || is_tail {
                        chunk_clips.push(ScanClip {
                            pos: ref_end,
                            right: true,
                            seq: cseq.to_vec(),
                            frag: dec.frag,
                        });
                    }
                }
            }
            let tlen = i64::from(dec.tlen);
            let mate_tid_opt = rec.mate_reference_sequence_id(header).transpose()?;
            let same_chr = mate_tid_opt == rec.reference_sequence_id(header).transpose()?;
            if owned && dec.mapq >= 20 && dec.flags & scan::PAIRED != 0 {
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
                    chunk_ins_anchors.push(InsAnchor {
                        pos: if right_facing { ref_end } else { dec.pos },
                        right_facing,
                        mate_tid: mtid,
                        mate_bin: mbin,
                        frag: dec.frag,
                    });
                }
            }
            if owned
                && dec.mapq >= 20
                && dec.flags & scan::PAIRED != 0
                && dec.flags & scan::MATE_UNMAPPED == 0
                && let Some(mstart) = rec.mate_alignment_start().transpose()?
            {
                let rev = dec.flags & scan::REVERSE != 0;
                let mate_rev = dec.flags & scan::MATE_REVERSE != 0;
                let mpos = usize::from(mstart) as i64 - 1;
                if same_chr {
                    if !rev && mate_rev && tlen > discordant_lim && tlen <= MAX_INTRA_SPAN {
                        disc_left.push((ref_end, mpos, tlen, dec.frag));
                    } else if rev && !mate_rev && (-tlen) > discordant_lim && (-tlen) <= MAX_INTRA_SPAN {
                        disc_right_ok.push((dec.frag, dec.pos));
                    }
                    if rev && !mate_rev && mpos > dec.pos + MIN_RF_SEP && mpos - dec.pos <= MAX_INTRA_SPAN {
                        rf_left.push((dec.pos, mpos, dec.frag));
                    } else if !rev && mate_rev && dec.pos > mpos + MIN_RF_SEP && dec.pos - mpos <= MAX_INTRA_SPAN {
                        rf_right_ok.push((dec.frag, dec.pos, ref_end));
                    }
                    if !rev && !mate_rev {
                        if (mpos > dec.pos && mpos - dec.pos <= MAX_INTRA_SPAN)
                            || (mpos == dec.pos && dec.flags & FIRST_SEGMENT != 0)
                        {
                            inv_ff_left.push((ref_end, mpos, dec.frag));
                        } else if (dec.pos > mpos && dec.pos - mpos <= MAX_INTRA_SPAN)
                            || (dec.pos == mpos && dec.flags & FIRST_SEGMENT == 0)
                        {
                            inv_ff_right_ok.push((dec.frag, dec.pos, ref_end));
                        }
                    }
                    if rev && mate_rev {
                        if (mpos > dec.pos && mpos - dec.pos <= MAX_INTRA_SPAN)
                            || (mpos == dec.pos && dec.flags & FIRST_SEGMENT != 0)
                        {
                            inv_rr_left.push((dec.pos, mpos, dec.frag));
                        } else if (dec.pos > mpos && dec.pos - mpos <= MAX_INTRA_SPAN)
                            || (dec.pos == mpos && dec.flags & FIRST_SEGMENT == 0)
                        {
                            inv_rr_right_ok.push((dec.frag, dec.pos));
                        }
                    }
                } else if let Some(mtid) = mate_tid_opt {
                    inter_reads.push(InterRead {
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
            if owned
                && dec.mapq >= 20
                && let Some(sa_str) = aln::sa_tag(rec)?
            {
                let rev = dec.flags & scan::REVERSE != 0;
                for sp in rearr::parse_sa_splits(
                    ctx.tid as u32,
                    dec.pos,
                    &ops,
                    rev,
                    &sa_str,
                    ctx.contig_ids,
                    dec.frag,
                ) {
                    if sp.tid1 == sp.tid2 {
                        local_sa.push(sp);
                    } else {
                        inter_sa.push(sp);
                    }
                }
            }
            if tlen.abs() > signal_disc_lim || dec.flags & scan::MATE_UNMAPPED != 0 || !same_chr {
                has_signal = true;
            }
        }
        reads.push(RawRead {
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
        });
        Ok(())
    })?;

    chunk_small_indels.sort_unstable_by_key(|x| x.pos);

    let costs = seq::mismatch_costs();
    let mut chunk_calls: Vec<Call> = Vec::new();
    let mut chunk_normal_models: Vec<(CallModelKey, NormalModel)> = Vec::new();
    let mut t_start = chunk_start;
    let mut read_cursor = 0usize;
    let mut tile_raw: Vec<&RawRead> = Vec::with_capacity(2048);

    while t_start < chunk_end {
        if reads.is_empty() {
            break;
        }
        let t_end = (t_start + TILE_SIZE).min(ctx.contig_len);
        let lo = (t_start - TILE_PAD).max(0);
        let hi = (t_end + TILE_PAD).min(ctx.contig_len);
        while read_cursor < reads.len() && reads[read_cursor].pos < lo - 400 {
            read_cursor += 1;
        }
        if read_cursor >= reads.len() {
            break;
        }
        if reads[read_cursor].pos >= hi {
            // Fast-forward over empty inter-region gaps inside wide sparse CRAM chunks.
            let target = reads[read_cursor].pos - TILE_SIZE - TILE_PAD;
            if target > t_start {
                let steps = ((target - t_start) / TILE_STEP).max(1);
                t_start += steps * TILE_STEP;
                continue;
            }
        }
        ctx.stats.tiles_total.fetch_add(1, Ordering::Relaxed);
        tile_raw.clear();
        let mut i = read_cursor;
        while i < reads.len() && reads[i].pos < hi {
            if reads[i].ref_end >= lo {
                tile_raw.push(&reads[i]);
            }
            i += 1;
        }
        if tile_raw.len() < 8 {
            t_start += TILE_STEP;
            continue;
        }
        let ref_lo = (t_start - LOCAL_REF_PAD).max(0);
        let ref_hi = (t_end + LOCAL_REF_PAD).min(ctx.contig_len);
        let local_ref = ctx.fasta.fetch(ctx.contig_name, ref_lo, ref_hi);
        if local_ref.is_empty() {
            t_start += TILE_STEP;
            continue;
        }
        let (asm_reads, has_activity) = assemble::prepare_tile_reads(
            &tile_raw,
            &local_ref,
            ctx.cfg.mismap,
            ctx.cfg.all_tiles,
            ctx.stats,
        );
        if !ctx.cfg.all_tiles && !has_activity {
            t_start += TILE_STEP;
            continue;
        }
        ctx.stats.tiles_active.fetch_add(1, Ordering::Relaxed);
        let approx_depth = (asm_reads.iter().map(|r| r.seq.len()).sum::<usize>() as f64)
            / ((hi - lo).max(1) as f64);
        if approx_depth > (6.0 * ctx.est_median_depth).max(200.0) {
            t_start += TILE_STEP;
            continue;
        }
        let ref_index = contig::build_ref_seed_index(&local_ref);
        let min_solid = if ctx.cfg.somatic {
            if approx_depth > (2.0 * ctx.est_median_depth).max(120.0) { 3 } else { 2 }
        } else if approx_depth > (1.8 * ctx.est_median_depth).max(55.0) || ctx.est_median_depth >= 55.0 {
            3
        } else {
            2
        };
        let (contigs, hub_contigs, cycle_contigs) = assemble::assemble_tile(
            &asm_reads,
            min_solid,
            ctx.cfg.somatic,
            &local_ref,
            &ref_index,
            ctx.stats,
        );
        if contigs.is_empty() && hub_contigs.is_empty() && cycle_contigs.is_empty() {
            t_start += TILE_STEP;
            continue;
        }

        let mut aligned_contigs: Vec<AlignedContig> = Vec::new();
        let mut candidates: Vec<CandidateEvent> = Vec::new();
        let mut overhangs: Vec<Overhang> = Vec::new();

        let mut next_cid = 1u32;
        for (cseq, cov) in &contigs {
            if contig::is_exact_substring(cseq, &local_ref, &ref_index) {
                continue;
            }
            ctx.stats.contigs_nonref.fetch_add(1, Ordering::Relaxed);
            let chain = contig::chain_contig(cseq, &local_ref, &ref_index);
            let cid = next_cid;
            next_cid += 1;
            if let Some(ac) =
                contig::align_contig_from_chain(cseq, *cov, &local_ref, ref_lo, &chain, cid, &mut overhangs)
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
                if contig::is_exact_substring(cseq, &local_ref, &ref_index) {
                    continue;
                }
                let chain = contig::chain_contig(cseq, &local_ref, &ref_index);
                let cid = next_cid;
                next_cid += 1;
                let _ = contig::align_contig_from_chain(
                    cseq,
                    *cov,
                    &local_ref,
                    ref_lo,
                    &chain,
                    cid,
                    &mut hub_overhangs,
                );
            }
        }
        let mut cycle_overhangs: Vec<Overhang> = Vec::new();
        for (cseq, cov) in &cycle_contigs {
            let chain = contig::chain_contig(cseq, &local_ref, &ref_index);
            let cid = next_cid;
            next_cid += 1;
            let _ = contig::align_contig_from_chain(
                cseq,
                *cov,
                &local_ref,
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
        let joined = contig::stitch_overhangs(
            &overhangs,
            &hub_overhangs,
            &oh_consumed,
            &local_ref,
            ref_lo,
            ctx.cfg.emit_unknown_ins,
            ctx.cfg.somatic,
        );
        ctx.stats.join_candidates.fetch_add(joined.len() as u64, Ordering::Relaxed);
        candidates.extend(joined);

        let core_lo = (t_start - 100).max(chunk_start);
        let core_hi = (t_start + TILE_STEP + 100).min(chunk_end);
        candidates.retain(|c| c.start >= core_lo && c.start < core_hi);
        if !candidates.is_empty() {
            ctx.stats.raw_candidates.fetch_add(candidates.len() as u64, Ordering::Relaxed);
            candidates.sort_by_key(|c| (c.start, c.end, c.svlen));
            let mut clusters: Vec<Vec<CandidateEvent>> = Vec::new();
            for cand in candidates {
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
            let raw_verify = assemble::build_verify_reads(&tile_raw, ctx.cfg.mismap);
            let si_lo = chunk_small_indels.partition_point(|x| x.pos < lo);
            let si_hi = chunk_small_indels.partition_point(|x| x.pos <= hi);
            let vctx = VerifyCtx {
                tid: ctx.tid,
                contig_name: ctx.contig_name,
                fasta: ctx.fasta,
                reads: &raw_verify,
                aligned_contigs: &aligned_contigs,
                small_indels: &chunk_small_indels[si_lo..si_hi],
                cfg: ctx.cfg,
                est_median_depth: ctx.est_median_depth,
                costs: &costs,
                mei_lib: ctx.mei_lib,
            };
            for cluster in clusters {
                chunk_calls.extend(verify::verify_cluster(&vctx, &cluster, &mut chunk_normal_models));
            }
        }
        t_start += TILE_STEP;
    }

    Ok(ChunkOut {
        calls: chunk_calls,
        normal_models: chunk_normal_models,
        depth_bins: depth_bins.into_iter().collect(),
        low_mq_depth_bins: low_mq_depth_bins.into_iter().collect(),
        clips: chunk_clips,
        clip_sites: chunk_clip_sites,
        ins_clips: chunk_ins_clips,
        ins_anchors: chunk_ins_anchors,
        spans: chunk_spans,
        disc_left,
        disc_right_ok,
        rf_left,
        rf_right_ok,
        inv_ff_left,
        inv_ff_right_ok,
        inv_rr_left,
        inv_rr_right_ok,
        inter_reads,
        local_sa,
        inter_sa,
    })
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

type SampledBamStats = (f64, Option<(f64, f64)>, Option<i64>);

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
    let est_insert = if tlens.len() >= 100 {
        tlens.sort_unstable();
        let med = tlens[tlens.len() / 2] as f64;
        let mut devs: Vec<f64> = tlens.iter().map(|&t| (t as f64 - med).abs()).collect();
        devs.sort_by(f64::total_cmp);
        let sigma = (1.4826 * devs[devs.len() / 2]).max(25.0);
        Some((med, sigma))
    } else {
        None
    };
    let est_rlen = if !rlens.is_empty() {
        rlens.sort_unstable();
        Some(rlens[rlens.len() / 2])
    } else {
        None
    };
    Ok((est_depth, est_insert, est_rlen))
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
        )?;
        calls_by_tid.entry(*tid).or_default().extend(calls);
        if targets.len() >= 2 {
            bnd_data_all.push(bnd_data);
        }
        if let Some(repo) = &shared_repo {
            repo.clear();
        }
    }

    let (ins_med, ins_sig, rlen) = cfg.resolved_library(fallback_insert, fallback_rlen);

    // Call interchromosomal translocations (`BND`) across all processed contigs.
    let mut bnd_pass_events = 0usize;
    if targets.len() >= 2 {
        let bnd_params = cfg.to_call_params(ins_med, ins_sig, rlen);
        let mut bnd_calls = rearr::call_bnd(&bnd_data_all, &contigs, &fasta, &bnd_params);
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

fn filter_assembled_calls(
    dedup_calls: &mut [Call],
    ev: &ContigEvidence,
    low_mq_depth: &[u32],
    median_depth: f64,
    eff_min_sup: usize,
    cfg: &EarlyConfig,
) {
    for c in dedup_calls.iter_mut() {
        if c.kind == Kind::Ins && c.alt.is_none() && c.svlen == 0 {
            c.filters.retain(|&f| f != "Small");
        }
        if c.assembled && c.frags.len() >= eff_min_sup.max(4) && c.bridge.is_some_and(|b| b >= 1) {
            c.filters.retain(|&f| f != "Unbridged");
        }
    }

    // Opposite-sign cancelling tandem-repeat pair guard.
    dedup_calls.sort_by_key(|c| (c.start, c.end));
    let mut mark_shift = vec![false; dedup_calls.len()];
    for i in 0..dedup_calls.len() {
        if !dedup_calls[i].filters.is_empty() || !dedup_calls[i].tr {
            continue;
        }
        for j in (i + 1)..dedup_calls.len() {
            if dedup_calls[j].start > dedup_calls[i].end + 450 {
                break;
            }
            if !dedup_calls[j].filters.is_empty() || !dedup_calls[j].tr {
                continue;
            }
            if dedup_calls[i].kind != dedup_calls[j].kind {
                let a = dedup_calls[i].svlen.abs();
                let b = dedup_calls[j].svlen.abs();
                let diff = a.abs_diff(b) as i64;
                if a > 0 && b > 0 && diff <= 60.max((a.max(b) * 2) / 5) {
                    mark_shift[i] = true;
                    mark_shift[j] = true;
                }
            }
        }
    }
    for (i, c) in dedup_calls.iter_mut().enumerate() {
        if mark_shift[i] {
            c.filters.push("RepeatShift");
        }
    }

    for c in dedup_calls.iter_mut() {
        // On long-read-length / BWA-MEM2 alignments, reads spanning a tandem-repeat deletion can
        // align cleanly to an adjacent repeat copy (NM <= 3), triggering `LowSupport` despite
        // homozygous bridging (`1/1`, `REFR == 0`) or clear copy-number loss (`DEPTHR <= 0.35`).
        if !cfg.somatic
            && c.assembled
            && c.kind == Kind::Del
            && !c.filters.is_empty()
            && c.filters.iter().all(|&f| f == "LowSupport")
            && c.frags.len() >= cfg.min_support.max(4)
            && c.bridge.is_some_and(|b| b >= 3)
            && ((c.gt == (1, 1) && c.ref_reads == 0)
                || c.depth_ratio.is_some_and(|r| r <= 0.35))
        {
            c.filters.clear();
        }
        if !c.filters.is_empty() {
            continue;
        }
        let af = c.frags.len() as f64 / (c.frags.len() + c.ref_reads as usize).max(1) as f64;
        if !cfg.somatic
            && c.kind == Kind::Del
            && (c.gt == (1, 1) || c.ref_reads == 0)
            && -c.svlen >= 200
            && c.depth_ratio.is_some_and(|r| r >= 0.60)
        {
            c.filters.push("FlatDepth");
        }
        if !cfg.somatic
            && c.filters.is_empty()
            && c.kind == Kind::Del
            && c.tr
            && af >= 0.25
            && -c.svlen >= 250
            && c.depth_ratio.is_some_and(|r| r >= 0.78)
        {
            c.filters.push("FlatDepth");
        }
        if c.filters.is_empty()
            && c.kind == Kind::Del
            && c.assembled
            && -c.svlen >= 250
            && c.pairs == 0
            && c.bridge.is_some_and(|b| b > 2 * c.frags.len() as u32)
        {
            c.filters.push("RepeatShift");
        }
        if c.filters.is_empty()
            && matches!(c.kind, Kind::Del | Kind::Dup)
            && c.tr
            && c.svlen.abs() >= 1_500
            && c.pairs == 0
        {
            c.filters.push("RepeatShift");
        }
        if (!cfg.somatic || !c.tr)
            && c.filters.is_empty()
            && matches!(c.kind, Kind::Ins | Kind::Dup)
            && c.assembled
            && !c.joined
            && c.family.is_none()
            && c.gap_reads == 0
            && c.split_reads > 0
            && af >= 0.25
            && c.svlen >= 300
        {
            let mean_bin = |a: i64, b: i64| -> f64 {
                let lo = (a.max(0) / BIN) as usize;
                let hi = ((b.max(a) / BIN) as usize).min(ev.depth.len());
                if hi <= lo {
                    return 0.0;
                }
                let s: u64 = ev.depth[lo..hi].iter().map(|&v| u64::from(v)).sum();
                s as f64 / (hi - lo) as f64
            };
            let dup_end = c.start + c.svlen;
            let inside = mean_bin(c.start, dup_end);
            let flank = 0.5 * (mean_bin(c.start - 800, c.start - 200) + mean_bin(dup_end + 200, dup_end + 800));
            let min_dr = if cfg.somatic { 1.15 } else { 1.20 };
            if flank > 0.0 && inside / flank < min_dr {
                c.filters.push("FlatDepth");
            }
        }
        let is_oh_ins = c.kind == Kind::Ins
            && c.joined
            && c.gap_reads == 0
            && c.pairs == 0
            && (c.alt.is_none() || c.family.is_some());
        let is_split_ins = c.kind == Kind::Ins
            && c.assembled
            && !c.joined
            && c.gap_reads == 0
            && c.split_reads > 0
            && c.alt.is_some();
        if c.filters.is_empty() && (is_oh_ins || is_split_ins) && median_depth >= 4.0 {
            let mq20_d = seq::mean_depth(&ev.depth, c.start - 100, c.start + 100);
            let low_d = seq::mean_depth(low_mq_depth, c.start - 100, c.start + 100);
            let tot_d = mq20_d + low_d;
            if tot_d > 3.5 * median_depth || (tot_d > 0.0 && low_d / tot_d > 0.60) {
                c.filters.push("MaxDepth");
            }
        }
        if cfg.somatic && c.filters.is_empty() && is_oh_ins && c.family.is_none() && af < 0.10 {
            c.filters.push("LowAlleleFraction");
        }
        if c.tr
            && c.alt
                .as_ref()
                .is_some_and(|a| a.len().min((c.end - c.start).max(0) as usize) >= 40)
        {
            c.filters.push("RepeatShift");
        }
        let large_del_depth = c.kind == Kind::Del
            && -c.svlen >= 1_000
            && c.depth_ratio.is_some_and(|r| r < 0.65);
        if c.gq < 18.0 && c.qual < 30.0 && !large_del_depth {
            c.filters.push("LowQual");
        }
        if c.filters.is_empty()
            && c.del_collapse_suspect
            && c.pairs < 2
            && c.depth_ratio.is_none_or(|r| r >= 0.72)
        {
            c.filters.push("RepeatShift");
        }
        if cfg.somatic
            && c.filters.is_empty()
            && c.kind == Kind::Del
            && -c.svlen >= 250
            && af >= 0.40
            && c.depth_ratio.is_some_and(|r| r >= 0.88)
        {
            c.filters.push("FlatDepth");
        }
    }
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
) -> std::io::Result<(Vec<Call>, ContigBndData)> {
    let started = Instant::now();
    let mut cfg = base_cfg.clone();
    let (est_median_depth, est_insert, est_rlen) =
        sample_bam_stats(reader, header, &cfg.bam, tid, chrom, reg_start, reg_end)?;
    if let Some(ins) = est_insert {
        *fallback_insert = Some(ins);
    }
    if let Some(rl) = est_rlen {
        *fallback_rlen = Some(rl);
    }
    let (ins_med, ins_sig, rlen) =
        cfg.resolved_library(est_insert.or(*fallback_insert), est_rlen.or(*fallback_rlen));
    cfg.insert_median = ins_med;
    cfg.insert_sigma = ins_sig;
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

    struct ContigAccum {
        all_calls: Vec<Call>,
        normal_model_map: FxHashMap<CallModelKey, NormalModel>,
        ev: ContigEvidence,
        low_mq_depth: Vec<u32>,
        all_clip_sites: Vec<(i64, bool, u64)>,
        all_ins_clips: Vec<InsClipSite>,
        all_ins_anchors: Vec<InsAnchor>,
        all_disc_left: Vec<(i64, i64, i64, u64)>,
        disc_right_set: FxHashSet<(u64, i64)>,
        all_rf_left: Vec<(i64, i64, u64)>,
        rf_right_map: FxHashMap<(u64, i64), i64>,
        all_inv_ff_left: Vec<(i64, i64, u64)>,
        inv_ff_right_map: FxHashMap<(u64, i64), i64>,
        all_inv_rr_left: Vec<(i64, i64, u64)>,
        inv_rr_right_set: FxHashSet<(u64, i64)>,
        all_inter_reads: Vec<InterRead>,
        all_local_sa: Vec<SaSplit>,
        all_inter_sa: Vec<SaSplit>,
        err: Option<std::io::Error>,
    }

    let mut init_ev = ContigEvidence { tid, ..Default::default() };
    init_ev.depth.resize(max_bin, 0);
    let accum = std::sync::Mutex::new(ContigAccum {
        all_calls: Vec::new(),
        normal_model_map: FxHashMap::default(),
        ev: init_ev,
        low_mq_depth: vec![0; max_bin],
        all_clip_sites: Vec::new(),
        all_ins_clips: Vec::new(),
        all_ins_anchors: Vec::new(),
        all_disc_left: Vec::new(),
        disc_right_set: FxHashSet::default(),
        all_rf_left: Vec::new(),
        rf_right_map: FxHashMap::default(),
        all_inv_ff_left: Vec::new(),
        inv_ff_right_map: FxHashMap::default(),
        all_inv_rr_left: Vec::new(),
        inv_rr_right_set: FxHashSet::default(),
        all_inter_reads: Vec::new(),
        all_local_sa: Vec::new(),
        all_inter_sa: Vec::new(),
        err: None,
    });

    let chunk_ctx = ChunkCtx {
        fasta,
        contig_name: chrom,
        tid,
        contig_ids,
        contig_len,
        cfg: &cfg,
        est_median_depth,
        mei_lib,
        stats: &stats,
    };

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
                loop {
                    if aborted.load(Ordering::Relaxed) {
                        break;
                    }
                    let idx = next_chunk.fetch_add(1, Ordering::Relaxed) as usize;
                    if idx >= chunks.len() {
                        break;
                    }
                    let (cs, ce) = chunks[idx];
                    match process_chunk(&mut t_reader, &t_header, &chunk_ctx, cs, ce) {
                        Ok(co) => {
                            let mut acc = accum.lock().unwrap();
                            acc.all_calls.extend(co.calls);
                            for (key, model) in co.normal_models {
                                acc.normal_model_map.entry(key).or_insert(model);
                            }
                            for (b, v) in co.depth_bins {
                                if b < acc.ev.depth.len() {
                                    acc.ev.depth[b] = acc.ev.depth[b].saturating_add(v);
                                }
                            }
                            for (b, v) in co.low_mq_depth_bins {
                                if b < acc.low_mq_depth.len() {
                                    acc.low_mq_depth[b] = acc.low_mq_depth[b].saturating_add(v);
                                }
                            }
                            acc.ev.clips.extend(co.clips);
                            acc.all_clip_sites.extend(co.clip_sites);
                            acc.all_ins_clips.extend(co.ins_clips);
                            acc.all_ins_anchors.extend(co.ins_anchors);
                            acc.ev.spans.extend(co.spans);
                            acc.all_disc_left.extend(co.disc_left);
                            acc.disc_right_set.extend(co.disc_right_ok);
                            acc.all_rf_left.extend(co.rf_left);
                            for (f, p, re) in co.rf_right_ok {
                                acc.rf_right_map.insert((f, p), re);
                            }
                            acc.all_inv_ff_left.extend(co.inv_ff_left);
                            for (f, p, re) in co.inv_ff_right_ok {
                                acc.inv_ff_right_map.insert((f, p), re);
                            }
                            acc.all_inv_rr_left.extend(co.inv_rr_left);
                            acc.inv_rr_right_set.extend(co.inv_rr_right_ok);
                            acc.all_inter_reads.extend(co.inter_reads);
                            acc.all_local_sa.extend(co.local_sa);
                            acc.all_inter_sa.extend(co.inter_sa);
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
            });
        }
    });

    let acc = accum.into_inner().unwrap();
    if let Some(e) = acc.err {
        return Err(e);
    }
    let ContigAccum {
        mut all_calls,
        normal_model_map,
        mut ev,
        low_mq_depth,
        mut all_clip_sites,
        mut all_ins_clips,
        all_ins_anchors,
        all_disc_left,
        disc_right_set,
        all_rf_left,
        rf_right_map,
        all_inv_ff_left,
        inv_ff_right_map,
        all_inv_rr_left,
        inv_rr_right_set,
        all_inter_reads,
        all_local_sa,
        all_inter_sa,
        err: _,
    } = acc;
    ev.spans.sort_unstable_by_key(|s| (s.start, s.end));
    ev.clips.sort_unstable_by_key(|c| c.pos);
    for (left_end, right_start, tlen, frag) in all_disc_left {
        if disc_right_set.contains(&(frag, right_start)) {
            ev.pairs.push(ScanPair { left_end, right_start, tlen, frag });
        }
    }
    let rf_pairs: Vec<(i64, i64, u64)> = all_rf_left
        .into_iter()
        .filter_map(|(pos, mpos, frag)| rf_right_map.get(&(frag, mpos)).map(|&m_end| (pos, m_end, frag)))
        .collect();
    let ff_pairs: Vec<(i64, i64, u64)> = all_inv_ff_left
        .into_iter()
        .filter_map(|(ref_end, mpos, frag)| inv_ff_right_map.get(&(frag, mpos)).map(|&m_end| (ref_end, m_end, frag)))
        .collect();
    let rr_pairs: Vec<(i64, i64, u64)> = all_inv_rr_left
        .into_iter()
        .filter(|&(_, mpos, frag)| inv_rr_right_set.contains(&(frag, mpos)))
        .collect();

    all_calls.sort_by(|a, b| {
        a.start
            .cmp(&b.start)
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
            if c.frags.len() > o.frags.len() || (c.frags.len() == o.frags.len() && c.qual > o.qual) {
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
                if c.pairs >= 4 && c.frags.len() >= cfg.min_support {
                    c.filters.retain(|&f| f != "LowSupport");
                }
                if c.gap_reads == 0 {
                    (c.gt, c.gq, c.qual) =
                        call::genotype_for(c.frags.len() as u32, c.ref_reads, cfg.somatic);
                }
            }
        }
    }
    // Attach fitting outward-facing `RF` pairs to assembled large tandem duplications (`DUP >= 500 bp`).
    if !rf_pairs.is_empty() {
        let reach = (cfg.insert_median + 4.0 * cfg.insert_sigma).max(400.0) as i64;
        for c in &mut dedup_calls {
            if c.kind != Kind::Dup || c.svlen < 500 {
                continue;
            }
            let mut pe_frags: FxHashSet<u64> = FxHashSet::default();
            for &(p1, p2, frag) in &rf_pairs {
                if matches_rf_pair(p1, p2, c.start, c.end, reach) {
                    pe_frags.insert(frag);
                    c.frags.insert(frag);
                }
            }
            if !pe_frags.is_empty() {
                c.pairs = pe_frags.len() as u32;
                if c.frags.len() >= cfg.min_support {
                    c.filters.retain(|&f| f != "LowSupport");
                }
                (c.gt, c.gq, c.qual) =
                    call::genotype_for(c.frags.len() as u32, c.ref_reads, cfg.somatic);
            }
        }
    }

    let call_params = cfg.to_call_params(cfg.insert_median, cfg.insert_sigma, cfg.read_length);
    call::finish(&mut dedup_calls, &ev, chrom, fasta, &call_params);

    let median_depth = ev.median_depth();
    let eff_min_sup = call::min_support_for(median_depth, &call_params);
    filter_assembled_calls(&mut dedup_calls, &ev, &low_mq_depth, median_depth, eff_min_sup, &cfg);

    // Supplement with MEI, pair-only DEL, large DUP/INV, and bilateral discordant-mate <INS>.
    all_clip_sites.sort_unstable_by_key(|c| c.0);
    let mut direct_calls = match mei_lib {
        Some(lib) => mei::calls(tid, chrom, &ev, lib, fasta, cfg.mei_symbolic, None),
        None => Vec::new(),
    };
    direct_calls.extend(call::candidates(&ev, &call_params));
    direct_calls.extend(rearr::call_intra(
        tid,
        chrom,
        fasta,
        &ev,
        &low_mq_depth,
        &all_clip_sites,
        rf_pairs,
        ff_pairs,
        rr_pairs,
        &all_local_sa,
        &dedup_calls,
        &call_params,
    ));
    if cfg.emit_unknown_ins {
        direct_calls.extend(disc_mate_ins_calls(
            tid,
            chrom,
            fasta,
            &ev,
            &low_mq_depth,
            median_depth,
            &all_ins_anchors,
            &mut all_ins_clips,
            &dedup_calls,
            &cfg,
        ));
    }
    call::finish(&mut direct_calls, &ev, chrom, fasta, &call_params);

    let mut iu_anchors: Vec<InsAnchor> = all_ins_anchors
        .iter()
        .copied()
        .filter(|a| a.mate_tid != tid as i32)
        .collect();
    iu_anchors.sort_unstable_by_key(|a| a.pos);
    let min_mei_pe = (0.06 * median_depth).round().clamp(5.0, 7.0) as usize;
    for d in &mut direct_calls {
        if d.kind == Kind::Ins && d.alt.is_none() && d.svlen == 0 {
            d.filters.retain(|&f| f != "Small");
        }
        if d.filters.is_empty() && d.family.is_some() && d.gq < 18.0 && d.qual < 30.0 {
            d.filters.push("LowQual");
        }
        if d.filters.is_empty() && d.family.is_some() && median_depth >= 4.0 {
            let (lo, hi) = (d.start - 500, d.start + 500);
            let i0 = iu_anchors.partition_point(|a| a.pos < lo);
            let mut pe_frags: FxHashSet<u64> = FxHashSet::default();
            for a in &iu_anchors[i0..] {
                if a.pos > hi {
                    break;
                }
                if (a.right_facing && a.pos <= d.start + 80)
                    || (!a.right_facing && a.pos >= d.start - 80)
                {
                    pe_frags.insert(a.frag);
                }
            }
            if pe_frags.len() < min_mei_pe {
                d.filters.push("LowSupport");
            }
        }
        if !cfg.somatic
            && d.filters.is_empty()
            && !d.precise()
            && d.kind == Kind::Del
            && median_depth >= 4.0
        {
            let bad_be = f64::from(d.pairs) > 3.0 * median_depth
                || [d.start, d.end].iter().any(|&bp| {
                    let mq20_d = seq::mean_depth(&ev.depth, bp - 100, bp + 100);
                    let low_d = seq::mean_depth(&low_mq_depth, bp - 100, bp + 100);
                    mq20_d + low_d > 3.5 * median_depth
                });
            if bad_be {
                d.filters.push("MaxDepth");
            }
        }
        if d.filters.is_empty()
            && d.kind == Kind::Del
            && d.alt.is_none()
            && -d.svlen < 1_000
            && !d.depth_ratio.is_some_and(|r| r < 0.35)
        {
            d.filters.push("FlatDepth");
        }
        let d_af = d.frags.len() as f64 / (d.frags.len() + d.ref_reads as usize).max(1) as f64;
        if d.filters.is_empty() && !d.precise() && d.kind == Kind::Del && -d.svlen >= 1_000 {
            let (dir_sim, _) = call::breakend_kmer_sim(fasta, chrom, d.start, d.end);
            if dir_sim >= 0.12 && d.depth_ratio.is_none_or(|r| r >= 0.85) {
                d.filters.push("RepeatShift");
            } else if cfg.somatic
                && d.depth_ratio
                    .is_some_and(|r| (d_af >= 0.20 && r >= 0.88) || r >= 1.00)
            {
                d.filters.push("FlatDepth");
            }
        }
        if cfg.somatic
            && d.filters.is_empty()
            && d.kind == Kind::Dup
            && d.sa_reads == 0
            && d_af >= 0.25
            && d.depth_ratio.is_some_and(|r| r < 1.15)
        {
            d.filters.push("FlatDepth");
        }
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
                a.start - 200 <= d.end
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
        if c.kind == Kind::Ins && c.alt.is_none() && c.svlen == 0 {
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
        &ev,
        &low_mq_depth,
        &all_clip_sites,
        all_inter_reads,
        all_inter_sa,
    );

    let pass = dedup_calls.iter().filter(|c| c.filters.is_empty()).count();
    let pairs_seen = stats.pairs_seen.load(Ordering::Relaxed);
    let pairs_merged = stats.pairs_merged.load(Ordering::Relaxed);
    eprintln!(
        "[{:>6.1}s] {chrom}:{}-{} ({n_threads}t, median_depth={:.1}x, ins={:.0}+/-{:.0}, rlen={}): tiles {}/{} (fast_ref {}), merged {}/{} ({:.1}%), ec_fixes {}, nonref_contigs {}, cands {} (del {}, dup {}, join {}, direct_pass {}), calls {} ({} PASS)",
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
        dedup_calls.len(),
        pass,
    );
    Ok((dedup_calls, bnd_data))
}

/// Detect symbolic unknown-length `<INS>` events from bilateral inward-facing discordant or
/// unmapped mate anchors paired with tight bilateral soft-clip piles.
#[allow(clippy::too_many_arguments)]
fn disc_mate_ins_calls(
    tid: usize,
    chrom: &str,
    fasta: &Fasta,
    ev: &ContigEvidence,
    low_mq_depth: &[u32],
    med: f64,
    anchors: &[InsAnchor],
    ins_clips: &mut [InsClipSite],
    existing: &[Call],
    cfg: &EarlyConfig,
) -> Vec<Call> {
    if anchors.is_empty() || med < 4.0 {
        return Vec::new();
    }
    let min_side: usize = if cfg.somatic {
        ((0.08 * med).round() as usize).max(cfg.min_support.max(6))
    } else {
        (0.28 * med).round().max(4.0) as usize
    };
    let min_clip_pile: usize = if cfg.somatic {
        2
    } else {
        (0.06 * med).round().max(2.0) as usize
    };

    let mut fwd: Vec<InsAnchor> = anchors.iter().copied().filter(|a| a.right_facing).collect();
    let mut rev: Vec<InsAnchor> = anchors.iter().copied().filter(|a| !a.right_facing).collect();
    fwd.sort_unstable_by_key(|a| a.pos);
    rev.sort_unstable_by_key(|a| a.pos);
    ins_clips.sort_unstable_by_key(|c| c.pos);

    let cluster = |pts: &[InsAnchor]| -> Vec<(usize, usize)> {
        let mut out: Vec<(usize, usize)> = Vec::new();
        let mut i = 0;
        while i < pts.len() {
            let mut j = i + 1;
            while j < pts.len() && pts[j].pos - pts[j - 1].pos <= 250 {
                j += 1;
            }
            if j - i >= min_side && pts[j - 1].pos - pts[i].pos <= 1_000 {
                out.push((i, j));
            }
            i = j;
        }
        out
    };
    let f_clusters = cluster(&fwd);
    let r_clusters = cluster(&rev);
    if f_clusters.is_empty() || r_clusters.is_empty() {
        return Vec::new();
    }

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

    let mut out: Vec<Call> = Vec::new();
    let mut j = 0usize;
    for &(fi, fj) in &f_clusters {
        let fc = &fwd[fi..fj];
        let fe = fc[fc.len() - 1].pos;
        while j < r_clusters.len() && rev[r_clusters[j].0].pos < fe - 200 {
            j += 1;
        }
        let mut k = j;
        while k < r_clusters.len() && rev[r_clusters[k].0].pos <= fe + 100 {
            let (ri, rj) = r_clusters[k];
            let rc = &rev[ri..rj];
            let rs = rc[0].pos;
            k += 1;

            let f_frags: FxHashSet<u64> = fc.iter().map(|a| a.frag).collect();
            let r_frags: FxHashSet<u64> = rc.iter().map(|a| a.frag).collect();
            if f_frags.len() < min_side || r_frags.len() < min_side {
                continue;
            }
            let f_iu = fc.iter().filter(|a| a.mate_tid != tid as i32).count();
            let r_iu = rc.iter().filter(|a| a.mate_tid != tid as i32).count();
            if f_iu * 2 < fc.len() || r_iu * 2 < rc.len() {
                continue;
            }
            if let (Some((fb, ff)), Some((rb, rf))) = (modal_bin(fc), modal_bin(rc))
                && ((fb == rb && ff >= 0.35 && rf >= 0.35)
                    || (fb.0 != rb.0 && (ff >= 0.70 || rf >= 0.70)))
            {
                continue;
            }
            let brk = (fe + rs) / 2;
            let mq20_d = seq::mean_depth(&ev.depth, brk - 100, brk + 100);
            let low_d = seq::mean_depth(low_mq_depth, brk - 100, brk + 100);
            if mq20_d < 0.45 * med || mq20_d + low_d > 2.4 * med || low_d > 0.45 * mq20_d {
                continue;
            }

            let (c_lo, c_hi) = (brk - 80, brk + 80);
            let idx0 = ins_clips.partition_point(|c| c.pos < c_lo);
            let mut r_pts: Vec<InsClipSite> = Vec::new();
            let mut l_pts: Vec<InsClipSite> = Vec::new();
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
            let Some((nr_clip, pos_r, rf_clips, r_mem)) = tight_pile(&r_pts) else {
                continue;
            };
            let Some((nl_clip, pos_l, lf_clips, l_mem)) = tight_pile(&l_pts) else {
                continue;
            };
            if nr_clip < min_clip_pile || nl_clip < min_clip_pile {
                continue;
            }
            if pos_r - pos_l > 25 && !r_mem.is_empty() && !l_mem.is_empty() {
                let l_ext_f =
                    l_mem.iter().filter(|c| c.ref_end > pos_r + 10).count() as f64 / l_mem.len() as f64;
                let r_ext_f =
                    r_mem.iter().filter(|c| c.ref_start < pos_l - 10).count() as f64 / r_mem.len() as f64;
                let dbl_f = (l_mem.iter().filter(|c| c.has_other_clip).count()
                    + r_mem.iter().filter(|c| c.has_other_clip).count()) as f64
                    / (l_mem.len() + r_mem.len()) as f64;
                if l_ext_f < 0.20
                    && r_ext_f < 0.20
                    && (dbl_f >= 0.30 || !call::in_repeat(fasta, chrom, pos_l, pos_r))
                {
                    continue;
                }
            }
            let at = (pos_r + pos_l) / 2;
            let ref_win = fasta.fetch(chrom, (at - 200).max(0), at + 200);
            let tot_c = r_mem.len() + l_mem.len();
            let in_ref_n = r_mem
                .iter()
                .chain(l_mem.iter())
                .filter(|c| ref_win.windows(12).any(|w| w == c.probe))
                .count();
            if tot_c > 0 && in_ref_n * 100 >= tot_c * 60 {
                continue;
            }
            let bin_at = (at.max(0) / BIN) as usize;
            let at_mq20 = f64::from(ev.depth.get(bin_at).copied().unwrap_or(0)) / BIN as f64;
            let at_low = f64::from(low_mq_depth.get(bin_at).copied().unwrap_or(0)) / BIN as f64;
            if at_mq20 < 0.45 * med || at_mq20 + at_low > 2.4 * med || at_low > 0.45 * at_mq20 {
                continue;
            }
            let suppressed = existing.iter().any(|c| {
                (c.kind == Kind::Ins && c.filters.is_empty() && (c.start - at).abs() <= 250)
                    || (c.kind == Kind::Del
                        && c.filters.is_empty()
                        && c.start - 500 <= at
                        && at <= c.end + 500)
                    || (c.assembled
                        && c.filters.contains(&"Small")
                        && (c.start - at).abs() <= 150)
            });
            if suppressed || out.iter().any(|o| (o.start - at).abs() <= 250) {
                continue;
            }

            let mut frags: FxHashSet<u64> = f_frags.union(&r_frags).copied().collect();
            frags.extend(rf_clips);
            frags.extend(lf_clips);
            let mut call = Call::new(tid, at, at, None, 0);
            call.kind = Kind::Ins;
            call.pairs = (f_frags.len() + r_frags.len()) as u32;
            call.split_reads = (nr_clip + nl_clip) as u32;
            call.frags = frags;
            out.push(call);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use crate::assemble::{assemble_tile, merge_pair, AsmRead, RawRead, TileStats};
    use crate::contig::{align_contig_from_chain, build_ref_seed_index, chain_contig};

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
                        mismap: 1e-6,
                        bwa_clean_nm: 255,
                        has_sv_clip: true,
                        has_cigar_del: false,
                        tlen: 0,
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
                        mismap: 1e-6,
                        bwa_clean_nm: 255,
                        has_sv_clip: true,
                        has_cigar_del: false,
                        tlen: 0,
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
}
