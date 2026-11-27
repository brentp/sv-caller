//! Early-assembly short-read SV caller (v2):
//! 1. Stream reads in overlapping genomic tiles (parallelized by 500 kb chunks).
//! 2. Pair R1/R2 within each tile (recovering mate MAPQ locally without MQ tags) and
//!    merge unambiguous overlapping read pairs into 151-290 bp super-reads.
//! 3. Error-correct singleton sequencing errors at k=25.
//! 4. Run iterative multi-k de Bruijn graph assembly (k = 31 -> 55 -> 85 -> 115 -> 145)
//!    with fast reference early-exit after k=31 when a tile is purely linear reference,
//!    and read-threaded contig extension that refuses chimeric repeat-cycle collapses.
//! 5. Align assembled contigs back to the local reference (anchor chaining with 2-piece
//!    affine gap penalties + base-level refinement + bidirectional split-contig search
//!    for large deletions AND tandem duplications + opposing overhang stitching with TSDs).
//! 6. Verify and genotype clusters using the ACTUAL assembled contigs (preserving phased
//!    SNPs/indels!) alongside non-SV assembled background contigs in a diploid pair-likelihood
//!    model, then apply depth and support filters.

use std::fs::File;
use std::io::BufWriter;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use rustc_hash::{FxHashMap, FxHashSet};

use crate::aln::{self, AlnReader};
use crate::call::{self, Call, CallParams, Kind};
use crate::fasta::Fasta;
use crate::mei;
use crate::rearr::{self, ContigBndData, InterRead, SaSplit, MAX_INTRA_SPAN, MIN_RF_SEP};
use crate::scan::{self, Clip as ScanClip, ContigEvidence, Pair as ScanPair, Span as ScanSpan, BIN};
use crate::vcf;

const TILE_SIZE: i64 = 4_000;
const TILE_STEP: i64 = 3_000;
const TILE_PAD: i64 = 450;
const CHUNK_SIZE: i64 = 500_000;
const LOCAL_REF_PAD: i64 = 2_000;
const WIDE_DEL_PAD: i64 = 60_000;
const WIDE_DUP_PAD: i64 = 20_000;
const DEFAULT_QUAL: u8 = 30;
const QUAL_CAP: u8 = 40;
const MIN_PAIR_OVL: usize = 12;
const EC_K: usize = 25;
const MULTI_KS: &[usize] = &[31, 61, 95, 135];
const SEED: usize = 15;
const PLACE_SEED: usize = 16;
const MAX_MISMATCHES: u32 = 8;
const JUNCTION_ANCHOR: i64 = 8;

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

#[derive(Clone)]
struct RawRead {
    frag: u64,
    name: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    pos: i64,
    ref_end: i64,
    mapq: u8,
    flags: u16,
    has_signal: bool,
    has_left_clip: bool,
    has_right_clip: bool,
    has_indel: bool,
    unmapped: bool,
    /// If mapped cleanly (MAPQ>=20, no clip>=8, no indel>=12), the BWA edit count (NM), else 255.
    bwa_clean_nm: u8,
    has_sv_clip: bool,
    tlen: i32,
}

#[derive(Clone)]
struct AsmRead {
    frag: u64,
    seq: Vec<u8>,
    qual: Vec<u8>,
    pos: i64,
    ref_end: i64,
    mismap: f64,
    bwa_clean_nm: u8,
    has_sv_clip: bool,
    tlen: i32,
}

#[derive(Clone, Debug)]
struct OhPair {
    r_brk: i64,
    r_flank: Vec<u8>,
    r_seq: Vec<u8>,
    l_brk: i64,
    l_seq: Vec<u8>,
    l_flank: Vec<u8>,
}

/// Exact haplotype/junction model captured during tumor verification so matched-normal scoring
/// evaluates normal reads against the exact same phased alleles (preserving flanking germline
/// SNPs/small indels and split-duplication micro-insertions).
enum NormalModel {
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

type CallModelKey = (Kind, i64, i64, i64);

#[derive(Clone, Debug)]
struct CandidateEvent {
    start: i64,
    end: i64,
    alt: Option<Vec<u8>>,
    svlen: i64,
    from_join: bool,
    /// For tandem duplications found by split-contig alignment (reference [dup_start, dup_end) duplicated).
    dup_span: Option<(i64, i64)>,
    /// For unknown-length <INS> from opposing assembled overhangs (carrying their assembled flanks).
    oh_pair: Option<OhPair>,
}

/// An assembled contig aligned to a reference span `[ref_start, ref_end)`, carrying its
/// full phased sequence (SNPs, small indels, and any SVs), exact chain anchors, and extracted SVs.
#[derive(Clone)]
struct AlignedContig {
    ref_start: i64,
    ref_end: i64,
    /// Contig slice corresponding to `[ref_start, ref_end)` (aligned portion from first to last anchor).
    seq: Vec<u8>,
    /// Exact chain anchors in coordinates relative to `seq` (`q - q_lo`) and genomic `r` (`ref_start_base + r`).
    anchors: Vec<(usize, i64, usize)>,
    /// Extracted SV events with both genomic coordinates and offsets `(hs, he)` inside `seq`.
    events: Vec<(CandidateEvent, usize, usize)>,
}

#[derive(Clone)]
struct Overhang {
    contig_id: u32,
    right: bool,
    brk: i64,
    seq: Vec<u8>,
    flank: Vec<u8>,
    cov: f32,
}

#[derive(Default)]
struct TileStats {
    tiles_total: AtomicU64,
    tiles_active: AtomicU64,
    tiles_fast_ref: AtomicU64,
    pairs_seen: AtomicU64,
    pairs_merged: AtomicU64,
    bases_corrected: AtomicU64,
    contigs_nonref: AtomicU64,
    raw_candidates: AtomicU64,
    split_del_candidates: AtomicU64,
    split_dup_candidates: AtomicU64,
    join_candidates: AtomicU64,
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

fn read_mismap(mapq: u8, floor: f64) -> f64 {
    if mapq == 255 {
        floor
    } else {
        10f64.powf(-f64::from(mapq) / 10.0).max(floor)
    }
}

/// Merge an overlapping inward read pair (fwd = 5'->3' on ref, rev = 5'->3' on ref).
/// Guards against tandem-repeat collapse:
/// 1. Refuses ambiguous overlaps (multiple shifts with similar score).
/// 2. When both reads are mapped cleanly without inner facing clips or indels, ONLY accepts an
///    overlap consistent with their aligned reference overlap (`|ovl - ref_ovl| <= 4`). Otherwise
///    a non-overlapping pair whose left read ends in copy 1 and right read starts in copy 2 of a
///    2-copy tandem repeat would be falsely fused into a synthetic deletion super-read!
fn merge_pair(fwd: &RawRead, rev: &RawRead, local_ref: &[u8]) -> Option<(Vec<u8>, Vec<u8>)> {
    let a = &fwd.seq;
    let b = &rev.seq;
    let qa = &fwd.qual;
    let qb = &rev.qual;
    if a.len() < MIN_PAIR_OVL || b.len() < MIN_PAIR_OVL {
        return None;
    }
    let both_clean_mapped = !fwd.unmapped
        && !rev.unmapped
        && !fwd.has_right_clip
        && !rev.has_left_clip
        && !fwd.has_indel
        && !rev.has_indel;
    let ref_ovl = fwd.ref_end - rev.pos;
    if both_clean_mapped && ref_ovl < (MIN_PAIR_OVL as i64 - 4) {
        return None;
    }
    let max_ovl = a.len().min(b.len());
    let mut best: Option<(usize, usize, i32)> = None;
    let mut good_hits: Vec<(usize, usize, i32)> = Vec::new();
    for ovl in MIN_PAIR_OVL..=max_ovl {
        let max_mm = if ovl < 20 { 0 } else { (ovl / 15).max(1) };
        let a_off = a.len() - ovl;
        let mut mm = 0usize;
        let mut bad_n = false;
        for i in 0..ovl {
            let ba = a[a_off + i];
            let bb = b[i];
            if ba == b'N' || bb == b'N' {
                bad_n = true;
                break;
            }
            if ba != bb {
                mm += 1;
                if mm > max_mm {
                    break;
                }
            }
        }
        if !bad_n && mm <= max_mm {
            let score = ovl as i32 - 8 * mm as i32;
            good_hits.push((ovl, mm, score));
            if best.is_none_or(|b| score > b.2) {
                best = Some((ovl, mm, score));
            }
        }
    }
    let (ovl, mm, best_score) = best?;
    if both_clean_mapped && (ovl as i64 - ref_ovl).abs() > 4 {
        return None;
    }
    // Never collapse a pair across a deletion-sized gap (`ovl > ref_ovl + 10`) unless the
    // facing ends actually carry a clip/unmapped signal AND the overlap sequence is not
    // repeated in the local reference (prevents fusing clipped reads across 2-copy TRs!).
    if !fwd.unmapped && !rev.unmapped && (ovl as i64) > ref_ovl + 10 {
        if !fwd.has_right_clip && !rev.has_left_clip {
            return None;
        }
        let probe = &b[..ovl.min(25)];
        if !local_ref.is_empty() && probe.len() >= 15 {
            let occ = local_ref.windows(probe.len()).filter(|w| *w == probe).count();
            if occ >= 2 {
                return None;
            }
        }
    }
    for &(o2, m2, s2) in &good_hits {
        if o2 == ovl {
            continue;
        }
        if m2 <= mm + 1 || s2 + 10 >= best_score {
            return None;
        }
    }
    if ovl < 30 {
        let slice = &b[..ovl];
        let mut counts = [0usize; 4];
        for &c in slice {
            match c {
                b'A' => counts[0] += 1,
                b'C' => counts[1] += 1,
                b'G' => counts[2] += 1,
                b'T' => counts[3] += 1,
                _ => {}
            }
        }
        let max_c = counts.iter().copied().max().unwrap_or(0);
        if max_c * 10 >= ovl * 8 {
            return None;
        }
    }
    let a_off = a.len() - ovl;
    let out_len = a.len() + b.len() - ovl;
    let mut seq = Vec::with_capacity(out_len);
    let mut qual = Vec::with_capacity(out_len);
    seq.extend_from_slice(&a[..a_off]);
    qual.extend_from_slice(&qa[..a_off]);
    for i in 0..ovl {
        let ba = a[a_off + i];
        let bb = b[i];
        let q1 = qa[a_off + i];
        let q2 = qb[i];
        if ba == bb {
            seq.push(ba);
            qual.push(q1.saturating_add(q2).min(QUAL_CAP));
        } else if q1 >= q2 {
            seq.push(ba);
            qual.push(q1.saturating_sub(q2).max(2));
        } else {
            seq.push(bb);
            qual.push(q2.saturating_sub(q1).max(2));
        }
    }
    seq.extend_from_slice(&b[ovl..]);
    qual.extend_from_slice(&qb[ovl..]);
    Some((seq, qual))
}

/// Pair reads within a tile, recover mate MAPQ locally without MQ tags, and merge
/// unambiguous overlapping pairs into super-reads. Also returns the unmerged anchored read
/// list (`raw_verify`) so verification counts genuine sequenced reads without synthetic
/// pair-merge artifacts.
fn prepare_tile_reads(
    raw: &[RawRead],
    local_ref: &[u8],
    mismap_floor: f64,
    stats: &TileStats,
) -> (Vec<AsmRead>, Vec<AsmRead>, bool) {
    let mut by_frag: FxHashMap<u64, Vec<usize>> = FxHashMap::default();
    let mut signal_frags: FxHashSet<u64> = FxHashSet::default();
    let mut low_mapq_frags: FxHashSet<u64> = FxHashSet::default();
    for (idx, r) in raw.iter().enumerate() {
        by_frag.entry(r.frag).or_default().push(idx);
        if r.has_signal || r.unmapped {
            signal_frags.insert(r.frag);
        }
        if r.mapq < 20 {
            low_mapq_frags.insert(r.frag);
        }
    }
    let has_activity = signal_frags.len() >= 2 || low_mapq_frags.len() >= 4;
    let mut out: Vec<AsmRead> = Vec::with_capacity(raw.len());
    let mut raw_verify: Vec<AsmRead> = Vec::with_capacity(raw.len());
    for (_, idxs) in by_frag {
        if idxs.len() == 2 {
            let r1 = &raw[idxs[0]];
            let r2 = &raw[idxs[1]];
            if r1.name == r2.name && (r1.flags & 0xC0) != (r2.flags & 0xC0) {
                let pair_mapq = match (r1.unmapped, r2.unmapped) {
                    (false, false) => r1.mapq.max(r2.mapq),
                    (false, true) => r1.mapq,
                    (true, false) => r2.mapq,
                    (true, true) => 0,
                };
                if pair_mapq < 10 {
                    continue;
                }
                // Always add raw unmerged reads to `raw_verify`.
                for r in [r1, r2] {
                    let eff_mapq = if r.unmapped || r.mapq < 10 {
                        pair_mapq.min(20)
                    } else {
                        r.mapq
                    };
                    raw_verify.push(AsmRead {
                        frag: r.frag,
                        seq: r.seq.clone(),
                        qual: r.qual.clone(),
                        pos: r.pos,
                        ref_end: r.ref_end,
                        mismap: read_mismap(eff_mapq, mismap_floor),
                        bwa_clean_nm: r.bwa_clean_nm,
                        has_sv_clip: r.has_sv_clip,
                        tlen: r.tlen,
                    });
                }
                let inward_pair = match (r1.unmapped, r2.unmapped) {
                    (false, false) => {
                        let rev1 = r1.flags & scan::REVERSE != 0;
                        let rev2 = r2.flags & scan::REVERSE != 0;
                        if !rev1 && rev2 {
                            Some((r1, r2))
                        } else if rev1 && !rev2 {
                            Some((r2, r1))
                        } else {
                            None
                        }
                    }
                    (false, true) => {
                        if r1.flags & scan::REVERSE == 0 {
                            Some((r1, r2))
                        } else {
                            Some((r2, r1))
                        }
                    }
                    (true, false) => {
                        if r2.flags & scan::REVERSE == 0 {
                            Some((r2, r1))
                        } else {
                            Some((r1, r2))
                        }
                    }
                    (true, true) => None,
                };
                if let Some((fwd, rev)) = inward_pair {
                    stats.pairs_seen.fetch_add(1, Ordering::Relaxed);
                    let try_merge = fwd.unmapped
                        || rev.unmapped
                        || fwd.has_signal
                        || rev.has_signal
                        || (rev.pos - fwd.pos).abs() <= 350;
                    if try_merge && let Some((mseq, mqual)) = merge_pair(fwd, rev, local_ref) {
                        stats.pairs_merged.fetch_add(1, Ordering::Relaxed);
                        out.push(AsmRead {
                            frag: fwd.frag,
                            seq: mseq,
                            qual: mqual,
                            pos: fwd.pos.min(rev.pos),
                            ref_end: fwd.ref_end.max(rev.ref_end),
                            mismap: read_mismap(pair_mapq, mismap_floor),
                            bwa_clean_nm: 255,
                            has_sv_clip: fwd.has_sv_clip || rev.has_sv_clip,
                            tlen: fwd.tlen,
                        });
                        continue;
                    }
                }
                for r in [r1, r2] {
                    let eff_mapq = if r.unmapped || r.mapq < 10 {
                        pair_mapq.min(20)
                    } else {
                        r.mapq
                    };
                    out.push(AsmRead {
                        frag: r.frag,
                        seq: r.seq.clone(),
                        qual: r.qual.clone(),
                        pos: r.pos,
                        ref_end: r.ref_end,
                        mismap: read_mismap(eff_mapq, mismap_floor),
                        bwa_clean_nm: r.bwa_clean_nm,
                        has_sv_clip: r.has_sv_clip,
                        tlen: r.tlen,
                    });
                }
                continue;
            }
        }
        for idx in idxs {
            let r = &raw[idx];
            if r.unmapped || r.mapq < 10 {
                continue;
            }
            let ar = AsmRead {
                frag: r.frag,
                seq: r.seq.clone(),
                qual: r.qual.clone(),
                pos: r.pos,
                ref_end: r.ref_end,
                mismap: read_mismap(r.mapq, mismap_floor),
                bwa_clean_nm: r.bwa_clean_nm,
                has_sv_clip: r.has_sv_clip,
                tlen: r.tlen,
            };
            raw_verify.push(ar.clone());
            out.push(ar);
        }
    }
    out.sort_unstable_by_key(|r| r.frag);
    raw_verify.sort_unstable_by_key(|r| r.frag);
    (out, raw_verify, has_activity)
}

#[inline]
fn base_to_2bit(b: u8) -> Option<u64> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn encode_kmer25(s: &[u8]) -> Option<u64> {
    let mut v = 0u64;
    for &b in s {
        v = (v << 2) | base_to_2bit(b)?;
    }
    Some(v)
}

fn error_correct_reads(reads: &[AsmRead], min_solid: u32) -> (Vec<Vec<u8>>, u64) {
    let mut counts: FxHashMap<u64, (u32, u64)> =
        FxHashMap::with_capacity_and_hasher(reads.len() * 12, Default::default());
    let mask = (1u64 << (2 * EC_K)) - 1;
    for r in reads {
        if r.seq.len() < EC_K {
            continue;
        }
        let mut val = 0u64;
        let mut good = 0usize;
        for &b in &r.seq {
            if let Some(bits) = base_to_2bit(b) {
                val = ((val << 2) | bits) & mask;
                good += 1;
                if good >= EC_K {
                    let e = counts.entry(val).or_insert((0, u64::MAX));
                    if e.1 != r.frag {
                        e.0 = e.0.saturating_add(1);
                        e.1 = r.frag;
                    }
                }
            } else {
                good = 0;
                val = 0;
            }
        }
    }
    let solid = |kmer: u64| counts.get(&kmer).is_some_and(|&(c, _)| c >= min_solid);
    let mut corrected = Vec::with_capacity(reads.len());
    let mut total_fixes = 0u64;
    let mut is_solid: Vec<bool> = Vec::with_capacity(300);
    for r in reads {
        let mut seq = r.seq.clone();
        if seq.len() < EC_K + 2 {
            corrected.push(seq);
            continue;
        }
        let n = seq.len();
        let n_kmers = n - EC_K + 1;
        is_solid.clear();
        is_solid.resize(n_kmers, false);
        let mut val = 0u64;
        let mut good = 0usize;
        let mut all_solid = true;
        for (pos, &b) in seq.iter().enumerate() {
            if let Some(bits) = base_to_2bit(b) {
                val = ((val << 2) | bits) & mask;
                good += 1;
                if good >= EC_K {
                    let ok = solid(val);
                    is_solid[pos + 1 - EC_K] = ok;
                    if !ok {
                        all_solid = false;
                    }
                }
            } else {
                good = 0;
                val = 0;
                all_solid = false;
            }
        }
        if all_solid {
            corrected.push(seq);
            continue;
        }
        let mut fixes = 0usize;
        let mut i = 0;
        while i + 1 < n_kmers && fixes < 3 {
            if is_solid[i] && !is_solid[i + 1] {
                let err_pos = i + EC_K;
                if err_pos < n {
                    let orig = seq[err_pos];
                    let mut best_b = None;
                    let mut best_c = 0u32;
                    let mut n_good = 0u32;
                    for &cand in b"ACGT" {
                        if cand == orig {
                            continue;
                        }
                        seq[err_pos] = cand;
                        if let Some(k1) = encode_kmer25(&seq[i + 1..i + 1 + EC_K]) {
                            let c1 = counts.get(&k1).map_or(0, |&(c, _)| c);
                            if c1 >= min_solid {
                                let ok2 = if i + 2 < n_kmers {
                                    encode_kmer25(&seq[i + 2..i + 2 + EC_K]).is_some_and(solid)
                                } else {
                                    c1 >= min_solid + 1
                                };
                                if ok2 {
                                    n_good += 1;
                                    if c1 > best_c {
                                        best_c = c1;
                                        best_b = Some(cand);
                                    }
                                }
                            }
                        }
                    }
                    if n_good == 1 && let Some(b) = best_b {
                        seq[err_pos] = b;
                        fixes += 1;
                        total_fixes += 1;
                        for j in (i + 1)..=(err_pos.min(n_kmers - 1)) {
                            is_solid[j] = encode_kmer25(&seq[j..j + EC_K]).is_some_and(solid);
                        }
                    } else {
                        seq[err_pos] = orig;
                    }
                }
            }
            i += 1;
        }
        let mut i = n_kmers - 1;
        while i > 0 && fixes < 3 {
            if is_solid[i] && !is_solid[i - 1] {
                let err_pos = i - 1;
                let orig = seq[err_pos];
                let mut best_b = None;
                let mut best_c = 0u32;
                let mut n_good = 0u32;
                for &cand in b"ACGT" {
                    if cand == orig {
                        continue;
                    }
                    seq[err_pos] = cand;
                    if let Some(k1) = encode_kmer25(&seq[err_pos..err_pos + EC_K]) {
                        let c1 = counts.get(&k1).map_or(0, |&(c, _)| c);
                        if c1 >= min_solid {
                            let ok2 = if err_pos > 0 {
                                encode_kmer25(&seq[err_pos - 1..err_pos - 1 + EC_K]).is_some_and(solid)
                            } else {
                                c1 >= min_solid + 1
                            };
                            if ok2 {
                                n_good += 1;
                                if c1 > best_c {
                                    best_c = c1;
                                    best_b = Some(cand);
                                }
                            }
                        }
                    }
                }
                if n_good == 1 && let Some(b) = best_b {
                    seq[err_pos] = b;
                    fixes += 1;
                    total_fixes += 1;
                    let lo = err_pos.saturating_sub(EC_K - 1);
                    for j in lo..=err_pos.min(n_kmers - 1) {
                        is_solid[j] = encode_kmer25(&seq[j..j + EC_K]).is_some_and(solid);
                    }
                } else {
                    seq[err_pos] = orig;
                }
            }
            i -= 1;
        }
        corrected.push(seq);
    }
    (corrected, total_fixes)
}

#[derive(Clone)]
struct Unitig {
    seq: Vec<u8>,
    mean_cov: f32,
    in_edges: Vec<usize>,
    out_edges: Vec<usize>,
    dead: bool,
}

fn decode_kmer_u64(v: u64, k: usize) -> Vec<u8> {
    let mut seq = vec![0u8; k];
    for i in 0..k {
        seq[k - 1 - i] = b"ACGT"[((v >> (2 * i)) & 3) as usize];
    }
    seq
}

/// Fast 2-bit `u64` de Bruijn unitig graph builder for `k <= 32` (exact match to slice path).
fn build_unitig_graph_u64(
    seqs: &[Vec<u8>],
    frags: &[u64],
    prev_unitigs: &[Vec<u8>],
    k: usize,
    min_count: u32,
) -> Vec<Unitig> {
    let mask = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let top_shift = 2 * (k - 1);
    let mut kmers: FxHashMap<u64, (u32, u64)> =
        FxHashMap::with_capacity_and_hasher(seqs.len() * 12, Default::default());
    for (seq, &frag) in seqs.iter().zip(frags) {
        if seq.len() < k {
            continue;
        }
        let mut val = 0u64;
        let mut good = 0usize;
        for &b in seq {
            if let Some(bits) = base_to_2bit(b) {
                val = ((val << 2) | bits) & mask;
                good += 1;
                if good >= k {
                    let e = kmers.entry(val).or_insert((0, u64::MAX));
                    if e.1 != frag {
                        e.0 = e.0.saturating_add(1);
                        e.1 = frag;
                    }
                }
            } else {
                good = 0;
                val = 0;
            }
        }
    }
    for u in prev_unitigs {
        if u.len() < k {
            continue;
        }
        let mut val = 0u64;
        let mut good = 0usize;
        for &b in u {
            if let Some(bits) = base_to_2bit(b) {
                val = ((val << 2) | bits) & mask;
                good += 1;
                if good >= k {
                    let e = kmers.entry(val).or_insert((0, u64::MAX - 1));
                    if e.0 < min_count {
                        e.0 = min_count;
                    }
                }
            } else {
                good = 0;
                val = 0;
            }
        }
    }
    let solid: FxHashMap<u64, u32> = kmers
        .into_iter()
        .filter_map(|(w, (c, _))| (c >= min_count).then_some((w, c)))
        .collect();
    if solid.is_empty() {
        return Vec::new();
    }
    let mut degs: FxHashMap<u64, (u8, u8)> =
        FxHashMap::with_capacity_and_hasher(solid.len(), Default::default());
    for &w in solid.keys() {
        let prev_base = w >> 2;
        let mut id = 0u8;
        for b in 0u64..4 {
            if solid.contains_key(&(prev_base | (b << top_shift))) {
                id += 1;
            }
        }
        let next_base = (w << 2) & mask;
        let mut od = 0u8;
        for b in 0u64..4 {
            if solid.contains_key(&(next_base | b)) {
                od += 1;
            }
        }
        degs.insert(w, (id, od));
    }

    let mut visited: FxHashSet<u64> =
        FxHashSet::with_capacity_and_hasher(solid.len(), Default::default());
    let mut unitigs: Vec<Unitig> = Vec::new();

    let walk_from_u64 = |start: u64,
                         visited: &mut FxHashSet<u64>|
     -> Unitig {
        let mut seq = decode_kmer_u64(start, k);
        let mut cov_sum = u64::from(*solid.get(&start).unwrap_or(&min_count));
        let mut cov_n = 1u64;
        visited.insert(start);
        let mut cur = start;
        loop {
            let &(_, od) = degs.get(&cur).unwrap_or(&(0, 0));
            if od != 1 {
                break;
            }
            let next_prefix = (cur << 2) & mask;
            let mut next_val = None;
            let mut next_b = 0u8;
            for b in 0u64..4 {
                let cand = next_prefix | b;
                if solid.contains_key(&cand) {
                    next_val = Some(cand);
                    next_b = b"ACGT"[b as usize];
                    break;
                }
            }
            let Some(nxt) = next_val else { break };
            let &(id, _) = degs.get(&nxt).unwrap_or(&(0, 0));
            if id != 1 || visited.contains(&nxt) {
                break;
            }
            visited.insert(nxt);
            seq.push(next_b);
            cov_sum += u64::from(*solid.get(&nxt).unwrap_or(&min_count));
            cov_n += 1;
            cur = nxt;
        }
        Unitig {
            seq,
            mean_cov: cov_sum as f32 / cov_n as f32,
            in_edges: Vec::new(),
            out_edges: Vec::new(),
            dead: false,
        }
    };

    let mut starts: Vec<u64> = Vec::new();
    for (&w, &(id, _)) in &degs {
        if id != 1 {
            starts.push(w);
        } else {
            let prev_base = w >> 2;
            for b in 0u64..4 {
                if let Some(&(_, pod)) = degs.get(&(prev_base | (b << top_shift))) {
                    if pod != 1 {
                        starts.push(w);
                    }
                    break;
                }
            }
        }
    }
    starts.sort_unstable();
    for s in starts {
        if !visited.contains(&s) {
            unitigs.push(walk_from_u64(s, &mut visited));
        }
    }
    let mut remaining: Vec<u64> = solid.keys().copied().filter(|w| !visited.contains(w)).collect();
    remaining.sort_unstable();
    for s in remaining {
        if !visited.contains(&s) {
            unitigs.push(walk_from_u64(s, &mut visited));
        }
    }
    unitigs
}

fn decode_kmer_u128(v: u128, k: usize) -> Vec<u8> {
    let mut seq = vec![0u8; k];
    for i in 0..k {
        seq[k - 1 - i] = b"ACGT"[((v >> (2 * i)) & 3) as usize];
    }
    seq
}

/// Fast 2-bit `u128` de Bruijn unitig graph builder for `33 <= k <= 64` (covers `k = 61`).
fn build_unitig_graph_u128(
    seqs: &[Vec<u8>],
    frags: &[u64],
    prev_unitigs: &[Vec<u8>],
    k: usize,
    min_count: u32,
) -> Vec<Unitig> {
    let mask: u128 = if k == 64 { u128::MAX } else { (1u128 << (2 * k)) - 1 };
    let top_shift = 2 * (k - 1);
    let mut kmers: FxHashMap<u128, (u32, u64)> =
        FxHashMap::with_capacity_and_hasher(seqs.len() * 10, Default::default());
    for (seq, &frag) in seqs.iter().zip(frags) {
        if seq.len() < k {
            continue;
        }
        let mut val = 0u128;
        let mut good = 0usize;
        for &b in seq {
            if let Some(bits) = base_to_2bit(b) {
                val = ((val << 2) | u128::from(bits)) & mask;
                good += 1;
                if good >= k {
                    let e = kmers.entry(val).or_insert((0, u64::MAX));
                    if e.1 != frag {
                        e.0 = e.0.saturating_add(1);
                        e.1 = frag;
                    }
                }
            } else {
                good = 0;
                val = 0;
            }
        }
    }
    for u in prev_unitigs {
        if u.len() < k {
            continue;
        }
        let mut val = 0u128;
        let mut good = 0usize;
        for &b in u {
            if let Some(bits) = base_to_2bit(b) {
                val = ((val << 2) | u128::from(bits)) & mask;
                good += 1;
                if good >= k {
                    let e = kmers.entry(val).or_insert((0, u64::MAX - 1));
                    if e.0 < min_count {
                        e.0 = min_count;
                    }
                }
            } else {
                good = 0;
                val = 0;
            }
        }
    }
    let solid: FxHashMap<u128, u32> = kmers
        .into_iter()
        .filter_map(|(w, (c, _))| (c >= min_count).then_some((w, c)))
        .collect();
    if solid.is_empty() {
        return Vec::new();
    }
    let mut degs: FxHashMap<u128, (u8, u8)> =
        FxHashMap::with_capacity_and_hasher(solid.len(), Default::default());
    for &w in solid.keys() {
        let prev_base = w >> 2;
        let mut id = 0u8;
        for b in 0u128..4 {
            if solid.contains_key(&(prev_base | (b << top_shift))) {
                id += 1;
            }
        }
        let next_base = (w << 2) & mask;
        let mut od = 0u8;
        for b in 0u128..4 {
            if solid.contains_key(&(next_base | b)) {
                od += 1;
            }
        }
        degs.insert(w, (id, od));
    }

    let mut visited: FxHashSet<u128> =
        FxHashSet::with_capacity_and_hasher(solid.len(), Default::default());
    let mut unitigs: Vec<Unitig> = Vec::new();

    let walk_from_u128 = |start: u128, visited: &mut FxHashSet<u128>| -> Unitig {
        let mut seq = decode_kmer_u128(start, k);
        let mut cov_sum = u64::from(*solid.get(&start).unwrap_or(&min_count));
        let mut cov_n = 1u64;
        visited.insert(start);
        let mut cur = start;
        loop {
            let &(_, od) = degs.get(&cur).unwrap_or(&(0, 0));
            if od != 1 {
                break;
            }
            let next_prefix = (cur << 2) & mask;
            let mut next_val = None;
            let mut next_b = 0u8;
            for b in 0u128..4 {
                let cand = next_prefix | b;
                if solid.contains_key(&cand) {
                    next_val = Some(cand);
                    next_b = b"ACGT"[b as usize];
                    break;
                }
            }
            let Some(nxt) = next_val else { break };
            let &(id, _) = degs.get(&nxt).unwrap_or(&(0, 0));
            if id != 1 || visited.contains(&nxt) {
                break;
            }
            visited.insert(nxt);
            seq.push(next_b);
            cov_sum += u64::from(*solid.get(&nxt).unwrap_or(&min_count));
            cov_n += 1;
            cur = nxt;
        }
        Unitig {
            seq,
            mean_cov: cov_sum as f32 / cov_n as f32,
            in_edges: Vec::new(),
            out_edges: Vec::new(),
            dead: false,
        }
    };

    let mut starts: Vec<u128> = Vec::new();
    for (&w, &(id, _)) in &degs {
        if id != 1 {
            starts.push(w);
        } else {
            let prev_base = w >> 2;
            for b in 0u128..4 {
                if let Some(&(_, pod)) = degs.get(&(prev_base | (b << top_shift))) {
                    if pod != 1 {
                        starts.push(w);
                    }
                    break;
                }
            }
        }
    }
    starts.sort_unstable();
    for s in starts {
        if !visited.contains(&s) {
            unitigs.push(walk_from_u128(s, &mut visited));
        }
    }
    let mut remaining: Vec<u128> = solid.keys().copied().filter(|w| !visited.contains(w)).collect();
    remaining.sort_unstable();
    for s in remaining {
        if !visited.contains(&s) {
            unitigs.push(walk_from_u128(s, &mut visited));
        }
    }
    unitigs
}

/// Fixed-width 2-bit k-mer key stored in `N` little-endian `u64` words (up to `32 * N` bases).
/// Enables rolling 2-bit DBG construction for `k = 95` (`N = 3`) and `k = 135` (`N = 5`) with
/// zero slice hashing or `memcmp`.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
struct KmerBits<const N: usize>([u64; N]);

impl<const N: usize> Ord for KmerBits<N> {
    #[inline]
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        for i in (0..N).rev() {
            match self.0[i].cmp(&other.0[i]) {
                std::cmp::Ordering::Equal => {}
                ord => return ord,
            }
        }
        std::cmp::Ordering::Equal
    }
}

impl<const N: usize> PartialOrd for KmerBits<N> {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl<const N: usize> KmerBits<N> {
    #[inline]
    fn zero() -> Self {
        Self([0u64; N])
    }

    #[inline]
    fn push_right(mut self, base: u64, top_mask: u64) -> Self {
        let mut carry = base;
        for w in &mut self.0 {
            let next_carry = *w >> 62;
            *w = (*w << 2) | carry;
            carry = next_carry;
        }
        self.0[N - 1] &= top_mask;
        self
    }

    #[inline]
    fn push_left(mut self, base: u64, top_shift: u32) -> Self {
        let mut carry = 0u64;
        for i in (0..N).rev() {
            let next_carry = self.0[i] & 3;
            self.0[i] = (self.0[i] >> 2) | (carry << 62);
            carry = next_carry;
        }
        self.0[N - 1] |= base << top_shift;
        self
    }

    fn decode(self, k: usize) -> Vec<u8> {
        let mut out = vec![0u8; k];
        for i in 0..k {
            let bit = 2 * (k - 1 - i);
            let word = bit / 64;
            let shift = bit % 64;
            out[i] = b"ACGT"[((self.0[word] >> shift) & 3) as usize];
        }
        out
    }
}

fn build_unitig_graph_bits<const N: usize>(
    seqs: &[Vec<u8>],
    frags: &[u64],
    prev_unitigs: &[Vec<u8>],
    k: usize,
    min_count: u32,
) -> Vec<Unitig> {
    debug_assert!(k <= 32 * N && k > 32 * (N - 1));
    let top_bits = 2 * k - 64 * (N - 1);
    let top_mask = if top_bits == 64 { u64::MAX } else { (1u64 << top_bits) - 1 };
    let top_shift = (top_bits - 2) as u32;

    let mut kmers: FxHashMap<KmerBits<N>, (u32, u64)> =
        FxHashMap::with_capacity_and_hasher(seqs.len() * 8, Default::default());
    for (seq, &frag) in seqs.iter().zip(frags) {
        if seq.len() < k {
            continue;
        }
        let mut acc = KmerBits::<N>::zero();
        let mut run = 0usize;
        for &b in seq {
            let v = match b {
                b'A' => 0u64,
                b'C' => 1u64,
                b'G' => 2u64,
                b'T' => 3u64,
                _ => {
                    acc = KmerBits::zero();
                    run = 0;
                    continue;
                }
            };
            acc = acc.push_right(v, top_mask);
            run += 1;
            if run >= k {
                let e = kmers.entry(acc).or_insert((0, u64::MAX));
                if e.1 != frag {
                    e.0 = e.0.saturating_add(1);
                    e.1 = frag;
                }
            }
        }
    }
    for u in prev_unitigs {
        if u.len() < k {
            continue;
        }
        let mut acc = KmerBits::<N>::zero();
        let mut run = 0usize;
        for &b in u {
            let v = match b {
                b'A' => 0u64,
                b'C' => 1u64,
                b'G' => 2u64,
                b'T' => 3u64,
                _ => {
                    acc = KmerBits::zero();
                    run = 0;
                    continue;
                }
            };
            acc = acc.push_right(v, top_mask);
            run += 1;
            if run >= k {
                let e = kmers.entry(acc).or_insert((0, u64::MAX - 1));
                if e.0 < min_count {
                    e.0 = min_count;
                }
            }
        }
    }
    let solid: FxHashMap<KmerBits<N>, u32> = kmers
        .into_iter()
        .filter_map(|(w, (c, _))| (c >= min_count).then_some((w, c)))
        .collect();
    if solid.is_empty() {
        return Vec::new();
    }
    let mut degs: FxHashMap<KmerBits<N>, (u8, u8)> =
        FxHashMap::with_capacity_and_hasher(solid.len(), Default::default());
    for &w in solid.keys() {
        let mut id = 0u8;
        for b in 0u64..4 {
            if solid.contains_key(&w.push_left(b, top_shift)) {
                id += 1;
            }
        }
        let mut od = 0u8;
        for b in 0u64..4 {
            if solid.contains_key(&w.push_right(b, top_mask)) {
                od += 1;
            }
        }
        degs.insert(w, (id, od));
    }

    let mut visited: FxHashSet<KmerBits<N>> =
        FxHashSet::with_capacity_and_hasher(solid.len(), Default::default());
    let mut unitigs: Vec<Unitig> = Vec::new();

    let walk_from_bits = |start: KmerBits<N>, visited: &mut FxHashSet<KmerBits<N>>| -> Unitig {
        let mut seq = start.decode(k);
        let mut cov_sum = u64::from(*solid.get(&start).unwrap_or(&min_count));
        let mut cov_n = 1u64;
        visited.insert(start);
        let mut cur = start;
        loop {
            let &(_, od) = degs.get(&cur).unwrap_or(&(0, 0));
            if od != 1 {
                break;
            }
            let mut next_val = None;
            let mut next_b = 0u8;
            for b in 0u64..4 {
                let cand = cur.push_right(b, top_mask);
                if solid.contains_key(&cand) {
                    next_val = Some(cand);
                    next_b = b"ACGT"[b as usize];
                    break;
                }
            }
            let Some(nxt) = next_val else { break };
            let &(id, _) = degs.get(&nxt).unwrap_or(&(0, 0));
            if id != 1 || visited.contains(&nxt) {
                break;
            }
            visited.insert(nxt);
            seq.push(next_b);
            cov_sum += u64::from(*solid.get(&nxt).unwrap_or(&min_count));
            cov_n += 1;
            cur = nxt;
        }
        Unitig {
            seq,
            mean_cov: cov_sum as f32 / cov_n as f32,
            in_edges: Vec::new(),
            out_edges: Vec::new(),
            dead: false,
        }
    };

    let mut starts: Vec<KmerBits<N>> = Vec::new();
    for (&w, &(id, _)) in &degs {
        if id != 1 {
            starts.push(w);
        } else {
            for b in 0u64..4 {
                if let Some(&(_, pod)) = degs.get(&w.push_left(b, top_shift)) {
                    if pod != 1 {
                        starts.push(w);
                    }
                    break;
                }
            }
        }
    }
    starts.sort_unstable();
    for s in starts {
        if !visited.contains(&s) {
            unitigs.push(walk_from_bits(s, &mut visited));
        }
    }
    let mut remaining: Vec<KmerBits<N>> = solid.keys().copied().filter(|w| !visited.contains(w)).collect();
    remaining.sort_unstable();
    for s in remaining {
        if !visited.contains(&s) {
            unitigs.push(walk_from_bits(s, &mut visited));
        }
    }
    unitigs
}

fn build_unitig_graph(
    seqs: &[Vec<u8>],
    frags: &[u64],
    prev_unitigs: &[Vec<u8>],
    k: usize,
    min_count: u32,
    somatic: bool,
) -> Vec<Unitig> {
    let mut unitigs = if k <= 32 {
        build_unitig_graph_u64(seqs, frags, prev_unitigs, k, min_count)
    } else if k <= 64 {
        build_unitig_graph_u128(seqs, frags, prev_unitigs, k, min_count)
    } else if k <= 96 {
        build_unitig_graph_bits::<3>(seqs, frags, prev_unitigs, k, min_count)
    } else if k <= 160 {
        build_unitig_graph_bits::<5>(seqs, frags, prev_unitigs, k, min_count)
    } else {
        build_unitig_graph_slice(seqs, frags, prev_unitigs, k, min_count)
    };
    link_and_trim(&mut unitigs, k, somatic);
    unitigs
}

fn build_unitig_graph_slice(
    seqs: &[Vec<u8>],
    frags: &[u64],
    prev_unitigs: &[Vec<u8>],
    k: usize,
    min_count: u32,
) -> Vec<Unitig> {
    let mut kmers: FxHashMap<&[u8], (u32, u64)> =
        FxHashMap::with_capacity_and_hasher(seqs.len() * 8, Default::default());
    for (seq, &frag) in seqs.iter().zip(frags) {
        if seq.len() < k {
            continue;
        }
        for run in seq.split(|&b| b == b'N') {
            if run.len() < k {
                continue;
            }
            for w in run.windows(k) {
                let e = kmers.entry(w).or_insert((0, u64::MAX));
                if e.1 != frag {
                    e.0 = e.0.saturating_add(1);
                    e.1 = frag;
                }
            }
        }
    }
    for u in prev_unitigs {
        if u.len() < k {
            continue;
        }
        for run in u.split(|&b| b == b'N') {
            if run.len() < k {
                continue;
            }
            for w in run.windows(k) {
                let e = kmers.entry(w).or_insert((0, u64::MAX - 1));
                if e.0 < min_count {
                    e.0 = min_count;
                }
            }
        }
    }
    let solid: FxHashMap<&[u8], u32> = kmers
        .into_iter()
        .filter_map(|(w, (c, _))| (c >= min_count).then_some((w, c)))
        .collect();
    if solid.is_empty() {
        return Vec::new();
    }
    let mut buf = vec![0u8; k];
    let mut degs: FxHashMap<&[u8], (u8, u8)> =
        FxHashMap::with_capacity_and_hasher(solid.len(), Default::default());
    for &w in solid.keys() {
        buf[1..].copy_from_slice(&w[..k - 1]);
        let mut id = 0u8;
        for &b in b"ACGT" {
            buf[0] = b;
            if solid.contains_key(buf.as_slice()) {
                id += 1;
            }
        }
        buf[..k - 1].copy_from_slice(&w[1..]);
        let mut od = 0u8;
        for &b in b"ACGT" {
            buf[k - 1] = b;
            if solid.contains_key(buf.as_slice()) {
                od += 1;
            }
        }
        degs.insert(w, (id, od));
    }

    let mut visited: FxHashSet<&[u8]> =
        FxHashSet::with_capacity_and_hasher(solid.len(), Default::default());
    let mut unitigs: Vec<Unitig> = Vec::new();

    fn walk_from<'a>(
        start: &'a [u8],
        k: usize,
        min_count: u32,
        visited: &mut FxHashSet<&'a [u8]>,
        solid: &FxHashMap<&'a [u8], u32>,
        degs: &FxHashMap<&'a [u8], (u8, u8)>,
    ) -> Unitig {
        let mut seq = start.to_vec();
        let mut cov_sum = u64::from(*solid.get(start).unwrap_or(&min_count));
        let mut cov_n = 1u64;
        visited.insert(start);
        let mut cur = start;
        let mut step_buf = vec![0u8; k];
        loop {
            let &(_, od) = degs.get(cur).unwrap_or(&(0, 0));
            if od != 1 {
                break;
            }
            step_buf[..k - 1].copy_from_slice(&cur[1..]);
            let mut next_slice: Option<&'a [u8]> = None;
            let mut next_base = 0u8;
            for &b in b"ACGT" {
                step_buf[k - 1] = b;
                if let Some((&key, _)) = solid.get_key_value(step_buf.as_slice()) {
                    next_slice = Some(key);
                    next_base = b;
                    break;
                }
            }
            let Some(nxt) = next_slice else { break };
            let &(id, _) = degs.get(nxt).unwrap_or(&(0, 0));
            if id != 1 || visited.contains(nxt) {
                break;
            }
            visited.insert(nxt);
            seq.push(next_base);
            cov_sum += u64::from(*solid.get(nxt).unwrap_or(&min_count));
            cov_n += 1;
            cur = nxt;
        }
        Unitig {
            seq,
            mean_cov: cov_sum as f32 / cov_n as f32,
            in_edges: Vec::new(),
            out_edges: Vec::new(),
            dead: false,
        }
    }

    let mut starts: Vec<&[u8]> = Vec::new();
    for (&w, &(id, _)) in &degs {
        if id != 1 {
            starts.push(w);
        } else {
            buf[1..].copy_from_slice(&w[..k - 1]);
            for &b in b"ACGT" {
                buf[0] = b;
                if let Some(&(_, pod)) = degs.get(buf.as_slice()) {
                    if pod != 1 {
                        starts.push(w);
                    }
                    break;
                }
            }
        }
    }
    starts.sort_unstable();
    for s in starts {
        if !visited.contains(s) {
            unitigs.push(walk_from(s, k, min_count, &mut visited, &solid, &degs));
        }
    }
    let mut remaining: Vec<&[u8]> = solid.keys().copied().filter(|w| !visited.contains(w)).collect();
    remaining.sort_unstable();
    for s in remaining {
        if !visited.contains(s) {
            unitigs.push(walk_from(s, k, min_count, &mut visited, &solid, &degs));
        }
    }
    unitigs
}

fn link_unitigs(unitigs: &mut [Unitig], k: usize) {
    let ovl = k - 1;
    let mut by_prefix: FxHashMap<Vec<u8>, Vec<usize>> = FxHashMap::default();
    for (i, u) in unitigs.iter_mut().enumerate() {
        u.in_edges.clear();
        u.out_edges.clear();
        if !u.dead && u.seq.len() >= ovl {
            by_prefix.entry(u.seq[..ovl].to_vec()).or_default().push(i);
        }
    }
    let mut edges: Vec<(usize, usize)> = Vec::new();
    for (i, u) in unitigs.iter().enumerate() {
        if u.dead || u.seq.len() < ovl {
            continue;
        }
        let suf = &u.seq[u.seq.len() - ovl..];
        if let Some(targets) = by_prefix.get(suf) {
            for &j in targets {
                edges.push((i, j));
            }
        }
    }
    for (i, j) in edges {
        unitigs[i].out_edges.push(j);
        unitigs[j].in_edges.push(i);
    }
}

fn link_and_trim(unitigs: &mut Vec<Unitig>, k: usize, somatic: bool) {
    let ovl = k - 1;
    for _round in 0..3 {
        link_unitigs(unitigs, k);
        let mut trimmed = false;
        for i in 0..unitigs.len() {
            if unitigs[i].dead {
                continue;
            }
            let added = unitigs[i].seq.len().saturating_sub(ovl);
            let is_out_tip = unitigs[i].out_edges.is_empty() && !unitigs[i].in_edges.is_empty();
            let is_in_tip = unitigs[i].in_edges.is_empty() && !unitigs[i].out_edges.is_empty();
            if !(is_out_tip || is_in_tip) {
                continue;
            }
            // In somatic mode preserve >= 25 bp tips with cov >= 1.8 so 5% VAF overhangs at 100x
            // are not trimmed by a 95x reference sister branch.
            let trim_tip = if somatic {
                added < k && (unitigs[i].mean_cov < 1.8 || (added < 25 && unitigs[i].mean_cov < 3.5))
            } else {
                added < k && unitigs[i].mean_cov < 3.5
            };
            if trim_tip {
                let sister_cov = if is_out_tip {
                    unitigs[i]
                        .in_edges
                        .iter()
                        .flat_map(|&p| &unitigs[p].out_edges)
                        .filter(|&&s| s != i && !unitigs[s].dead)
                        .map(|&s| unitigs[s].mean_cov)
                        .fold(0.0f32, f32::max)
                } else {
                    unitigs[i]
                        .out_edges
                        .iter()
                        .flat_map(|&c| &unitigs[c].in_edges)
                        .filter(|&&s| s != i && !unitigs[s].dead)
                        .map(|&s| unitigs[s].mean_cov)
                        .fold(0.0f32, f32::max)
                };
                if sister_cov >= 2.0 * unitigs[i].mean_cov || unitigs[i].mean_cov <= 2.1 {
                    unitigs[i].dead = true;
                    trimmed = true;
                }
            }
        }
        if !trimmed {
            break;
        }
        link_unitigs(unitigs, k);
        let mut merged = true;
        while merged {
            merged = false;
            for i in 0..unitigs.len() {
                if unitigs[i].dead || unitigs[i].out_edges.len() != 1 {
                    continue;
                }
                let j = unitigs[i].out_edges[0];
                if j == i || unitigs[j].dead || unitigs[j].in_edges.len() != 1 {
                    continue;
                }
                let len_i = unitigs[i].seq.len().saturating_sub(ovl).max(1) as f32;
                let len_j = unitigs[j].seq.len().saturating_sub(ovl).max(1) as f32;
                let new_cov = (unitigs[i].mean_cov * len_i + unitigs[j].mean_cov * len_j) / (len_i + len_j);
                let tail = unitigs[j].seq[ovl..].to_vec();
                let next_out = unitigs[j].out_edges.clone();
                unitigs[i].seq.extend_from_slice(&tail);
                unitigs[i].mean_cov = new_cov;
                unitigs[i].out_edges = next_out.clone();
                unitigs[j].dead = true;
                for &t in &next_out {
                    for edge in &mut unitigs[t].in_edges {
                        if *edge == j {
                            *edge = i;
                        }
                    }
                }
                merged = true;
            }
        }
    }
    unitigs.retain(|u| !u.dead);
    link_unitigs(unitigs, k);
}

/// Read-threaded support index for validating transitions across repeat/branching unitigs.
struct ReadIndex<'a> {
    seqs: &'a [Vec<u8>],
    hits: FxHashMap<&'a [u8], Vec<(usize, usize)>>,
}

impl<'a> ReadIndex<'a> {
    fn new(seqs: &'a [Vec<u8>]) -> Self {
        let mut hits: FxHashMap<&'a [u8], Vec<(usize, usize)>> = FxHashMap::default();
        for (ri, s) in seqs.iter().enumerate() {
            if s.len() < 21 {
                continue;
            }
            for i in (0..=s.len() - 21).step_by(4) {
                let w = &s[i..i + 21];
                if !w.contains(&b'N') {
                    let e = hits.entry(w).or_default();
                    if e.len() < 256 {
                        e.push((ri, i));
                    }
                }
            }
        }
        Self { seqs, hits }
    }

    /// Count how many reads in `seqs` contain `needle` as an exact substring.
    fn count_contains(&self, needle: &[u8]) -> usize {
        if needle.len() < 21 {
            return 0;
        }
        // Probe up to 4 seed offsets inside needle to handle the step=4 index.
        let mut checked: FxHashSet<usize> = FxHashSet::default();
        let mut count = 0usize;
        for off in 0..4usize {
            if off + 21 > needle.len() {
                break;
            }
            if let Some(occ) = self.hits.get(&needle[off..off + 21]) {
                for &(ri, pos) in occ {
                    if pos < off {
                        continue;
                    }
                    let start = pos - off;
                    let s = &self.seqs[ri];
                    if start + needle.len() <= s.len()
                        && checked.insert(ri)
                        && &s[start..start + needle.len()] == needle
                    {
                        count += 1;
                    }
                }
            }
        }
        count
    }
}

/// Detect which unitigs are repeat/cycle hubs (`in_deg >= 2 && out_deg >= 2` or in ANY directed
/// cycle via Tarjan's SCC). Walking blindly across a cycle fabricates chimeric repeat-collapse
/// deletions; we only cross a hub when actual reads physically bridge entry -> hub -> exit.
fn repeat_hubs(unitigs: &[Unitig]) -> Vec<bool> {
    let n = unitigs.len();
    let mut is_hub = vec![false; n];
    for (i, u) in unitigs.iter().enumerate() {
        if (u.in_edges.len() >= 2 && u.out_edges.len() >= 2) || u.out_edges.contains(&i) {
            is_hub[i] = true;
        }
    }
    // Tarjan's SCC to catch cycles of ANY length (including cycles with SNP bubbles inside them).
    let mut index = vec![usize::MAX; n];
    let mut lowlink = vec![0usize; n];
    let mut on_stack = vec![false; n];
    let mut stack = Vec::new();
    let mut cur_index = 0usize;

    fn strongconnect(
        v: usize,
        unitigs: &[Unitig],
        index: &mut [usize],
        lowlink: &mut [usize],
        on_stack: &mut [bool],
        stack: &mut Vec<usize>,
        cur_index: &mut usize,
        is_hub: &mut [bool],
    ) {
        index[v] = *cur_index;
        lowlink[v] = *cur_index;
        *cur_index += 1;
        stack.push(v);
        on_stack[v] = true;
        for &w in &unitigs[v].out_edges {
            if index[w] == usize::MAX {
                strongconnect(w, unitigs, index, lowlink, on_stack, stack, cur_index, is_hub);
                lowlink[v] = lowlink[v].min(lowlink[w]);
            } else if on_stack[w] {
                lowlink[v] = lowlink[v].min(index[w]);
            }
        }
        if lowlink[v] == index[v] {
            let mut scc = Vec::new();
            loop {
                let w = stack.pop().unwrap();
                on_stack[w] = false;
                scc.push(w);
                if w == v {
                    break;
                }
            }
            if scc.len() > 1 {
                for w in scc {
                    is_hub[w] = true;
                }
            }
        }
    }

    for v in 0..n {
        if index[v] == usize::MAX {
            strongconnect(
                v,
                unitigs,
                &mut index,
                &mut lowlink,
                &mut on_stack,
                &mut stack,
                &mut cur_index,
                &mut is_hub,
            );
        }
    }
    is_hub
}

/// Extract contigs from a unitig graph with read-threaded repeat protection.
/// Never invents a chimeric shortcut across an unspanned repeat cycle!
fn extract_contigs<'a>(
    unitigs: &[Unitig],
    k: usize,
    flank_budget: usize,
    ec_seqs: &'a [Vec<u8>],
    read_idx: &mut Option<ReadIndex<'a>>,
) -> Vec<(Vec<u8>, f32)> {
    let ovl = k - 1;
    let hubs = repeat_hubs(unitigs);
    let any_hub = hubs.iter().any(|&h| h);
    let ridx = if any_hub {
        Some(read_idx.get_or_insert_with(|| ReadIndex::new(ec_seqs)))
    } else {
        None
    };
    let mut contigs: Vec<(Vec<u8>, f32)> = Vec::new();

    // Check if an actual read physically bridges `left_u -> mid_u -> right_u`.
    let bridges = |left_u: usize, mid_u: usize, right_u: usize| -> usize {
        let Some(ridx) = ridx.as_deref() else { return 0 };
        let ls = &unitigs[left_u].seq;
        let ms = &unitigs[mid_u].seq;
        let rs = &unitigs[right_u].seq;
        if ls.len() <= ovl || rs.len() <= ovl {
            return 0;
        }
        let l_take = 4.min(ls.len() - ovl);
        let r_take = 4.min(rs.len() - ovl);
        let mut probe = Vec::with_capacity(l_take + ms.len() + r_take);
        probe.extend_from_slice(&ls[ls.len() - ovl - l_take..ls.len() - ovl]);
        probe.extend_from_slice(ms);
        probe.extend_from_slice(&rs[ovl..ovl + r_take]);
        ridx.count_contains(&probe)
    };

    for (idx, u) in unitigs.iter().enumerate() {
        // Do not seed a chimeric walk starting directly inside a repeat hub unless it's isolated.
        if hubs[idx] && (!u.in_edges.is_empty() || !u.out_edges.is_empty()) {
            continue;
        }
        // Walk left up to flank_budget.
        let mut left_chain: Vec<usize> = Vec::new();
        let mut seen: FxHashSet<usize> = FxHashSet::default();
        seen.insert(idx);
        let mut cur = idx;
        let mut left_len = 0usize;
        while left_len < flank_budget && !unitigs[cur].in_edges.is_empty() {
            // If cur itself is a repeat hub (we entered it from right_child), require read threading to exit left!
            let prev_choice = if hubs[cur] {
                let right_child = if left_chain.len() >= 2 {
                    left_chain[left_chain.len() - 2]
                } else {
                    idx
                };
                unitigs[cur]
                    .in_edges
                    .iter()
                    .copied()
                    .filter(|&p| !seen.contains(&p) && !hubs[p])
                    .filter_map(|p| {
                        let sup = bridges(p, cur, right_child);
                        (sup >= 1).then_some((sup, p))
                    })
                    .max_by(|a, b| {
                        a.0.cmp(&b.0)
                            .then_with(|| unitigs[a.1].mean_cov.total_cmp(&unitigs[b.1].mean_cov))
                    })
                    .map(|(_, p)| p)
            } else {
                unitigs[cur]
                    .in_edges
                    .iter()
                    .copied()
                    .filter(|p| !seen.contains(p))
                    .max_by(|&a, &b| {
                        unitigs[a]
                            .mean_cov
                            .total_cmp(&unitigs[b].mean_cov)
                            .then_with(|| unitigs[a].seq.len().cmp(&unitigs[b].seq.len()))
                    })
            };
            let Some(p) = prev_choice else { break };
            seen.insert(p);
            left_chain.push(p);
            left_len += unitigs[p].seq.len().saturating_sub(ovl);
            cur = p;
        }
        // If the walk ended ON a repeat hub (couldn't bridge out of it), stop right before entering that hub
        // or keep the hub's overlap without jumping to an arbitrary exit.
        left_chain.reverse();

        // Walk right up to flank_budget.
        let mut right_chain: Vec<usize> = Vec::new();
        let mut cur = idx;
        let mut right_len = 0usize;
        while right_len < flank_budget && !unitigs[cur].out_edges.is_empty() {
            let next_choice = if hubs[cur] {
                let left_parent = if right_chain.len() >= 2 {
                    right_chain[right_chain.len() - 2]
                } else {
                    idx
                };
                unitigs[cur]
                    .out_edges
                    .iter()
                    .copied()
                    .filter(|&n| !seen.contains(&n) && !hubs[n])
                    .filter_map(|n| {
                        let sup = bridges(left_parent, cur, n);
                        (sup >= 1).then_some((sup, n))
                    })
                    .max_by(|a, b| {
                        a.0.cmp(&b.0)
                            .then_with(|| unitigs[a.1].mean_cov.total_cmp(&unitigs[b.1].mean_cov))
                    })
                    .map(|(_, n)| n)
            } else {
                unitigs[cur]
                    .out_edges
                    .iter()
                    .copied()
                    .filter(|n| !seen.contains(n))
                    .max_by(|&a, &b| {
                        unitigs[a]
                            .mean_cov
                            .total_cmp(&unitigs[b].mean_cov)
                            .then_with(|| unitigs[a].seq.len().cmp(&unitigs[b].seq.len()))
                    })
            };
            let Some(n) = next_choice else { break };
            seen.insert(n);
            right_chain.push(n);
            right_len += unitigs[n].seq.len().saturating_sub(ovl);
            cur = n;
        }
        let mut seq = Vec::new();
        for &p in &left_chain {
            if seq.is_empty() {
                seq.extend_from_slice(&unitigs[p].seq);
            } else {
                seq.extend_from_slice(&unitigs[p].seq[ovl..]);
            }
        }
        if seq.is_empty() {
            seq.extend_from_slice(&u.seq);
        } else {
            seq.extend_from_slice(&u.seq[ovl..]);
        }
        for &n in &right_chain {
            seq.extend_from_slice(&unitigs[n].seq[ovl..]);
        }
        if seq.len() >= 150 {
            contigs.push((seq, u.mean_cov));
        }
    }
    contigs.sort_by(|a, b| b.0.len().cmp(&a.0.len()));
    let mut deduped: Vec<(Vec<u8>, f32)> = Vec::new();
    for (c, cov) in contigs {
        if !deduped
            .iter()
            .any(|(d, _)| d.len() >= c.len() && d.windows(c.len()).any(|w| w == c.as_slice()))
        {
            deduped.push((c, cov));
        }
    }
    deduped
}

/// Extract one-sided overhang contigs leaving a non-hub flank into a repeat hub or secondary
/// branch (NEVER crossing out the far side of a hub). Used strictly for unknown-length `<INS>`
/// verification (`oh_pair`), never for `split_search_overhang` or local DEL/DUP calling, so
/// heterozygous/homozygous repeat-hub insertions that `extract_contigs` skips are recovered
/// without risking chimeric repeat-collapse deletions or duplications.
fn extract_hub_overhang_contigs(unitigs: &[Unitig], k: usize, min_cov: f32) -> Vec<(Vec<u8>, f32)> {
    let ovl = k - 1;
    let hubs = repeat_hubs(unitigs);
    let mut out: Vec<(Vec<u8>, f32)> = Vec::new();
    for (i, u) in unitigs.iter().enumerate() {
        if hubs[i] || u.seq.len() < 60 {
            continue;
        }
        // Outgoing edges into a hub or secondary branch (non-max-cov).
        if u.out_edges.len() >= 2 || u.out_edges.iter().any(|&h| hubs[h]) {
            let top_out = u
                .out_edges
                .iter()
                .copied()
                .max_by(|&a, &b| {
                    unitigs[a]
                        .mean_cov
                        .total_cmp(&unitigs[b].mean_cov)
                        .then_with(|| unitigs[a].seq.len().cmp(&unitigs[b].seq.len()))
                });
            for &h in &u.out_edges {
                if !hubs[h] && Some(h) == top_out {
                    continue;
                }
                if unitigs[h].mean_cov < min_cov || unitigs[h].seq.len() <= ovl + 15 {
                    continue;
                }
                let take_u = u.seq.len().min(250);
                let mut seq = Vec::with_capacity(take_u + unitigs[h].seq.len() - ovl);
                seq.extend_from_slice(&u.seq[u.seq.len() - take_u..]);
                seq.extend_from_slice(&unitigs[h].seq[ovl..]);
                if seq.len() >= 90 {
                    out.push((seq, unitigs[h].mean_cov));
                }
            }
        }
        // Incoming edges from a hub or secondary branch (non-max-cov).
        if u.in_edges.len() >= 2 || u.in_edges.iter().any(|&h| hubs[h]) {
            let top_in = u
                .in_edges
                .iter()
                .copied()
                .max_by(|&a, &b| {
                    unitigs[a]
                        .mean_cov
                        .total_cmp(&unitigs[b].mean_cov)
                        .then_with(|| unitigs[a].seq.len().cmp(&unitigs[b].seq.len()))
                });
            for &h in &u.in_edges {
                if !hubs[h] && Some(h) == top_in {
                    continue;
                }
                if unitigs[h].mean_cov < min_cov || unitigs[h].seq.len() <= ovl + 15 {
                    continue;
                }
                let take_u = u.seq.len().saturating_sub(ovl).min(250);
                let mut seq = Vec::with_capacity(unitigs[h].seq.len() + take_u);
                seq.extend_from_slice(&unitigs[h].seq);
                seq.extend_from_slice(&u.seq[ovl..ovl + take_u]);
                if seq.len() >= 90 {
                    out.push((seq, unitigs[h].mean_cov));
                }
            }
        }
    }
    out
}

/// Extract novel hub-to-hub junction contigs inside SCC cycles (e.g. tandem-duplication back-edges
/// `D -> D` or `D -> J -> D` where `D` is marked as a `repeat_hub` by Tarjan SCC and therefore
/// skipped by `extract_contigs`). Filtered immediately by `!is_exact_substring(local_ref)` so
/// ordinary reference repeat transitions are discarded in O(1); used strictly for tandem
/// duplication detection (`split_search_overhang` with `dup_span.is_some()`), never for deletions.
fn extract_hub_cycle_contigs(
    unitigs: &[Unitig],
    k: usize,
    min_cov: f32,
    local_ref: &[u8],
    ref_index: &FxHashMap<&[u8], Vec<u32>>,
) -> Vec<(Vec<u8>, f32)> {
    let ovl = k - 1;
    let hubs = repeat_hubs(unitigs);
    let mut out: Vec<(Vec<u8>, f32)> = Vec::new();
    for (i, u) in unitigs.iter().enumerate() {
        if !hubs[i] || u.mean_cov < min_cov || u.seq.len() <= ovl {
            continue;
        }
        let take_u = u.seq.len().min(250);
        let u_tail = &u.seq[u.seq.len() - take_u..];
        for &v in &u.out_edges {
            if !hubs[v] || unitigs[v].mean_cov < min_cov || unitigs[v].seq.len() <= ovl {
                continue;
            }
            let v_ext = (unitigs[v].seq.len() - ovl).min(250);
            let mut seq = Vec::with_capacity(u_tail.len() + v_ext);
            seq.extend_from_slice(u_tail);
            seq.extend_from_slice(&unitigs[v].seq[ovl..ovl + v_ext]);
            let cov = u.mean_cov.min(unitigs[v].mean_cov);
            if seq.len() >= 110 && !is_exact_substring(&seq, local_ref, ref_index) {
                out.push((seq, cov));
            }
            // If `v` is a short junction bridge (e.g. micro-insertion/SNP at dup breakpoint),
            // take one more step `u -> v -> w` inside the SCC.
            if v != i && v_ext < 60 {
                for &w in &unitigs[v].out_edges {
                    if !hubs[w] || unitigs[w].mean_cov < min_cov || unitigs[w].seq.len() <= ovl {
                        continue;
                    }
                    let w_ext = (unitigs[w].seq.len() - ovl).min(250);
                    let mut seq2 = Vec::with_capacity(u_tail.len() + v_ext + w_ext);
                    seq2.extend_from_slice(u_tail);
                    seq2.extend_from_slice(&unitigs[v].seq[ovl..ovl + v_ext]);
                    seq2.extend_from_slice(&unitigs[w].seq[ovl..ovl + w_ext]);
                    let cov2 = cov.min(unitigs[w].mean_cov);
                    if seq2.len() >= 110 && !is_exact_substring(&seq2, local_ref, ref_index) {
                        out.push((seq2, cov2));
                    }
                }
            }
        }
    }
    out
}

/// Fast O(1)-amortized check whether `needle` occurs verbatim in `haystack` using `seed_index`.
fn is_exact_substring(
    needle: &[u8],
    haystack: &[u8],
    ref_index: &FxHashMap<&[u8], Vec<u32>>,
) -> bool {
    if needle.len() < SEED || needle.len() > haystack.len() {
        return false;
    }
    let Some(hits) = ref_index.get(&needle[..SEED]) else {
        return false;
    };
    for &pos in hits {
        let p = pos as usize;
        if p + needle.len() <= haystack.len() && &haystack[p..p + needle.len()] == needle {
            return true;
        }
    }
    false
}

/// Check whether `needle` aligns end-to-end along ONE single diagonal of `haystack` with at most
/// 4% mismatches (i.e. pure reference + homozygous/heterozygous SNPs, ZERO indels).
fn is_ref_with_snps(
    needle: &[u8],
    haystack: &[u8],
    ref_index: &FxHashMap<&[u8], Vec<u32>>,
) -> bool {
    if needle.len() < SEED || needle.len() > haystack.len() {
        return false;
    }
    if is_exact_substring(needle, haystack, ref_index) {
        return true;
    }
    let max_mm = (needle.len() / 25).max(1);
    let step = (needle.len() / 6).max(SEED).min(120);
    let mut checked: [usize; 8] = [usize::MAX; 8];
    let mut n_checked = 0usize;
    let mut q = 0usize;
    while q + SEED <= needle.len() {
        if let Some(hits) = ref_index.get(&needle[q..q + SEED])
            && hits.len() <= 8
        {
            for &rpos in hits {
                let rpos = rpos as usize;
                if rpos < q {
                    continue;
                }
                let start = rpos - q;
                if start + needle.len() > haystack.len() {
                    continue;
                }
                if checked[..n_checked].contains(&start) {
                    continue;
                }
                if n_checked < checked.len() {
                    checked[n_checked] = start;
                    n_checked += 1;
                }
                let mut mm = 0usize;
                for (&a, &b) in needle.iter().zip(&haystack[start..start + needle.len()]) {
                    if a != b {
                        mm += 1;
                        if mm > max_mm {
                            break;
                        }
                    }
                }
                if mm <= max_mm {
                    return true;
                }
            }
        }
        q += step;
    }
    false
}

/// Iterative multi-k assembly for one tile, with fast reference early exit after k=31 or k=61.
fn assemble_tile(
    reads: &[AsmRead],
    min_solid: u32,
    somatic: bool,
    local_ref: &[u8],
    ref_index: &FxHashMap<&[u8], Vec<u32>>,
    stats: &TileStats,
) -> (Vec<(Vec<u8>, f32)>, Vec<(Vec<u8>, f32)>, Vec<(Vec<u8>, f32)>) {
    if reads.len() < 4 {
        return (Vec::new(), Vec::new(), Vec::new());
    }
    let (ec_seqs, fixes) = error_correct_reads(reads, min_solid);
    if fixes > 0 {
        stats.bases_corrected.fetch_add(fixes, Ordering::Relaxed);
    }
    let frags: Vec<u64> = reads.iter().map(|r| r.frag).collect();
    let max_read_len = ec_seqs.iter().map(|s| s.len()).max().unwrap_or(0);
    let mut prev_seqs: Vec<Vec<u8>> = Vec::new();
    let mut all_contigs: Vec<(Vec<u8>, f32)> = Vec::new();
    let mut hub_contigs: Vec<(Vec<u8>, f32)> = Vec::new();
    let mut cycle_contigs: Vec<(Vec<u8>, f32)> = Vec::new();
    let mut last_k = 0usize;
    let mut last_unitigs: Vec<Unitig> = Vec::new();
    let mut read_idx: Option<ReadIndex<'_>> = None;

    for &k in MULTI_KS {
        if k > max_read_len && prev_seqs.iter().all(|u| u.len() < k) {
            break;
        }
        let unitigs = build_unitig_graph(&ec_seqs, &frags, &prev_seqs, k, min_solid, somatic);
        if unitigs.is_empty() {
            break;
        }
        // Fast early exit at k=31 or k=61: if the graph has NO cycles/hubs and every unitig is
        // either reference (+SNPs, 0 indels) OR a simple 1-in-1-out SNP/small-indel bubble branch
        // (<= 20 bp net diff vs a reference sister), no SV >= 30 bp can exist — skip larger k!
        if k == MULTI_KS[0] || k == MULTI_KS[1] {
            let hubs = repeat_hubs(&unitigs);
            let mut is_simple_ref_or_snp = !hubs.iter().any(|&h| h);
            if is_simple_ref_or_snp {
                for (i, u) in unitigs.iter().enumerate() {
                    if is_ref_with_snps(&u.seq, local_ref, ref_index) {
                        continue;
                    }
                    let small_branch = u.in_edges.len() == 1
                        && u.out_edges.len() == 1
                        && u.seq.len() <= 2 * k + 24
                        && unitigs[u.in_edges[0]].out_edges.iter().any(|&s| {
                            s != i
                                && unitigs[s].out_edges == u.out_edges
                                && unitigs[s].seq.len().abs_diff(u.seq.len()) <= 20
                                && is_ref_with_snps(&unitigs[s].seq, local_ref, ref_index)
                        });
                    if !small_branch {
                        is_simple_ref_or_snp = false;
                        break;
                    }
                }
            }
            if is_simple_ref_or_snp {
                stats.tiles_fast_ref.fetch_add(1, Ordering::Relaxed);
                return (Vec::new(), Vec::new(), Vec::new());
            }
        }

        let mut next_prev: Vec<Vec<u8>> = Vec::with_capacity(unitigs.len() * 2);
        for u in &unitigs {
            next_prev.push(u.seq.clone());
        }
        // Only bridge simple equal-length 1-in-1-out SNP bubbles into next_prev so het SNPs don't
        // fragment unitigs before larger k. NEVER blindly bridge unequal-length bubbles (which are
        // often tandem-repeat copy-number bubbles where bridging at small k fabricates a chimeric
        // deletion and injects it as solid k-mers into larger k!).
        for (i, u) in unitigs.iter().enumerate() {
            if u.out_edges.len() == 2 {
                let (b1, b2) = (u.out_edges[0], u.out_edges[1]);
                if b1 != i
                    && b2 != i
                    && unitigs[b1].in_edges.len() == 1
                    && unitigs[b2].in_edges.len() == 1
                    && unitigs[b1].out_edges.len() == 1
                    && unitigs[b2].out_edges.len() == 1
                    && unitigs[b1].out_edges[0] == unitigs[b2].out_edges[0]
                {
                    let r = unitigs[b1].out_edges[0];
                    if r != i && r != b1 && r != b2 {
                        let equal_snp = unitigs[b1].seq.len() == unitigs[b2].seq.len()
                            && unitigs[b1].seq.len() <= 2 * k + 4;
                        let ovl = k - 1;
                        if equal_snp {
                            for b in [b1, b2] {
                                let mut s = u.seq.clone();
                                s.extend_from_slice(&unitigs[b].seq[ovl..]);
                                s.extend_from_slice(&unitigs[r].seq[ovl..]);
                                next_prev.push(s);
                            }
                        } else {
                            // For unequal-length bubbles (real indels/SVs), only bridge a branch if
                            // an actual read spans it OR its sequence is NOT already a repeat cycle
                            // (i.e. longer branch = insertion, or shorter branch spanned by >= 2 reads).
                            let ridx = read_idx.get_or_insert_with(|| ReadIndex::new(&ec_seqs));
                            for b in [b1, b2] {
                                let bs = &unitigs[b].seq;
                                let ls = &u.seq;
                                let rs = &unitigs[r].seq;
                                let mut bridged = false;
                                if bs.len() <= 2 * k {
                                    // Short/deletion branch: require at least 2 real reads spanning across b!
                                    let l_take = 4.min(ls.len().saturating_sub(ovl));
                                    let r_take = 4.min(rs.len().saturating_sub(ovl));
                                    let mut probe = Vec::with_capacity(l_take + bs.len() + r_take);
                                    probe.extend_from_slice(&ls[ls.len() - ovl - l_take..ls.len() - ovl]);
                                    probe.extend_from_slice(bs);
                                    probe.extend_from_slice(&rs[ovl..ovl + r_take]);
                                    if ridx.count_contains(&probe) >= 2 {
                                        bridged = true;
                                    }
                                } else {
                                    // Long branch (e.g. genuine insertion > k bp): safe to carry forward!
                                    bridged = true;
                                }
                                if bridged {
                                    let mut s = u.seq.clone();
                                    s.extend_from_slice(&bs[ovl..]);
                                    s.extend_from_slice(&rs[ovl..]);
                                    next_prev.push(s);
                                }
                            }
                        }
                    }
                }
            }
        }
        let hub_cov = if somatic { 1.8f32 } else { 2.2f32 };
        let cyc_cov = if somatic { 1.8f32 } else { 2.5f32 };
        // Extract contigs at k=61, k=95 (resolves 61-94 bp repeats with 3.4x higher 151bp-read
        // coverage than k=135), and final k=135.
        if k == 61 || k == 95 {
            all_contigs.extend(extract_contigs(&unitigs, k, 350, &ec_seqs, &mut read_idx));
            hub_contigs.extend(extract_hub_overhang_contigs(&unitigs, k, hub_cov));
            cycle_contigs.extend(extract_hub_cycle_contigs(&unitigs, k, cyc_cov, local_ref, ref_index));
        }
        prev_seqs = next_prev;
        last_unitigs = unitigs;
        last_k = k;
    }
    if last_k > 0 && last_k != 61 && last_k != 95 {
        let hub_cov = if somatic { 1.8f32 } else { 2.2f32 };
        let cyc_cov = if somatic { 1.8f32 } else { 2.5f32 };
        all_contigs.extend(extract_contigs(&last_unitigs, last_k, 400, &ec_seqs, &mut read_idx));
        hub_contigs.extend(extract_hub_overhang_contigs(&last_unitigs, last_k, hub_cov));
        cycle_contigs.extend(extract_hub_cycle_contigs(&last_unitigs, last_k, cyc_cov, local_ref, ref_index));
    }
    all_contigs.sort_by(|a, b| b.0.len().cmp(&a.0.len()));
    let mut deduped: Vec<(Vec<u8>, f32)> = Vec::new();
    for (c, cov) in all_contigs {
        if !deduped
            .iter()
            .any(|(d, _)| d.len() >= c.len() && d.windows(c.len()).any(|w| w == c.as_slice()))
        {
            deduped.push((c, cov));
        }
    }
    hub_contigs.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| b.1.total_cmp(&a.1)));
    hub_contigs.dedup_by(|a, b| a.0 == b.0);
    cycle_contigs.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| b.1.total_cmp(&a.1)));
    cycle_contigs.dedup_by(|a, b| a.0 == b.0);
    (deduped, hub_contigs, cycle_contigs)
}

#[derive(Clone, Copy, Debug)]
struct Anchor {
    q: usize,
    r: usize,
    len: usize,
}

fn build_ref_seed_index(reference: &[u8]) -> FxHashMap<&[u8], Vec<u32>> {
    let mut idx: FxHashMap<&[u8], Vec<u32>> =
        FxHashMap::with_capacity_and_hasher(reference.len(), Default::default());
    if reference.len() < SEED {
        return idx;
    }
    let mut base = 0usize;
    for run in reference.split(|&b| b == b'N') {
        if run.len() >= SEED {
            for (i, w) in run.windows(SEED).enumerate() {
                idx.entry(w).or_default().push((base + i) as u32);
            }
        }
        base += run.len() + 1;
    }
    idx
}

fn chain_contig(
    contig: &[u8],
    reference: &[u8],
    ref_index: &FxHashMap<&[u8], Vec<u32>>,
) -> Vec<Anchor> {
    if contig.len() < SEED || reference.len() < SEED {
        return Vec::new();
    }
    let mut by_diag: FxHashMap<i64, Vec<usize>> = FxHashMap::default();
    let step = 4usize;
    let mut pos = 0usize;
    while pos + SEED <= contig.len() {
        if let Some(hits) = ref_index.get(&contig[pos..pos + SEED])
            && hits.len() <= 32
        {
            for &rpos in hits {
                let diag = rpos as i64 - pos as i64;
                by_diag.entry(diag).or_default().push(pos);
            }
        }
        pos += step;
    }
    let last_pos = contig.len() - SEED;
    if last_pos % step != 0
        && let Some(hits) = ref_index.get(&contig[last_pos..last_pos + SEED])
        && hits.len() <= 32
    {
        for &rpos in hits {
            let diag = rpos as i64 - last_pos as i64;
            by_diag.entry(diag).or_default().push(last_pos);
        }
    }

    let mut anchors: Vec<Anchor> = Vec::new();
    for (diag, mut qs) in by_diag {
        qs.sort_unstable();
        qs.dedup();
        let mut i = 0;
        while i < qs.len() {
            let mut q0 = qs[i];
            let mut q1 = q0 + SEED;
            let mut r0 = (q0 as i64 + diag) as usize;
            let mut r1 = r0 + SEED;
            while q0 > 0 && r0 > 0 && contig[q0 - 1] == reference[r0 - 1] {
                q0 -= 1;
                r0 -= 1;
            }
            while q1 < contig.len() && r1 < reference.len() && contig[q1] == reference[r1] {
                q1 += 1;
                r1 += 1;
            }
            anchors.push(Anchor { q: q0, r: r0, len: q1 - q0 });
            while i < qs.len() && qs[i] + SEED <= q1 {
                i += 1;
            }
        }
    }
    if anchors.is_empty() {
        return Vec::new();
    }
    anchors.sort_unstable_by_key(|a| (a.q, a.r, std::cmp::Reverse(a.len)));
    if anchors.len() > 2000 {
        anchors.sort_unstable_by(|a, b| b.len.cmp(&a.len));
        anchors.truncate(2000);
        anchors.sort_unstable_by_key(|a| (a.q, a.r));
    }

    let n = anchors.len();
    let mut dp = vec![0.0f64; n];
    let mut prev = vec![usize::MAX; n];
    let mut best_end = 0usize;
    let mut best_score = f64::NEG_INFINITY;
    let mut large_anchors: Vec<usize> = Vec::new();

    for i in 0..n {
        let a = anchors[i];
        dp[i] = a.len as f64;
        let mut try_prev = |j: usize| {
            let b = anchors[j];
            if b.q >= a.q || b.r >= a.r {
                return;
            }
            let b_qend = b.q + b.len;
            let b_rend = b.r + b.len;
            let ovl_q = b_qend.saturating_sub(a.q);
            let ovl_r = b_rend.saturating_sub(a.r);
            let ovl = ovl_q.max(ovl_r);
            if ovl >= a.len {
                return;
            }
            let added = (a.len - ovl) as f64;
            let dq = (a.q + ovl).saturating_sub(b_qend);
            let dr = (a.r + ovl).saturating_sub(b_rend);
            if dq > 4000 || dr > 6000 {
                return;
            }
            let indel = dq.abs_diff(dr) as f64;
            let gap_min = dq.min(dr) as f64;
            let indel_pen = if indel == 0.0 {
                0.0
            } else {
                (6.0 + 1.5 * indel).min(22.0 + 0.03 * indel)
            };
            let mm_pen = 1.6 * gap_min;
            let cand = dp[j] + added - indel_pen - mm_pen;
            if cand > dp[i] {
                dp[i] = cand;
                prev[i] = j;
            }
        };
        let lo = i.saturating_sub(128);
        for j in (lo..i).rev() {
            try_prev(j);
        }
        // Also always consider earlier large anchors (>= 40 bp) so a cloud of > 128 short
        // tandem-repeat anchors cannot sever the chain between unique left and right flanks.
        for &j in large_anchors.iter().rev().take(64) {
            if j < lo {
                try_prev(j);
            }
        }
        if a.len >= 40 {
            large_anchors.push(i);
        }
        if dp[i] > best_score {
            best_score = dp[i];
            best_end = i;
        }
    }
    let mut chain = Vec::new();
    let mut cur = best_end;
    while cur != usize::MAX {
        chain.push(anchors[cur]);
        cur = prev[cur];
    }
    chain.reverse();
    chain
}

fn align_gotoh_small(hap: &[u8], reference: &[u8]) -> Vec<(u8, usize)> {
    const MISMATCH: i32 = 4;
    const OPEN: i32 = 8;
    const EXTEND: i32 = 1;
    const INF: i32 = i32::MAX / 4;
    let (n, m) = (hap.len(), reference.len());
    let w = m + 1;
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
    let min3 = |a: i32, b: i32, c: i32| -> (i32, u8) {
        if a <= b && a <= c {
            (a, 0)
        } else if b <= c {
            (b, 1)
        } else {
            (c, 2)
        }
    };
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

/// Align a contig from its chain, returning an `AlignedContig` (including non-SV contigs with
/// SNPs/small indels so they serve as background competitors!) plus recording overhangs.
fn align_contig_from_chain(
    contig: &[u8],
    cov: f32,
    reference: &[u8],
    ref_start: i64,
    chain: &[Anchor],
    contig_id: u32,
    overhangs: &mut Vec<Overhang>,
) -> Option<AlignedContig> {
    if chain.is_empty() {
        return None;
    }
    let aligned_bases: usize = chain.iter().map(|a| a.len).sum();
    if aligned_bases < 50 {
        return None;
    }
    let first = chain[0];
    let last = *chain.last().unwrap();
    let q_lo = first.q;
    let q_hi = last.q + last.len;
    let r_lo = first.r;
    let r_hi = last.r + last.len;

    // A floating middle-aligned island with >= 50 bp unaligned on BOTH ends AND < 50% of the
    // contig aligned is a paralogous/chimeric contig and must not emit overhangs.
    let left_oh_len = q_lo;
    let right_oh_len = contig.len().saturating_sub(q_hi);
    let floating_island =
        left_oh_len >= 50 && right_oh_len >= 50 && aligned_bases * 2 < contig.len();
    if left_oh_len >= 25 && !floating_island && aligned_bases >= 55 {
        let flank_hi = (q_lo + 250).min(q_hi);
        overhangs.push(Overhang {
            contig_id,
            right: false,
            brk: ref_start + r_lo as i64,
            seq: contig[..q_lo].to_vec(),
            flank: contig[q_lo..flank_hi].to_vec(),
            cov,
        });
    }
    if right_oh_len >= 25 && !floating_island && aligned_bases >= 55 {
        let flank_lo = q_hi.saturating_sub(250).max(q_lo);
        overhangs.push(Overhang {
            contig_id,
            right: true,
            brk: ref_start + r_hi as i64,
            seq: contig[q_hi..].to_vec(),
            flank: contig[flank_lo..q_hi].to_vec(),
            cov,
        });
    }

    let mut prefix_aligned = vec![0usize; chain.len()];
    let mut suffix_aligned = vec![0usize; chain.len()];
    let mut acc = 0usize;
    for i in 0..chain.len() {
        acc += chain[i].len;
        prefix_aligned[i] = acc;
    }
    acc = 0;
    for i in (0..chain.len()).rev() {
        acc += chain[i].len;
        suffix_aligned[i] = acc;
    }

    // (rs, re, alt, qs_abs, qe_abs)
    let mut raw_evs: Vec<(usize, usize, Vec<u8>, usize, usize)> = Vec::new();
    for i in 0..chain.len().saturating_sub(1) {
        if prefix_aligned[i] < 28 || suffix_aligned[i + 1] < 28 {
            continue;
        }
        let a = chain[i];
        let b = chain[i + 1];
        let mut q1 = a.q + a.len;
        let mut r1 = a.r + a.len;
        let q2 = b.q;
        let r2 = b.r;
        if q1 > q2 {
            let ov = q1 - q2;
            q1 -= ov;
            r1 = r1.saturating_sub(ov);
        }
        if r1 > r2 {
            let ov = r1 - r2;
            r1 -= ov;
            q1 = q1.saturating_sub(ov);
        }
        if q1 > q2 || r1 > r2 {
            continue;
        }
        let dq = q2 - q1;
        let dr = r2 - r1;
        if dq.abs_diff(dr) < 20 {
            continue;
        }
        if dq == 0 || dr == 0 {
            raw_evs.push((r1, r2, contig[q1..q2].to_vec(), q1, q2));
        } else {
            let h = &contig[q1..q2];
            let r = &reference[r1..r2];
            let pfx = h.iter().zip(r).take_while(|(x, y)| x == y).count();
            let sfx = h[pfx..]
                .iter()
                .rev()
                .zip(r[pfx..].iter().rev())
                .take_while(|(x, y)| x == y)
                .count();
            let (hs, he) = (pfx, h.len() - sfx);
            let (rs, re) = (pfx, r.len() - sfx);
            let (hn, rn) = (he - hs, re - rs);
            if hn == 0 || rn == 0 {
                raw_evs.push((r1 + rs, r1 + re, h[hs..he].to_vec(), q1 + hs, q1 + he));
            } else if hn * rn <= 500_000 {
                let runs = align_gotoh_small(&h[hs..he], &r[rs..re]);
                let (mut hi, mut ri) = (0usize, 0usize);
                let mut cur: Option<(usize, usize, usize, usize, usize, usize)> = None;
                let mut piece_evs: Vec<(usize, usize, Vec<u8>, usize, usize)> = Vec::new();
                let flush = |c: Option<(usize, usize, usize, usize, usize, usize)>,
                             out: &mut Vec<(usize, usize, Vec<u8>, usize, usize)>| {
                    if let Some((crs, chs, cre, che, d, ins)) = c
                        && d.max(ins) >= 20
                    {
                        out.push((
                            r1 + rs + crs,
                            r1 + rs + cre,
                            h[hs + chs..hs + che].to_vec(),
                            q1 + hs + chs,
                            q1 + hs + che,
                        ));
                    }
                };
                for (op, len) in runs {
                    match op {
                        b'M' => {
                            if len >= 25 {
                                flush(cur.take(), &mut piece_evs);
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
                flush(cur, &mut piece_evs);
                // Complex replacement fallback (e.g. DEL 123 + INS 40 at chr20:393038):
                // if Gotoh shattered the replacement so no >=20bp piece survived, emit the whole replacement.
                let piece_net: i64 = piece_evs.iter().map(|e| e.2.len() as i64 - (e.1 - e.0) as i64).sum();
                let whole_net = hn as i64 - rn as i64;
                if piece_evs.is_empty() || (whole_net.abs() >= 30 && piece_net.abs() * 2 < whole_net.abs()) {
                    raw_evs.push((r1 + rs, r1 + re, h[hs..he].to_vec(), q1 + hs, q1 + he));
                } else {
                    raw_evs.extend(piece_evs);
                }
            } else {
                raw_evs.push((r1 + rs, r1 + re, h[hs..he].to_vec(), q1 + hs, q1 + he));
            }
        }
    }

    // Join adjacent opposite-sign gaps on the same contig within 500 bp when they cancel out
    // below SV size (a tandem-repeat alignment shift like -169 DEL + +177 INS = +8 bp net, or
    // -85 DEL + +40 INS = -45 bp net); also join adjacent same-sign gaps within 25 bp (prevents
    // one deletion from shattering across a tiny internal match, e.g. chr20:23122666).
    let mut joined: Vec<(usize, usize, Vec<u8>, usize, usize)> = Vec::new();
    for (rs, re, alt, qs, qe) in raw_evs {
        let net = alt.len() as i64 - (re - rs) as i64;
        if let Some(last) = joined.last_mut() {
            let last_net = last.2.len() as i64 - (last.1 - last.0) as i64;
            let dist = rs.saturating_sub(last.1);
            let opposite = last_net.signum() != net.signum() && rs >= last.1;
            let same_sign_close = last_net.signum() == net.signum() && rs >= last.1 && dist <= 45;
            let cancels = opposite && dist <= 500 && (last_net + net).abs() < 48;
            if cancels || same_sign_close {
                last.2.extend_from_slice(&reference[last.1..rs]);
                last.2.extend_from_slice(&alt);
                last.1 = re;
                last.4 = qe;
                continue;
            }
        }
        joined.push((rs, re, alt, qs, qe));
    }

    let events: Vec<(CandidateEvent, usize, usize)> = joined
        .into_iter()
        .filter_map(|(rs, re, alt, qs, qe)| {
            let net = alt.len() as i64 - (re - rs) as i64;
            if net.abs() < 30 || qs < q_lo || qe > q_hi {
                return None;
            }
            // Unique-flank repeat-span invariant: if the event touches a reference tandem repeat
            // `[rep_lo, rep_hi]`, the aligned contig MUST extend at least 25 bp past BOTH unique
            // flanks of the repeat! Otherwise an alignment ending inside the repeat can jump
            // arbitrarily between repeat copies (creating chimeric TR deletions/insertions).
            let (rep_a, _) = call::repeat_extent(reference, rs, 100);
            let (_, rep_b) = call::repeat_extent(reference, re.min(reference.len()), 100);
            let rep_lo = rep_a.min(rs);
            let rep_hi = rep_b.max(re);
            if r_lo + 25 > rep_lo || r_hi < rep_hi + 25 {
                return None;
            }
            // Also verify we actually have >= 25 aligned bases in chain anchors outside the repeat on each side.
            let left_outside: usize = chain
                .iter()
                .map(|a| rep_lo.saturating_sub(a.r).min(a.len))
                .sum();
            let right_outside: usize = chain
                .iter()
                .map(|a| (a.r + a.len).saturating_sub(rep_hi).min(a.len))
                .sum();
            if left_outside < 25 || right_outside < 25 {
                return None;
            }
            Some((
                CandidateEvent {
                    start: ref_start + rs as i64,
                    end: ref_start + re as i64,
                    alt: Some(alt),
                    svlen: net,
                    from_join: false,
                    dup_span: None,
                    oh_pair: None,
                },
                qs - q_lo,
                qe - q_lo,
            ))
        })
        .collect();

    let anchors: Vec<(usize, i64, usize)> = chain
        .iter()
        .map(|a| (a.q - q_lo, ref_start + a.r as i64, a.len))
        .collect();

    Some(AlignedContig {
        ref_start: ref_start + r_lo as i64,
        ref_end: ref_start + r_hi as i64,
        seq: contig[q_lo..q_hi].to_vec(),
        anchors,
        events,
    })
}

/// Bidirectional split-contig search on an overhang:
/// - Downstream match for right overhang (or upstream for left overhang) => exact large DEL!
/// - Upstream match for right overhang (or downstream for left overhang) => exact TANDEM DUP (as INS)!
fn split_search_overhang(
    oh: &Overhang,
    contig_name: &str,
    fasta: &Fasta,
    min_cov: f32,
) -> Option<CandidateEvent> {
    if oh.seq.len() < 35 || oh.cov < min_cov {
        return None;
    }
    let (search_lo, search_hi) = if oh.right {
        ((oh.brk - WIDE_DUP_PAD).max(0), oh.brk + WIDE_DEL_PAD)
    } else {
        ((oh.brk - WIDE_DEL_PAD).max(0), oh.brk + WIDE_DUP_PAD)
    };
    if search_hi <= search_lo + 40 {
        return None;
    }
    let wide = fasta.fetch(contig_name, search_lo, search_hi);
    if wide.len() < 40 {
        return None;
    }
    const K: usize = 17;
    if oh.seq.len() < K {
        return None;
    }
    let mut seeds: Vec<(usize, &[u8])> = Vec::new();
    let max_probe = oh.seq.len().min(120);
    let step = 8usize;
    if oh.right {
        let mut p = 0;
        while p + K <= max_probe {
            if !oh.seq[p..p + K].contains(&b'N') {
                seeds.push((p, &oh.seq[p..p + K]));
            }
            p += step;
        }
    } else {
        let start = oh.seq.len() - max_probe;
        let mut p = start;
        while p + K <= oh.seq.len() {
            if !oh.seq[p..p + K].contains(&b'N') {
                seeds.push((p, &oh.seq[p..p + K]));
            }
            p += step;
        }
    }
    if seeds.is_empty() {
        return None;
    }
    let mut seed_set: FxHashMap<&[u8], Vec<usize>> = FxHashMap::default();
    for (p, s) in &seeds {
        seed_set.entry(*s).or_default().push(*p);
    }
    let mut diag_votes: FxHashMap<i64, u32> = FxHashMap::default();
    for (rpos, w) in wide.windows(K).enumerate() {
        if let Some(qps) = seed_set.get(w) {
            for &qp in qps {
                let d = rpos as i64 - qp as i64;
                // Exclude trivial self-diagonal right at oh.brk!
                let landed = if oh.right {
                    search_lo + d
                } else {
                    search_lo + d + oh.seq.len() as i64
                };
                if (landed - oh.brk).abs() < 40 {
                    continue;
                }
                *diag_votes.entry(d).or_default() += 1;
            }
        }
    }
    let mut best_diags: Vec<(u32, i64)> = diag_votes.into_iter().map(|(d, v)| (v, d)).collect();
    best_diags.sort_unstable_by(|a, b| b.cmp(a));
    let &(v1, d1) = best_diags.first()?;
    if v1 < 2 {
        return None;
    }
    if best_diags.len() > 1 && best_diags[1].0 * 2 >= v1 && (best_diags[1].1 - d1).abs() > 20 {
        return None;
    }
    let mut matches = 0usize;
    let mut compared = 0usize;
    let mut first_m = usize::MAX;
    let mut last_m = 0usize;
    for (qi, &b) in oh.seq.iter().enumerate() {
        let ri = d1 + qi as i64;
        if ri < 0 || ri as usize >= wide.len() {
            continue;
        }
        compared += 1;
        if wide[ri as usize] == b {
            matches += 1;
            if first_m == usize::MAX {
                first_m = qi;
            }
            last_m = qi + 1;
        }
    }
    if compared < 35 || matches * 100 < compared * 92 {
        return None;
    }
    if oh.right {
        if first_m > 30 {
            return None;
        }
        let dest = search_lo + d1 + first_m as i64;
        let micro_ins = oh.seq[..first_m].to_vec();
        if dest > oh.brk + 45 {
            // Large Deletion: [oh.brk, dest) deleted, micro_ins inserted.
            let svlen = micro_ins.len() as i64 - (dest - oh.brk);
            Some(CandidateEvent {
                start: oh.brk,
                end: dest,
                alt: Some(micro_ins),
                svlen,
                from_join: false,
                dup_span: None,
                oh_pair: None,
            })
        } else if dest + 45 < oh.brk {
            // Tandem Duplication: [dest, oh.brk) duplicated!
            let dup_len = oh.brk - dest;
            if dup_len > 10_000 {
                return None;
            }
            let dup_seq = fasta.fetch(contig_name, dest, oh.brk);
            let mut ins = dup_seq;
            ins.extend_from_slice(&micro_ins);
            let svlen = ins.len() as i64;
            Some(CandidateEvent {
                start: dest,
                end: dest,
                alt: Some(ins),
                svlen,
                from_join: false,
                dup_span: Some((dest, oh.brk)),
                oh_pair: None,
            })
        } else {
            None
        }
    } else {
        let unaligned_tail = oh.seq.len() - last_m;
        if unaligned_tail > 30 {
            return None;
        }
        let dest_end = search_lo + d1 + last_m as i64;
        let micro_ins = oh.seq[last_m..].to_vec();
        if oh.brk > dest_end + 45 {
            // Large Deletion: [dest_end, oh.brk) deleted.
            let svlen = micro_ins.len() as i64 - (oh.brk - dest_end);
            Some(CandidateEvent {
                start: dest_end,
                end: oh.brk,
                alt: Some(micro_ins),
                svlen,
                from_join: false,
                dup_span: None,
                oh_pair: None,
            })
        } else if dest_end > oh.brk + 45 {
            // Tandem Duplication: [oh.brk, dest_end) duplicated!
            let dup_len = dest_end - oh.brk;
            if dup_len > 10_000 {
                return None;
            }
            let dup_seq = fasta.fetch(contig_name, oh.brk, dest_end);
            let mut ins = dup_seq;
            ins.extend_from_slice(&micro_ins);
            let svlen = ins.len() as i64;
            Some(CandidateEvent {
                start: oh.brk,
                end: oh.brk,
                alt: Some(ins),
                svlen,
                from_join: false,
                dup_span: Some((oh.brk, dest_end)),
                oh_pair: None,
            })
        } else {
            None
        }
    }
}

/// Check whether `[ds, de)` already has an adjacent tandem copy immediately upstream or
/// downstream in reference (>= 50% shared 15-mers). Inside an existing multi-copy VNTR, a single
/// unit-boundary junction cannot distinguish a 1-copy duplication from a multi-copy expansion or a
/// copy-specific SNP, so SCC cycle duplications are restricted to non-tandem spans.
fn is_adjacent_tandem_copy(contig_name: &str, fasta: &Fasta, ds: i64, de: i64) -> bool {
    let dup_len = de - ds;
    if dup_len < 15 {
        return false;
    }
    let lo = (ds - dup_len - 20).max(0);
    let hi = de + dup_len + 20;
    let win = fasta.fetch(contig_name, lo, hi);
    let s = (ds - lo) as usize;
    let e = (de - lo).min(win.len() as i64) as usize;
    if e < s + 15 {
        return false;
    }
    const K: usize = 15;
    let mut span_kmers: FxHashSet<&[u8]> = FxHashSet::default();
    for w in win[s..e].windows(K) {
        span_kmers.insert(w);
    }
    if span_kmers.is_empty() {
        return false;
    }
    let shared_pct = |side: &[u8]| -> usize {
        let mut seen: FxHashSet<&[u8]> = FxHashSet::default();
        for w in side.windows(K) {
            if span_kmers.contains(w) {
                seen.insert(w);
            }
        }
        seen.len() * 100 / span_kmers.len()
    };
    let up = &win[..(s + 20).min(win.len())];
    let dn = &win[e.saturating_sub(20)..];
    shared_pct(up) >= 50 || shared_pct(dn) >= 50
}

fn stitch_overhangs(
    overhangs: &[Overhang],
    hub_overhangs: &[Overhang],
    consumed: &[bool],
    local_ref: &[u8],
    ref_start: i64,
    emit_unknown_ins: bool,
    somatic: bool,
) -> Vec<CandidateEvent> {
    let stitch_cov = if somatic { 1.8f32 } else { 2.5f32 };
    let oh_cov = if somatic { 1.8f32 } else { 2.2f32 };
    let rights: Vec<(usize, &Overhang)> = overhangs
        .iter()
        .enumerate()
        .filter(|&(i, o)| !consumed[i] && o.right && o.cov >= stitch_cov)
        .collect();
    let lefts: Vec<(usize, &Overhang)> = overhangs
        .iter()
        .enumerate()
        .filter(|&(i, o)| !consumed[i] && !o.right && o.cov >= stitch_cov)
        .collect();
    let mut out = Vec::new();
    let mut used_r = vec![false; rights.len()];
    let mut used_l = vec![false; lefts.len()];

    let occurrences = |hay: &[u8], needle: &[u8]| hay.windows(needle.len()).filter(|w| *w == needle).count();
    let min_o = ((200.0 * local_ref.len().max(1000) as f64).ln() / 4f64.ln()).ceil() as usize;

    for (ri, &(_, r)) in rights.iter().enumerate() {
        for (li, &(_, l)) in lefts.iter().enumerate() {
            if used_l[li] || l.contig_id == r.contig_id {
                continue;
            }
            let diff = l.brk - r.brk;
            if !(-30..=40).contains(&diff) {
                continue;
            }
            let max_o = r.seq.len().min(l.seq.len()).saturating_sub(1);
            if max_o >= min_o {
                let best_o = (min_o..=max_o)
                    .rev()
                    .find(|&o| {
                        let end = &r.seq[r.seq.len() - o..];
                        end == &l.seq[..o]
                            && occurrences(local_ref, end) == 0
                            && occurrences(&r.seq, end) == 1
                            && occurrences(&l.seq, end) == 1
                    })
                    .or_else(|| {
                        // Tolerate a single mismatch in long (>= 18 bp) unique overlaps so a single
                        // error base never prevents resolving an insertion's exact length.
                        let min_mm = min_o.max(18);
                        (min_mm..=max_o).rev().find(|&o| {
                            let end = &r.seq[r.seq.len() - o..];
                            let beg = &l.seq[..o];
                            let mm = end.iter().zip(beg).filter(|(a, b)| a != b).count();
                            mm <= 1
                                && occurrences(local_ref, end) == 0
                                && occurrences(local_ref, beg) == 0
                                && occurrences(&r.seq, end) == 1
                                && occurrences(&l.seq, beg) == 1
                        })
                    });
                if let Some(o) = best_o {
                    let mut ins = Vec::new();
                    let (start, end);
                    if diff >= 0 {
                        start = r.brk;
                        end = l.brk;
                        ins.extend_from_slice(&r.seq);
                        ins.extend_from_slice(&l.seq[o..]);
                    } else {
                        start = l.brk;
                        end = l.brk;
                        let tsd_lo = (l.brk - ref_start).max(0) as usize;
                        let tsd_hi = (r.brk - ref_start).max(0) as usize;
                        if tsd_hi <= local_ref.len() && tsd_lo < tsd_hi {
                            ins.extend_from_slice(&local_ref[tsd_lo..tsd_hi]);
                        }
                        ins.extend_from_slice(&r.seq);
                        ins.extend_from_slice(&l.seq[o..]);
                    }
                    let svlen = ins.len() as i64 - (end - start);
                    if svlen >= 40 {
                        out.push(CandidateEvent {
                            start,
                            end,
                            alt: Some(ins),
                            svlen,
                            from_join: true,
                            dup_span: None,
                            oh_pair: None,
                        });
                    }
                    // Always mark stitched pairs used (even if svlen < 40) so a resolved
                    // sub-40bp small indel never falls through into unknown-length <INS>.
                    used_r[ri] = true;
                    used_l[li] = true;
                    break;
                }
            }
        }
    }
    if emit_unknown_ins {
        // Check if an overhang re-enters unique downstream (for right overhang) or upstream (for
        // left overhang) local reference with net SV length < 48 bp AND stays aligned to reference
        // (>= 85% identity) all the way to its tip. This proves a sub-50bp small indel or net
        // deletion while never rejecting a real >= 50 bp insertion whose chain broke early at a
        // flanking SNP (which diverges from reference into the insertion toward the tip).
        let reenters_ref_small = |oh: &Overhang| -> bool {
            const PROBE: usize = 18;
            if oh.seq.len() < PROBE {
                return false;
            }
            let unique_pos = |needle: &[u8]| -> Option<usize> {
                let mut found: Option<usize> = None;
                for (p, w) in local_ref.windows(PROBE).enumerate() {
                    if w == needle {
                        if found.is_some() {
                            return None;
                        }
                        found = Some(p);
                    }
                }
                found
            };
            let mut qi = 0usize;
            while qi + PROBE <= oh.seq.len() {
                if let Some(rp_rel) = unique_pos(&oh.seq[qi..qi + PROBE]) {
                    let rp = ref_start + rp_rel as i64;
                    if oh.right {
                        if rp >= oh.brk - 20 && rp <= oh.brk + 200 {
                            let net_svlen = qi as i64 - (rp - oh.brk);
                            if net_svlen < 48 {
                                let rem = oh.seq.len() - qi;
                                if rp_rel + rem <= local_ref.len() {
                                    let eq = oh.seq[qi..]
                                        .iter()
                                        .zip(&local_ref[rp_rel..rp_rel + rem])
                                        .filter(|(a, b)| a == b)
                                        .count();
                                    if eq * 100 >= rem * 85 {
                                        return true;
                                    }
                                }
                            }
                        }
                    } else {
                        let rp_end = rp + PROBE as i64;
                        if rp_end <= oh.brk + 20 && rp_end >= oh.brk - 200 {
                            let tail_len = (oh.seq.len() - (qi + PROBE)) as i64;
                            let net_svlen = tail_len - (oh.brk - rp_end);
                            if net_svlen < 48 {
                                let pref = qi + PROBE;
                                if rp_rel + PROBE >= pref {
                                    let r_lo = rp_rel + PROBE - pref;
                                    let eq = oh.seq[..pref]
                                        .iter()
                                        .zip(&local_ref[r_lo..r_lo + pref])
                                        .filter(|(a, b)| a == b)
                                        .count();
                                    if eq * 100 >= pref * 85 {
                                        return true;
                                    }
                                }
                            }
                        }
                    }
                }
                qi += 4;
            }
            false
        };
        // Consider opposing assembled overhangs (and hub/secondary-branch overhangs, which only
        // feed unknown-length `<INS>`) with shorter >= 25 bp when partner >= 40 bp, excluding any
        // overhang that re-enters unique reference with net svlen < 48 bp.
        let mut all_rights: Vec<&Overhang> = overhangs
            .iter()
            .enumerate()
            .filter(|&(i, o)| {
                o.right
                    && o.seq.len() >= 25
                    && o.cov >= oh_cov
                    && !rights
                        .iter()
                        .enumerate()
                        .any(|(ri, &(idx, _))| idx == i && used_r[ri])
                    && !reenters_ref_small(o)
            })
            .map(|(_, o)| o)
            .collect();
        let mut all_lefts: Vec<&Overhang> = overhangs
            .iter()
            .enumerate()
            .filter(|&(i, o)| {
                !o.right
                    && o.seq.len() >= 25
                    && o.cov >= oh_cov
                    && !lefts
                        .iter()
                        .enumerate()
                        .any(|(li, &(idx, _))| idx == i && used_l[li])
                    && !reenters_ref_small(o)
            })
            .map(|(_, o)| o)
            .collect();
        for ho in hub_overhangs {
            if ho.seq.len() < 25 || ho.cov < oh_cov || reenters_ref_small(ho) {
                continue;
            }
            if ho.right {
                let near_used = rights
                    .iter()
                    .enumerate()
                    .any(|(ri, &(_, o))| used_r[ri] && (o.brk - ho.brk).abs() <= 20);
                if !near_used
                    && !all_rights
                        .iter()
                        .any(|o| (o.brk - ho.brk).abs() <= 10 && o.seq.len() >= ho.seq.len())
                {
                    all_rights.push(ho);
                }
            } else {
                let near_used = lefts
                    .iter()
                    .enumerate()
                    .any(|(li, &(_, o))| used_l[li] && (o.brk - ho.brk).abs() <= 20);
                if !near_used
                    && !all_lefts
                        .iter()
                        .any(|o| (o.brk - ho.brk).abs() <= 10 && o.seq.len() >= ho.seq.len())
                {
                    all_lefts.push(ho);
                }
            }
        }
        let mut used_ul = vec![false; all_lefts.len()];
        let matches_ref_near = |probe: &[u8], center: i64| -> bool {
            let lo = (center - ref_start - 120).max(0) as usize;
            let hi = ((center - ref_start + 120).max(0) as usize).min(local_ref.len());
            hi > lo && probe.len() <= hi - lo && local_ref[lo..hi].windows(probe.len()).any(|w| w == probe)
        };
        // In a tandem-repeat expansion of reference width W (66..800 bp), left-anchored reads clip
        // at the right repeat boundary (r.brk) and right-anchored reads clip at the left boundary
        // (l.brk), so `diff = l.brk - r.brk ≈ -W`. Allow this negative span ONLY when both
        // breakpoints sit on the same reference tandem repeat array.
        let in_same_tr = |l_brk: i64, r_brk: i64| -> bool {
            if local_ref.is_empty() {
                return false;
            }
            let mid = ((l_brk + r_brk) / 2 - ref_start).clamp(0, (local_ref.len() - 1) as i64) as usize;
            let (ra, rb) = call::repeat_extent(local_ref, mid, 120);
            if rb <= ra + 30 {
                return false;
            }
            let tr_lo = ref_start + ra as i64;
            let tr_hi = ref_start + rb as i64;
            l_brk >= tr_lo - 45 && r_brk <= tr_hi + 45
        };
        for r in &all_rights {
            let mut best_li: Option<usize> = None;
            let mut best_key: (bool, usize) = (false, 0);
            for (li, l) in all_lefts.iter().enumerate() {
                if used_ul[li] || l.contig_id == r.contig_id {
                    continue;
                }
                if r.seq.len().max(l.seq.len()) < 40 {
                    continue;
                }
                let diff = l.brk - r.brk;
                let is_local = (-65..=65).contains(&diff);
                let is_wide_tr = !is_local && (-800..-65).contains(&diff) && in_same_tr(l.brk, r.brk);
                if !is_local && !is_wide_tr {
                    continue;
                }
                // Guard against a deletion gap whose overhangs actually match the
                // opposite reference flank (without matching their own flank, to stay TR-safe).
                if diff > 20 {
                    let r_probe = &r.seq[..25.min(r.seq.len())];
                    let l_probe = &l.seq[l.seq.len().saturating_sub(25)..];
                    if matches_ref_near(r_probe, l.brk) || matches_ref_near(l_probe, r.brk) {
                        continue;
                    }
                } else if diff > 10 {
                    let r_probe = &r.seq[..18.min(r.seq.len())];
                    let l_probe = &l.seq[l.seq.len().saturating_sub(18)..];
                    let r_at_l = r_probe.len() == 18
                        && matches_ref_near(r_probe, l.brk)
                        && !matches_ref_near(r_probe, r.brk);
                    let l_at_r = l_probe.len() == 18
                        && matches_ref_near(l_probe, r.brk)
                        && !matches_ref_near(l_probe, l.brk);
                    if r_at_l || l_at_r {
                        continue;
                    }
                }
                let key = (is_local, l.seq.len());
                if best_li.is_none() || key > best_key {
                    best_key = key;
                    best_li = Some(li);
                }
            }
            if let Some(li) = best_li {
                let l = all_lefts[li];
                let pos = r.brk.min(l.brk);
                out.push(CandidateEvent {
                    start: pos,
                    end: pos,
                    alt: None,
                    svlen: 0,
                    from_join: true,
                    dup_span: None,
                    oh_pair: Some(OhPair {
                        r_brk: r.brk,
                        r_flank: r.flank.clone(),
                        r_seq: r.seq.clone(),
                        l_brk: l.brk,
                        l_seq: l.seq.clone(),
                        l_flank: l.flank.clone(),
                    }),
                });
                used_ul[li] = true;
            }
        }
    }
    out
}

fn mismatch_costs() -> [f64; 256] {
    std::array::from_fn(|q| {
        let phred = q.min(usize::from(QUAL_CAP)) as f64;
        let e = 10f64.powf(-phred / 10.0).min(0.75);
        (3.0 * (1.0 - e) / e).ln()
    })
}

fn place_seed_index(hap: &[u8]) -> FxHashMap<&[u8], Vec<u32>> {
    let mut index: FxHashMap<&[u8], Vec<u32>> = FxHashMap::default();
    if hap.len() < PLACE_SEED {
        return index;
    }
    for (i, w) in hap.windows(PLACE_SEED).enumerate() {
        index.entry(w).or_default().push(i as u32);
    }
    index
}

fn ungapped_place(
    read: &[u8],
    quals: &[u8],
    hap: &[u8],
    index: &FxHashMap<&[u8], Vec<u32>>,
    costs: &[f64; 256],
) -> (u32, i64, f64) {
    if read.len() < PLACE_SEED {
        return (MAX_MISMATCHES, i64::MIN, f64::INFINITY);
    }
    let mut votes: FxHashMap<i64, u32> = FxHashMap::default();
    let mut starts: Vec<usize> = (0..=read.len() - PLACE_SEED).step_by(8).collect();
    starts.push(read.len() - PLACE_SEED);
    for i in starts {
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
            // Insertion in query (consumes query[i], target stays -> band b+1 -> b).
            if b + 1 < B && prev[b + 1].0 < INF_E {
                let (ie, ic) = (prev[b + 1].0 + 1, prev[b + 1].1 + GAP_COST);
                if ic < cur[b].1 {
                    cur[b] = (ie, ic);
                }
            }
        }
        // Deletion in query (consumes target[ti], query stays -> band b-1 -> b).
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
/// Returns `(alt_edits, diag, alt_cost, ref_edits, same_flank_ref_cost)`.
#[allow(clippy::too_many_arguments)]
fn ungapped_place_junc(
    read: &[u8],
    quals: &[u8],
    hap: &[u8],
    index: &FxHashMap<&[u8], Vec<u32>>,
    same_flank_ref: &[u8],
    junc: i64,
    ref_shift: i64,
    right_truncated: bool,
    costs: &[f64; 256],
) -> Option<(u32, i64, f64, u32, f64)> {
    if read.len() < PLACE_SEED || hap.len() < PLACE_SEED {
        return None;
    }
    let mut votes: FxHashMap<i64, u32> = FxHashMap::default();
    let mut starts: Vec<usize> = (0..=read.len() - PLACE_SEED).step_by(8).collect();
    starts.push(read.len() - PLACE_SEED);
    for i in starts {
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

fn same_ev(a: &CandidateEvent, b: &CandidateEvent) -> bool {
    a.svlen.signum() == b.svlen.signum()
        && call::similar(a.svlen, b.svlen, 0.85)
        && (a.start - b.start).abs() <= 60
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
    // Snap left edge to an exact base inside an anchor with genomic pos >= win_lo.
    let (q_start, r_start) = if ac.ref_start >= win_lo {
        (0usize, ac.ref_start)
    } else {
        let mut found = None;
        for &(aq, ar, alen) in &ac.anchors {
            let ar_end = ar + alen as i64;
            if ar_end > win_lo {
                let off = (win_lo - ar).max(0) as usize;
                found = Some((aq + off, ar + off as i64));
                break;
            }
        }
        found?
    };
    // Snap right edge to an exact base inside an anchor with genomic pos <= win_hi.
    let (q_end, r_end) = if ac.ref_end <= win_hi {
        (ac.seq.len(), ac.ref_end)
    } else {
        let mut found = None;
        for &(aq, ar, alen) in ac.anchors.iter().rev() {
            if ar < win_hi {
                let take = (win_hi - ar).min(alen as i64).max(0) as usize;
                found = Some((aq + take, ar + take as i64));
                break;
            }
        }
        found?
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

/// Verify and genotype one cluster of nearby candidate events using the ACTUAL assembled
/// contigs (embedded at exact anchor coordinates with zero frame-shift!) plus non-SV
/// assembled background contigs and per-event SV-reverted backgrounds.
#[allow(clippy::too_many_arguments)]
fn verify_cluster(
    tid: usize,
    contig_name: &str,
    fasta: &Fasta,
    reads: &[AsmRead],
    aligned_contigs: &[AlignedContig],
    candidates: &[CandidateEvent],
    cfg: &EarlyConfig,
    est_median_depth: f64,
    costs: &[f64; 256],
    mei_lib: Option<&mei::Library>,
    normal_models_out: &mut Vec<(CallModelKey, NormalModel)>,
) -> Vec<Call> {
    if candidates.is_empty() {
        return Vec::new();
    }
    let mut out = Vec::new();
    let mut local_cands: Vec<&CandidateEvent> = Vec::new();
    let mut junction_cands: Vec<&CandidateEvent> = Vec::new();

    for c in candidates {
        if c.alt.is_none() || (c.end - c.start) > 1_500 || c.dup_span.is_some() {
            junction_cands.push(c);
        } else {
            local_cands.push(c);
        }
    }

    // 1. Joint diploid haplotype scoring on local candidates using exact-embedded assembled contigs!
    if !local_cands.is_empty() {
        let min_s = local_cands.iter().map(|c| c.start).min().unwrap();
        let max_e = local_cands.iter().map(|c| c.end).max().unwrap();
        let pad = 320i64;
        let win_lo = (min_s - pad).max(0);
        let win_hi = max_e + pad;
        let ref_hap = fasta.fetch(contig_name, win_lo, win_hi);
        if !ref_hap.is_empty() {
            let mut haps: Vec<Vec<u8>> = vec![ref_hap.clone()];
            let mut hap_evs: Vec<Vec<(CandidateEvent, usize, usize, usize, usize)>> = vec![Vec::new()];

            // First add non-SV assembled contigs covering this cluster as SNP/small-indel
            // backgrounds; require near-reference length (<20 bp diff) so a truncated SV contig
            // whose SV failed unique-flank cannot disguise itself as a non-SV background.
            for ac in aligned_contigs {
                if !ac.events.is_empty() {
                    continue;
                }
                if ac.ref_start <= min_s - 40 && ac.ref_end >= max_e + 40 {
                    if let Some((h, _, _, _)) = embed_contig_exact(ac, contig_name, fasta, win_lo, win_hi)
                        && h.len().abs_diff(ref_hap.len()) < 20
                        && !haps.contains(&h)
                        && haps.len() < 8
                    {
                        haps.push(h);
                        hap_evs.push(Vec::new());
                    }
                }
            }

            // Next add SV-carrying assembled contigs (exact anchor-snapped, zero frame-shift!).
            let mut covered_cands: Vec<bool> = vec![false; local_cands.len()];
            for ac in aligned_contigs {
                if ac.events.is_empty() {
                    continue;
                }
                let Some((h, shift_add, q_start, q_end)) =
                    embed_contig_exact(ac, contig_name, fasta, win_lo, win_hi)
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
                if relevant.is_empty() {
                    continue;
                }
                if haps.len() < 20 && !haps.contains(&h) {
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
                        // For EVERY event on `h`, also offer the exact SV-reverted haplotype
                        // (identical phased SNPs/indels outside this event, ONLY this event reverted
                        // to reference). Prevents flanking SNPs or companion events from inflating
                        // support for a false repeat call.
                        for (ei, (_, rs, re, hs, he)) in ev_list.iter().enumerate() {
                            if *he <= h.len() && *re <= ref_hap.len() && haps.len() < 28 {
                                let mut h_nosv = Vec::with_capacity(h.len() - (he - hs) + (re - rs));
                                h_nosv.extend_from_slice(&h[..*hs]);
                                h_nosv.extend_from_slice(&ref_hap[*rs..*re]);
                                h_nosv.extend_from_slice(&h[*he..]);
                                if !haps.contains(&h_nosv) {
                                    // Keep any other events on `h` with adjusted offsets.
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

            if haps.len() > 1 && hap_evs.iter().any(|e| !e.is_empty()) {
                let local_reads: Vec<&AsmRead> = reads
                    .iter()
                    .filter(|r| r.pos + (r.seq.len() as i64) >= win_lo - 100 && r.pos <= win_hi + 100)
                    .collect();
                if !local_reads.is_empty() {
                    let indexes: Vec<_> = haps.iter().map(|h| place_seed_index(h)).collect();
                    let placed: Vec<Vec<(u32, i64, f64)>> = local_reads
                        .iter()
                        .map(|r| {
                            haps.iter()
                                .zip(&indexes)
                                .map(|(h, idx)| ungapped_place(&r.seq, &r.qual, h, idx, costs))
                                .collect()
                        })
                        .collect();
                    let ll: Vec<Vec<f64>> = placed
                        .iter()
                        .zip(&local_reads)
                        .map(|(row, r)| {
                            let mu = r.mismap;
                            row.iter()
                                .map(|&(_, _, c)| ((1.0 - mu) * (-c).exp() + mu).ln())
                                .collect()
                        })
                        .collect();
                    // Background haplotypes (carrying only SNPs, no SV) pay a small prior (1.0)
                    // while SV haplotypes pay cfg.hap_prior, so SNP-only backgrounds freely compete!
                    let hap_cost = |i: usize| -> f64 {
                        if i == 0 {
                            0.0
                        } else if hap_evs[i].is_empty() {
                            1.0
                        } else {
                            cfg.hap_prior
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
                    let (best, a, b, best_no_sv, chosen_with_ll): (f64, usize, usize, f64, Vec<(usize, f64)>) =
                        if cfg.somatic {
                            // 3-component somatic mixture MLE: compete each SV haplotype against
                            // the best diploid no-SV (REF/SNP/small-indel) background pair so
                            // low-VAF somatic SVs survive even adjacent to het germline SNPs.
                            let mut bg_best = (pair_ll(0, 0), 0usize, 0usize);
                            for x in 0..haps.len() {
                                if !hap_evs[x].is_empty() {
                                    continue;
                                }
                                for y in x..haps.len() {
                                    if !hap_evs[y].is_empty() {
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
                                    let sc = -cfg.hap_prior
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
                            (top, bg_a, winners.first().map_or(bg_b, |w| w.0), bg_score, winners)
                        } else {
                            let mut scored: Vec<(f64, usize, usize)> = Vec::new();
                            for a in 0..haps.len() {
                                for b in a..haps.len() {
                                    scored.push((pair_ll(a, b), a, b));
                                }
                            }
                            scored.sort_by(|x, y| y.0.total_cmp(&x.0));
                            let (best, a, b) = scored[0];
                            // Best no-SV pair (reference + any SNP-only background!).
                            let best_no_sv = scored
                                .iter()
                                .find(|(_, x, y)| hap_evs[*x].is_empty() && hap_evs[*y].is_empty())
                                .map_or(pair_ll(0, 0), |s| s.0);
                            let chosen: Vec<(usize, f64)> =
                                if a == b { vec![(a, best)] } else { vec![(a, best), (b, best)] };
                            (best, a, b, best_no_sv, chosen)
                        };
                    // Recompute diploid `scored` lazily only in germline mode for `other` GQ.
                    let germline_scored: Vec<(f64, usize, usize)> = if cfg.somatic {
                        Vec::new()
                    } else {
                        let mut s = Vec::new();
                        for x in 0..haps.len() {
                            for y in x..haps.len() {
                                s.push((pair_ll(x, y), x, y));
                            }
                        }
                        s.sort_by(|u, v| v.0.total_cmp(&u.0));
                        s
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
                                let (_, d, _) = placed[r][hi];
                                let rlen = local_reads[r].seq.len() as i64;
                                let at = at as i64;
                                d != i64::MIN && d <= at - JUNCTION_ANCHOR && d + rlen >= at + JUNCTION_ANCHOR
                            };
                            let over = |r: usize, hi: usize, from: usize, to: usize| {
                                over_point(r, hi, from) || over_point(r, hi, to)
                            };
                            let mut alt_frags: FxHashSet<u64> = FxHashSet::default();
                            let mut sv_bwa_frags: FxHashSet<u64> = FxHashSet::default();
                            let mut sv_bwa_hq_frags: FxHashSet<u64> = FxHashSet::default();
                            let mut sv_clip_frags: FxHashSet<u64> = FxHashSet::default();
                            let mut ref_frags: FxHashSet<u64> = FxHashSet::default();
                            let mut ref_left_frags: FxHashSet<u64> = FxHashSet::default();
                            let mut ref_right_frags: FxHashSet<u64> = FxHashSet::default();
                            let mut ref_junc_frags: FxHashSet<u64> = FxHashSet::default();
                            let mut pos_left = 0usize;
                            let mut pos_right = 0usize;
                            let mut pos_left_hq = 0usize;
                            let mut pos_right_hq = 0usize;
                            let mut alt_tlens: Vec<i32> = Vec::new();
                            for (ri, l) in ll.iter().enumerate() {
                                let with = carriers.iter().map(|&i| l[i]).fold(f64::NEG_INFINITY, f64::max);
                                let without = non_carriers.iter().map(|&i| l[i]).fold(f64::NEG_INFINITY, f64::max);
                                if with > without + 1.0 && over(ri, h, *hs, *he) {
                                    let r = local_reads[ri];
                                    alt_frags.insert(r.frag);
                                    if r.bwa_clean_nm >= 4 {
                                        sv_bwa_frags.insert(r.frag);
                                        if r.mismap <= 0.11 {
                                            sv_bwa_hq_frags.insert(r.frag);
                                        }
                                    }
                                    if r.has_sv_clip {
                                        sv_clip_frags.insert(r.frag);
                                    }
                                    if r.pos < cand.start {
                                        pos_left += 1;
                                        if r.mismap <= 0.011 {
                                            pos_left_hq += 1;
                                        }
                                    } else {
                                        pos_right += 1;
                                        if r.mismap <= 0.011 {
                                            pos_right_hq += 1;
                                        }
                                    }
                                    let tl = r.tlen.abs();
                                    if (50..=2000).contains(&tl) {
                                        alt_tlens.push(tl);
                                    }
                                } else {
                                    // Track non-alt reads that still align cleanly across the deletion junction
                                    // on `haps[h]`, diagnosing direct-repeat / Alu-Alu junction homology collapse.
                                    if cand.svlen <= -150 {
                                        let (mh, dh, _) = placed[ri][h];
                                        let rlen = local_reads[ri].seq.len() as i64;
                                        let jat = *hs as i64;
                                        if mh <= 2
                                            && dh != i64::MIN
                                            && dh <= jat - JUNCTION_ANCHOR
                                            && dh + rlen >= jat + JUNCTION_ANCHOR
                                        {
                                            ref_junc_frags.insert(local_reads[ri].frag);
                                        }
                                    }
                                    if without > with + 1.0 {
                                        // Best non-carrier haplotype (REF or SNP-only background) across the reference span.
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
                                    if c_lo < c_hi {
                                        for c in &mut cover[c_lo..c_hi] {
                                            *c += 1;
                                        }
                                    }
                                };
                                mark(d);
                                // For exact 0-mismatch reads inside a tandem-repeat insertion/allele,
                                // credit all exact placements on `haps[h]` so arbitrary tie-breaking
                                // to copy 1 in `ungapped_place` doesn't starve copy 2 of bridge cover.
                                if m == 0 && rseq.len() >= PLACE_SEED {
                                    if let Some(hits) = indexes[h].get(&rseq[..PLACE_SEED]) {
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
                            }
                            let bridge = cover.iter().copied().min().unwrap_or(0);
                            let mut call = Call::new(tid, cand.start, cand.end, cand.alt.clone(), cand.svlen);
                            // Structural haplotype & read-origin integrity invariants:
                            // 1. At least 2 supporting fragments must not already be cleanly mapped
                            //    to reference (MAPQ>=20, no clip>=8, no indel>=12, NM<=3); prevents
                            //    1-SNP / 1-bp-indel copy-mismatch reads from voting for a TR deletion.
                            if sv_bwa_frags.len() < 2 {
                                call.filters.push("LowSupport");
                            }
                            // 2. Reject deletions carried on a haplotype with a >=30 bp unlabeled
                            //    length distortion or a co-occurring opposite-sign SV (repeat shift),
                            //    and in a tandem repeat require two-sided read-origin balance.
                            if cand.svlen < 0 {
                                let ev_sum: i64 = hap_evs[h].iter().map(|(e, _, _, _, _)| e.svlen).sum();
                                let unlabeled_delta = (haps[h].len() as i64 - ref_hap.len() as i64) - ev_sum;
                                let has_opp = hap_evs[h]
                                    .iter()
                                    .any(|(e, _, _, _, _)| e.svlen.signum() != cand.svlen.signum());
                                if unlabeled_delta.abs() >= 30 || has_opp {
                                    call.filters.push("RepeatShift");
                                } else {
                                    let (ra, rb) = call::repeat_extent(&ref_hap, *rs, 250);
                                    let (rc, rd) = call::repeat_extent(&ref_hap, (*re).min(ref_hap.len()), 250);
                                    if rb > ra || rd > rc {
                                        alt_tlens.sort_unstable();
                                        let med_tl = alt_tlens.get(alt_tlens.len() / 2).copied().unwrap_or(0);
                                        // A heterozygous tandem-repeat deletion (70..400 bp) with
                                        // ZERO clipped/large-indel supporting reads AND no local
                                        // base-level depth drop (DR >= 0.65) is a repeat-alignment
                                        // or repeat-expansion copy jump.
                                        let mut no_clip_flat = false;
                                        let af_est = alt_frags.len() as f64
                                            / (alt_frags.len() + ref_frags.len()).max(1) as f64;
                                        if cand.svlen <= -70
                                            && cand.svlen > -400
                                            && !cfg.somatic
                                            && gt_hap != (1, 1)
                                            && !ref_frags.is_empty()
                                            && af_est >= 0.25
                                            && sv_clip_frags.is_empty()
                                        {
                                            let ds = cand.start;
                                            let de = cand.end;
                                            let fl_lo = ds - 400;
                                            let fl_hi = ds - 100;
                                            let fr_lo = de + 100;
                                            let fr_hi = de + 400;
                                            let (mut in_b, mut fl_b, mut fr_b) = (0i64, 0i64, 0i64);
                                            for r in reads {
                                                if r.mismap > 0.011 || r.ref_end <= r.pos {
                                                    continue;
                                                }
                                                if r.ref_end > ds && r.pos < de {
                                                    in_b += r.ref_end.min(de) - r.pos.max(ds);
                                                }
                                                if r.ref_end > fl_lo && r.pos < fl_hi {
                                                    fl_b += r.ref_end.min(fl_hi) - r.pos.max(fl_lo);
                                                }
                                                if r.ref_end > fr_lo && r.pos < fr_hi {
                                                    fr_b += r.ref_end.min(fr_hi) - r.pos.max(fr_lo);
                                                }
                                            }
                                            let in_d = in_b as f64 / (de - ds).max(1) as f64;
                                            let fl_d = (fl_b + fr_b) as f64 / 600.0;
                                            if fl_d >= (0.20 * est_median_depth).max(3.0)
                                                && in_d / fl_d >= 0.65
                                            {
                                                no_clip_flat = true;
                                            }
                                        }
                                        if no_clip_flat {
                                            call.filters.push("RepeatShift");
                                        } else if (!cfg.somatic || alt_frags.len() >= 10)
                                            && (pos_right == 0
                                                || (pos_left == 0
                                                    && med_tl > 0
                                                    && f64::from(med_tl) < cfg.insert_median - 40.0))
                                        {
                                            call.filters.push("RepeatShift");
                                        }
                                    } else if cand.svlen <= -250
                                        && *rs >= 60
                                        && *re + 60 <= ref_hap.len()
                                        && (pos_left_hq == 0 || pos_right_hq == 0)
                                    {
                                        // Direct-repeat breakpoint homology (e.g. Alu-Alu dimers
                                        // whose period > 250 bp exceeds repeat_extent): a single
                                        // read cannot span >120 bp of homology, so one-sided
                                        // support with zero MAPQ>=20 reads from the opposite flank
                                        // indicates paralogous/gene-conversion copy collapse.
                                        let hl = ref_hap[*rs - 60..*rs]
                                            .iter()
                                            .zip(&ref_hap[*re - 60..*re])
                                            .filter(|(a, b)| a == b)
                                            .count();
                                        let hr = ref_hap[*rs..*rs + 60]
                                            .iter()
                                            .zip(&ref_hap[*re..*re + 60])
                                            .filter(|(a, b)| a == b)
                                            .count();
                                        if hl >= 42 && hr >= 42 {
                                            call.filters.push("RepeatShift");
                                        }
                                    }
                                    // Somatic assembled DEL (`>= 150 bp`) repeat/Alu-collapse screening:
                                    // flag suspect collapses here, then enforce after PE and DEPTHR are
                                    // attached so genuine deletions with PE >= 2 or DEPTHR < 0.72 are never lost.
                                    if cfg.somatic
                                        && call.filters.is_empty()
                                        && cand.svlen <= -150
                                    {
                                        let ref_junc_collapse = ref_junc_frags.len() >= 3
                                            && ref_junc_frags.len() * 2 >= alt_frags.len();
                                        let no_hq_bwa = sv_bwa_hq_frags.len() < 2;
                                        let mut tlen_unshifted = false;
                                        if cand.svlen <= -180 && alt_tlens.len() >= 4 && cfg.insert_median > 0.0 {
                                            alt_tlens.sort_unstable();
                                            let med_tl = f64::from(alt_tlens[alt_tlens.len() / 2]);
                                            let p75_tl = f64::from(alt_tlens[(alt_tlens.len() * 3) / 4]);
                                            let del_len = (-cand.svlen) as f64;
                                            if med_tl < cfg.insert_median + 20.0
                                                && p75_tl < cfg.insert_median + 0.30 * del_len
                                            {
                                                tlen_unshifted = true;
                                            }
                                        }
                                        let mut dr_hom = false;
                                        if *rs >= 50
                                            && *re + 50 <= ref_hap.len()
                                            && (pos_left_hq == 0 || pos_right_hq == 0)
                                        {
                                            let hl = ref_hap[*rs - 50..*rs]
                                                .iter()
                                                .zip(&ref_hap[*re - 50..*re])
                                                .filter(|(a, b)| a == b)
                                                .count();
                                            let hr = ref_hap[*rs..*rs + 50]
                                                .iter()
                                                .zip(&ref_hap[*re..*re + 50])
                                                .filter(|(a, b)| a == b)
                                                .count();
                                            if hl >= 35 && hr >= 35 {
                                                dr_hom = true;
                                            }
                                        }
                                        if ref_junc_collapse || no_hq_bwa || tlen_unshifted || dr_hom {
                                            call.del_collapse_suspect = true;
                                        }
                                    }
                                }
                            }
                            call.assembled = true;
                            call.joined = cand.from_join;
                            call.frags = alt_frags;
                            // A deletion >= 120 bp has two separated reference breakpoints (`rs` and
                            // `re`) vs one alt junction; average the two sides so ref depth is not
                            // double-counted against alt depth.
                            call.ref_reads = if cand.svlen < 0 && re.saturating_sub(*rs) >= 120 {
                                ((ref_left_frags.len() + ref_right_frags.len() + 1) / 2) as u32
                            } else {
                                ref_frags.len() as u32
                            };
                            call.bridge = Some(bridge);
                            if cfg.somatic {
                                let (gt_som, gq_som, _) =
                                    call::genotype_somatic(call.frags.len() as u32, call.ref_reads);
                                call.gt = gt_som;
                                call.qual = ((h_ll - best_no_sv) * 10.0 / std::f64::consts::LN_10)
                                    .clamp(0.0, 999.0);
                                call.gq = call.qual.min(99.0).max(gq_som);
                            } else {
                                let (_, gq_bin, _) =
                                    call::genotype(call.frags.len() as u32, call.ref_reads);
                                call.gt = gt_hap;
                                call.gq = ((best - other) * 10.0 / std::f64::consts::LN_10)
                                    .min(99.0)
                                    .max(gq_bin);
                                call.qual = ((best - best_no_sv) * 10.0 / std::f64::consts::LN_10)
                                    .clamp(0.0, 999.0);
                            }
                            call.gap_reads = call.frags.len() as u32;
                            if cfg.normal_bam.is_some()
                                && (call.filters.is_empty()
                                    || (call.filters.len() == 1 && call.filters[0] == "LowSupport"))
                            {
                                // Include ONLY pure no-SV background haplotypes (`ref_hap`, SNP/small-indel
                                // contigs, and `h_nosv`) — never other SV alleles in the same cluster.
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
            }
        }
    }

    // 2. Score large deletions (> 1500 bp), tandem duplications (from split contigs), and unknown-length INS.
    for cand in junction_cands {
        let Some(alt) = &cand.alt else {
            let Some(ohp) = &cand.oh_pair else {
                continue;
            };
            let flank = 250i64;
            let lo = (ohp.r_brk.min(ohp.l_brk) - flank).max(0);
            let hi = ohp.r_brk.max(ohp.l_brk) + flank;
            let ref_h = fasta.fetch(contig_name, lo, hi);
            if ref_h.len() < 160 {
                continue;
            }
            // Build each overhang junction using the contig's OWN assembled flank (preserving
            // phased SNPs/small indels in the flank) paired against a matching-flank reference
            // so flanking differences cancel out identically!
            let r_flank = if ohp.r_flank.len() >= 40 {
                ohp.r_flank.clone()
            } else {
                fasta.fetch(contig_name, (ohp.r_brk - flank).max(0), ohp.r_brk)
            };
            let l_flank = if ohp.l_flank.len() >= 40 {
                ohp.l_flank.clone()
            } else {
                fasta.fetch(contig_name, ohp.l_brk, ohp.l_brk + flank)
            };
            let ref_after = fasta.fetch(
                contig_name,
                ohp.r_brk,
                ohp.r_brk + (ohp.r_seq.len() as i64).max(flank),
            );
            let ref_before = fasta.fetch(
                contig_name,
                (ohp.l_brk - (ohp.l_seq.len() as i64).max(flank)).max(0),
                ohp.l_brk,
            );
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

            let idx_ref = place_seed_index(&ref_h);
            let idx_l = place_seed_index(&left_junc);
            let idx_r = place_seed_index(&right_junc);
            let idx_lr = place_seed_index(&left_ref);
            let idx_rr = place_seed_index(&right_ref);
            // Collect assembled contigs that span BOTH breakpoints with NO >= 45 bp insertion
            // (reference+SNPs, < 48 bp small indels, or deletions). Any read already cleanly
            // explained by such a spanning non-SV/small-indel contig must NOT count as evidence
            // for an unknown-length >= 50 bp `<INS>`!
            let oh_min = ohp.r_brk.min(ohp.l_brk);
            let oh_max = ohp.r_brk.max(ohp.l_brk);
            let mut bg_haps: Vec<Vec<u8>> = Vec::new();
            for ac in aligned_contigs {
                if ac.ref_start <= oh_min - 30
                    && ac.ref_end >= oh_max + 30
                    && !ac.events.iter().any(|(e, _, _)| e.svlen >= 50)
                {
                    if let Some((h, _, _, _)) = embed_contig_exact(ac, contig_name, fasta, lo, hi)
                        && h.len() < ref_h.len() + 50
                        && h != ref_h
                        && !bg_haps.contains(&h)
                        && bg_haps.len() < 4
                    {
                        bg_haps.push(h);
                    }
                }
            }
            let bg_idxs: Vec<FxHashMap<&[u8], Vec<u32>>> =
                bg_haps.iter().map(|h| place_seed_index(h)).collect();
            let lj = r_flank.len() as i64;
            let rj = ohp.l_seq.len() as i64;
            let r_shift = ref_before.len() as i64 - rj;
            let span_lo = (oh_min - lo) as i64;
            let span_hi = (oh_max - lo) as i64;
            let mut left_frags = FxHashSet::default();
            let mut right_frags = FxHashSet::default();
            let mut left_hq = FxHashSet::default();
            let mut right_hq = FxHashSet::default();
            let mut left_ext_n = 0usize;
            let mut right_ext_n = 0usize;
            let mut left_alt_n = 0usize;
            let mut right_alt_n = 0usize;
            let mut ref_frags = FxHashSet::default();
            let mut ref_l_frags = FxHashSet::default();
            let mut ref_r_frags = FxHashSet::default();
            let mut brk_frags = FxHashSet::default();
            let mut brk_l_frags = FxHashSet::default();
            let mut brk_r_frags = FxHashSet::default();
            let wide_pair = (ohp.r_brk - ohp.l_brk).abs() >= 120;
            let brk_lo = oh_min - 50;
            let brk_hi = oh_max + 50;
            for r in reads {
                if r.pos + (r.seq.len() as i64) < lo - 100 || r.pos > hi + 100 {
                    continue;
                }
                let rlen = r.seq.len() as i64;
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
                let (mr, dr, cr) = ungapped_place(&r.seq, &r.qual, &ref_h, &idx_ref, costs);
                let lhit = ungapped_place_junc(
                    &r.seq, &r.qual, &left_junc, &idx_l, &left_ref, lj, 0, true, costs,
                );
                let rhit = ungapped_place_junc(
                    &r.seq, &r.qual, &right_junc, &idx_r, &right_ref, rj, r_shift, false, costs,
                );
                // Require genuinely clipped / large-indel / unmapped / low-MAPQ BWA reads
                // (`bwa_clean_nm == 255`) not already explained by reference or a spanning
                // non-SV/<48bp assembled contig; assign each read exclusively to its better side.
                let left_cand = r.bwa_clean_nm == 255
                    && lhit.is_some_and(|(el, _, cl, el_ref, cl_ref)| {
                        el + 3 <= el_ref && cl + 4.0 < cl_ref
                    });
                let right_cand = r.bwa_clean_nm == 255
                    && rhit.is_some_and(|(er, _, crr, er_ref, crr_ref)| {
                        er + 3 <= er_ref && crr + 4.0 < crr_ref
                    });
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
                            let (mb, _, cb) = ungapped_place(&r.seq, &r.qual, bh, bidx, costs);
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
                let left_ok = left_cand
                    && lhit.is_some_and(|(_, _, cl, _, _)| !(bg_m <= 3 && bg_c <= cl + 2.0));
                let right_ok = right_cand
                    && rhit.is_some_and(|(_, _, crr, _, _)| !(bg_m <= 3 && bg_c <= crr + 2.0));
                let mut is_alt = false;
                let hq = r.mismap <= 0.011 && r.has_sv_clip; // MAPQ >= 20 with clip>=12 or indel>=30 or unmapped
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
                if !is_alt {
                    let cl_best = lhit.map_or(f64::INFINITY, |x| x.2);
                    let cr_best = rhit.map_or(f64::INFINITY, |x| x.2);
                    let alt_best = cl_best.min(cr_best);
                    let spans_ref_h = !wide_pair
                        && mr <= 3
                        && cr + 2.0 < alt_best
                        && dr != i64::MIN
                        && dr <= span_lo - 10
                        && dr + rlen >= span_hi + 10;
                    let (mlr, dlr, clr) = ungapped_place(&r.seq, &r.qual, &left_ref, &idx_lr, costs);
                    let sp_l = mlr <= 3
                        && clr + 2.0 < alt_best
                        && dlr != i64::MIN
                        && dlr <= lj - 10
                        && dlr + rlen >= lj + 10;
                    let (mrr, drr, crr) = ungapped_place(&r.seq, &r.qual, &right_ref, &idx_rr, costs);
                    let rb = ref_before.len() as i64;
                    let sp_r = mrr <= 3
                        && crr + 2.0 < alt_best
                        && drr != i64::MIN
                        && drr <= rb - 10
                        && drr + rlen >= rb + 10;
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
                (brk_l_frags.len() + brk_r_frags.len() + 1) / 2
            } else {
                brk_frags.len()
            };
            let min_side =
                ((0.5 * cfg.min_support_fraction * est_median_depth).floor() as usize).max(2);
            if left_frags.len() < min_side
                || right_frags.len() < min_side
                || left_hq.is_empty()
                || right_hq.is_empty()
            {
                continue;
            }
            // Foreign-island / decoy-exon geometry guard outside tandem repeats: when left-clip
            // sits strictly upstream of right-clip (`r_brk - l_brk > 25`), real non-TR insertions
            // anchor in the left and right flanks outside `[l_brk, r_brk]`.
            if ohp.r_brk - ohp.l_brk > 25 && left_alt_n > 0 && right_alt_n > 0 {
                let l_ext_f = left_ext_n as f64 / left_alt_n as f64;
                let r_ext_f = right_ext_n as f64 / right_alt_n as f64;
                if l_ext_f < 0.20
                    && r_ext_f < 0.20
                    && !call::in_repeat(fasta, contig_name, ohp.l_brk, ohp.r_brk)
                {
                    continue;
                }
            }
            let mut sup = left_frags;
            sup.extend(right_frags);
            let min_brk_frac = (cfg.min_allele_fraction * 0.5).clamp(0.015, 0.125);
            if (sup.len() as f64) < min_brk_frac * (brk_n as f64) {
                continue;
            }
            let (call_alt, call_len, call_fam) =
                if let Some(lib) = mei_lib
                    && let Some((fam, seq)) = mei::place_overhang_pair(&ohp.r_seq, &ohp.l_seq, lib)
                {
                    let len = seq.len() as i64;
                    ((!cfg.mei_symbolic).then_some(seq), len, Some(fam))
                } else {
                    (None, 0, None)
                };
            let mut call = Call::new(tid, cand.start, cand.end, call_alt, call_len);
            call.kind = Kind::Ins;
            call.assembled = true;
            call.joined = true;
            call.family = call_fam;
            call.split_reads = sup.len() as u32;
            call.frags = sup;
            call.ref_reads = if wide_pair {
                ((ref_l_frags.len() + ref_r_frags.len() + 1) / 2) as u32
            } else {
                ref_frags.len() as u32
            };
            let (gt, gq, qual) = if cfg.somatic {
                call::genotype_somatic(call.frags.len() as u32, call.ref_reads)
            } else {
                call::genotype(call.frags.len() as u32, call.ref_reads)
            };
            (call.gt, call.gq, call.qual) = (gt, gq, qual);
            if cfg.normal_bam.is_some() {
                normal_models_out.push((
                    (call.kind, call.start, call.end, call.svlen),
                    NormalModel::OhPair {
                        ohp: ohp.clone(),
                        bg_haps,
                    },
                ));
            }
            out.push(call);
            continue;
        };
        let flank = 250i64;
        let (lref, rref, alt_hap, j_from, j_to, brk_l, brk_r) = if let Some((ds, de)) = cand.dup_span {
            // Tandem duplication junction: end of copy 1 (`de`) -> start of copy 2 (`ds`).
            let lref = fasta.fetch(contig_name, (ds - flank).max(0), ds + flank);
            let rref = fasta.fetch(contig_name, (de - flank).max(0), de + flank);
            let left_of_j = fasta.fetch(contig_name, (de - flank).max(0), de);
            let right_of_j = fasta.fetch(contig_name, ds, ds + flank);
            let micro = alt.len().saturating_sub((de - ds) as usize);
            let micro_seq = &alt[alt.len() - micro..];
            let mut ah = Vec::with_capacity(left_of_j.len() + micro_seq.len() + right_of_j.len());
            ah.extend_from_slice(&left_of_j);
            ah.extend_from_slice(micro_seq);
            ah.extend_from_slice(&right_of_j);
            (lref, rref, ah, left_of_j.len(), left_of_j.len() + micro_seq.len(), ds, de)
        } else {
            // Large deletion junction: `cand.start` -> `cand.end`.
            let lref = fasta.fetch(contig_name, (cand.start - flank).max(0), cand.start + flank);
            let rref = fasta.fetch(contig_name, (cand.end - flank).max(0), cand.end + flank);
            let lpart = fasta.fetch(contig_name, (cand.start - flank).max(0), cand.start);
            let rpart = fasta.fetch(contig_name, cand.end, cand.end + flank);
            let mut ah = Vec::with_capacity(lpart.len() + alt.len() + rpart.len());
            ah.extend_from_slice(&lpart);
            ah.extend_from_slice(alt);
            ah.extend_from_slice(&rpart);
            (lref, rref, ah, lpart.len(), lpart.len() + alt.len(), cand.start, cand.end)
        };
        if alt_hap.len() < 160 {
            continue;
        }
        let idx_alt = place_seed_index(&alt_hap);
        let idx_l = place_seed_index(&lref);
        let idx_r = place_seed_index(&rref);
        let mut alt_frags = FxHashSet::default();
        let mut sv_bwa_frags = FxHashSet::default();
        let mut ref_frags = FxHashSet::default();
        let mut ref_left_frags = FxHashSet::default();
        let mut ref_right_frags = FxHashSet::default();
        for r in reads {
            let near_l = r.pos + r.seq.len() as i64 >= brk_l - flank && r.pos <= brk_l + flank;
            let near_r = r.pos + r.seq.len() as i64 >= brk_r - flank && r.pos <= brk_r + flank;
            if !near_l && !near_r {
                continue;
            }
            let (ma, da, ca) = ungapped_place(&r.seq, &r.qual, &alt_hap, &idx_alt, costs);
            let (_, dl, cl) = ungapped_place(&r.seq, &r.qual, &lref, &idx_l, costs);
            let (_, dr, cr) = ungapped_place(&r.seq, &r.qual, &rref, &idx_r, costs);
            let cref = cl.min(cr);
            let rlen = r.seq.len() as i64;
            if ma <= 3
                && ca + 2.0 < cref
                && da <= j_from as i64 - JUNCTION_ANCHOR
                && da + rlen >= j_to as i64 + JUNCTION_ANCHOR
            {
                alt_frags.insert(r.frag);
                if r.bwa_clean_nm >= 4 {
                    sv_bwa_frags.insert(r.frag);
                }
            } else if cref + 2.0 < ca {
                let spans_l = dl != i64::MIN && dl <= flank - JUNCTION_ANCHOR && dl + rlen >= flank + JUNCTION_ANCHOR;
                let spans_r = dr != i64::MIN && dr <= flank - JUNCTION_ANCHOR && dr + rlen >= flank + JUNCTION_ANCHOR;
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
        let mut call = if let Some((ds, de)) = cand.dup_span
            && de - ds >= 1_000
        {
            let mut c = Call::new(tid, ds.max(1), de, None, de - ds);
            c.kind = Kind::Dup;
            c.precise_bp = true;
            c
        } else {
            Call::new(tid, cand.start, cand.end, Some(alt.clone()), cand.svlen)
        };
        if sv_bwa_frags.len() < 2 {
            call.filters.push("LowSupport");
        }
        call.assembled = true;
        call.split_reads = alt_frags.len() as u32;
        call.frags = alt_frags;
        // Large deletions and tandem duplications have two separated reference breakpoints vs one
        // alt junction; average the two reference sides when separated by >= 120 bp.
        call.ref_reads = if (brk_r - brk_l).abs() >= 120 {
            ((ref_left_frags.len() + ref_right_frags.len() + 1) / 2) as u32
        } else {
            ref_frags.len() as u32
        };
        let (gt, gq, qual) = if cfg.somatic {
            call::genotype_somatic(call.frags.len() as u32, call.ref_reads)
        } else {
            call::genotype(call.frags.len() as u32, call.ref_reads)
        };
        (call.gt, call.gq, call.qual) = (gt, gq, qual);
        if cfg.normal_bam.is_some()
            && (call.filters.is_empty()
                || (call.filters.len() == 1 && call.filters[0] == "LowSupport"))
        {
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
        out.push(call);
    }
    out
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

#[allow(clippy::too_many_arguments)]
fn process_chunk(
    reader: &mut AlnReader,
    header: &noodles_sam::Header,
    fasta: &Fasta,
    contig_name: &str,
    tid: usize,
    contig_ids: &FxHashMap<String, u32>,
    chunk_start: i64,
    chunk_end: i64,
    contig_len: i64,
    cfg: &EarlyConfig,
    est_median_depth: f64,
    mei_lib: Option<&mei::Library>,
    stats: &TileStats,
) -> std::io::Result<ChunkOut> {
    let fetch_lo = (chunk_start - TILE_PAD - 200).max(0);
    let fetch_hi = (chunk_end + TILE_SIZE + TILE_PAD + 200).min(contig_len);
    let region: noodles_core::Region = format!("{contig_name}:{}-{}", fetch_lo + 1, fetch_hi)
        .parse()
        .map_err(|e| std::io::Error::other(format!("{e:?}")))?;

    let mut reads: Vec<RawRead> = Vec::new();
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
    let discordant_lim = (cfg.insert_median + 4.0 * cfg.insert_sigma) as i64;
    let signal_disc_lim = (cfg.insert_median + 4.5 * cfg.insert_sigma) as i64;
    let is_cram = reader.is_cram();
    let cram_ref_lo = (fetch_lo - 500).max(0);
    let mut cram_ref: Option<Vec<u8>> = None;

    reader.query_each(header, &region, |rec| {
        let flags = u16::from(rec.flags()?);
        if flags & (scan::SECONDARY | scan::SUPPLEMENTARY | scan::DUPLICATE | scan::QC_FAIL) != 0 {
            return Ok(());
        }
        let unmapped = flags & scan::UNMAPPED != 0;
        if unmapped && (flags & scan::MATE_UNMAPPED != 0) {
            return Ok(());
        }
        let Some(start) = rec.alignment_start().transpose()? else {
            return Ok(());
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
        let mut ref_end = pos + seq.len() as i64;
        let mut has_signal = false;
        let mut has_left_clip = false;
        let mut has_right_clip = false;
        let mut has_indel = false;
        let mut bwa_clean_nm: u8 = 255;
        let mut has_sv_clip = unmapped;
        let rec_tlen = rec.template_length()?;
        let name: Vec<u8> = rec.name().map_or(Vec::new(), |n| AsRef::<[u8]>::as_ref(n).to_vec());
        let frag = scan::frag_id(&name);
        let owned = pos >= chunk_start && pos < chunk_end;

        if unmapped {
            if flags & scan::MATE_REVERSE == 0 {
                seq = revcomp(&seq);
                qual.reverse();
            }
            has_signal = true;
        } else {
            let mut r = pos;
            let mut q = 0usize;
            let mut max_clip = 0u32;
            let mut max_indel = 0u32;
            let ops = aln::cigar_ops(rec)?;
            let last = ops.len().saturating_sub(1);
            for (i, &(op, len)) in ops.iter().enumerate() {
                match op {
                    b'M' | b'=' | b'X' => {
                        if r >= chunk_start && r < chunk_end {
                            let from = r.max(chunk_start);
                            let to = (r + i64::from(len)).min(chunk_end);
                            let target_bins = if mapq >= 20 {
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
                            if len >= 5 {
                                has_signal = true;
                                has_indel = true;
                            }
                        }
                        r += i64::from(len);
                    }
                    b'I' => {
                        max_indel = max_indel.max(len);
                        if len >= 5 {
                            has_signal = true;
                            has_indel = true;
                        }
                        q += len as usize;
                    }
                    b'S' => {
                        max_clip = max_clip.max(len);
                        if len >= 10 && (i == 0 || i == last) {
                            let qs = qual.get(q..q + len as usize).unwrap_or(&[]);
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
            if mapq >= 20 && max_clip < 8 && max_indel < 12 {
                let nm = match aln::edit_distance(rec)? {
                    Some(n) => Some(n),
                    None if is_cram => {
                        let cref = cram_ref.get_or_insert_with(|| {
                            fasta.fetch(contig_name, cram_ref_lo, (fetch_hi + 500).min(contig_len))
                        });
                        Some(aln::compute_nm(pos, &ops, &seq, cref, cram_ref_lo))
                    }
                    None => None,
                };
                if let Some(n) = nm {
                    bwa_clean_nm = n.clamp(0, 254) as u8;
                }
            }
            if owned && mapq >= 20 {
                chunk_spans.push(ScanSpan { start: pos, end: ref_end, frag });
                // Collect >=20 bp end soft clips (plus >=12 bp poly-A/T tail clips) for built-in MEI calling.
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
                    && let Some(cseq) = seq.get(..l_clip_len as usize)
                {
                    chunk_clip_sites.push((pos, false, frag));
                    if cseq.len() >= 12 {
                        let mut probe = [0u8; 12];
                        probe.copy_from_slice(&cseq[cseq.len() - 12..]);
                        chunk_ins_clips.push(InsClipSite {
                            pos,
                            ref_start: pos,
                            ref_end,
                            is_right: false,
                            has_other_clip: r_clip_len >= 10,
                            frag,
                            probe,
                        });
                    }
                    let is_tail = cseq.iter().rev().take(14).filter(|&&b| b == b'A').count() >= 10;
                    if l_clip_len >= 20 || is_tail {
                        chunk_clips.push(ScanClip { pos, right: false, seq: cseq.to_vec(), frag });
                    }
                }
                if r_clip_len >= 12 && seq.len() >= r_clip_len as usize {
                    chunk_clip_sites.push((ref_end, true, frag));
                    let cseq = &seq[seq.len() - r_clip_len as usize..];
                    if cseq.len() >= 12 {
                        let mut probe = [0u8; 12];
                        probe.copy_from_slice(&cseq[..12]);
                        chunk_ins_clips.push(InsClipSite {
                            pos: ref_end,
                            ref_start: pos,
                            ref_end,
                            is_right: true,
                            has_other_clip: l_clip_len >= 10,
                            frag,
                            probe,
                        });
                    }
                    let is_tail = cseq.iter().take(14).filter(|&&b| b == b'T').count() >= 10;
                    if r_clip_len >= 20 || is_tail {
                        chunk_clips.push(ScanClip { pos: ref_end, right: true, seq: cseq.to_vec(), frag });
                    }
                }
            }
            let tlen = i64::from(rec_tlen);
            let mate_tid_opt = rec.mate_reference_sequence_id(header).transpose()?;
            let same_chr = mate_tid_opt == rec.reference_sequence_id(header).transpose()?;
            if owned && mapq >= 20 && flags & scan::PAIRED != 0 {
                let mate_unmapped = flags & scan::MATE_UNMAPPED != 0;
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
                    let right_facing = flags & scan::REVERSE == 0;
                    chunk_ins_anchors.push(InsAnchor {
                        pos: if right_facing { ref_end } else { pos },
                        right_facing,
                        mate_tid: mtid,
                        mate_bin: mbin,
                        frag,
                    });
                }
            }
            if owned
                && mapq >= 20
                && flags & scan::PAIRED != 0
                && flags & scan::MATE_UNMAPPED == 0
            {
                let rev = flags & scan::REVERSE != 0;
                let mate_rev = flags & scan::MATE_REVERSE != 0;
                if let Some(mstart) = rec.mate_alignment_start().transpose()? {
                    let mpos = usize::from(mstart) as i64 - 1;
                    if same_chr {
                        if !rev && mate_rev && tlen > discordant_lim && tlen <= MAX_INTRA_SPAN {
                            disc_left.push((ref_end, mpos, tlen, frag));
                        } else if rev && !mate_rev && (-tlen) > discordant_lim && (-tlen) <= MAX_INTRA_SPAN {
                            disc_right_ok.push((frag, pos));
                        }
                        // Outward-facing RF pairs for large tandem duplications (DUP).
                        if rev && !mate_rev && mpos > pos + MIN_RF_SEP && mpos - pos <= MAX_INTRA_SPAN {
                            rf_left.push((pos, mpos, frag));
                        } else if !rev && mate_rev && pos > mpos + MIN_RF_SEP && pos - mpos <= MAX_INTRA_SPAN {
                            rf_right_ok.push((frag, pos, ref_end));
                        }
                        // Same-strand FF pairs for inversions (INV).
                        if !rev && !mate_rev {
                            if (mpos > pos && mpos - pos <= MAX_INTRA_SPAN)
                                || (mpos == pos && flags & FIRST_SEGMENT != 0)
                            {
                                inv_ff_left.push((ref_end, mpos, frag));
                            } else if (pos > mpos && pos - mpos <= MAX_INTRA_SPAN)
                                || (pos == mpos && flags & FIRST_SEGMENT == 0)
                            {
                                inv_ff_right_ok.push((frag, pos, ref_end));
                            }
                        }
                        // Same-strand RR pairs for inversions (INV).
                        if rev && mate_rev {
                            if (mpos > pos && mpos - pos <= MAX_INTRA_SPAN)
                                || (mpos == pos && flags & FIRST_SEGMENT != 0)
                            {
                                inv_rr_left.push((pos, mpos, frag));
                            } else if (pos > mpos && pos - mpos <= MAX_INTRA_SPAN)
                                || (pos == mpos && flags & FIRST_SEGMENT == 0)
                            {
                                inv_rr_right_ok.push((frag, pos));
                            }
                        }
                    } else if let Some(mtid) = mate_tid_opt {
                        inter_reads.push(InterRead {
                            tid: tid as u32,
                            pos,
                            ref_end,
                            is_rev: rev,
                            mate_tid: mtid as u32,
                            mate_pos: mpos,
                            mate_rev,
                            frag,
                        });
                    }
                }
            }
            if owned && mapq >= 20
                && let Some(sa_str) = aln::sa_tag(rec)?
            {
                let rev = flags & scan::REVERSE != 0;
                for sp in rearr::parse_sa_splits(tid as u32, pos, &ops, rev, &sa_str, contig_ids, frag) {
                    if sp.tid1 == sp.tid2 {
                        local_sa.push(sp);
                    } else {
                        inter_sa.push(sp);
                    }
                }
            }
            if tlen.abs() > signal_disc_lim || flags & scan::MATE_UNMAPPED != 0 || !same_chr {
                has_signal = true;
            }
        }
        reads.push(RawRead {
            frag,
            name,
            seq,
            qual,
            pos,
            ref_end,
            mapq,
            flags,
            has_signal,
            has_left_clip,
            has_right_clip,
            has_indel,
            unmapped,
            bwa_clean_nm,
            has_sv_clip,
            tlen: rec_tlen,
        });
        Ok(())
    })?;

    let costs = mismatch_costs();
    let mut chunk_calls: Vec<Call> = Vec::new();
    let mut chunk_normal_models: Vec<(CallModelKey, NormalModel)> = Vec::new();
    let mut t_start = chunk_start;
    let mut read_cursor = 0usize;

    while t_start < chunk_end {
        let t_end = (t_start + TILE_SIZE).min(contig_len);
        stats.tiles_total.fetch_add(1, Ordering::Relaxed);
        let lo = (t_start - TILE_PAD).max(0);
        let hi = (t_end + TILE_PAD).min(contig_len);
        while read_cursor < reads.len() && reads[read_cursor].pos < lo - 400 {
            read_cursor += 1;
        }
        let mut tile_raw: Vec<RawRead> = Vec::new();
        let mut i = read_cursor;
        while i < reads.len() && reads[i].pos < hi {
            if reads[i].ref_end >= lo {
                tile_raw.push(reads[i].clone());
            }
            i += 1;
        }
        if tile_raw.len() < 8 {
            t_start += TILE_STEP;
            continue;
        }
        let ref_lo = (t_start - LOCAL_REF_PAD).max(0);
        let ref_hi = (t_end + LOCAL_REF_PAD).min(contig_len);
        let local_ref = fasta.fetch(contig_name, ref_lo, ref_hi);
        if local_ref.is_empty() {
            t_start += TILE_STEP;
            continue;
        }
        let (asm_reads, raw_verify, has_activity) =
            prepare_tile_reads(&tile_raw, &local_ref, cfg.mismap, stats);
        if !cfg.all_tiles && !has_activity {
            t_start += TILE_STEP;
            continue;
        }
        stats.tiles_active.fetch_add(1, Ordering::Relaxed);
        let approx_depth = (asm_reads.iter().map(|r| r.seq.len()).sum::<usize>() as f64)
            / ((hi - lo).max(1) as f64);
        if approx_depth > (6.0 * est_median_depth).max(200.0) {
            t_start += TILE_STEP;
            continue;
        }
        let ref_index = build_ref_seed_index(&local_ref);
        let min_solid = if cfg.somatic {
            if approx_depth > (2.0 * est_median_depth).max(120.0) {
                3
            } else {
                2
            }
        } else if approx_depth > (1.8 * est_median_depth).max(55.0) || est_median_depth >= 55.0 {
            3
        } else {
            2
        };
        let (contigs, hub_contigs, cycle_contigs) =
            assemble_tile(&asm_reads, min_solid, cfg.somatic, &local_ref, &ref_index, stats);
        if contigs.is_empty() && hub_contigs.is_empty() && cycle_contigs.is_empty() {
            t_start += TILE_STEP;
            continue;
        }

        let mut aligned_contigs: Vec<AlignedContig> = Vec::new();
        let mut candidates: Vec<CandidateEvent> = Vec::new();
        let mut overhangs: Vec<Overhang> = Vec::new();

        let mut next_cid = 1u32;
        for (cseq, cov) in &contigs {
            if is_exact_substring(cseq, &local_ref, &ref_index) {
                continue;
            }
            stats.contigs_nonref.fetch_add(1, Ordering::Relaxed);
            let chain = chain_contig(cseq, &local_ref, &ref_index);
            let cid = next_cid;
            next_cid += 1;
            if let Some(ac) = align_contig_from_chain(cseq, *cov, &local_ref, ref_lo, &chain, cid, &mut overhangs) {
                for (ev, _, _) in &ac.events {
                    candidates.push(ev.clone());
                }
                aligned_contigs.push(ac);
            }
        }
        let mut hub_overhangs: Vec<Overhang> = Vec::new();
        if cfg.emit_unknown_ins {
            for (cseq, cov) in &hub_contigs {
                if is_exact_substring(cseq, &local_ref, &ref_index) {
                    continue;
                }
                let chain = chain_contig(cseq, &local_ref, &ref_index);
                let cid = next_cid;
                next_cid += 1;
                let _ = align_contig_from_chain(cseq, *cov, &local_ref, ref_lo, &chain, cid, &mut hub_overhangs);
            }
        }
        let mut cycle_overhangs: Vec<Overhang> = Vec::new();
        for (cseq, cov) in &cycle_contigs {
            let chain = chain_contig(cseq, &local_ref, &ref_index);
            let cid = next_cid;
            next_cid += 1;
            let _ = align_contig_from_chain(cseq, *cov, &local_ref, ref_lo, &chain, cid, &mut cycle_overhangs);
        }
        let oh_min_cov = if cfg.somatic { 1.8f32 } else { 2.5f32 };
        let mut oh_consumed = vec![false; overhangs.len()];
        for (oi, oh) in overhangs.iter().enumerate() {
            if let Some(ev) = split_search_overhang(oh, contig_name, fasta, oh_min_cov) {
                if ev.dup_span.is_some() {
                    stats.split_dup_candidates.fetch_add(1, Ordering::Relaxed);
                } else {
                    stats.split_del_candidates.fetch_add(1, Ordering::Relaxed);
                }
                oh_consumed[oi] = true;
                candidates.push(ev);
            }
        }
        for oh in &cycle_overhangs {
            if let Some(ev) = split_search_overhang(oh, contig_name, fasta, oh_min_cov)
                && let Some((ds, de)) = ev.dup_span
                && !is_adjacent_tandem_copy(contig_name, fasta, ds, de)
            {
                stats.split_dup_candidates.fetch_add(1, Ordering::Relaxed);
                candidates.push(ev);
            }
        }
        let joined = stitch_overhangs(
            &overhangs,
            &hub_overhangs,
            &oh_consumed,
            &local_ref,
            ref_lo,
            cfg.emit_unknown_ins,
            cfg.somatic,
        );
        stats.join_candidates.fetch_add(joined.len() as u64, Ordering::Relaxed);
        candidates.extend(joined);

        let core_lo = (t_start - 100).max(chunk_start);
        let core_hi = (t_start + TILE_STEP + 100).min(chunk_end);
        candidates.retain(|c| c.start >= core_lo && c.start < core_hi);
        if !candidates.is_empty() {
            stats.raw_candidates.fetch_add(candidates.len() as u64, Ordering::Relaxed);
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
            for cluster in clusters {
                chunk_calls.extend(verify_cluster(
                    tid,
                    contig_name,
                    fasta,
                    &raw_verify,
                    &aligned_contigs,
                    &cluster,
                    cfg,
                    est_median_depth,
                    &costs,
                    mei_lib,
                    &mut chunk_normal_models,
                ));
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
    if let Some((chrom, coords)) = spec.split_once(':') {
        if let Some((s, e)) = coords.split_once('-') {
            let s = s.replace(',', "").parse::<i64>().unwrap_or(1).max(1) - 1;
            let e = e.replace(',', "").parse::<i64>().unwrap_or(contig_len).min(contig_len);
            return (chrom.to_owned(), s, e);
        }
    }
    (spec.to_owned(), 0, contig_len)
}

/// Quickly sample up to 24 evenly-spaced 4 kb windows across `[reg_start, reg_end)` to estimate
/// chromosome/region median depth, insert-size distribution, and read length before assembly,
/// and verify that aligned reads carry the required `NM` tag.
fn sample_bam_stats(
    reader: &mut AlnReader,
    header: &noodles_sam::Header,
    path: &Path,
    chrom: &str,
    reg_start: i64,
    reg_end: i64,
) -> std::io::Result<(f64, Option<(f64, f64)>, Option<i64>)> {
    let span = (reg_end - reg_start).max(1);
    let win_len = 4_000i64.min(span);
    let n_wins = if span <= win_len { 1 } else { 24.min((span / win_len) as usize) };
    let mut depths: Vec<f64> = Vec::with_capacity(n_wins);
    let mut tlens: Vec<i64> = Vec::new();
    let mut rlens: Vec<i64> = Vec::new();
    let mut mapped_checked = 0usize;
    let mut nm_present = 0usize;
    for wi in 0..n_wins {
        let ws = if n_wins == 1 {
            reg_start
        } else {
            reg_start + ((span - win_len) * wi as i64) / (n_wins as i64 - 1)
        };
        let we = (ws + win_len).min(reg_end);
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
    let est_depth = if depths.is_empty() {
        30.0
    } else {
        depths[depths.len() / 2]
    };
    let est_insert = if tlens.len() >= 100 {
        tlens.sort_unstable();
        let med = tlens[tlens.len() / 2] as f64;
        let mut devs: Vec<f64> = tlens.iter().map(|&t| (t as f64 - med).abs()).collect();
        devs.sort_by(f64::total_cmp);
        let mad = devs[devs.len() / 2];
        let sigma = (1.4826 * mad).max(25.0);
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
    let mut reader = AlnReader::open(&cfg.bam, &cfg.reference)?;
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
        bnd_data_all.push(bnd_data);
    }

    // Call interchromosomal translocations (`BND`) across all processed contigs.
    let mut bnd_pass_events = 0usize;
    if targets.len() >= 2 {
        let ins_med = if cfg.insert_median > 0.0 {
            cfg.insert_median
        } else {
            fallback_insert.map_or(380.0, |(m, _)| m)
        };
        let ins_sig = if cfg.insert_sigma > 0.0 {
            cfg.insert_sigma
        } else {
            fallback_insert.map_or(165.0, |(_, s)| s)
        };
        let rlen = if cfg.read_length > 0 {
            cfg.read_length
        } else {
            fallback_rlen.unwrap_or(151)
        };
        let bnd_params = CallParams {
            insert_median: ins_med,
            insert_sigma: ins_sig,
            read_len: rlen,
            gap_window: 150,
            size_similarity: 0.75,
            split_window: 20,
            min_support: cfg.min_support,
            min_len: cfg.min_len,
            anchor: 20,
            depth_min_len: 1_000,
            depth_test_min_len: 200,
            min_pair_only: 3,
            min_qual: 20.0,
            min_allele_fraction: cfg.min_allele_fraction,
            min_support_fraction: cfg.min_support_fraction,
            min_bridge_fraction: cfg.min_bridge_fraction,
            max_depth_factor: 3.0,
            somatic: cfg.somatic,
        };
        let mut bnd_calls = rearr::call_bnd(&bnd_data_all, &contigs, &fasta, &bnd_params);
        if let Some(normal_bam) = &cfg.normal_bam {
            let reach = (ins_med + 4.0 * ins_sig).max(400.0) as i64;
            rearr::filter_bnds_with_normal(&mut bnd_calls, &contigs, normal_bam, &cfg.reference, reach)?;
        }
        bnd_pass_events = bnd_calls.iter().filter(|(_, c)| c.filters.is_empty()).count() / 2;
        let mut bnd_bps_by_tid: FxHashMap<usize, Vec<i64>> = FxHashMap::default();
        for (tid, c) in bnd_calls {
            if c.filters.is_empty() {
                bnd_bps_by_tid.entry(tid).or_default().push(c.start);
            }
            calls_by_tid.entry(tid).or_default().push(c);
        }
        // Suppress symbolic unknown-length <INS> calls sitting on a PASS BND breakend.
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

    // Suppress PE-only shadow calls transitively explained by two adjacent primary junctions.
    {
        let ins_med = if cfg.insert_median > 0.0 {
            cfg.insert_median
        } else {
            fallback_insert.map_or(380.0, |(m, _)| m)
        };
        let ins_sig = if cfg.insert_sigma > 0.0 {
            cfg.insert_sigma
        } else {
            fallback_insert.map_or(165.0, |(_, s)| s)
        };
        let max_bridge = (ins_med + 3.0 * ins_sig).clamp(400.0, 1_500.0) as i64;
        rearr::filter_transitive_shadows(&mut calls_by_tid, &contig_ids, max_bridge);
    }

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
        // Sort by exact emitted VCF position (accounting for vcf::record's common-prefix trimming)
        // so tabix indexing never fails on adjacent shifted records.
        calls.sort_by_cached_key(|c| {
            let pos = if matches!(c.kind, Kind::Del | Kind::Ins)
                && let Some(alt) = c
                    .alt
                    .as_ref()
                    .filter(|a| c.end - c.start <= 10_000 && a.len() as i64 <= 10_000)
            {
                let mut r = fasta.fetch(chrom, c.start, c.end);
                let mut a = alt.clone();
                while !r.is_empty() && !a.is_empty() && r.last() == a.last() {
                    r.pop();
                    a.pop();
                }
                let common = r.iter().zip(&a).take_while(|(x, y)| x == y).count();
                c.start + common as i64
            } else {
                c.start.max(1)
            };
            (c.tid, pos, c.end)
        });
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

#[allow(clippy::too_many_arguments)]
fn run_region(
    base_cfg: &EarlyConfig,
    fasta: &Fasta,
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
        sample_bam_stats(reader, header, &cfg.bam, chrom, reg_start, reg_end)?;
    if let Some(ins) = est_insert {
        *fallback_insert = Some(ins);
    }
    if let Some(rl) = est_rlen {
        *fallback_rlen = Some(rl);
    }
    let chosen_insert = est_insert.or(*fallback_insert);
    let chosen_rlen = est_rlen.or(*fallback_rlen);
    if cfg.insert_median <= 0.0 {
        cfg.insert_median = chosen_insert.map_or(380.0, |(m, _)| m);
    }
    if cfg.insert_sigma <= 0.0 {
        cfg.insert_sigma = chosen_insert.map_or(165.0, |(_, s)| s);
    }
    if cfg.read_length <= 0 {
        cfg.read_length = chosen_rlen.unwrap_or(151);
    }

    let mut chunks: Vec<(i64, i64)> = Vec::new();
    let mut s = reg_start;
    while s < reg_end {
        let e = (s + CHUNK_SIZE).min(reg_end);
        chunks.push((s, e));
        s = e;
    }
    let n_threads = cfg.threads.max(1).min(chunks.len().max(1));
    let stats = TileStats::default();
    let next_chunk = AtomicU64::new(0);
    let results: std::sync::Mutex<Vec<std::io::Result<ChunkOut>>> =
        std::sync::Mutex::new(Vec::new());

    std::thread::scope(|scope| {
        for _ in 0..n_threads {
            scope.spawn(|| {
                let mut t_reader = match AlnReader::open(&cfg.bam, &cfg.reference) {
                    Ok(r) => r,
                    Err(e) => {
                        results.lock().unwrap().push(Err(e));
                        return;
                    }
                };
                let t_header = match t_reader.read_header() {
                    Ok(h) => h,
                    Err(e) => {
                        results.lock().unwrap().push(Err(e));
                        return;
                    }
                };
                loop {
                    let idx = next_chunk.fetch_add(1, Ordering::Relaxed) as usize;
                    if idx >= chunks.len() {
                        break;
                    }
                    let (cs, ce) = chunks[idx];
                    let res = process_chunk(
                        &mut t_reader,
                        &t_header,
                        fasta,
                        chrom,
                        tid,
                        contig_ids,
                        cs,
                        ce,
                        contig_len,
                        &cfg,
                        est_median_depth,
                        mei_lib,
                        &stats,
                    );
                    results.lock().unwrap().push(res);
                }
            });
        }
    });

    let mut all_calls: Vec<Call> = Vec::new();
    let mut normal_model_map: FxHashMap<CallModelKey, NormalModel> = FxHashMap::default();
    let mut ev = ContigEvidence { tid, ..Default::default() };
    let max_bin = (contig_len / BIN) as usize + 1;
    ev.depth.resize(max_bin, 0);
    let mut low_mq_depth: Vec<u32> = vec![0; max_bin];
    let mut all_clip_sites: Vec<(i64, bool, u64)> = Vec::new();
    let mut all_ins_clips: Vec<InsClipSite> = Vec::new();
    let mut all_ins_anchors: Vec<InsAnchor> = Vec::new();
    let mut all_disc_left: Vec<(i64, i64, i64, u64)> = Vec::new();
    let mut disc_right_set: FxHashSet<(u64, i64)> = FxHashSet::default();
    let mut all_rf_left: Vec<(i64, i64, u64)> = Vec::new();
    let mut rf_right_map: FxHashMap<(u64, i64), i64> = FxHashMap::default();
    let mut all_inv_ff_left: Vec<(i64, i64, u64)> = Vec::new();
    let mut inv_ff_right_map: FxHashMap<(u64, i64), i64> = FxHashMap::default();
    let mut all_inv_rr_left: Vec<(i64, i64, u64)> = Vec::new();
    let mut inv_rr_right_set: FxHashSet<(u64, i64)> = FxHashSet::default();
    let mut all_inter_reads: Vec<InterRead> = Vec::new();
    let mut all_local_sa: Vec<SaSplit> = Vec::new();
    let mut all_inter_sa: Vec<SaSplit> = Vec::new();

    for res in results.into_inner().unwrap() {
        let co = res?;
        all_calls.extend(co.calls);
        for (key, model) in co.normal_models {
            normal_model_map.entry(key).or_insert(model);
        }
        for (b, v) in co.depth_bins {
            if b < ev.depth.len() {
                ev.depth[b] = ev.depth[b].saturating_add(v);
            }
        }
        for (b, v) in co.low_mq_depth_bins {
            if b < low_mq_depth.len() {
                low_mq_depth[b] = low_mq_depth[b].saturating_add(v);
            }
        }
        ev.clips.extend(co.clips);
        all_clip_sites.extend(co.clip_sites);
        all_ins_clips.extend(co.ins_clips);
        all_ins_anchors.extend(co.ins_anchors);
        ev.spans.extend(co.spans);
        all_disc_left.extend(co.disc_left);
        disc_right_set.extend(co.disc_right_ok);
        all_rf_left.extend(co.rf_left);
        for (f, p, re) in co.rf_right_ok {
            rf_right_map.insert((f, p), re);
        }
        all_inv_ff_left.extend(co.inv_ff_left);
        for (f, p, re) in co.inv_ff_right_ok {
            inv_ff_right_map.insert((f, p), re);
        }
        all_inv_rr_left.extend(co.inv_rr_left);
        inv_rr_right_set.extend(co.inv_rr_right_ok);
        all_inter_reads.extend(co.inter_reads);
        all_local_sa.extend(co.local_sa);
        all_inter_sa.extend(co.inter_sa);
    }
    ev.spans.sort_unstable_by_key(|s| (s.start, s.end));
    ev.clips.sort_unstable_by_key(|c| c.pos);
    // Verify mate MAPQ >= 20 for discordant pairs without needing MQ tags!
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

    // Attach fitting spanning discordant pairs (`ev.pairs`) to assembled deletions >= 500 bp so
    // large deletions combine split-read and paired-end evidence (and recompute binomial GT/QUAL
    // for junction-verified large deletions that had no haplotype pair-likelihood).
    if !ev.pairs.is_empty() {
        ev.pairs.sort_unstable_by_key(|p| p.left_end);
        let reach = (cfg.insert_median + 4.0 * cfg.insert_sigma) as i64;
        let slack = 30i64;
        for c in &mut dedup_calls {
            if c.kind != Kind::Del || -c.svlen < 500 {
                continue;
            }
            let del_len = c.end - c.start;
            let lo = ev.pairs.partition_point(|p| p.left_end < c.start - reach);
            let mut pe_frags: FxHashSet<u64> = FxHashSet::default();
            for pr in &ev.pairs[lo..] {
                if pr.left_end > c.start + slack {
                    break;
                }
                if pr.right_start >= c.end - slack
                    && pr.right_start <= c.end + reach
                    && ((pr.tlen - del_len) as f64 - cfg.insert_median).abs()
                        <= 4.0 * cfg.insert_sigma
                {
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
                    let (gt, gq, qual) = if cfg.somatic {
                        call::genotype_somatic(c.frags.len() as u32, c.ref_reads)
                    } else {
                        call::genotype(c.frags.len() as u32, c.ref_reads)
                    };
                    (c.gt, c.gq, c.qual) = (gt, gq, qual);
                }
            }
        }
    }
    // Attach fitting outward-facing `RF` pairs to assembled large tandem duplications (`DUP >= 500 bp`)
    // so split-read and paired-end evidence combine seamlessly just like large deletions.
    if !rf_pairs.is_empty() {
        let reach = (cfg.insert_median + 4.0 * cfg.insert_sigma).max(400.0) as i64;
        for c in &mut dedup_calls {
            if c.kind != Kind::Dup || c.svlen < 500 {
                continue;
            }
            let mut pe_frags: FxHashSet<u64> = FxHashSet::default();
            for &(p1, p2, frag) in &rf_pairs {
                if p1 >= c.start - 30
                    && p1 <= c.start + reach
                    && p2 <= c.end + 30
                    && p2 >= c.end - reach
                {
                    pe_frags.insert(frag);
                    c.frags.insert(frag);
                }
            }
            if !pe_frags.is_empty() {
                c.pairs = pe_frags.len() as u32;
                if c.frags.len() >= cfg.min_support {
                    c.filters.retain(|&f| f != "LowSupport");
                }
                let (gt, gq, qual) = if cfg.somatic {
                    call::genotype_somatic(c.frags.len() as u32, c.ref_reads)
                } else {
                    call::genotype(c.frags.len() as u32, c.ref_reads)
                };
                (c.gt, c.gq, c.qual) = (gt, gq, qual);
            }
        }
    }

    let call_params = CallParams {
        insert_median: cfg.insert_median,
        insert_sigma: cfg.insert_sigma,
        read_len: cfg.read_length,
        gap_window: 150,
        size_similarity: 0.75,
        split_window: 20,
        min_support: cfg.min_support,
        min_len: cfg.min_len,
        anchor: 20,
        depth_min_len: 1_000,
        depth_test_min_len: 200,
        min_pair_only: 3,
        min_qual: 20.0,
        min_allele_fraction: cfg.min_allele_fraction,
        min_support_fraction: cfg.min_support_fraction,
        min_bridge_fraction: cfg.min_bridge_fraction,
        max_depth_factor: 3.0,
        somatic: cfg.somatic,
    };
    call::finish(&mut dedup_calls, &ev, chrom, fasta, &call_params);

    // Exempt verified unknown-length <INS> calls (svlen == 0, alt == None) from `Small`, and
    // exempt depth-scaled supported assembled calls whose every base is covered by at least 1
    // closely-fitting read (`BRIDGE >= 1`) from `Unbridged` (0-coverage gaps remain filtered).
    let eff_min_sup = call::min_support(&ev, &call_params);
    for c in &mut dedup_calls {
        if c.kind == Kind::Ins && c.alt.is_none() && c.svlen == 0 {
            c.filters.retain(|&f| f != "Small");
        }
        if c.assembled && c.frags.len() >= eff_min_sup.max(4) && c.bridge.is_some_and(|b| b >= 1) {
            c.filters.retain(|&f| f != "Unbridged");
        }
    }

    // Opposite-sign cancelling tandem-repeat pair guard: two separate contigs in the same repeat
    // misaligned with roughly equal DEL and INS within 450 bp cancel out to a small net change.
    // Run before FlatDepth so a FlatDepth-filtered partner still cancels its mirror call.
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

    // Relative-depth and quality guards (all depth-ratio checks are conditioned on germline-like
    // allele fraction >= 0.25 so low-VAF somatic calls are not falsely rejected for flat depth):
    for c in &mut dedup_calls {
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
        // A germline-like tandem-repeat deletion >= 250 bp must show at least a modest depth drop
        // (< 0.78); flat/elevated depth signals a repeat expansion copy jump.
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
        // An assembled deletion >= 250 bp without discordant-pair support whose junction bridge
        // exceeds 2x its supporting fragment count means reference reads align cleanly across the
        // deletion junction (repeat / Alu homology collapse, since each alt fragment has <= 2 reads).
        if c.filters.is_empty()
            && c.kind == Kind::Del
            && c.assembled
            && -c.svlen >= 250
            && c.pairs == 0
            && c.bridge.is_some_and(|b| b > 2 * c.frags.len() as u32)
        {
            c.filters.push("RepeatShift");
        }
        // A tandem-repeat deletion or duplication >= 1.5 kb without any spanning discordant pairs
        // is a repeat copy jump rather than a genuine kilobase SV.
        if c.filters.is_empty()
            && matches!(c.kind, Kind::Del | Kind::Dup)
            && c.tr
            && c.svlen.abs() >= 1_500
            && c.pairs == 0
        {
            c.filters.push("RepeatShift");
        }
        // A germline-like (AF >= 0.25) split-overhang tandem duplication >= 300 bp must show
        // elevated copy-number depth inside [start, start + svlen) relative to flanking bins.
        // In somatic mode restrict to non-tandem-repeat loci (TR loci lose MAPQ>=20 inside).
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
            let fl_l = mean_bin(c.start - 800, c.start - 200);
            let fl_r = mean_bin(dup_end + 200, dup_end + 800);
            let flank = 0.5 * (fl_l + fl_r);
            let min_dr = if cfg.somatic { 1.15 } else { 1.20 };
            if flank > 0.0 && inside / flank < min_dr {
                c.filters.push("FlatDepth");
            }
        }
        // Collapsed high-depth / low-MAPQ satellite guard: `MaxDepth` in `call::finish` only
        // checks MAPQ >= 20 depth, missing collapsed pericentromeric/satellite regions where
        // MAPQ < 20 reads inflate total depth or dominate alignment support.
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
        if c.filters.is_empty() && (is_oh_ins || is_split_ins) {
            let med = ev.median_depth();
            if med >= 4.0 {
                let lo = ((c.start - 100).max(0) / BIN) as usize;
                let hi = (((c.start + 100).max(0) / BIN) as usize + 1).min(ev.depth.len());
                if hi > lo {
                    let span_bp = ((hi - lo) as f64) * BIN as f64;
                    let mq20_d: f64 = ev.depth[lo..hi].iter().map(|&v| f64::from(v)).sum::<f64>() / span_bp;
                    let low_d: f64 = low_mq_depth[lo..hi].iter().map(|&v| f64::from(v)).sum::<f64>() / span_bp;
                    let tot_d = mq20_d + low_d;
                    if tot_d > 3.5 * med || (tot_d > 0.0 && low_d / tot_d > 0.60) {
                        c.filters.push("MaxDepth");
                    }
                }
            }
        }
        // Somatic AF floor for unknown-length overhang-only `<INS>` (skip sequence-verified MEIs).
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
        // Filter low GQ (< 18) only when QUAL is also marginal (< 30, genuine 0/0-vs-0/1
        // uncertainty), never when QUAL >= 30 (which only reflects 0/1-vs-1/1 zygosity ties).
        if c.gq < 18.0 && c.qual < 30.0 && !large_del_depth {
            c.filters.push("LowQual");
        }
        // Enforce somatic assembled DEL collapse guard only when unsupported by discordant pairs
        // (`PE < 2`) and without a real coverage drop (`DEPTHR >= 0.72` or absent).
        if c.filters.is_empty()
            && c.del_collapse_suspect
            && c.pairs < 2
            && c.depth_ratio.is_none_or(|r| r >= 0.72)
        {
            c.filters.push("RepeatShift");
        }
        // High-AF somatic deletion copy-number conservation guard: a >= 250 bp deletion with
        // AF >= 0.40 (clonal/germline-like, expected DR ~ 0.50-0.65) cannot have flat/elevated
        // depth (DR >= 0.88). Leaves low-VAF somatic deletions (< 25-35% AF) completely untouched.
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

    // Supplement with MEI calling (built-in or custom library), pair-only long deletions (>= 1 kb),
    // large tandem duplications (RF pairs / SA), inversions (FF/RR pairs / SA), and bilateral
    // discordant-mate + tight-clip-pile unknown-length <INS> calls.
    all_clip_sites.sort_unstable_by_key(|c| c.0);
    let mut direct_calls = match mei_lib {
        Some(lib) => mei::calls(tid, chrom, &ev, lib, fasta, cfg.mei_symbolic, None),
        None => Vec::new(),
    };
    let pair_calls = call::candidates(&ev, &call_params);
    direct_calls.extend(pair_calls);
    let intra_rearr = rearr::call_intra(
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
    );
    direct_calls.extend(intra_rearr);
    if cfg.emit_unknown_ins {
        let disc_ins = disc_mate_ins_calls(
            tid,
            chrom,
            fasta,
            &ev,
            &low_mq_depth,
            &all_ins_anchors,
            &mut all_ins_clips,
            &dedup_calls,
            &cfg,
        );
        direct_calls.extend(disc_ins);
    }
    call::finish(&mut direct_calls, &ev, chrom, fasta, &call_params);
    // Paired-end inward-anchor confirmation for >= 250 bp MEIs: a true mobile-element
    // insertion produces inward-facing discordant (interchromosomal) or unmapped mate anchors
    // flanking the insertion site. Clip-only hits without discordant mate support are artifacts.
    let mut iu_anchors: Vec<InsAnchor> = all_ins_anchors
        .iter()
        .copied()
        .filter(|a| a.mate_tid != tid as i32)
        .collect();
    iu_anchors.sort_unstable_by_key(|a| a.pos);
    let med_depth_mei = ev.median_depth();
    let min_mei_pe = (0.06 * med_depth_mei).round().clamp(5.0, 7.0) as usize;
    for d in &mut direct_calls {
        if d.kind == Kind::Ins && d.alt.is_none() && d.svlen == 0 {
            d.filters.retain(|&f| f != "Small");
        }
        if d.filters.is_empty() && d.family.is_some() && d.gq < 18.0 && d.qual < 30.0 {
            d.filters.push("LowQual");
        }
        if d.filters.is_empty() && d.family.is_some() && med_depth_mei >= 4.0 {
            let lo = d.start - 500;
            let hi = d.start + 500;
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
        // Sub-kilobase pair-only (IMPRECISE) deletions lack split/assembly confirmation and sit
        // near the insert-size tail; require strong homozygous-like depth confirmation (< 0.35).
        if d.filters.is_empty()
            && d.kind == Kind::Del
            && d.alt.is_none()
            && -d.svlen < 1_000
            && !d.depth_ratio.is_some_and(|r| r < 0.35)
        {
            d.filters.push("FlatDepth");
        }
        // Depth-invariant paralogous-repeat and copy-number guards on >= 1 kb pair-only
        // (IMPRECISE) deletions and high-AF somatic duplications.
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
    // Drop unknown-length <INS> calls that are already explained by a resolved PASS INS (or MEI)
    // or sit on top of a PASS INV/DUP breakend within 300 bp.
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
        let costs = mismatch_costs();
        filter_calls_with_normal(
            &mut dedup_calls,
            &normal_model_map,
            normal_bam,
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
        ev.median_depth(),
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
/// unmapped mate anchors paired with tight bilateral soft-clip piles. Recovers mobile-element,
/// NUMT, viral, and dispersed insertions whose clipped segments are too short, repetitive, or
/// one-sided for full de novo contig assembly, while rejecting reference repeat holes and
/// single-locus BWA mapping sinks (e.g. GRCh38 `chr2:32.9Mb`).
#[allow(clippy::too_many_arguments)]
fn disc_mate_ins_calls(
    tid: usize,
    chrom: &str,
    fasta: &Fasta,
    ev: &ContigEvidence,
    low_mq_depth: &[u32],
    anchors: &[InsAnchor],
    ins_clips: &mut [InsClipSite],
    existing: &[Call],
    cfg: &EarlyConfig,
) -> Vec<Call> {
    if anchors.is_empty() {
        return Vec::new();
    }
    let med = ev.median_depth();
    if med < 4.0 {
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

    let mean_depth = |arr: &[u32], from: i64, to: i64| -> f64 {
        let lo = (from.max(0) / BIN) as usize;
        let hi = ((to.max(from) / BIN) as usize + 1).min(arr.len());
        if hi <= lo {
            return 0.0;
        }
        let s: u64 = arr[lo..hi].iter().map(|&v| u64::from(v)).sum();
        s as f64 / ((hi - lo) as f64 * BIN as f64)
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
            // Require >= 50% interchromosomal or unmapped mates on each side so intrachromosomal
            // `|tlen| > 5 kb` DEL/DUP/INV clusters cannot masquerade as insertions, while keeping
            // real MEIs on Alu-rich chromosomes where a minority of mates hit same-contig copies.
            let f_iu = fc.iter().filter(|a| a.mate_tid != tid as i32).count();
            let r_iu = rc.iter().filter(|a| a.mate_tid != tid as i32).count();
            if f_iu * 2 < fc.len() || r_iu * 2 < rc.len() {
                continue;
            }
            // Reject single-locus mapping sinks (e.g. GRCh38 chr2:32.9Mb poly-A/T sink):
            // either both sides send >= 35% of mates to the exact same 2 kb bin, or one side
            // dumps >= 70% of mates into a single 2 kb bin on a different contig than the other.
            if let (Some((fb, ff)), Some((rb, rf))) = (modal_bin(fc), modal_bin(rc))
                && ((fb == rb && ff >= 0.35 && rf >= 0.35)
                    || (fb.0 != rb.0 && (ff >= 0.70 || rf >= 0.70)))
            {
                continue;
            }
            let brk = (fe + rs) / 2;
            let mq20_d = mean_depth(&ev.depth, brk - 100, brk + 100);
            let low_d = mean_depth(low_mq_depth, brk - 100, brk + 100);
            if mq20_d < 0.45 * med || mq20_d + low_d > 2.4 * med || low_d > 0.45 * mq20_d {
                continue;
            }

            let c_lo = brk - 80;
            let c_hi = brk + 80;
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
            // Foreign-island / decoy-exon geometry guard: when left-clip sits upstream of
            // right-clip (`pos_r - pos_l > 25`), real insertions anchor in the left and right
            // flanks outside `[pos_l, pos_r]`. Reads from a remote copy/exon map only inside
            // `[pos_l, pos_r]` and clip at both ends without extending past the opposite end.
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
            // Local-reference clip guard: reject piles whose clipped bases match adjacent local
            // reference (small tandem-repeat indels miscalled as unknown-length `<INS>`).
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
            // Verify normal mappable depth in the exact 100 bp bin at the breakpoint itself
            // (eliminates reference repeat holes and collapsed high-depth satellites).
            let bin_at = (at.max(0) / BIN) as usize;
            let at_mq20 = f64::from(ev.depth.get(bin_at).copied().unwrap_or(0)) / BIN as f64;
            let at_low = f64::from(low_mq_depth.get(bin_at).copied().unwrap_or(0)) / BIN as f64;
            if at_mq20 < 0.45 * med || at_mq20 + at_low > 2.4 * med || at_low > 0.45 * at_mq20 {
                continue;
            }
            // Skip if already explained by a PASS INS, nearby PASS DEL, or a <50 bp Small call.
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

/// Score every passing tumor call against reads from `--normal-bam` using the exact same
/// haplotype / junction / overhang / discordant-pair models, annotating `NAD` and filtering
/// germline or shared-artifact variants as `Germline`.
#[allow(clippy::too_many_arguments)]
fn filter_calls_with_normal(
    calls: &mut [Call],
    normal_models: &FxHashMap<CallModelKey, NormalModel>,
    normal_bam: &Path,
    chrom: &str,
    contig_len: i64,
    fasta: &Fasta,
    cfg: &EarlyConfig,
    costs: &[f64; 256],
) -> std::io::Result<()> {
    let mut reader = AlnReader::open(normal_bam, &cfg.reference)?;
    let header = reader.read_header()?;
    let dummy_stats = TileStats::default();
    let reach = (cfg.insert_median + 4.0 * cfg.insert_sigma) as i64;
    let mut nm_checked = 0usize;
    let mut nm_present = 0usize;

    struct NormSlice {
        reads: Vec<AsmRead>,
        disc_pairs: Vec<(i64, i64, i64, u64)>,
        rf_pairs: Vec<(i64, i64, u64)>,
        clip_frags: FxHashSet<u64>,
        disc_ins_fwd: FxHashSet<u64>,
        disc_ins_rev: FxHashSet<u64>,
    }

    let mut fetch_norm = |reader: &mut AlnReader,
                          lo: i64,
                          hi: i64|
     -> std::io::Result<NormSlice> {
        let q_lo = lo.max(0);
        let q_hi = hi.min(contig_len);
        if q_hi <= q_lo {
            return Ok(NormSlice {
                reads: Vec::new(),
                disc_pairs: Vec::new(),
                rf_pairs: Vec::new(),
                clip_frags: FxHashSet::default(),
                disc_ins_fwd: FxHashSet::default(),
                disc_ins_rev: FxHashSet::default(),
            });
        }
        let local_ref = fasta.fetch(chrom, q_lo, q_hi);
        let is_cram = reader.is_cram();
        let cram_ref_lo = (q_lo - 500).max(0);
        let cram_ref = if is_cram {
            fasta.fetch(chrom, cram_ref_lo, (q_hi + 500).min(contig_len))
        } else {
            Vec::new()
        };
        let region: noodles_core::Region = format!("{chrom}:{}-{}", q_lo + 1, q_hi)
            .parse()
            .map_err(|e| std::io::Error::other(format!("{e:?}")))?;
        let mut raw: Vec<RawRead> = Vec::new();
        let mut disc_pairs: Vec<(i64, i64, i64, u64)> = Vec::new();
        let mut rf_pairs: Vec<(i64, i64, u64)> = Vec::new();
        let mut clip_frags: FxHashSet<u64> = FxHashSet::default();
        let mut disc_ins_fwd: FxHashSet<u64> = FxHashSet::default();
        let mut disc_ins_rev: FxHashSet<u64> = FxHashSet::default();
        let mid_pos = (lo + hi) / 2;
        reader.query_each(&header, &region, |rec| {
            let flags = u16::from(rec.flags()?);
            if flags & (scan::SECONDARY | scan::SUPPLEMENTARY | scan::DUPLICATE | scan::QC_FAIL) != 0 {
                return Ok(());
            }
            let unmapped = flags & scan::UNMAPPED != 0;
            if unmapped && (flags & scan::MATE_UNMAPPED != 0) {
                return Ok(());
            }
            let Some(start) = rec.alignment_start().transpose()? else {
                return Ok(());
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
            let name: Vec<u8> = rec.name().map_or(Vec::new(), |n| AsRef::<[u8]>::as_ref(n).to_vec());
            let frag = scan::frag_id(&name);
            let mut ref_end = pos + seq.len() as i64;
            let mut has_sv_clip = unmapped;
            let mut max_clip = 0u32;
            let mut max_indel = 0u32;
            let mut clip_positions: Vec<i64> = Vec::new();
            let mut ops: Vec<(u8, u32)> = Vec::new();
            let rec_tlen = rec.template_length()?;
            if unmapped {
                if flags & scan::MATE_REVERSE == 0 {
                    seq = revcomp(&seq);
                    qual.reverse();
                }
            } else {
                let mut r = pos;
                ops = aln::cigar_ops(rec)?;
                for &(op, len) in &ops {
                    match op {
                        b'M' | b'=' | b'X' => r += i64::from(len),
                        b'D' | b'N' => {
                            if op == b'D' {
                                max_indel = max_indel.max(len);
                            }
                            r += i64::from(len);
                        }
                        b'I' => max_indel = max_indel.max(len),
                        b'S' => {
                            max_clip = max_clip.max(len);
                            if len >= 12 {
                                clip_positions.push(r);
                            }
                        }
                        _ => {}
                    }
                }
                ref_end = r;
                if max_clip >= 12 || max_indel >= 30 {
                    has_sv_clip = true;
                }
                let tlen = i64::from(rec_tlen);
                let mate_tid_opt = rec.mate_reference_sequence_id(&header).transpose()?;
                let same_chr = mate_tid_opt == rec.reference_sequence_id(&header).transpose()?;
                if mapq >= 20 && flags & scan::PAIRED != 0 {
                    let mate_unmapped = flags & scan::MATE_UNMAPPED != 0;
                    if mate_unmapped || !same_chr || tlen.abs() > 5_000 {
                        let right_facing = flags & scan::REVERSE == 0;
                        let anchor_p = if right_facing { ref_end } else { pos };
                        if (anchor_p - mid_pos).abs() <= 400 {
                            clip_frags.insert(frag);
                        }
                        if right_facing && anchor_p >= mid_pos - 450 && anchor_p <= mid_pos + 50 {
                            disc_ins_fwd.insert(frag);
                        } else if !right_facing && anchor_p >= mid_pos - 50 && anchor_p <= mid_pos + 450 {
                            disc_ins_rev.insert(frag);
                        }
                    }
                }
                if mapq >= 20
                    && flags & scan::PAIRED != 0
                    && flags & scan::MATE_UNMAPPED == 0
                    && same_chr
                {
                    let mpos = rec.mate_alignment_start().transpose()?.map_or(0, |s| usize::from(s) as i64 - 1);
                    if flags & scan::REVERSE == 0
                        && flags & scan::MATE_REVERSE != 0
                        && tlen > (cfg.insert_median + 3.5 * cfg.insert_sigma) as i64
                        && tlen <= MAX_INTRA_SPAN
                    {
                        disc_pairs.push((ref_end, mpos, tlen, frag));
                    } else if flags & scan::REVERSE != 0
                        && flags & scan::MATE_REVERSE == 0
                        && mpos > pos + rearr::MIN_RF_SEP
                        && mpos - pos <= MAX_INTRA_SPAN
                    {
                        rf_pairs.push((pos, mpos, frag));
                    }
                }
            }
            for cp in clip_positions {
                if (cp - mid_pos).abs() <= 40 {
                    clip_frags.insert(frag);
                }
            }
            let nm_val = if !unmapped {
                match aln::edit_distance(rec)? {
                    Some(n) => Some(n),
                    None if is_cram => Some(aln::compute_nm(pos, &ops, &seq, &cram_ref, cram_ref_lo)),
                    None => None,
                }
            } else {
                None
            };
            if !unmapped && !is_cram && nm_checked < 200 {
                nm_checked += 1;
                if nm_val.is_some() {
                    nm_present += 1;
                }
            }
            let bwa_clean_nm: u8 = if !unmapped && mapq >= 20 && max_clip < 8 && max_indel < 12 {
                nm_val.map_or(255, |nm| nm.clamp(0, 254) as u8)
            } else {
                255
            };
            raw.push(RawRead {
                frag,
                name,
                seq,
                qual,
                pos,
                ref_end,
                mapq,
                flags,
                has_signal: has_sv_clip,
                has_left_clip: false,
                has_right_clip: false,
                has_indel: max_indel >= 5,
                unmapped,
                bwa_clean_nm,
                has_sv_clip,
                tlen: rec_tlen,
            });
            Ok(())
        })?;
        if !is_cram && nm_checked >= 20 && nm_present == 0 {
            return Err(std::io::Error::other(format!(
                "normal alignment file {} has no NM tags on mapped reads (checked {nm_checked} reads); svx requires NM tags (e.g. from bwa mem, minimap2, or `samtools calmd`)",
                normal_bam.display()
            )));
        }
        let (_, raw_verify, _) = prepare_tile_reads(&raw, &local_ref, cfg.mismap, &dummy_stats);
        Ok(NormSlice {
            reads: raw_verify,
            disc_pairs,
            rf_pairs,
            clip_frags,
            disc_ins_fwd,
            disc_ins_rev,
        })
    };

    for c in calls.iter_mut() {
        if !c.filters.is_empty() {
            continue;
        }
        let mut norm_alt: FxHashSet<u64> = FxHashSet::default();
        let mut norm_ref: FxHashSet<u64> = FxHashSet::default();
        let mut norm_ref_override: Option<u32> = None;

        if matches!(c.kind, Kind::Inv | Kind::Dup) && !c.assembled {
            let (nr, na) = rearr::score_rearr_in_normal(
                &mut reader,
                &header,
                chrom,
                contig_len,
                c.start,
                chrom,
                contig_len,
                c.end,
                c.kind,
                None,
                reach,
            )?;
            c.normal_ad = Some((nr, na));
            let naf = f64::from(na) / f64::from((na + nr).max(1));
            let ta = c.frags.len() as f64;
            let taf = ta / (ta + f64::from(c.ref_reads)).max(1.0);
            if na >= 4 || (na >= 2 && naf >= 0.02) || (na >= 1 && (naf >= 0.05 || naf >= 0.25 * taf)) {
                c.filters.push("Germline");
            } else if nr < 3 {
                c.filters.push("LowNormalDepth");
            }
            continue;
        }
        if c.family.is_some() {
            // Direct MEI call (its ALT is a library consensus, not a sample-assembled contig):
            // check normal SV-clip pileups within +/- 40 bp of c.start.
            let ns = fetch_norm(&mut reader, c.start - 250, c.start + 250)?;
            norm_alt.extend(ns.clip_frags);
            for r in &ns.reads {
                if !norm_alt.contains(&r.frag)
                    && r.bwa_clean_nm <= 3
                    && r.pos <= c.start - 15
                    && r.ref_end >= c.start + 15
                {
                    norm_ref.insert(r.frag);
                }
            }
        } else if let Some(model) = normal_models.get(&(c.kind, c.start, c.end, c.svlen)) {
            match model {
                NormalModel::LocalHap {
                    win_lo,
                    win_hi,
                    alt_hap,
                    bg_haps,
                    hs,
                    he,
                    rs,
                    re,
                } => {
                    let idx_alt = place_seed_index(alt_hap);
                    let bg_idxs: Vec<_> = bg_haps.iter().map(|h| place_seed_index(h)).collect();
                    let fetch_lo = if c.kind == Kind::Del && -c.svlen >= 400 {
                        (c.start - reach).min(*win_lo - 100)
                    } else {
                        *win_lo - 100
                    };
                    let ns = fetch_norm(&mut reader, fetch_lo, *win_hi + 100)?;
                    let mut ref_l: FxHashSet<u64> = FxHashSet::default();
                    let mut ref_r: FxHashSet<u64> = FxHashSet::default();
                    for r in &ns.reads {
                        let rlen = r.seq.len() as i64;
                        let (ma, da, ca) = ungapped_place(&r.seq, &r.qual, alt_hap, &idx_alt, costs);
                        let mut best_bg_m = u32::MAX;
                        let mut best_bg_c = f64::INFINITY;
                        let mut best_bg_d = i64::MIN;
                        let mut ref0_d = i64::MIN;
                        for (bi, (bh, bidx)) in bg_haps.iter().zip(&bg_idxs).enumerate() {
                            let (mb, db, cb) = ungapped_place(&r.seq, &r.qual, bh, bidx, costs);
                            if bi == 0 {
                                ref0_d = db;
                            }
                            if cb < best_bg_c {
                                best_bg_m = mb;
                                best_bg_c = cb;
                                best_bg_d = db;
                            }
                        }
                        let over_pt = |d: i64, at: usize| {
                            d != i64::MIN
                                && d <= at as i64 - JUNCTION_ANCHOR
                                && d + rlen >= at as i64 + JUNCTION_ANCHOR
                        };
                        if ma <= 4
                            && ca + 2.0 < best_bg_c
                            && (over_pt(da, *hs) || over_pt(da, *he))
                        {
                            norm_alt.insert(r.frag);
                        } else if best_bg_m < MAX_MISMATCHES && best_bg_c + 2.0 < ca {
                            let on_l = over_pt(best_bg_d, *rs) || over_pt(ref0_d, *rs);
                            let on_r = over_pt(best_bg_d, *re) || over_pt(ref0_d, *re);
                            if on_l || on_r {
                                norm_ref.insert(r.frag);
                                if on_l {
                                    ref_l.insert(r.frag);
                                }
                                if on_r {
                                    ref_r.insert(r.frag);
                                }
                            }
                        }
                    }
                    if c.kind == Kind::Del && -c.svlen >= 400 {
                        let del_len = c.end - c.start;
                        for (left_end, right_start, tlen, frag) in ns.disc_pairs {
                            if left_end <= c.start + 30
                                && right_start >= c.end - 30
                                && right_start <= c.end + reach
                                && ((tlen - del_len) as f64 - cfg.insert_median).abs()
                                    <= 4.0 * cfg.insert_sigma
                            {
                                norm_alt.insert(frag);
                            }
                        }
                    }
                    if c.kind == Kind::Del && re.saturating_sub(*rs) >= 120 {
                        norm_ref_override = Some(((ref_l.len() + ref_r.len() + 1) / 2) as u32);
                    }
                }
                NormalModel::Junction {
                    alt_hap,
                    lref,
                    rref,
                    j_from,
                    j_to,
                    brk_l,
                    brk_r,
                    is_del,
                } => {
                    let flank = 250i64;
                    let idx_a = place_seed_index(alt_hap);
                    let idx_l = place_seed_index(lref);
                    let idx_r = place_seed_index(rref);
                    let fetch_l_lo = if *is_del { *brk_l - reach } else { *brk_l - 400 };
                    let ns_l = fetch_norm(&mut reader, fetch_l_lo, *brk_l + 400)?;
                    let ns_r = if (*brk_r - *brk_l).abs() >= 120 {
                        Some(fetch_norm(&mut reader, *brk_r - 400, *brk_r + 400)?)
                    } else {
                        None
                    };
                    let mut ref_l: FxHashSet<u64> = FxHashSet::default();
                    let mut ref_r: FxHashSet<u64> = FxHashSet::default();
                    let empty_reads: &[AsmRead] = &[];
                    let r_reads = ns_r.as_ref().map_or(empty_reads, |s| s.reads.as_slice());
                    for r in ns_l.reads.iter().chain(r_reads) {
                        let rlen = r.seq.len() as i64;
                        let (ma, da, ca) = ungapped_place(&r.seq, &r.qual, alt_hap, &idx_a, costs);
                        let (_, dl, cl) = ungapped_place(&r.seq, &r.qual, lref, &idx_l, costs);
                        let (_, dr, cr) = ungapped_place(&r.seq, &r.qual, rref, &idx_r, costs);
                        let cref = cl.min(cr);
                        if ma <= 3
                            && ca + 2.0 < cref
                            && da != i64::MIN
                            && da <= *j_from as i64 - JUNCTION_ANCHOR
                            && da + rlen >= *j_to as i64 + JUNCTION_ANCHOR
                        {
                            norm_alt.insert(r.frag);
                        } else if cref + 2.0 < ca {
                            let sp_l = dl != i64::MIN
                                && dl <= flank - JUNCTION_ANCHOR
                                && dl + rlen >= flank + JUNCTION_ANCHOR;
                            let sp_r = dr != i64::MIN
                                && dr <= flank - JUNCTION_ANCHOR
                                && dr + rlen >= flank + JUNCTION_ANCHOR;
                            if sp_l || sp_r {
                                norm_ref.insert(r.frag);
                                if sp_l {
                                    ref_l.insert(r.frag);
                                }
                                if sp_r {
                                    ref_r.insert(r.frag);
                                }
                            }
                        }
                    }
                    if *is_del {
                        let del_len = *brk_r - *brk_l;
                        for (left_end, right_start, tlen, frag) in ns_l.disc_pairs {
                            if left_end <= *brk_l + 30
                                && right_start >= *brk_r - 30
                                && right_start <= *brk_r + reach
                                && ((tlen - del_len) as f64 - cfg.insert_median).abs()
                                    <= 4.0 * cfg.insert_sigma
                            {
                                norm_alt.insert(frag);
                            }
                        }
                    } else if *brk_r - *brk_l >= 500 {
                        for (p1, mpos, frag) in ns_l.rf_pairs {
                            if p1 >= *brk_l - 30
                                && p1 <= *brk_l + reach
                                && mpos <= *brk_r + 30
                                && mpos >= *brk_r - reach
                            {
                                norm_alt.insert(frag);
                            }
                        }
                    }
                    if (*brk_r - *brk_l).abs() >= 120 {
                        norm_ref_override = Some(((ref_l.len() + ref_r.len() + 1) / 2) as u32);
                    }
                }
                NormalModel::OhPair { ohp, bg_haps } => {
                    let flank = 250i64;
                    let lo = (ohp.r_brk.min(ohp.l_brk) - flank).max(0);
                    let hi = (ohp.r_brk.max(ohp.l_brk) + flank).min(contig_len);
                    let r_flank = &ohp.r_flank;
                    let l_flank = &ohp.l_flank;
                    let ref_after = fasta.fetch(chrom, ohp.r_brk, ohp.r_brk + ohp.r_seq.len() as i64 + 60);
                    let ref_before = fasta.fetch(chrom, (ohp.l_brk - ohp.l_seq.len() as i64 - 60).max(0), ohp.l_brk);
                    let mut left_junc = Vec::with_capacity(r_flank.len() + ohp.r_seq.len());
                    left_junc.extend_from_slice(r_flank);
                    left_junc.extend_from_slice(&ohp.r_seq);
                    let mut left_ref = Vec::with_capacity(r_flank.len() + ref_after.len());
                    left_ref.extend_from_slice(r_flank);
                    left_ref.extend_from_slice(&ref_after);
                    let mut right_junc = Vec::with_capacity(ohp.l_seq.len() + l_flank.len());
                    right_junc.extend_from_slice(&ohp.l_seq);
                    right_junc.extend_from_slice(l_flank);
                    let mut right_ref = Vec::with_capacity(ref_before.len() + l_flank.len());
                    right_ref.extend_from_slice(&ref_before);
                    right_ref.extend_from_slice(l_flank);
                    let idx_l = place_seed_index(&left_junc);
                    let idx_r = place_seed_index(&right_junc);
                    let idx_lr = place_seed_index(&left_ref);
                    let idx_rr = place_seed_index(&right_ref);
                    let bg_idxs: Vec<_> = bg_haps.iter().map(|h| place_seed_index(h)).collect();
                    let lj = r_flank.len() as i64;
                    let rj = ohp.l_seq.len() as i64;
                    let r_shift = ref_before.len() as i64 - rj;
                    let ns = fetch_norm(&mut reader, lo - 200, hi + 200)?;
                    for r in &ns.reads {
                        let rlen = r.seq.len() as i64;
                        let mut bg_m = u32::MAX;
                        let mut bg_c = f64::INFINITY;
                        for (bh, bidx) in bg_haps.iter().zip(&bg_idxs) {
                            let (mb, _, cb) = ungapped_place(&r.seq, &r.qual, bh, bidx, costs);
                            if cb < bg_c {
                                bg_m = mb;
                                bg_c = cb;
                            }
                        }
                        let lhit = ungapped_place_junc(&r.seq, &r.qual, &left_junc, &idx_l, &left_ref, lj, 0, true, costs);
                        let rhit = ungapped_place_junc(&r.seq, &r.qual, &right_junc, &idx_r, &right_ref, rj, r_shift, false, costs);
                        let lok = r.bwa_clean_nm == 255
                            && lhit.is_some_and(|(el, _, cl, el_ref, cl_ref)| {
                                el + 3 <= el_ref && cl + 4.0 < cl_ref && !(bg_m <= 3 && bg_c <= cl + 2.0)
                            });
                        let rok = r.bwa_clean_nm == 255
                            && rhit.is_some_and(|(er, _, cr, er_ref, cr_ref)| {
                                er + 3 <= er_ref && cr + 4.0 < cr_ref && !(bg_m <= 3 && bg_c <= cr + 2.0)
                            });
                        if lok || rok {
                            norm_alt.insert(r.frag);
                        } else {
                            let (ml, dl, _) = ungapped_place(&r.seq, &r.qual, &left_ref, &idx_lr, costs);
                            let (mr, dr, _) = ungapped_place(&r.seq, &r.qual, &right_ref, &idx_rr, costs);
                            if (ml <= 3 && dl != i64::MIN && dl <= lj - 10 && dl + rlen >= lj + 10)
                                || (mr <= 3
                                    && dr != i64::MIN
                                    && dr <= ref_before.len() as i64 - 10
                                    && dr + rlen >= ref_before.len() as i64 + 10)
                            {
                                norm_ref.insert(r.frag);
                            }
                        }
                    }
                    // Also detect germline insertions in normal via bilateral inward-facing
                    // discordant/unmapped mate anchors when thin normal depth misses junction clips.
                    if ns.disc_ins_fwd.len() >= 2 && ns.disc_ins_rev.len() >= 2 {
                        let n_bilat = ns.disc_ins_fwd.len().min(ns.disc_ins_rev.len());
                        for f in ns.disc_ins_fwd.iter().copied().take(n_bilat) {
                            norm_alt.insert(f);
                        }
                    }
                }
            }
        } else if c.kind == Kind::Ins {
            // Direct MEI or discordant-mate <INS> call: check normal clip pileups and
            // discordant-mate anchors around c.start.
            let ns = fetch_norm(&mut reader, c.start - 450, c.start + 450)?;
            norm_alt.extend(ns.clip_frags);
            for r in &ns.reads {
                if !norm_alt.contains(&r.frag)
                    && r.bwa_clean_nm <= 3
                    && r.pos <= c.start - 15
                    && r.ref_end >= c.start + 15
                {
                    norm_ref.insert(r.frag);
                }
            }
        } else {
            // Imprecise pair-only DEL: check normal discordant pairs spanning [start, end)
            // with generous slack for imprecise breakpoint estimation.
            let ns = fetch_norm(&mut reader, c.start - reach - 500, c.start + 500)?;
            for (left_end, right_start, tlen, frag) in ns.disc_pairs {
                if left_end <= c.start + 300
                    && right_start >= c.end - 300
                    && right_start <= c.end + reach + 500
                    && tlen > (cfg.insert_median + 3.5 * cfg.insert_sigma) as i64
                {
                    norm_alt.insert(frag);
                }
            }
            for r in &ns.reads {
                if !norm_alt.contains(&r.frag)
                    && r.bwa_clean_nm <= 3
                    && r.pos <= c.start - 15
                    && r.ref_end >= c.start + 15
                {
                    norm_ref.insert(r.frag);
                }
            }
        }

        let na = norm_alt.len() as u32;
        let nr = norm_ref_override.unwrap_or(norm_ref.len() as u32);
        c.normal_ad = Some((nr, na));
        let naf = f64::from(na) / f64::from((na + nr).max(1));
        let ta = c.frags.len() as f64;
        let taf = ta / (ta + f64::from(c.ref_reads)).max(1.0);
        if na >= 4 || (na >= 2 && naf >= 0.02) || (na >= 1 && (naf >= 0.05 || naf >= 0.25 * taf)) {
            c.filters.push("Germline");
        } else if nr < 3 {
            c.filters.push("LowNormalDepth");
        }
    }
    Ok(())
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

        // Non-overlapping pair whose fwd ends in copy 1 and rev starts in copy 2 of a 2-copy 96bp repeat:
        // must NOT be fused into a fake -96bp deletion!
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
        // 20-bp repeat unit with 18 reference copies and 30 alt copies (+240 bp INS) produces
        // > 200 intervening repeat anchors between the unique flanks; chaining must still join them.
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
