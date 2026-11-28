//! Tile read pairing/merging, k-mer error correction, generic 2-bit multi-k de Bruijn graph
//! assembly, and read-threaded contig extraction.

use std::hash::Hash;
use std::sync::atomic::{AtomicU64, Ordering};

use rustc_hash::{FxHashMap, FxHashSet};

use crate::contig::{is_exact_substring, is_ref_with_snps};
use crate::scan;
use crate::seq::{self, QUAL_CAP};

pub const DEFAULT_QUAL: u8 = 30;
const MIN_PAIR_OVL: usize = 12;
const EC_K: usize = 25;
const MULTI_KS: &[usize] = &[31, 61, 95, 135];

#[derive(Clone)]
pub struct RawRead {
    pub frag: u64,
    pub name: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub pos: i64,
    pub ref_end: i64,
    pub mapq: u8,
    pub flags: u16,
    pub has_signal: bool,
    pub has_left_clip: bool,
    pub has_right_clip: bool,
    pub has_indel: bool,
    pub unmapped: bool,
    /// If mapped cleanly (MAPQ>=20, no clip>=8, no indel>=12), the BWA edit count (NM), else 255.
    pub bwa_clean_nm: u8,
    pub has_sv_clip: bool,
    pub tlen: i32,
}

impl RawRead {
    pub fn to_asm(&self, eff_mapq: u8, mismap_floor: f64) -> AsmRead {
        AsmRead {
            frag: self.frag,
            seq: self.seq.clone(),
            qual: self.qual.clone(),
            pos: self.pos,
            ref_end: self.ref_end,
            mismap: read_mismap(eff_mapq, mismap_floor),
            bwa_clean_nm: self.bwa_clean_nm,
            has_sv_clip: self.has_sv_clip,
            tlen: self.tlen,
        }
    }
}

#[derive(Clone)]
pub struct AsmRead {
    pub frag: u64,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub pos: i64,
    pub ref_end: i64,
    pub mismap: f64,
    pub bwa_clean_nm: u8,
    pub has_sv_clip: bool,
    pub tlen: i32,
}

#[derive(Default)]
pub struct TileStats {
    pub tiles_total: AtomicU64,
    pub tiles_active: AtomicU64,
    pub tiles_fast_ref: AtomicU64,
    pub pairs_seen: AtomicU64,
    pub pairs_merged: AtomicU64,
    pub bases_corrected: AtomicU64,
    pub contigs_nonref: AtomicU64,
    pub raw_candidates: AtomicU64,
    pub split_del_candidates: AtomicU64,
    pub split_dup_candidates: AtomicU64,
    pub join_candidates: AtomicU64,
}

pub fn read_mismap(mapq: u8, floor: f64) -> f64 {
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
pub fn merge_pair(fwd: &RawRead, rev: &RawRead, local_ref: &[u8]) -> Option<(Vec<u8>, Vec<u8>)> {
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

fn paired_mapq(r1: &RawRead, r2: &RawRead) -> u8 {
    match (r1.unmapped, r2.unmapped) {
        (false, false) => r1.mapq.max(r2.mapq),
        (false, true) => r1.mapq,
        (true, false) => r2.mapq,
        (true, true) => 0,
    }
}

fn eff_pair_mapq(r: &RawRead, pair_mapq: u8) -> u8 {
    if r.unmapped || r.mapq < 10 {
        pair_mapq.min(20)
    } else {
        r.mapq
    }
}

/// Pair reads locally to recover mate MAPQ without merging overlaps (used for normal-BAM scoring).
pub fn build_verify_reads(raw: &[RawRead], mismap_floor: f64) -> Vec<AsmRead> {
    let mut by_frag: FxHashMap<u64, Vec<usize>> = FxHashMap::default();
    for (idx, r) in raw.iter().enumerate() {
        by_frag.entry(r.frag).or_default().push(idx);
    }
    let mut raw_verify: Vec<AsmRead> = Vec::with_capacity(raw.len());
    for (_, idxs) in by_frag {
        if idxs.len() == 2 {
            let (r1, r2) = (&raw[idxs[0]], &raw[idxs[1]]);
            if r1.name == r2.name && (r1.flags & 0xC0) != (r2.flags & 0xC0) {
                let pair_mapq = paired_mapq(r1, r2);
                if pair_mapq >= 10 {
                    for r in [r1, r2] {
                        raw_verify.push(r.to_asm(eff_pair_mapq(r, pair_mapq), mismap_floor));
                    }
                }
                continue;
            }
        }
        for idx in idxs {
            let r = &raw[idx];
            if !r.unmapped && r.mapq >= 10 {
                raw_verify.push(r.to_asm(r.mapq, mismap_floor));
            }
        }
    }
    raw_verify.sort_unstable_by_key(|r| r.frag);
    raw_verify
}

/// Pair reads within a tile, recover mate MAPQ locally without MQ tags, and merge
/// unambiguous overlapping pairs into super-reads. Also returns the unmerged anchored read
/// list (`raw_verify`) so verification counts genuine sequenced reads without synthetic
/// pair-merge artifacts.
pub fn prepare_tile_reads(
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
            let (r1, r2) = (&raw[idxs[0]], &raw[idxs[1]]);
            if r1.name == r2.name && (r1.flags & 0xC0) != (r2.flags & 0xC0) {
                let pair_mapq = paired_mapq(r1, r2);
                if pair_mapq < 10 {
                    continue;
                }
                for r in [r1, r2] {
                    raw_verify.push(r.to_asm(eff_pair_mapq(r, pair_mapq), mismap_floor));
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
                    (false, true) => Some(if r1.flags & scan::REVERSE == 0 { (r1, r2) } else { (r2, r1) }),
                    (true, false) => Some(if r2.flags & scan::REVERSE == 0 { (r2, r1) } else { (r1, r2) }),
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
                    out.push(r.to_asm(eff_pair_mapq(r, pair_mapq), mismap_floor));
                }
                continue;
            }
        }
        for idx in idxs {
            let r = &raw[idx];
            if r.unmapped || r.mapq < 10 {
                continue;
            }
            let ar = r.to_asm(r.mapq, mismap_floor);
            raw_verify.push(ar.clone());
            out.push(ar);
        }
    }
    out.sort_unstable_by_key(|r| r.frag);
    raw_verify.sort_unstable_by_key(|r| r.frag);
    (out, raw_verify, has_activity)
}

fn encode_kmer25(s: &[u8]) -> Option<u64> {
    let mut v = 0u64;
    for &b in s {
        v = (v << 2) | seq::base_to_2bit(b)?;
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
            if let Some(bits) = seq::base_to_2bit(b) {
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
    let try_fix_base = |seq: &mut [u8],
                        is_solid: &mut [bool],
                        err_pos: usize,
                        k1_start: usize,
                        k2_start: Option<usize>,
                        refresh_lo: usize,
                        refresh_hi: usize|
     -> bool {
        let orig = seq[err_pos];
        let mut best_b = None;
        let mut best_c = 0u32;
        let mut n_good = 0u32;
        for &cand in b"ACGT" {
            if cand == orig {
                continue;
            }
            seq[err_pos] = cand;
            if let Some(k1) = encode_kmer25(&seq[k1_start..k1_start + EC_K]) {
                let c1 = counts.get(&k1).map_or(0, |&(c, _)| c);
                if c1 >= min_solid {
                    let ok2 = match k2_start {
                        Some(k2s) => encode_kmer25(&seq[k2s..k2s + EC_K]).is_some_and(solid),
                        None => c1 > min_solid,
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
            for (j, slot) in is_solid
                .iter_mut()
                .enumerate()
                .take(refresh_hi + 1)
                .skip(refresh_lo)
            {
                *slot = encode_kmer25(&seq[j..j + EC_K]).is_some_and(solid);
            }
            true
        } else {
            seq[err_pos] = orig;
            false
        }
    };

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
            if let Some(bits) = seq::base_to_2bit(b) {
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
                if err_pos < n
                    && try_fix_base(
                        &mut seq,
                        &mut is_solid,
                        err_pos,
                        i + 1,
                        (i + 2 < n_kmers).then_some(i + 2),
                        i + 1,
                        err_pos.min(n_kmers - 1),
                    )
                {
                    fixes += 1;
                    total_fixes += 1;
                }
            }
            i += 1;
        }
        let mut i = n_kmers - 1;
        while i > 0 && fixes < 3 {
            if is_solid[i] && !is_solid[i - 1] {
                let err_pos = i - 1;
                if try_fix_base(
                    &mut seq,
                    &mut is_solid,
                    err_pos,
                    err_pos,
                    (err_pos > 0).then(|| err_pos - 1),
                    err_pos.saturating_sub(EC_K - 1),
                    err_pos.min(n_kmers - 1),
                ) {
                    fixes += 1;
                    total_fixes += 1;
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

/// Fixed-width 2-bit k-mer key stored in `N` little-endian `u64` words (up to `32 * N` bases).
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

trait KmerKey: Copy + Eq + Ord + Hash {
    type Cfg: Copy;
    fn cfg(k: usize) -> Self::Cfg;
    fn zero() -> Self;
    fn push_right(self, base: u64, cfg: Self::Cfg) -> Self;
    fn push_left(self, base: u64, cfg: Self::Cfg) -> Self;
    fn decode(self, k: usize) -> Vec<u8>;
}

impl KmerKey for u64 {
    type Cfg = (u64, u32);
    #[inline]
    fn cfg(k: usize) -> Self::Cfg {
        let mask = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
        (mask, (2 * (k - 1)) as u32)
    }
    #[inline]
    fn zero() -> Self {
        0
    }
    #[inline]
    fn push_right(self, base: u64, (mask, _): Self::Cfg) -> Self {
        ((self << 2) | base) & mask
    }
    #[inline]
    fn push_left(self, base: u64, (_, top_shift): Self::Cfg) -> Self {
        (self >> 2) | (base << top_shift)
    }
    fn decode(self, k: usize) -> Vec<u8> {
        let mut seq = vec![0u8; k];
        for i in 0..k {
            seq[k - 1 - i] = b"ACGT"[((self >> (2 * i)) & 3) as usize];
        }
        seq
    }
}

impl KmerKey for u128 {
    type Cfg = (u128, u32);
    #[inline]
    fn cfg(k: usize) -> Self::Cfg {
        let mask = if k == 64 { u128::MAX } else { (1u128 << (2 * k)) - 1 };
        (mask, (2 * (k - 1)) as u32)
    }
    #[inline]
    fn zero() -> Self {
        0
    }
    #[inline]
    fn push_right(self, base: u64, (mask, _): Self::Cfg) -> Self {
        ((self << 2) | u128::from(base)) & mask
    }
    #[inline]
    fn push_left(self, base: u64, (_, top_shift): Self::Cfg) -> Self {
        (self >> 2) | (u128::from(base) << top_shift)
    }
    fn decode(self, k: usize) -> Vec<u8> {
        let mut seq = vec![0u8; k];
        for i in 0..k {
            seq[k - 1 - i] = b"ACGT"[((self >> (2 * i)) & 3) as usize];
        }
        seq
    }
}

impl<const N: usize> KmerKey for KmerBits<N> {
    type Cfg = (u64, u32);
    #[inline]
    fn cfg(k: usize) -> Self::Cfg {
        debug_assert!(k <= 32 * N && k > 32 * (N - 1));
        let top_bits = 2 * k - 64 * (N - 1);
        let top_mask = if top_bits == 64 { u64::MAX } else { (1u64 << top_bits) - 1 };
        (top_mask, (top_bits - 2) as u32)
    }
    #[inline]
    fn zero() -> Self {
        Self([0u64; N])
    }
    #[inline]
    fn push_right(mut self, base: u64, (top_mask, _): Self::Cfg) -> Self {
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
    fn push_left(mut self, base: u64, (_, top_shift): Self::Cfg) -> Self {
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
        for (i, slot) in out.iter_mut().enumerate() {
            let bit = 2 * (k - 1 - i);
            *slot = b"ACGT"[((self.0[bit / 64] >> (bit % 64)) & 3) as usize];
        }
        out
    }
}

/// Generic rolling 2-bit de Bruijn unitig graph builder (monomorphized for `u64`, `u128`, and
/// `KmerBits<N>`).
fn build_unitig_graph_kmer<K: KmerKey>(
    seqs: &[Vec<u8>],
    frags: &[u64],
    prev_unitigs: &[Vec<u8>],
    k: usize,
    min_count: u32,
) -> Vec<Unitig> {
    let cfg = K::cfg(k);
    let mut kmers: FxHashMap<K, (u32, u64)> =
        FxHashMap::with_capacity_and_hasher(seqs.len() * 10, Default::default());
    for (seq, &frag) in seqs.iter().zip(frags) {
        if seq.len() < k {
            continue;
        }
        let mut val = K::zero();
        let mut good = 0usize;
        for &b in seq {
            if let Some(bits) = seq::base_to_2bit(b) {
                val = val.push_right(bits, cfg);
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
                val = K::zero();
            }
        }
    }
    for u in prev_unitigs {
        if u.len() < k {
            continue;
        }
        let mut val = K::zero();
        let mut good = 0usize;
        for &b in u {
            if let Some(bits) = seq::base_to_2bit(b) {
                val = val.push_right(bits, cfg);
                good += 1;
                if good >= k {
                    let e = kmers.entry(val).or_insert((0, u64::MAX - 1));
                    if e.0 < min_count {
                        e.0 = min_count;
                    }
                }
            } else {
                good = 0;
                val = K::zero();
            }
        }
    }
    let solid: FxHashMap<K, u32> = kmers
        .into_iter()
        .filter_map(|(w, (c, _))| (c >= min_count).then_some((w, c)))
        .collect();
    if solid.is_empty() {
        return Vec::new();
    }
    let mut degs: FxHashMap<K, (u8, u8)> =
        FxHashMap::with_capacity_and_hasher(solid.len(), Default::default());
    for &w in solid.keys() {
        let mut id = 0u8;
        let mut od = 0u8;
        for b in 0u64..4 {
            if solid.contains_key(&w.push_left(b, cfg)) {
                id += 1;
            }
            if solid.contains_key(&w.push_right(b, cfg)) {
                od += 1;
            }
        }
        degs.insert(w, (id, od));
    }

    let mut visited: FxHashSet<K> =
        FxHashSet::with_capacity_and_hasher(solid.len(), Default::default());
    let mut unitigs: Vec<Unitig> = Vec::new();

    let walk_from = |start: K, visited: &mut FxHashSet<K>| -> Unitig {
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
                let cand = cur.push_right(b, cfg);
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

    let mut starts: Vec<K> = Vec::new();
    for (&w, &(id, _)) in &degs {
        if id != 1 {
            starts.push(w);
        } else {
            for b in 0u64..4 {
                if let Some(&(_, pod)) = degs.get(&w.push_left(b, cfg)) {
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
            unitigs.push(walk_from(s, &mut visited));
        }
    }
    let mut remaining: Vec<K> = solid.keys().copied().filter(|w| !visited.contains(w)).collect();
    remaining.sort_unstable();
    for s in remaining {
        if !visited.contains(&s) {
            unitigs.push(walk_from(s, &mut visited));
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
        build_unitig_graph_kmer::<u64>(seqs, frags, prev_unitigs, k, min_count)
    } else if k <= 64 {
        build_unitig_graph_kmer::<u128>(seqs, frags, prev_unitigs, k, min_count)
    } else if k <= 96 {
        build_unitig_graph_kmer::<KmerBits<3>>(seqs, frags, prev_unitigs, k, min_count)
    } else {
        build_unitig_graph_kmer::<KmerBits<5>>(seqs, frags, prev_unitigs, k, min_count)
    };
    link_and_trim(&mut unitigs, k, somatic);
    unitigs
}

fn link_unitigs(unitigs: &mut [Unitig], k: usize) {
    let ovl = k - 1;
    let mut by_prefix: FxHashMap<&[u8], Vec<usize>> = FxHashMap::default();
    for (i, u) in unitigs.iter().enumerate() {
        if !u.dead && u.seq.len() >= ovl {
            by_prefix.entry(&u.seq[..ovl]).or_default().push(i);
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
    for u in unitigs.iter_mut() {
        u.in_edges.clear();
        u.out_edges.clear();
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
    struct Tarjan<'a> {
        unitigs: &'a [Unitig],
        index: Vec<usize>,
        lowlink: Vec<usize>,
        on_stack: Vec<bool>,
        stack: Vec<usize>,
        cur_index: usize,
        is_hub: Vec<bool>,
    }
    impl Tarjan<'_> {
        fn strongconnect(&mut self, v: usize) {
            self.index[v] = self.cur_index;
            self.lowlink[v] = self.cur_index;
            self.cur_index += 1;
            self.stack.push(v);
            self.on_stack[v] = true;
            for &w in &self.unitigs[v].out_edges {
                if self.index[w] == usize::MAX {
                    self.strongconnect(w);
                    self.lowlink[v] = self.lowlink[v].min(self.lowlink[w]);
                } else if self.on_stack[w] {
                    self.lowlink[v] = self.lowlink[v].min(self.index[w]);
                }
            }
            if self.lowlink[v] == self.index[v] {
                let mut scc = Vec::new();
                loop {
                    let w = self.stack.pop().unwrap();
                    self.on_stack[w] = false;
                    scc.push(w);
                    if w == v {
                        break;
                    }
                }
                if scc.len() > 1 {
                    for w in scc {
                        self.is_hub[w] = true;
                    }
                }
            }
        }
    }

    let mut t = Tarjan {
        unitigs,
        index: vec![usize::MAX; n],
        lowlink: vec![0usize; n],
        on_stack: vec![false; n],
        stack: Vec::new(),
        cur_index: 0,
        is_hub,
    };
    for v in 0..n {
        if t.index[v] == usize::MAX {
            t.strongconnect(v);
        }
    }
    t.is_hub
}

fn best_edge_by_cov(unitigs: &[Unitig], edges: &[usize]) -> Option<usize> {
    edges.iter().copied().max_by(|&a, &b| {
        unitigs[a]
            .mean_cov
            .total_cmp(&unitigs[b].mean_cov)
            .then_with(|| unitigs[a].seq.len().cmp(&unitigs[b].seq.len()))
    })
}

fn dedup_contigs(mut contigs: Vec<(Vec<u8>, f32)>) -> Vec<(Vec<u8>, f32)> {
    contigs.sort_by_key(|c| std::cmp::Reverse(c.0.len()));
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

/// Extract contigs from a unitig graph with read-threaded repeat protection.
/// Never invents a chimeric shortcut across an unspanned repeat cycle!
fn extract_contigs<'a>(
    unitigs: &[Unitig],
    hubs: &[bool],
    k: usize,
    flank_budget: usize,
    ec_seqs: &'a [Vec<u8>],
    read_idx: &mut Option<ReadIndex<'a>>,
) -> Vec<(Vec<u8>, f32)> {
    let ovl = k - 1;
    let ridx = if hubs.iter().any(|&h| h) {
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

    let walk_side = |idx: usize, walk_left: bool, seen: &mut FxHashSet<usize>| -> Vec<usize> {
        let mut chain: Vec<usize> = Vec::new();
        let mut cur = idx;
        let mut walked_len = 0usize;
        while walked_len < flank_budget {
            let edges = if walk_left { &unitigs[cur].in_edges } else { &unitigs[cur].out_edges };
            if edges.is_empty() {
                break;
            }
            let choice = if hubs[cur] {
                let prev_node = if chain.len() >= 2 { chain[chain.len() - 2] } else { idx };
                edges
                    .iter()
                    .copied()
                    .filter(|&nb| !seen.contains(&nb) && !hubs[nb])
                    .filter_map(|nb| {
                        let sup = if walk_left {
                            bridges(nb, cur, prev_node)
                        } else {
                            bridges(prev_node, cur, nb)
                        };
                        (sup >= 1).then_some((sup, nb))
                    })
                    .max_by(|a, b| {
                        a.0.cmp(&b.0)
                            .then_with(|| unitigs[a.1].mean_cov.total_cmp(&unitigs[b.1].mean_cov))
                    })
                    .map(|(_, nb)| nb)
            } else {
                edges
                    .iter()
                    .copied()
                    .filter(|nb| !seen.contains(nb))
                    .max_by(|&a, &b| {
                        unitigs[a]
                            .mean_cov
                            .total_cmp(&unitigs[b].mean_cov)
                            .then_with(|| unitigs[a].seq.len().cmp(&unitigs[b].seq.len()))
                    })
            };
            let Some(nb) = choice else { break };
            seen.insert(nb);
            chain.push(nb);
            walked_len += unitigs[nb].seq.len().saturating_sub(ovl);
            cur = nb;
        }
        chain
    };

    for (idx, u) in unitigs.iter().enumerate() {
        // Do not seed a chimeric walk starting directly inside a repeat hub unless it's isolated.
        if hubs[idx] && (!u.in_edges.is_empty() || !u.out_edges.is_empty()) {
            continue;
        }
        let mut seen: FxHashSet<usize> = FxHashSet::default();
        seen.insert(idx);
        let mut left_chain = walk_side(idx, true, &mut seen);
        left_chain.reverse();
        let right_chain = walk_side(idx, false, &mut seen);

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
    dedup_contigs(contigs)
}

/// Extract one-sided overhang contigs leaving a non-hub flank into a repeat hub or secondary
/// branch (NEVER crossing out the far side of a hub). Used strictly for unknown-length `<INS>`
/// verification (`oh_pair`), never for `split_search_overhang` or local DEL/DUP calling, so
/// heterozygous/homozygous repeat-hub insertions that `extract_contigs` skips are recovered
/// without risking chimeric repeat-collapse deletions or duplications.
fn extract_hub_overhang_contigs(
    unitigs: &[Unitig],
    hubs: &[bool],
    k: usize,
    min_cov: f32,
) -> Vec<(Vec<u8>, f32)> {
    let ovl = k - 1;
    let mut out: Vec<(Vec<u8>, f32)> = Vec::new();
    for (i, u) in unitigs.iter().enumerate() {
        if hubs[i] || u.seq.len() < 60 {
            continue;
        }
        for (is_out, edges) in [(true, &u.out_edges), (false, &u.in_edges)] {
            if edges.len() < 2 && !edges.iter().any(|&h| hubs[h]) {
                continue;
            }
            let top = best_edge_by_cov(unitigs, edges);
            for &h in edges {
                if !hubs[h] && Some(h) == top {
                    continue;
                }
                if unitigs[h].mean_cov < min_cov || unitigs[h].seq.len() <= ovl + 15 {
                    continue;
                }
                let seq = if is_out {
                    let take_u = u.seq.len().min(250);
                    let mut s = Vec::with_capacity(take_u + unitigs[h].seq.len() - ovl);
                    s.extend_from_slice(&u.seq[u.seq.len() - take_u..]);
                    s.extend_from_slice(&unitigs[h].seq[ovl..]);
                    s
                } else {
                    let take_u = u.seq.len().saturating_sub(ovl).min(250);
                    let mut s = Vec::with_capacity(unitigs[h].seq.len() + take_u);
                    s.extend_from_slice(&unitigs[h].seq);
                    s.extend_from_slice(&u.seq[ovl..ovl + take_u]);
                    s
                };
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
    hubs: &[bool],
    k: usize,
    min_cov: f32,
    local_ref: &[u8],
    ref_index: &FxHashMap<&[u8], Vec<u32>>,
) -> Vec<(Vec<u8>, f32)> {
    let ovl = k - 1;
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

pub type ContigList = Vec<(Vec<u8>, f32)>;

/// Iterative multi-k assembly for one tile, with fast reference early exit after k=31 or k=61.
pub fn assemble_tile(
    reads: &[AsmRead],
    min_solid: u32,
    somatic: bool,
    local_ref: &[u8],
    ref_index: &FxHashMap<&[u8], Vec<u32>>,
    stats: &TileStats,
) -> (ContigList, ContigList, ContigList) {
    if reads.len() < 4 {
        return (Vec::new(), Vec::new(), Vec::new());
    }
    let (ec_seqs, fixes) = error_correct_reads(reads, min_solid);
    if fixes > 0 {
        stats.bases_corrected.fetch_add(fixes, Ordering::Relaxed);
    }
    let frags: Vec<u64> = reads.iter().map(|r| r.frag).collect();
    let max_read_len = ec_seqs.iter().map(|s| s.len()).max().unwrap_or(0);
    let hub_cov = if somatic { 1.8f32 } else { 2.2f32 };
    let cyc_cov = if somatic { 1.8f32 } else { 2.5f32 };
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
        let mut hubs_opt: Option<Vec<bool>> = None;
        // Fast early exit at k=31 or k=61: if the graph has NO cycles/hubs and every unitig is
        // either reference (+SNPs, 0 indels) OR a simple 1-in-1-out SNP/small-indel bubble branch
        // (<= 20 bp net diff vs a reference sister), no SV >= 30 bp can exist — skip larger k!
        if k == MULTI_KS[0] || k == MULTI_KS[1] {
            let hubs = hubs_opt.insert(repeat_hubs(&unitigs));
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
                            let ridx = read_idx.get_or_insert_with(|| ReadIndex::new(&ec_seqs));
                            for b in [b1, b2] {
                                let bs = &unitigs[b].seq;
                                let ls = &u.seq;
                                let rs = &unitigs[r].seq;
                                let bridged = if bs.len() <= 2 * k {
                                    let l_take = 4.min(ls.len().saturating_sub(ovl));
                                    let r_take = 4.min(rs.len().saturating_sub(ovl));
                                    let mut probe = Vec::with_capacity(l_take + bs.len() + r_take);
                                    probe.extend_from_slice(&ls[ls.len() - ovl - l_take..ls.len() - ovl]);
                                    probe.extend_from_slice(bs);
                                    probe.extend_from_slice(&rs[ovl..ovl + r_take]);
                                    ridx.count_contains(&probe) >= 2
                                } else {
                                    true
                                };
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
        // Extract contigs at k=61, k=95 (resolves 61-94 bp repeats with 3.4x higher 151bp-read
        // coverage than k=135), and final k=135.
        if k == 61 || k == 95 {
            let hubs = hubs_opt.get_or_insert_with(|| repeat_hubs(&unitigs));
            all_contigs.extend(extract_contigs(&unitigs, hubs, k, 350, &ec_seqs, &mut read_idx));
            hub_contigs.extend(extract_hub_overhang_contigs(&unitigs, hubs, k, hub_cov));
            cycle_contigs.extend(extract_hub_cycle_contigs(&unitigs, hubs, k, cyc_cov, local_ref, ref_index));
        }
        prev_seqs = next_prev;
        last_unitigs = unitigs;
        last_k = k;
    }
    if last_k > 0 && last_k != 61 && last_k != 95 {
        let hubs = repeat_hubs(&last_unitigs);
        all_contigs.extend(extract_contigs(&last_unitigs, &hubs, last_k, 400, &ec_seqs, &mut read_idx));
        hub_contigs.extend(extract_hub_overhang_contigs(&last_unitigs, &hubs, last_k, hub_cov));
        cycle_contigs.extend(extract_hub_cycle_contigs(&last_unitigs, &hubs, last_k, cyc_cov, local_ref, ref_index));
    }
    let deduped = dedup_contigs(all_contigs);
    hub_contigs.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| b.1.total_cmp(&a.1)));
    hub_contigs.dedup_by(|a, b| a.0 == b.0);
    cycle_contigs.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| b.1.total_cmp(&a.1)));
    cycle_contigs.dedup_by(|a, b| a.0 == b.0);
    (deduped, hub_contigs, cycle_contigs)
}
