//! Contig-to-reference alignment (anchor chaining, affine-gap Gotoh refinement, bidirectional
//! split-contig search for large DEL/DUP, and opposing overhang stitching).

use rustc_hash::{FxHashMap, FxHashSet};

use crate::call;
use crate::fasta::Fasta;

pub const SEED: usize = 15;
const WIDE_DEL_PAD: i64 = 60_000;
const WIDE_DUP_PAD: i64 = 20_000;

#[derive(Clone, Debug)]
pub struct OhPair {
    pub r_brk: i64,
    pub r_flank: Vec<u8>,
    pub r_seq: Vec<u8>,
    pub l_brk: i64,
    pub l_seq: Vec<u8>,
    pub l_flank: Vec<u8>,
}

#[derive(Clone, Debug)]
pub struct CandidateEvent {
    pub start: i64,
    pub end: i64,
    pub alt: Option<Vec<u8>>,
    pub svlen: i64,
    pub from_join: bool,
    /// For tandem duplications found by split-contig alignment (reference [dup_start, dup_end) duplicated).
    pub dup_span: Option<(i64, i64)>,
    /// For unknown-length <INS> from opposing assembled overhangs (carrying their assembled flanks).
    pub oh_pair: Option<OhPair>,
}

/// An assembled contig aligned to a reference span `[ref_start, ref_end)`, carrying its
/// full phased sequence (SNPs, small indels, and any SVs), exact chain anchors, and extracted SVs.
#[derive(Clone)]
pub struct AlignedContig {
    pub ref_start: i64,
    pub ref_end: i64,
    /// Contig slice corresponding to `[ref_start, ref_end)` (aligned portion from first to last anchor).
    pub seq: Vec<u8>,
    /// Exact chain anchors in coordinates relative to `seq` (`q - q_lo`) and genomic `r` (`ref_start_base + r`).
    pub anchors: Vec<(usize, i64, usize)>,
    /// Extracted SV events with both genomic coordinates and offsets `(hs, he)` inside `seq`.
    pub events: Vec<(CandidateEvent, usize, usize)>,
}

#[derive(Clone)]
pub struct Overhang {
    pub contig_id: u32,
    pub right: bool,
    pub brk: i64,
    pub seq: Vec<u8>,
    pub flank: Vec<u8>,
    pub cov: f32,
}

#[derive(Clone, Copy, Debug)]
pub struct Anchor {
    pub q: usize,
    pub r: usize,
    pub len: usize,
}

pub fn build_ref_seed_index(reference: &[u8]) -> FxHashMap<&[u8], Vec<u32>> {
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

/// Fast O(1)-amortized check whether `needle` occurs verbatim in `haystack` using `ref_index`.
pub fn is_exact_substring(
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
pub fn is_ref_with_snps(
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
    let step = (needle.len() / 6).clamp(SEED, 120);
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

pub fn chain_contig(
    contig: &[u8],
    reference: &[u8],
    ref_index: &FxHashMap<&[u8], Vec<u32>>,
) -> Vec<Anchor> {
    if contig.len() < SEED || reference.len() < SEED {
        return Vec::new();
    }
    let mut by_diag: FxHashMap<i64, Vec<usize>> = FxHashMap::default();
    let step = 4usize;
    let mut record = |pos: usize| {
        if let Some(hits) = ref_index.get(&contig[pos..pos + SEED])
            && hits.len() <= 32
        {
            for &rpos in hits {
                by_diag.entry(rpos as i64 - pos as i64).or_default().push(pos);
            }
        }
    };
    let last_pos = contig.len() - SEED;
    for pos in (0..=last_pos).step_by(step) {
        record(pos);
    }
    if !last_pos.is_multiple_of(step) {
        record(last_pos);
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
        anchors.sort_unstable_by_key(|a| std::cmp::Reverse(a.len));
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
            let ovl = b_qend.saturating_sub(a.q).max(b_rend.saturating_sub(a.r));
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
            let cand = dp[j] + added - indel_pen - 1.6 * gap_min;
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
    let mut cm = vec![INF; w];
    let mut cd = vec![INF; w];
    let mut ci = vec![INF; w];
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
        cm[0] = INF;
        cd[0] = INF;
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
        std::mem::swap(&mut pm, &mut cm);
        std::mem::swap(&mut pd, &mut cd);
        std::mem::swap(&mut pi, &mut ci);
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
pub fn align_contig_from_chain(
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
    // below SV size; also join adjacent same-sign gaps within 45 bp.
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
            // flanks of the repeat.
            let (rep_a, _) = call::repeat_extent(reference, rs, 100);
            let (_, rep_b) = call::repeat_extent(reference, re.min(reference.len()), 100);
            let rep_lo = rep_a.min(rs);
            let rep_hi = rep_b.max(re);
            if r_lo + 25 > rep_lo || r_hi < rep_hi + 25 {
                return None;
            }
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
pub fn split_search_overhang(
    oh: &Overhang,
    contig_name: &str,
    fasta: &Fasta,
    min_cov: f32,
) -> Option<CandidateEvent> {
    const K: usize = 17;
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
    let max_probe = oh.seq.len().min(120);
    let (probe_start, probe_end) = if oh.right {
        (0usize, max_probe)
    } else {
        (oh.seq.len() - max_probe, oh.seq.len())
    };
    let mut seed_set: FxHashMap<&[u8], Vec<usize>> = FxHashMap::default();
    let mut p = probe_start;
    while p + K <= probe_end {
        let w = &oh.seq[p..p + K];
        if !w.contains(&b'N') {
            seed_set.entry(w).or_default().push(p);
        }
        p += 8;
    }
    if seed_set.is_empty() {
        return None;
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

    let (unaligned_edge, dest, micro_ins, is_del) = if oh.right {
        let dest = search_lo + d1 + first_m as i64;
        (first_m, dest, oh.seq[..first_m].to_vec(), dest > oh.brk)
    } else {
        let dest = search_lo + d1 + last_m as i64;
        (oh.seq.len() - last_m, dest, oh.seq[last_m..].to_vec(), oh.brk > dest)
    };
    if unaligned_edge > 30 || (dest - oh.brk).abs() <= 45 {
        return None;
    }
    let (lo, hi) = (oh.brk.min(dest), oh.brk.max(dest));
    if is_del {
        let svlen = micro_ins.len() as i64 - (hi - lo);
        Some(CandidateEvent {
            start: lo,
            end: hi,
            alt: Some(micro_ins),
            svlen,
            from_join: false,
            dup_span: None,
            oh_pair: None,
        })
    } else {
        if hi - lo > 10_000 {
            return None;
        }
        let mut ins = fasta.fetch(contig_name, lo, hi);
        ins.extend_from_slice(&micro_ins);
        let svlen = ins.len() as i64;
        Some(CandidateEvent {
            start: lo,
            end: lo,
            alt: Some(ins),
            svlen,
            from_join: false,
            dup_span: Some((lo, hi)),
            oh_pair: None,
        })
    }
}

/// Check whether `[ds, de)` already has an adjacent tandem copy immediately upstream or
/// downstream in reference (>= 50% shared 15-mers). Inside an existing multi-copy VNTR, a single
/// unit-boundary junction cannot distinguish a 1-copy duplication from a multi-copy expansion or a
/// copy-specific SNP, so SCC cycle duplications are restricted to non-tandem spans.
pub fn is_adjacent_tandem_copy(contig_name: &str, fasta: &Fasta, ds: i64, de: i64) -> bool {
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
    let span_kmers: FxHashSet<&[u8]> = win[s..e].windows(K).collect();
    if span_kmers.is_empty() {
        return false;
    }
    let shared_pct = |side: &[u8]| -> usize {
        let seen: FxHashSet<&[u8]> = side.windows(K).filter(|w| span_kmers.contains(w)).collect();
        seen.len() * 100 / span_kmers.len()
    };
    let up = &win[..(s + 20).min(win.len())];
    let dn = &win[e.saturating_sub(20)..];
    shared_pct(up) >= 50 || shared_pct(dn) >= 50
}

/// Check if an overhang re-enters unique downstream (for right overhang) or upstream (for
/// left overhang) local reference with net SV length < 48 bp AND stays aligned to reference
/// (>= 85% identity) all the way to its tip.
fn reenters_ref_small(oh: &Overhang, local_ref: &[u8], ref_start: i64) -> bool {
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
                    let rem = oh.seq.len() - qi;
                    if net_svlen < 48 && rp_rel + rem <= local_ref.len() {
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
            } else {
                let rp_end = rp + PROBE as i64;
                if rp_end <= oh.brk + 20 && rp_end >= oh.brk - 200 {
                    let tail_len = (oh.seq.len() - (qi + PROBE)) as i64;
                    let net_svlen = tail_len - (oh.brk - rp_end);
                    let pref = qi + PROBE;
                    if net_svlen < 48 && rp_rel + PROBE >= pref {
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
        qi += 4;
    }
    false
}

pub fn stitch_overhangs(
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

    if !emit_unknown_ins {
        return out;
    }

    let collect_side = |want_right: bool, stitched: &[(usize, &Overhang)], used: &[bool]| -> Vec<&Overhang> {
        let mut side: Vec<&Overhang> = overhangs
            .iter()
            .enumerate()
            .filter(|&(i, o)| {
                o.right == want_right
                    && o.seq.len() >= 25
                    && o.cov >= oh_cov
                    && !stitched
                        .iter()
                        .enumerate()
                        .any(|(si, &(idx, _))| idx == i && used[si])
                    && !reenters_ref_small(o, local_ref, ref_start)
            })
            .map(|(_, o)| o)
            .collect();
        for ho in hub_overhangs {
            if ho.right != want_right
                || ho.seq.len() < 25
                || ho.cov < oh_cov
                || reenters_ref_small(ho, local_ref, ref_start)
            {
                continue;
            }
            let near_used = stitched
                .iter()
                .enumerate()
                .any(|(si, &(_, o))| used[si] && (o.brk - ho.brk).abs() <= 20);
            if !near_used
                && !side
                    .iter()
                    .any(|o| (o.brk - ho.brk).abs() <= 10 && o.seq.len() >= ho.seq.len())
            {
                side.push(ho);
            }
        }
        side
    };

    let all_rights = collect_side(true, &rights, &used_r);
    let all_lefts = collect_side(false, &lefts, &used_l);
    let mut used_ul = vec![false; all_lefts.len()];

    let matches_ref_near = |probe: &[u8], center: i64| -> bool {
        let lo = (center - ref_start - 120).max(0) as usize;
        let hi = ((center - ref_start + 120).max(0) as usize).min(local_ref.len());
        hi > lo && probe.len() <= hi - lo && local_ref[lo..hi].windows(probe.len()).any(|w| w == probe)
    };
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

    let homopolymer_base = |win: &[u8]| -> Option<u8> {
        if win.len() < 16 {
            return None;
        }
        for b in *b"ACGT" {
            if win.iter().filter(|&&x| x == b).count() * 9 >= win.len() * 7 {
                return Some(b);
            }
        }
        None
    };

    for r in &all_rights {
        let r_hp = homopolymer_base(&r.seq[..r.seq.len().min(18)]);
        let mut best_li: Option<usize> = None;
        let mut best_key: (bool, usize) = (false, 0);
        for (li, l) in all_lefts.iter().enumerate() {
            if used_ul[li] || l.contig_id == r.contig_id || r.seq.len().max(l.seq.len()) < 40 {
                continue;
            }
            // Reject bilateral same-base homopolymer overhangs (e.g. small <50 bp poly-A/T
            // expansions with post-homopolymer sequencing dephasing on both sides). Real MEIs
            // carry a poly-A/T tail on only one side, never both.
            if r_hp.is_some()
                && r_hp == homopolymer_base(&l.seq[l.seq.len().saturating_sub(18)..])
            {
                continue;
            }
            let diff = l.brk - r.brk;
            let is_local = (-65..=65).contains(&diff);
            let is_wide_tr = !is_local && (-800..-65).contains(&diff) && in_same_tr(l.brk, r.brk);
            if !is_local && !is_wide_tr {
                continue;
            }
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
    out
}
