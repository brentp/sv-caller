//! Shared sequence, k-mer, depth, and base-quality utilities.

use crate::scan::BIN;

pub const QUAL_CAP: u8 = 40;

const BASE_TO_2BIT_LUT: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t
};

#[inline]
pub fn base_to_2bit(b: u8) -> Option<u64> {
    let v = BASE_TO_2BIT_LUT[b as usize];
    if v < 4 { Some(u64::from(v)) } else { None }
}

/// Encode a short DNA k-mer (`k <= 16`) into 2-bit packed `u32`, case-insensitively.
#[inline]
pub fn encode_kmer_u32(w: &[u8]) -> Option<u32> {
    let mut k = 0u32;
    for &b in w {
        let v = match b.to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => return None,
        };
        k = (k << 2) | v;
    }
    Some(k)
}

/// Reverse complement of a DNA sequence (case-insensitive for ACGT, preserving other bytes).
pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' => b'A',
            other => other,
        })
        .collect()
}

/// Phred-scaled mismatch log-odds cost table indexed by base quality.
pub fn mismatch_costs() -> [f64; 256] {
    std::array::from_fn(|q| {
        let phred = q.min(usize::from(QUAL_CAP)) as f64;
        let e = 10f64.powf(-phred / 10.0).min(0.75);
        (3.0 * (1.0 - e) / e).ln()
    })
}

/// Mean per-base depth over the `BIN`-sized bins intersecting `[from, to]`.
pub fn mean_depth(arr: &[u32], from: i64, to: i64) -> f64 {
    let lo = (from.max(0) / BIN) as usize;
    let hi = ((to.max(from) / BIN) as usize + 1).min(arr.len());
    if hi <= lo {
        return 0.0;
    }
    let s: u64 = arr[lo..hi].iter().map(|&v| u64::from(v)).sum();
    s as f64 / ((hi - lo) as f64 * BIN as f64)
}
