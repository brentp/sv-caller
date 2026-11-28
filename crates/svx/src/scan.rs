//! Shared per-contig evidence containers and SAM flag constants.

use std::hash::{Hash, Hasher};

use rustc_hash::FxHashSet;

pub const PAIRED: u16 = 0x1;
pub const UNMAPPED: u16 = 0x4;
pub const MATE_UNMAPPED: u16 = 0x8;
pub const REVERSE: u16 = 0x10;
pub const MATE_REVERSE: u16 = 0x20;
pub const SECONDARY: u16 = 0x100;
pub const QC_FAIL: u16 = 0x200;
pub const DUPLICATE: u16 = 0x400;
pub const SUPPLEMENTARY: u16 = 0x800;

/// Depth bin width in bases.
pub const BIN: i64 = 100;

/// A long inward-facing pair: the left read ends at `left_end`, the right starts at
/// `right_start`.
#[derive(Debug, Clone, Copy)]
pub struct Pair {
    pub left_end: i64,
    pub right_start: i64,
    pub tlen: i64,
    pub frag: u64,
}

/// A soft-clipped segment of a read at an insertion junction. `pos` is the reference
/// position where the aligned part ends (`right`) or begins; `seq` is the clipped bases in
/// reference orientation.
#[derive(Debug, Clone)]
pub struct Clip {
    pub pos: i64,
    pub right: bool,
    pub seq: Vec<u8>,
    pub frag: u64,
}

/// A read's aligned reference extent, for counting reads that span a breakpoint unchanged.
#[derive(Debug, Clone, Copy)]
pub struct Span {
    pub start: i64,
    pub end: i64,
    pub frag: u64,
}

/// Count sorted `spans` covering `[from, to)` with `anchor` bases on each side, excluding `exclude`.
pub fn spanning_count(
    spans: &[Span],
    from: i64,
    to: i64,
    anchor: i64,
    exclude: &FxHashSet<u64>,
) -> u32 {
    const MAX_READ_SPAN: i64 = 2_000;
    let first = spans.partition_point(|s| s.start < from - anchor - MAX_READ_SPAN);
    spans[first..]
        .iter()
        .take_while(|s| s.start <= from - anchor)
        .filter(|s| s.end >= to + anchor && !exclude.contains(&s.frag))
        .count() as u32
}

#[derive(Debug, Default)]
pub struct ContigEvidence {
    pub tid: usize,
    pub spans: Vec<Span>,
    pub pairs: Vec<Pair>,
    /// Aligned bases per `BIN`, from reads with MAPQ at least `min_mapq`.
    pub depth: Vec<u32>,
    /// Soft clips at read ends, with sequence, for mobile-element calling.
    pub clips: Vec<Clip>,
}

impl ContigEvidence {
    #[cfg(test)]
    fn add_depth(&mut self, from: i64, to: i64) {
        let last = (to - 1) / BIN;
        if self.depth.len() <= last as usize {
            self.depth.resize(last as usize + 1, 0);
        }
        let mut p = from;
        while p < to {
            let b = p / BIN;
            let next = ((b + 1) * BIN).min(to);
            self.depth[b as usize] += (next - p) as u32;
            p = next;
        }
    }

    /// Median depth over bins with any reads.
    pub fn median_depth(&self) -> f64 {
        let mut d: Vec<u32> = self.depth.iter().copied().filter(|&v| v > 0).collect();
        if d.is_empty() {
            return 0.0;
        }
        let mid = d.len() / 2;
        let (_, m, _) = d.select_nth_unstable(mid);
        f64::from(*m) / BIN as f64
    }

    /// Mean depth over `[from, to)`, or `None` if it holds no whole bin.
    pub fn depth(&self, from: i64, to: i64) -> Option<f64> {
        let (a, b) = ((from.max(0) + BIN - 1) / BIN, to / BIN);
        if a >= b {
            return None;
        }
        let total: u64 = (a..b)
            .map(|i| u64::from(self.depth.get(i as usize).copied().unwrap_or(0)))
            .sum();
        Some(total as f64 / ((b - a) * BIN) as f64)
    }

    /// Mean depth inside `[start, end)` divided by mean depth over flanking windows of width
    /// `(end - start).min(5_000)`.
    pub fn depth_ratio(&self, start: i64, end: i64) -> Option<f64> {
        let flank = (end - start).min(5_000);
        let inside = self.depth(start, end)?;
        let left = self.depth(start - flank, start)?;
        let right = self.depth(end, end + flank)?;
        (left + right > 0.0).then(|| inside / (0.5 * (left + right)))
    }
}

pub fn frag_id(name: &[u8]) -> u64 {
    let mut h = rustc_hash::FxHasher::default();
    name.hash(&mut h);
    h.finish()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn depth_is_per_base_within_bins() {
        let mut e = ContigEvidence::default();
        e.add_depth(50, 250);
        assert_eq!(e.depth, vec![50, 100, 50]);
        assert_eq!(e.depth(100, 200), Some(1.0));
        assert_eq!(e.depth(120, 180), None);
    }
}
