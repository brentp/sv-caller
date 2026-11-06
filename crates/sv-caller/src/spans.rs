//! Fragment lengths as evidence for an allele's net size.
//!
//! Reads crossing one junction fit any copy count of a repeat, but a fragment whose two
//! outer ends lie beyond the whole event measures the size directly: on an allele with
//! net gain `n`, its outer span on the reference is `L - n` for true length `L`.
//!
//! Not every fragment can be seen this way. Both reads must keep enough bases in the
//! flanks to be placed, which leaves `flanks - 2 * anchor` placements for a fragment with
//! `flanks` bases outside the event. So insertions are thin in this evidence, and those
//! near or above a fragment length have nothing to say. The likelihood counts this
//! rather than treating every allele as equally visible.

use crate::config::Library;

/// Span distribution's contamination floor: placement errors and repeat misplacement.
const OUTLIER_DENSITY: f64 = 1e-4;
/// The smallest share of the reference's spanning fragments a sample is taken to have.
const VISIBLE_FLOOR: f64 = 0.01;
/// Alternate allele fractions considered: heterozygous and homozygous.
const FRACTIONS: [f64; 2] = [0.5, 1.0];

/// Placements leaving `anchor` bases on both sides, for observed span `span` and net gain `n`.
fn placements(span: f64, n: f64, anchor: f64) -> f64 {
    let flanks = if n > 0.0 { span } else { span + n };
    (flanks - 2.0 * anchor + 1.0).max(0.0)
}

fn normal(x: f64, median: f64, sigma: f64) -> f64 {
    let z = (x - median) / sigma;
    (-0.5 * z * z).exp() / (sigma * 2.506_628_274_631)
}

/// Mean placements over fragment lengths for an allele with gain `n`.
fn mean_placements(n: f64, library: &Library, anchor: f64) -> f64 {
    let (lo, hi) = (
        library.median - 6.0 * library.sigma,
        library.median + 6.0 * library.sigma,
    );
    let step = library.sigma / 10.0;
    let mut total = 0.0;
    let mut l = lo;
    while l <= hi {
        let flanks = l - n.max(0.0);
        total += normal(l, library.median, library.sigma)
            * step
            * (flanks - 2.0 * anchor + 1.0).max(0.0);
        l += step;
    }
    total
}

/// Log likelihood of spans at a locus, for a sample carrying net change `n` and the
/// reference, at the likeliest of the considered allele fractions.
pub fn log_likelihood(spans: &[i64], n: i64, library: &Library, anchor: f64) -> f64 {
    let n = n as f64;
    let reference = mean_placements(0.0, library, anchor);
    let alternate = mean_placements(n, library, anchor);
    let mut best = f64::NEG_INFINITY;
    for f in FRACTIONS {
        let denominator = (1.0 - f) * reference + f * alternate;
        // A sample in which almost no fragment can span the locus has nothing to explain
        // those that do, except outliers. Without this floor, dividing by a vanishing
        // tail makes any observed span look overwhelmingly likely.
        let denominator = denominator.max(VISIBLE_FLOOR * reference);
        let mut total = 0.0;
        for &s in spans {
            let s = s as f64;
            let r = normal(s, library.median, library.sigma) * placements(s, 0.0, anchor);
            let a = normal(s + n, library.median, library.sigma) * placements(s, n, anchor);
            let density = ((1.0 - f) * r + f * a) / denominator;
            total += ((1.0 - OUTLIER_DENSITY) * density + OUTLIER_DENSITY).ln();
        }
        best = best.max(total);
    }
    best
}

/// Likeliest net change in `from..=to` on a grid, and its log likelihood.
pub fn best_change(
    spans: &[i64],
    library: &Library,
    anchor: f64,
    from: i64,
    to: i64,
) -> (i64, f64) {
    let step = (library.sigma / 5.0).max(1.0) as i64;
    let mut best = (from, f64::NEG_INFINITY);
    let mut n = from;
    while n <= to {
        let ll = log_likelihood(spans, n, library, anchor);
        if ll > best.1 {
            best = (n, ll);
        }
        n += step;
    }
    best
}

/// The extent of a tandem repeat containing `at` in `seq`, or `(at, at)` if none does.
/// Each period is extended both ways while bases match one period along, with a
/// drop-off that tolerates imperfect copies, and the widest extent of at least two
/// copies wins. Reads inside this extent have no fixed place, so a fragment only
/// measures an event here if both of its ends lie outside it.
pub fn repeat_extent(seq: &[u8], at: usize, max_period: usize) -> (usize, usize) {
    const MATCH: i32 = 1;
    const MISMATCH: i32 = -3;
    const DROP: i32 = 15;
    let mut best = (at.min(seq.len()), at.min(seq.len()));
    if at > seq.len() {
        return best;
    }
    for period in 1..=max_period.min(seq.len() / 2) {
        let same = |i: usize| seq[i] == seq[i + period] && seq[i] != b'N';
        let (mut score, mut top) = (0, 0);
        let mut hi = at;
        let mut i = at;
        while i + period < seq.len() && score > top - DROP {
            score += if same(i) { MATCH } else { MISMATCH };
            i += 1;
            if score > top {
                top = score;
                hi = i + period;
            }
        }
        (score, top) = (0, 0);
        let mut lo = at;
        let mut i = at;
        while i > 0 && score > top - DROP {
            i -= 1;
            if i + period >= seq.len() {
                continue;
            }
            score += if same(i) { MATCH } else { MISMATCH };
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

#[cfg(test)]
mod tests {
    use super::*;

    fn library() -> Library {
        Library {
            median: 350.0,
            sigma: 50.0,
            read_len: 150,
        }
    }

    /// Spans as evenly spaced quantiles of each haplotype's fragment lengths.
    fn spans(change: i64, each: usize) -> Vec<i64> {
        let offsets: Vec<i64> = (0..each)
            .map(|i| ((i as f64 + 0.5) / each as f64 * 4.0 - 2.0) as i64 * 50)
            .collect();
        let mut out: Vec<i64> = offsets.iter().map(|o| 350 + o).collect();
        out.extend(offsets.iter().map(|o| 350 + o - change));
        out
    }

    #[test]
    fn a_deletion_size_is_recovered_from_a_mixture_of_spans() {
        let s = spans(-200, 20);
        let ll = |n| log_likelihood(&s, n, &library(), 30.0);
        assert!(ll(-200) > ll(-100) + 5.0);
        assert!(ll(-200) > ll(-300) + 5.0);
        assert!(ll(-200) > ll(0) + 5.0);
        let (n, _) = best_change(&s, &library(), 30.0, -1000, 1000);
        assert!((n + 200).abs() <= 30, "{n}");
    }

    #[test]
    fn a_small_insertion_is_told_from_a_larger_copy_count() {
        let s = spans(60, 20);
        let ll = |n| log_likelihood(&s, n, &library(), 30.0);
        assert!(ll(60) > ll(180) + 3.0, "{} {}", ll(60), ll(180));
    }

    #[test]
    fn long_insertions_cannot_be_told_apart() {
        // Reference-like spans, with the alternate allele too long for any fragment to
        // cross, say nothing about which long insertion it is.
        let s = spans(0, 20);
        let ll = |n| log_likelihood(&s, n, &library(), 30.0);
        assert!((ll(800) - ll(1500)).abs() < 1e-6);
    }

    #[test]
    fn an_allele_too_long_to_span_does_not_explain_observed_spans() {
        // Whatever these spans are, an insertion no fragment can cross, homozygous, must
        // not outscore a heterozygous one by dividing by a vanishing tail.
        let s = spans(100, 20);
        for n in [600, 640, 660, 700, 2000] {
            assert!(
                log_likelihood(&s, n, &library(), 30.0) < log_likelihood(&s, 100, &library(), 30.0)
            );
        }
    }

    #[test]
    fn repeat_extent_finds_an_imperfect_block_and_not_unique_sequence() {
        let mut x = 11u64;
        let mut random = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    x = x
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    b"ACGT"[(x >> 60) as usize & 3]
                })
                .collect()
        };
        let mut seq = random(300);
        let unit = random(23);
        let mut block: Vec<u8> = unit.iter().cycle().take(230).copied().collect();
        block[50] = if block[50] == b'A' { b'C' } else { b'A' };
        block[140] = if block[140] == b'A' { b'C' } else { b'A' };
        seq.extend_from_slice(&block);
        seq.extend(random(300));
        let (lo, hi) = repeat_extent(&seq, 330, 100);
        assert!(lo.abs_diff(300) <= 8 && hi.abs_diff(530) <= 8, "{lo} {hi}");
        let (lo, hi) = repeat_extent(&seq, 100, 100);
        assert!(hi - lo < 30, "{lo} {hi}");
    }
}
