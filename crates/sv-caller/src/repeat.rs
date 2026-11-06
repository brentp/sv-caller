//! Finding tandem repeats from the reference sequence alone.

/// The fraction of bases in `seq` equal to the base one period later, at the best
/// period up to `max_period`. Periods must fit at least twice, so a single duplicated
/// stretch does not count. Real repeats are imperfect, so this measures similarity
/// over the whole span rather than walking until the first bad stretch.
pub fn best_period_identity(seq: &[u8], max_period: usize) -> f64 {
    let mut best = 0.0f64;
    for period in 1..=max_period.min(seq.len() / 2) {
        let pairs = seq.len() - period;
        let same = (0..pairs)
            .filter(|&i| seq[i] == seq[i + period] && seq[i] != b'N')
            .count();
        best = best.max(same as f64 / pairs as f64);
    }
    best
}

/// A stretch of sequence that repeats with a fixed period.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TandemRepeat {
    pub start: i64,
    pub end: i64,
    pub period: usize,
    /// Fraction of bases equal to the base one period later.
    pub identity: f64,
}

/// A mismatch costs this many matches, which is the identity a repeat can sustain.
fn mismatch_cost(min_identity: f64) -> i64 {
    (min_identity / (1.0 - min_identity)).ceil() as i64
}

/// Tandem repeats in `seq` with at least two copies, found by following each lag and
/// keeping the best-scoring stretches of agreement. A period that a shorter one divides,
/// over about the same span and about as well, adds nothing and is dropped.
pub fn find_tandem_repeats(seq: &[u8], max_period: usize, min_identity: f64) -> Vec<TandemRepeat> {
    const MIN_AGREEMENT: usize = 20;
    /// How far a stretch's score may fall before the stretch has ended.
    const DROP: i64 = 30;
    let cost = mismatch_cost(min_identity);
    let mut found: Vec<TandemRepeat> = Vec::new();
    for period in 1..=max_period.min(seq.len() / 2) {
        let n = seq.len() - period;
        let mut i = 0;
        while i < n {
            // Stretches start on an agreeing base.
            if seq[i] != seq[i + period] || seq[i] == b'N' {
                i += 1;
                continue;
            }
            let start = i;
            let (mut score, mut best, mut best_end, mut same) = (0i64, 0i64, i, 0usize);
            let mut same_at_best = 0;
            while i < n && score >= 0 && score + DROP > best {
                if seq[i] == seq[i + period] && seq[i] != b'N' {
                    score += 1;
                    same += 1;
                } else {
                    score -= cost;
                }
                i += 1;
                if score > best {
                    (best, best_end, same_at_best) = (score, i, same);
                }
            }
            let len = best_end - start;
            if len >= period && len >= MIN_AGREEMENT {
                let t = TandemRepeat {
                    start: start as i64,
                    end: (best_end + period) as i64,
                    period,
                    identity: same_at_best as f64 / len as f64,
                };
                let redundant = found.iter().any(|k| {
                    let overlap = k.end.min(t.end) - k.start.max(t.start);
                    t.period.is_multiple_of(k.period)
                        && overlap * 5 >= (t.end - t.start) * 4
                        && k.identity + 0.02 >= t.identity
                });
                if !redundant {
                    found.push(t);
                }
            }
            i = best_end.max(start + 1);
        }
    }
    found
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 60) as usize & 3]
            })
            .collect()
    }

    #[test]
    fn a_perfect_repeat_scores_one() {
        let seq: Vec<u8> = b"ACGGTTCAGC".iter().copied().cycle().take(200).collect();
        assert!((best_period_identity(&seq, 50) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn unique_sequence_scores_near_chance() {
        let id = best_period_identity(&random(400, 3), 200);
        assert!(id < 0.45, "{id}");
    }

    #[test]
    fn an_imperfect_repeat_still_scores_high() {
        let mut seq: Vec<u8> = b"ACGGTTCAGCTA".iter().copied().cycle().take(240).collect();
        // Change one base in every copy, at a different place each time.
        for (copy, chunk) in seq.chunks_mut(12).enumerate() {
            let at = copy % 12;
            chunk[at] = if chunk[at] == b'A' { b'C' } else { b'A' };
        }
        let id = best_period_identity(&seq, 100);
        assert!(id > 0.8, "{id}");
    }

    #[test]
    fn a_period_must_fit_twice() {
        // One duplicated stretch of 50, with a distinct 50 after it, spans 150 bases.
        let unit = random(50, 7);
        let mut seq = unit.clone();
        seq.extend_from_slice(&unit);
        seq.extend(random(50, 8));
        assert!(best_period_identity(&seq, 200) < 0.75);
    }

    #[test]
    fn ns_and_short_sequences_do_not_count() {
        assert_eq!(best_period_identity(&[b'N'; 100], 50), 0.0);
        assert_eq!(best_period_identity(b"A", 50), 0.0);
        assert_eq!(best_period_identity(b"", 50), 0.0);
    }

    #[test]
    fn repeats_are_found_with_their_extent_and_shortest_period() {
        let mut seq = random(500, 21);
        let unit = random(23, 22);
        seq.extend(unit.iter().copied().cycle().take(23 * 10));
        seq.extend(random(500, 23));
        let found = find_tandem_repeats(&seq, 100, 0.75);
        let main: Vec<_> = found.iter().filter(|t| t.end - t.start > 100).collect();
        assert_eq!(main.len(), 1, "{found:?}");
        assert_eq!(main[0].period, 23);
        assert!((main[0].start - 500).abs() <= 3, "{:?}", main[0]);
        assert!((main[0].end - 730).abs() <= 3, "{:?}", main[0]);
    }

    #[test]
    fn unique_sequence_has_no_long_repeats() {
        let found = find_tandem_repeats(&random(3000, 31), 200, 0.75);
        assert!(found.iter().all(|t| t.end - t.start < 60), "{found:?}");
    }
}
