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
}
