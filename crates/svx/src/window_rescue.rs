//! Keep bounded original seed windows when transitive merging makes a component
//! too long to assemble. No new reference sequence or larger graph is introduced.

/// `seeds` and `merged` are sorted by start. At most two noncontained original
/// seeds survive per oversized component, longest first with coordinate ties.
pub fn windows(seeds: &[(i64, i64)], merged: &[(i64, i64)], max_len: i64) -> Vec<(i64, i64)> {
    let mut out = Vec::new();
    for &(start, end) in merged.iter().filter(|&&(s, e)| e - s > max_len) {
        let first = seeds.partition_point(|&(s, _)| s < start);
        let mut candidates: Vec<_> = seeds[first..].iter().copied()
            .take_while(|&(s, _)| s <= end)
            .filter(|&(s, e)| s >= start && e <= end && e > s && e - s <= max_len)
            .collect();
        candidates.sort_unstable_by_key(|&(s, e)| (std::cmp::Reverse(e - s), s, e));
        candidates.dedup();
        let mut chosen = Vec::new();
        for seed in candidates {
            if chosen.iter().any(|&(s, e)| s <= seed.0 && e >= seed.1) {
                continue;
            }
            chosen.push(seed);
            if chosen.len() == 2 { break; }
        }
        out.extend(chosen);
    }
    out.sort_unstable();
    out.dedup();
    out
}

#[cfg(test)]
mod tests {
    use super::windows;

    #[test]
    fn keeps_tractable_seeds_from_oversized_merge_without_expansion() {
        let seeds = [(0, 2900), (100, 400), (2500, 5200), (5100, 7000)];
        assert_eq!(windows(&seeds, &[(0, 7000)], 3000), vec![(0, 2900), (2500, 5200)]);
    }

    #[test]
    fn usable_components_and_intrinsically_oversized_seeds_add_nothing() {
        assert!(windows(&[(0, 3000)], &[(0, 3000)], 3000).is_empty());
        assert!(windows(&[(0, 3001)], &[(0, 3001)], 3000).is_empty());
    }

    #[test]
    fn deterministic_dedup_containment_and_component_boundaries() {
        let seeds = [(0, 2500), (0, 2500), (10, 500), (2000, 4500), (8000, 11000), (10000, 13000)];
        assert_eq!(windows(&seeds, &[(0, 4500), (8000, 13000)], 3000),
            vec![(0, 2500), (2000, 4500), (8000, 11000), (10000, 13000)]);
    }
}
