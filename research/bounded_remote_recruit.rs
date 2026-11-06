//! Experimental bounded, sequence-based recruitment for assembly.
//!
//! This module is intentionally not wired into calling. Input seeds must be novel,
//! reference-oriented terminal contig k-mers; source records may come from any retained
//! read pool. A source index identifies a record, not a fragment or a read end.
use std::collections::{HashMap, HashSet};

const K: usize = 31;
const MAX_SEEDS: usize = 8192;
const MAX_LOCI_PER_SEED: usize = 8;
const MAX_POSTINGS: usize = 64;
const MAX_READ_LEN: usize = 4096;
const MAX_READS_PER_LOCUS: usize = 256;
const MAX_BASES_PER_LOCUS: usize = 100_000;

pub struct Source<'a> {
    pub frag: u32,
    pub seq: &'a [u8],
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Recruited {
    pub source: usize,
    pub reverse: bool,
}

#[derive(Default, Debug)]
pub struct Stats {
    pub seed_limit_exceeded: bool,
    pub saturated_seeds: usize,
    pub saturated_loci: usize,
    pub oversized_sources: usize,
}

// Use only uppercase unambiguous bases; comparing canonical k-mers also records
// whether the original is reverse-complemented relative to the canonical form.
fn canonical(s: &[u8]) -> Option<([u8; K], bool)> {
    if s.len() != K {
        return None;
    }
    let mut a = [0; K];
    let mut b = [0; K];
    for i in 0..K {
        a[i] = s[i];
        b[K - 1 - i] = match s[i] {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => return None,
        };
    }
    if a <= b {
        Some((a, false))
    } else {
        Some((b, true))
    }
}
fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}
fn identity(frag: u32, seq: &[u8]) -> (u32, Vec<u8>) {
    let rc = revcomp(seq);
    (
        frag,
        if seq <= rc.as_slice() {
            seq.to_vec()
        } else {
            rc
        },
    )
}
#[derive(Default)]
struct Seed {
    // Locus and seed orientation, relative to its canonical sequence.
    destinations: Vec<(usize, bool)>,
    // Source and orientation relative to canonical seed; 3 denotes conflicting hits.
    postings: Vec<(usize, u8)>,
    saturated: bool,
}

/// Return one list per locus. All caps fail closed: the affected seed or entire
/// locus is dropped. `local` identifies all sequences already in each assembly;
/// source IDs remain intact through recruitment so callers can recover provenance.
/// No mate is added unless it independently matches an eligible seed.
pub fn recruit(
    seeds: &[(usize, Vec<u8>)],
    sources: &[Source<'_>],
    local: &[Vec<Source<'_>>],
) -> (Vec<Vec<Recruited>>, Stats) {
    let mut stats = Stats::default();
    let mut result = vec![Vec::new(); local.len()];
    let mut index: HashMap<[u8; K], Seed> = HashMap::new();
    for (locus, seq) in seeds {
        if *locus >= local.len() {
            continue;
        }
        let Some((key, flip)) = canonical(seq) else {
            continue;
        };
        if !index.contains_key(&key) && index.len() == MAX_SEEDS {
            stats.seed_limit_exceeded = true;
            return (result, stats);
        }
        let entry = index.entry(key).or_default();
        if entry.saturated {
            continue;
        }
        if !entry.destinations.contains(&(*locus, flip)) {
            entry.destinations.push((*locus, flip));
            if entry.destinations.len() > MAX_LOCI_PER_SEED {
                entry.saturated = true;
                entry.destinations.clear();
            }
        }
    }
    for (source, read) in sources.iter().enumerate() {
        if read.seq.len() > MAX_READ_LEN {
            stats.oversized_sources += 1;
            continue;
        }
        let mut hits = HashMap::<[u8; K], u8>::new();
        for w in read.seq.windows(K) {
            let Some((key, flip)) = canonical(w) else {
                continue;
            };
            if index.get(&key).is_some_and(|e| !e.saturated) {
                *hits.entry(key).or_default() |= if flip { 2 } else { 1 };
            }
        }
        for (key, orientation) in hits {
            let entry = index.get_mut(&key).unwrap();
            if entry.saturated {
                continue;
            }
            if entry.postings.len() == MAX_POSTINGS {
                entry.saturated = true;
                entry.postings.clear();
            } else {
                entry.postings.push((source, orientation));
            }
        }
    }
    stats.saturated_seeds = index.values().filter(|s| s.saturated).count();
    // Bound each locus while building candidates, not only after collecting them.
    let mut candidates: Vec<HashMap<usize, u8>> =
        (0..local.len()).map(|_| HashMap::new()).collect();
    let mut saturated = vec![false; local.len()];
    for entry in index.values().filter(|s| !s.saturated) {
        for &(locus, seed_flip) in &entry.destinations {
            if saturated[locus] {
                continue;
            }
            for &(source, orientation) in &entry.postings {
                let relative = if seed_flip {
                    ((orientation & 1) << 1) | ((orientation & 2) >> 1)
                } else {
                    orientation
                };
                let c = &mut candidates[locus];
                if !c.contains_key(&source) && c.len() == MAX_READS_PER_LOCUS {
                    saturated[locus] = true;
                    c.clear();
                    break;
                }
                *c.entry(source).or_default() |= relative;
            }
        }
    }
    for (locus, candidates) in candidates.into_iter().enumerate() {
        if saturated[locus] {
            stats.saturated_loci += 1;
            continue;
        }
        let mut seen: HashSet<_> = local[locus]
            .iter()
            .map(|s| identity(s.frag, s.seq))
            .collect();
        let mut entries: Vec<_> = candidates.into_iter().collect();
        entries.sort_unstable_by_key(|&(source, _)| source);
        let mut bases = 0usize;
        for (source, orientation) in entries {
            if orientation == 3 {
                continue;
            }
            let read = &sources[source];
            if !seen.insert(identity(read.frag, read.seq)) {
                continue;
            }
            bases += read.seq.len();
            if bases > MAX_BASES_PER_LOCUS {
                result[locus].clear();
                stats.saturated_loci += 1;
                break;
            }
            result[locus].push(Recruited {
                source,
                reverse: orientation == 2,
            });
        }
    }
    (result, stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    const SEQ: &[u8] = b"ACGTCAGTACGATCGATGCTAGCTAGGTCAC";
    fn source(frag: u32, seq: &[u8]) -> Source<'_> {
        Source { frag, seq }
    }
    #[test]
    fn strands_and_duplicate_pools_keep_source_identity() {
        let rc = revcomp(SEQ);
        let sources = [
            source(1, SEQ),
            source(1, &rc),
            source(2, &rc),
            source(3, SEQ),
        ];
        let local = vec![vec![source(3, &rc)]];
        let (got, _) = recruit(&[(0, SEQ.to_vec())], &sources, &local);
        assert_eq!(
            got[0],
            [
                Recruited {
                    source: 0,
                    reverse: false
                },
                Recruited {
                    source: 2,
                    reverse: true
                }
            ]
        );
    }
    #[test]
    fn conflicting_orientations_are_rejected() {
        let mut both = SEQ.to_vec();
        both.extend(revcomp(SEQ));
        let (got, _) = recruit(&[(0, SEQ.to_vec())], &[source(1, &both)], &[vec![]]);
        assert!(got[0].is_empty());
    }
    #[test]
    fn saturated_seed_is_dropped_retroactively() {
        let sources: Vec<_> = (0..=MAX_POSTINGS as u32).map(|i| source(i, SEQ)).collect();
        let (got, stats) = recruit(&[(0, SEQ.to_vec())], &sources, &[vec![]]);
        assert!(got[0].is_empty());
        assert_eq!(stats.saturated_seeds, 1);
    }
    #[test]
    fn shared_seed_saturation_drops_every_locus() {
        let seeds: Vec<_> = (0..=MAX_LOCI_PER_SEED).map(|i| (i, SEQ.to_vec())).collect();
        let local = (0..=MAX_LOCI_PER_SEED).map(|_| vec![]).collect::<Vec<_>>();
        let (got, stats) = recruit(&seeds, &[source(1, SEQ)], &local);
        assert!(got.iter().all(Vec::is_empty));
        assert_eq!(stats.saturated_seeds, 1);
    }
    #[test]
    fn invalid_seeds_and_oversized_reads_are_skipped() {
        let oversized = vec![b'A'; MAX_READ_LEN + 1];
        let (got, stats) = recruit(&[(0, vec![b'N'; K])], &[source(1, &oversized)], &[vec![]]);
        assert!(got[0].is_empty());
        assert_eq!(stats.oversized_sources, 1);
    }
    #[test]
    fn per_locus_read_limit_drops_the_whole_locus() {
        let seqs: Vec<Vec<u8>> = (0..=MAX_READS_PER_LOCUS)
            .map(|i| {
                let mut seq = vec![b'A'; K];
                let mut n = i;
                for base in seq.iter_mut().take(8) {
                    *base = b"ACGT"[n % 4];
                    n /= 4;
                }
                seq
            })
            .collect();
        let seeds: Vec<_> = seqs.iter().map(|s| (0, s.clone())).collect();
        let sources: Vec<_> = seqs
            .iter()
            .enumerate()
            .map(|(i, s)| source(i as u32, s))
            .collect();
        let (got, stats) = recruit(&seeds, &sources, &[vec![]]);
        assert!(got[0].is_empty());
        assert_eq!(stats.saturated_loci, 1);
    }
    #[test]
    fn base_limit_drops_the_whole_locus() {
        let mut seq = SEQ.to_vec();
        seq.resize(MAX_READ_LEN, b'N');
        let sources: Vec<_> = (0..25).map(|i| source(i, &seq)).collect();
        let (got, stats) = recruit(&[(0, SEQ.to_vec())], &sources, &[vec![]]);
        assert!(got[0].is_empty());
        assert_eq!(stats.saturated_loci, 1);
    }
}
