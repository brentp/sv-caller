//! Conservative 31-mer error correction for assembly input only.
//!
//! Do not use the returned reads for likelihoods, fragment support, placement, or allele
//! scoring. Compute proposals against the complete original read set and apply them only to
//! the assembly copy. This deliberately corrects only isolated substitution errors with
//! independent local evidence; it does not repair indels or reads with ambiguous contexts.
use crate::fasthash::HashMap;

use crate::evidence::FragId;

const K: usize = 31;
const MAX_READ_LEN: usize = 1_000;
const MAX_TOTAL_BASES: usize = 2_000_000;
const BASES: [u8; 4] = *b"ACGT";

#[derive(Clone, Copy, Default)]
struct Support {
    ids: [FragId; 3],
    len: u8,
}

impl Support {
    fn add(&mut self, id: FragId) {
        if self.ids[..usize::from(self.len)].contains(&id) || self.len == 3 {
            return;
        }
        self.ids[usize::from(self.len)] = id;
        self.len += 1;
    }
}

#[inline]
fn base_code(b: u8) -> Option<u64> {
    match b.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

#[inline]
fn encode(seq: &[u8]) -> Option<u64> {
    let mut word = 0u64;
    for &b in seq {
        word = (word << 2) | base_code(b)?;
    }
    Some(word)
}

/// Return assembly copies with only well-supported isolated substitutions corrected.
/// Work and memory are bounded: overlong reads or oversized batches are returned unchanged.
pub(crate) fn correct_assembly_reads(reads: &[(FragId, &[u8])]) -> Vec<Vec<u8>> {
    let total: usize = reads.iter().map(|(_, r)| r.len()).sum();
    if total > MAX_TOTAL_BASES || reads.iter().any(|(_, r)| r.len() > MAX_READ_LEN) {
        return reads.iter().map(|(_, r)| r.to_vec()).collect();
    }

    // Each encoded word records at most three *distinct fragments*. Repeated observations
    // within a fragment, including duplicate read records, never manufacture support.
    let mut support: HashMap<u64, Support> = HashMap::default();
    for &(frag, read) in reads {
        if read.len() < K {
            continue;
        }
        for start in 0..=read.len() - K {
            if let Some(word) = encode(&read[start..start + K]) {
                support.entry(word).or_default().add(frag);
            }
        }
    }

    reads
        .iter()
        .map(|&(_, read)| {
            if read.len() < K {
                return read.to_vec();
            }
            let mut protected = vec![false; read.len()];
            let mut votes = vec![[0u8; 4]; read.len()];

            // Establish every protected base before searching substitutions. Votes
            // on these bases can never be applied, so avoid their 3*K hash probes.
            // All words and support still come from the original reads.
            let words: Vec<_> = (0..=read.len() - K)
                .filter_map(|start| {
                    let word = encode(&read[start..start + K])?;
                    Some((start, word, support.get(&word).map_or(0, |s| s.len)))
                })
                .collect();
            for &(start, _, n) in &words {
                if n >= 2 {
                    protected[start..start + K].fill(true);
                }
            }
            for (start, word, n) in words {
                if n != 1 {
                    continue;
                }

                for offset in 0..K {
                    let pos = start + offset;
                    if protected[pos] {
                        continue;
                    }
                    let Some(old) = base_code(read[pos]) else {
                        continue;
                    };
                    let shift = 2 * (K - 1 - offset);
                    let mask = 3u64 << shift;
                    for (alt, vote) in votes[pos].iter_mut().enumerate() {
                        if alt as u64 == old {
                            continue;
                        }
                        let candidate = (word & !mask) | ((alt as u64) << shift);
                        if support.get(&candidate).is_some_and(|s| s.len >= 3) {
                            *vote = vote.saturating_add(1);
                        }
                    }
                }
            }

            let mut corrected = read.to_vec();
            for pos in 0..read.len() {
                if protected[pos] {
                    continue;
                }
                let mut winner = None;
                let mut ambiguous = false;
                for (alt, &count) in votes[pos].iter().enumerate() {
                    if count >= 3 {
                        if winner.is_some() {
                            ambiguous = true;
                            break;
                        }
                        winner = Some(alt);
                    }
                }
                if !ambiguous && let Some(alt) = winner {
                    corrected[pos] = BASES[alt];
                }
            }
            corrected
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn template(n: usize) -> Vec<u8> {
        // Deterministic high-complexity sequence, without relying on external RNG crates.
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                BASES[(x & 3) as usize]
            })
            .collect()
    }

    fn altered(seq: &[u8], pos: usize, base: u8) -> Vec<u8> {
        let mut out = seq.to_vec();
        out[pos] = base;
        out
    }

    #[test]
    fn corrects_an_isolated_substitution_error() {
        let reference = template(90);
        let p = 45;
        let error = if reference[p] == b'A' { b'C' } else { b'A' };
        let bad = altered(&reference, p, error);
        let owned = [
            reference.clone(),
            reference.clone(),
            reference.clone(),
            bad.clone(),
        ];
        let input: Vec<_> = owned
            .iter()
            .enumerate()
            .map(|(i, r)| (i as FragId, r.as_slice()))
            .collect();
        let corrected = correct_assembly_reads(&input);
        assert_eq!(corrected[3], reference);
        assert_eq!(owned[3], bad); // caller's original sequence is untouched
    }

    #[test]
    fn preserves_an_alternate_haplotype_with_two_fragments() {
        let reference = template(90);
        let p = 45;
        let alt_base = if reference[p] == b'A' { b'C' } else { b'A' };
        let alternate = altered(&reference, p, alt_base);
        let owned = [
            reference.clone(),
            reference.clone(),
            reference.clone(),
            alternate.clone(),
            alternate.clone(),
        ];
        let input: Vec<_> = owned
            .iter()
            .enumerate()
            .map(|(i, r)| (i as FragId, r.as_slice()))
            .collect();
        let corrected = correct_assembly_reads(&input);
        assert_eq!(corrected[3], alternate);
        assert_eq!(corrected[4], alternate);
    }

    #[test]
    fn leaves_ambiguous_supported_alternatives_unchanged() {
        let reference = template(90);
        let p = 45;
        let original = reference[p];
        let first = BASES.iter().copied().find(|&b| b != original).unwrap();
        let second = BASES
            .iter()
            .copied()
            .find(|&b| b != original && b != first)
            .unwrap();
        let target = altered(&reference, p, original); // target base has only one-fragment words below
        let first_hap = altered(&reference, p, first);
        let second_hap = altered(&reference, p, second);
        let mut owned = vec![target.clone()];
        owned.extend([first_hap.clone(), first_hap.clone(), first_hap]);
        owned.extend([second_hap.clone(), second_hap.clone(), second_hap]);
        let input: Vec<_> = owned
            .iter()
            .enumerate()
            .map(|(i, r)| (i as FragId, r.as_slice()))
            .collect();
        let corrected = correct_assembly_reads(&input);
        assert_eq!(corrected[0], target);
    }

    #[test]
    fn duplicate_records_from_one_fragment_do_not_create_support() {
        let reference = template(90);
        let p = 45;
        let error = if reference[p] == b'A' { b'C' } else { b'A' };
        let bad = altered(&reference, p, error);
        // The corrected words have support from only two distinct IDs; repeat records for
        // the first fragment must not satisfy the three-fragment candidate threshold.
        let owned = [
            reference.clone(),
            reference.clone(),
            reference.clone(),
            bad.clone(),
        ];
        let ids = [7, 7, 8, 9];
        let input: Vec<_> = owned
            .iter()
            .zip(ids)
            .map(|(r, id)| (id, r.as_slice()))
            .collect();
        let corrected = correct_assembly_reads(&input);
        assert_eq!(corrected[3], bad);
    }
}
