//! Interpreting terminal clips: consensus, local realignment, and two-sided
//! insertion breakpoints.
//!
//! A clip's bases say where the read goes next. If they match nearby reference, the
//! read crosses an adjacency with a known far side. If they do not, and clips from
//! the opposite side meet at the same place, sequence absent from the local reference
//! was inserted there. Every rule here applies to all clips alike.

use crate::config::Config;
use crate::error::Result;
use crate::evidence::{Clip, Side};
use crate::reference::RefSource;
use std::collections::{HashMap, HashSet};

/// Clips on one side of one breakpoint.
#[derive(Debug, Clone)]
pub struct ClipCluster<'a> {
    pub tid: i32,
    pub side: Side,
    /// The most common breakpoint position in the cluster.
    pub pos: i64,
    pub clips: Vec<&'a Clip>,
}

/// Group clips by side and position, anchoring each cluster on its first member so
/// that a run of nearby clips cannot chain across a region.
pub fn cluster_clips<'a>(clips: &'a [Clip], radius: i64) -> Vec<ClipCluster<'a>> {
    let mut sorted: Vec<&Clip> = clips.iter().collect();
    sorted.sort_by_key(|c| (c.tid, c.side, c.pos, c.frag));
    let mut out: Vec<ClipCluster<'a>> = Vec::new();
    let mut seed: Option<&Clip> = None;
    for c in sorted {
        let joined =
            seed.is_some_and(|s| s.tid == c.tid && s.side == c.side && c.pos - s.pos <= radius);
        if !joined {
            seed = Some(c);
            out.push(ClipCluster {
                tid: c.tid,
                side: c.side,
                pos: c.pos,
                clips: Vec::new(),
            });
        }
        out.last_mut().expect("pushed above").clips.push(c);
    }
    for cluster in &mut out {
        cluster.pos = modal_pos(&cluster.clips);
    }
    out
}

fn modal_pos(clips: &[&Clip]) -> i64 {
    let mut positions: Vec<i64> = clips.iter().map(|c| c.pos).collect();
    positions.sort_unstable();
    let (mut best, mut best_n, mut i) = (positions[0], 0, 0);
    while i < positions.len() {
        let j = positions[i..].partition_point(|&p| p == positions[i]) + i;
        if j - i > best_n {
            (best, best_n) = (positions[i], j - i);
        }
        i = j;
    }
    best
}

impl ClipCluster<'_> {
    /// Per-position majority of the clips at the modal position, built outward from
    /// the breakpoint. Sequencing errors vote out once two reads overlap.
    pub fn consensus(&self) -> Vec<u8> {
        let at_mode: Vec<&[u8]> = self
            .clips
            .iter()
            .filter(|c| c.pos == self.pos)
            .map(|c| c.seq.as_slice())
            .collect();
        let longest = at_mode.iter().map(|s| s.len()).max().unwrap_or(0);
        let mut out = Vec::with_capacity(longest);
        for i in 0..longest {
            let mut votes = [0u32; 5];
            for s in &at_mode {
                // Left-retained clips start at the breakpoint; right-retained end there.
                let base = match self.side {
                    Side::Left => s.get(i),
                    Side::Right => s.len().checked_sub(i + 1).map(|k| &s[k]),
                };
                if let Some(b) = base {
                    votes[base_index(*b)] += 1;
                }
            }
            let (best, _) = votes
                .iter()
                .enumerate()
                .max_by_key(|(i, v)| (**v, std::cmp::Reverse(*i)))
                .expect("five entries");
            out.push(b"ACGTN"[best]);
        }
        if self.side == Side::Right {
            out.reverse();
        }
        out
    }

    /// Fraction of clip bases covered by an exact k-mer also seen on another
    /// fragment in this cluster. Right clips are oriented out from the breakpoint
    /// just like `consensus`; repeated bases from one fragment never count twice.
    pub fn repeated_payload_share(&self, k: usize) -> f64 {
        if k == 0 || self.clips.len() < 2 {
            return 0.0;
        }
        let clips: Vec<_> = self.clips.iter().collect();
        let total: usize = clips.iter().map(|c| c.seq.len()).sum();
        let mut kmers: HashMap<&[u8], Vec<(usize, usize, u32)>> = HashMap::new();
        for (i, c) in clips.iter().enumerate() {
            if c.seq.len() >= k {
                for start in 0..=c.seq.len() - k {
                    let word = &c.seq[start..start + k];
                    if word.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
                        kmers.entry(word).or_default().push((i, start, c.frag));
                    }
                }
            }
        }
        let mut covered: Vec<Vec<bool>> = clips.iter().map(|c| vec![false; c.seq.len()]).collect();
        for occurrences in kmers.values() {
            let distinct: HashSet<_> = occurrences.iter().map(|&(_, _, frag)| frag).collect();
            if distinct.len() < 2 {
                continue;
            }
            for &(i, start, _) in occurrences {
                covered[i][start..start + k].fill(true);
            }
        }
        let repeated: usize = covered.iter().flatten().filter(|v| **v).count();
        if total == 0 {
            0.0
        } else {
            repeated as f64 / total as f64
        }
    }
}

fn base_index(b: u8) -> usize {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

/// Where a clip's bases lead, on the local reference.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Placement {
    /// Reference `[start, end)` is removed; `end < start` means it is present twice.
    pub start: i64,
    pub end: i64,
}

/// Look for the clip's consensus in the local reference. Hits within the smallest
/// SV size mean the read does not show a large event, so they return nothing even
/// if a further hit exists: in a repeat, the nearest explanation wins.
pub fn realign(
    cluster: &ClipCluster<'_>,
    consensus: &[u8],
    contig: &str,
    reference: &dyn RefSource,
    config: &Config,
) -> Result<Option<Placement>> {
    place(
        cluster.pos,
        cluster.side,
        consensus,
        contig,
        reference,
        config,
    )
}

/// Look for bases hanging off a breakpoint at `pos` in the local reference.
pub fn place(
    pos: i64,
    side: Side,
    consensus: &[u8],
    contig: &str,
    reference: &dyn RefSource,
    config: &Config,
) -> Result<Option<Placement>> {
    let seed_len = config.realign_seed as usize;
    if consensus.len() < seed_len {
        return Ok(None);
    }
    let window = config.realign_window as i64;
    let from = (pos - window).max(0);
    let seq = reference.fetch(contig, from as u64, (pos + window) as u64)?;
    let allowed = (consensus.len() as f64 * config.realign_max_mismatch).floor() as usize;

    // Fewest mismatches first, then nearest: a placement that only fits through
    // mismatches is what an aligner's overextension past a junction looks like.
    let mut best: Option<i64> = None;
    let mut best_rank = (usize::MAX, i64::MAX);
    if seq.len() >= consensus.len() {
        for i in 0..=seq.len() - consensus.len() {
            let window_seq = &seq[i..i + consensus.len()];
            // Seed at the end nearest the breakpoint, then check the whole clip.
            let seeded = match side {
                Side::Left => window_seq[..seed_len] == consensus[..seed_len],
                Side::Right => {
                    window_seq[window_seq.len() - seed_len..]
                        == consensus[consensus.len() - seed_len..]
                }
            };
            if !seeded {
                continue;
            }
            let mismatches = window_seq
                .iter()
                .zip(consensus)
                .filter(|(a, b)| a != b)
                .count();
            if mismatches > allowed {
                continue;
            }
            // The far edge of the adjacency on the reference.
            let far = match side {
                Side::Left => from + i as i64,
                Side::Right => from + (i + consensus.len()) as i64,
            };
            let rank = (mismatches, (far - pos).abs());
            if rank < best_rank {
                best_rank = rank;
                best = Some(far);
            }
        }
    }
    let Some(far) = best else {
        return Ok(None);
    };
    if best_rank.1 < i64::from(config.min_sv_len) {
        return Ok(None);
    }
    Ok(Some(match side {
        Side::Left => Placement {
            start: pos,
            end: far,
        },
        Side::Right => Placement {
            start: far,
            end: pos,
        },
    }))
}

/// Join a left-anchored and a right-anchored consensus if they overlap: then the
/// whole inserted sequence is known.
pub fn assemble_insertion(left: &[u8], right: &[u8], min_overlap: usize) -> Option<Vec<u8>> {
    let longest = left.len().min(right.len());
    for overlap in (min_overlap..=longest).rev() {
        let (a, b) = (&left[left.len() - overlap..], &right[..overlap]);
        let mismatches = a.iter().zip(b).filter(|(x, y)| x != y).count();
        if mismatches * 20 <= overlap {
            let mut out = left.to_vec();
            out.extend_from_slice(&right[overlap..]);
            return Some(out);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::MemoryRef;
    use std::collections::HashMap;

    fn clip(pos: i64, side: Side, seq: &[u8], frag: u32) -> Clip {
        Clip {
            tid: 0,
            pos,
            side,
            seq: seq.to_vec(),
            frag,
        }
    }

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
    fn consensus_votes_out_an_error_and_keeps_the_longest_clip() {
        let clips = [
            clip(100, Side::Left, b"ACGTACGT", 0),
            clip(100, Side::Left, b"ACTTAC", 1),
            clip(100, Side::Left, b"ACGTA", 2),
        ];
        let c = cluster_clips(&clips, 10);
        assert_eq!(c.len(), 1);
        assert_eq!(c[0].consensus(), b"ACGTACGT");

        let clips = [
            clip(100, Side::Right, b"TTACGT", 0),
            clip(100, Side::Right, b"ACTT", 1),
            clip(100, Side::Right, b"ACGT", 2),
        ];
        let c = cluster_clips(&clips, 10);
        assert_eq!(
            c[0].consensus(),
            b"TTACGT",
            "right-side clips align at their ends"
        );
    }

    #[test]
    fn repeated_payload_requires_an_independent_fragment() {
        let clips = [
            clip(100, Side::Left, b"ACGTACGTACGTACGTACGTACGT", 1),
            clip(100, Side::Left, b"ACGTACGTACGTACGTACGTACGT", 2),
        ];
        let c = cluster_clips(&clips, 0);
        assert_eq!(c[0].repeated_payload_share(21), 1.0);

        let duplicates = [clips[0].clone(), clips[0].clone()];
        let c = cluster_clips(&duplicates, 0);
        assert_eq!(c[0].repeated_payload_share(21), 0.0);

        let unrelated = [
            clip(100, Side::Left, b"ACGTACGTACGTACGTACGTACGT", 1),
            clip(100, Side::Left, b"TTTTCCCCAAAAGGGGTTTTCCCC", 2),
        ];
        let c = cluster_clips(&unrelated, 0);
        assert_eq!(c[0].repeated_payload_share(21), 0.0);

        let shifted = [
            clip(100, Side::Left, b"ACGTACGTACGTACGTACGTACGT", 1),
            clip(102, Side::Left, b"ACGTACGTACGTACGTACGTACGT", 2),
        ];
        let c = cluster_clips(&shifted, 5);
        assert_eq!(c.len(), 1);
        assert_eq!(c[0].repeated_payload_share(21), 1.0);

        let ambiguous = [
            clip(100, Side::Left, b"NNNNNNNNNNNNNNNNNNNNNNNN", 1),
            clip(100, Side::Left, b"NNNNNNNNNNNNNNNNNNNNNNNN", 2),
        ];
        let c = cluster_clips(&ambiguous, 0);
        assert_eq!(c[0].repeated_payload_share(21), 0.0);
    }

    #[test]
    fn clusters_do_not_chain() {
        let clips: Vec<Clip> = (0..30)
            .map(|i| clip(i * 8, Side::Left, b"ACGT", i as u32))
            .collect();
        assert!(cluster_clips(&clips, 10).len() > 10);
    }

    fn config() -> Config {
        Config::default()
    }

    fn reference(seq: &[u8]) -> MemoryRef {
        MemoryRef(HashMap::from([("c".to_owned(), seq.to_vec())]))
    }

    #[test]
    fn realignment_finds_both_sides_of_a_deletion() {
        let seq = random(5_000, 1);
        let r = reference(&seq);
        // Sample: reference up to 1000, then from 1500.
        let right_clip = seq[1500..1530].to_vec();
        let clips = [clip(1000, Side::Left, &right_clip, 0)];
        let c = cluster_clips(&clips, 10);
        let p = realign(&c[0], &c[0].consensus(), "c", &r, &config()).unwrap();
        assert_eq!(
            p,
            Some(Placement {
                start: 1000,
                end: 1500
            })
        );

        let left_clip = seq[970..1000].to_vec();
        let clips = [clip(1500, Side::Right, &left_clip, 0)];
        let c = cluster_clips(&clips, 10);
        let p = realign(&c[0], &c[0].consensus(), "c", &r, &config()).unwrap();
        assert_eq!(
            p,
            Some(Placement {
                start: 1000,
                end: 1500
            })
        );
    }

    #[test]
    fn upstream_hit_means_duplicated_sequence() {
        let seq = random(5_000, 2);
        let r = reference(&seq);
        let clips = [clip(2000, Side::Left, &seq[1800..1830], 0)];
        let c = cluster_clips(&clips, 10);
        let p = realign(&c[0], &c[0].consensus(), "c", &r, &config()).unwrap();
        assert_eq!(
            p,
            Some(Placement {
                start: 2000,
                end: 1800
            })
        );
    }

    #[test]
    fn inserted_sequence_has_no_placement_and_short_clips_are_not_searched() {
        let seq = random(5_000, 3);
        let r = reference(&seq);
        let foreign = random(40, 99);
        let clips = [clip(2000, Side::Left, &foreign, 0)];
        let c = cluster_clips(&clips, 10);
        assert_eq!(
            realign(&c[0], &c[0].consensus(), "c", &r, &config()).unwrap(),
            None
        );

        let clips = [clip(1000, Side::Left, &seq[1500..1510], 0)];
        let c = cluster_clips(&clips, 10);
        assert_eq!(
            realign(&c[0], &c[0].consensus(), "c", &r, &config()).unwrap(),
            None
        );
    }

    #[test]
    fn a_nearby_hit_beats_a_distant_one() {
        // A short tandem context: the clip matches right at the breakpoint and also far
        // away. The near hit means no large event is shown.
        let mut seq = random(5_000, 4);
        let unit = seq[2000..2030].to_vec();
        seq[3500..3530].copy_from_slice(&unit);
        let r = reference(&seq);
        let clips = [clip(2000, Side::Left, &unit, 0)];
        let c = cluster_clips(&clips, 10);
        assert_eq!(
            realign(&c[0], &c[0].consensus(), "c", &r, &config()).unwrap(),
            None
        );
    }

    #[test]
    fn insertion_assembly_needs_real_overlap() {
        let ins = random(120, 5);
        let joined = assemble_insertion(&ins[..80], &ins[50..], 15).unwrap();
        assert_eq!(joined, ins);
        assert_eq!(assemble_insertion(&random(50, 6), &random(50, 7), 15), None);
    }
}
