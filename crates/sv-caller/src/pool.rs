//! Recruiting reads from inside a long insertion, wherever they mapped.
//!
//! A read drawn from deep inside an insertion has no mate on either flank. It lands on
//! some similar sequence elsewhere, or nowhere, so nothing about its position says it
//! belongs at the insertion. Its bases do: it overlaps the bases an assembly could not
//! place. So the bases that leave the reference at a locus are followed through reads
//! the reference does not explain, and through their mates, until nothing new turns up.
//!
//! The same walk through a high-copy repeat would gather every copy in the genome, so a
//! k-mer found in too many reads recruits nothing. Whatever is recruited only proposes an
//! allele: fragments placed on the contig must bridge it, and reads must then fit it.
//!
//! The index here holds every k-mer of every pooled read, which suits a test panel. A
//! whole genome's pool is far larger, and would need a sampled index or a filtering pass.

use std::collections::VecDeque;

use crate::fasthash::{HashMap, HashSet};

use crate::assemble::reverse_complement;
use crate::bam::{Alignment, REVERSE};
use crate::evidence::FragId;

/// k-mer size linking reads. Long enough to be specific, short enough to survive an
/// overlap between reads at ordinary depth.
const K: usize = 31;
const MASK: u64 = (1 << (2 * K)) - 1;

/// A read with no reliable place on the reference.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PoolRead {
    /// As sequenced, whatever strand it was placed on.
    pub seq: Vec<u8>,
    pub frag: FragId,
}

impl PoolRead {
    pub fn new(a: &Alignment, frag: FragId) -> Self {
        let seq = if a.has(REVERSE) {
            reverse_complement(&a.seq)
        } else {
            a.seq.clone()
        };
        Self { seq, frag }
    }
}

/// Each k-mer of `seq`, as its position, forward code and reverse-complement code.
fn codes(seq: &[u8]) -> impl Iterator<Item = (usize, u64, u64)> + '_ {
    let (mut fw, mut rc, mut run) = (0u64, 0u64, 0usize);
    seq.iter().enumerate().filter_map(move |(i, b)| {
        let code = match b {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => {
                run = 0;
                return None;
            }
        };
        fw = ((fw << 2) | code) & MASK;
        rc = (rc >> 2) | ((3 - code) << (2 * (K - 1)));
        run += 1;
        (run >= K).then(|| (i + 1 - K, fw, rc))
    })
}

/// Reads by the k-mers they hold, on either strand.
pub struct PoolIndex<'a> {
    reads: &'a [PoolRead],
    /// Canonical k-mer to the reads holding it, on either strand, as `read << 1 | forward`.
    kmers: HashMap<u64, Vec<u32>>,
    /// Reads of each fragment.
    frags: HashMap<FragId, Vec<u32>>,
}

impl<'a> PoolIndex<'a> {
    pub fn new(reads: &'a [PoolRead], max_kmer_reads: usize) -> Self {
        let mut kmers: HashMap<u64, Vec<u32>> = HashMap::default();
        let mut frags: HashMap<FragId, Vec<u32>> = HashMap::default();
        for (i, r) in reads.iter().enumerate() {
            frags.entry(r.frag).or_default().push(i as u32);
            for (_, fw, rc) in codes(&r.seq) {
                let hit = (i as u32) << 1 | u32::from(fw <= rc);
                let list = kmers.entry(fw.min(rc)).or_default();
                if list.last() != Some(&hit) {
                    list.push(hit);
                }
            }
        }
        // Emptied rather than removed: too common is not the same as unseen, but neither
        // recruits anything.
        for list in kmers.values_mut() {
            if list.len() > max_kmer_reads {
                *list = Vec::new();
            }
        }
        Self {
            reads,
            kmers,
            frags,
        }
    }

    /// Reads reachable from the bases of `seeds` that `window` lacks, oriented along the
    /// seeds. Links through a read and its mate.
    pub fn recruit<'s>(
        &self,
        seeds: impl Iterator<Item = &'s [u8]>,
        window: &[u8],
        max_reads: usize,
    ) -> Vec<(FragId, Vec<u8>)> {
        if self.reads.is_empty() {
            return Vec::new();
        }
        let local: HashSet<u64> = codes(window).map(|(_, fw, rc)| fw.min(rc)).collect();
        // Every k-mer met so far, on the strand of the seeds.
        let mut along: HashSet<u64> = HashSet::default();
        let mut visited: HashSet<u64> = HashSet::default();
        let mut placed: HashSet<u32> = HashSet::default();
        let mut pending: VecDeque<Vec<u8>> = seeds.map(<[u8]>::to_vec).collect();
        let mut out = Vec::new();
        while let Some(seq) = pending.pop_front() {
            for (_, fw, _) in codes(&seq) {
                along.insert(fw);
            }
            for (_, fw, rc) in codes(&seq) {
                let canonical = fw.min(rc);
                if local.contains(&canonical) || !visited.insert(canonical) {
                    continue;
                }
                let Some(hits) = self.kmers.get(&canonical) else {
                    continue;
                };
                for &hit in hits {
                    if out.len() >= max_reads {
                        return out;
                    }
                    let read = hit >> 1;
                    if !placed.insert(read) {
                        continue;
                    }
                    let same = self.runs_along(read, &along);
                    self.take(read, same, &mut out, &mut pending);
                    // The mate lies on the other strand of the same fragment.
                    let frag = self.reads[read as usize].frag;
                    for &mate in &self.frags[&frag] {
                        if placed.insert(mate) {
                            self.take(mate, !same, &mut out, &mut pending);
                        }
                    }
                }
            }
        }
        out
    }

    /// Whether a read as sequenced runs along the seeds. Decided by all its k-mers: one
    /// shared k-mer can be low-complexity or part of an inverted copy, and a read taken
    /// the wrong way round would pass its strand on to every read reached through it.
    fn runs_along(&self, read: u32, along: &HashSet<u64>) -> bool {
        let (mut same, mut opposite) = (0, 0);
        for (_, fw, rc) in codes(&self.reads[read as usize].seq) {
            same += usize::from(along.contains(&fw));
            opposite += usize::from(along.contains(&rc));
        }
        same >= opposite
    }

    fn take(
        &self,
        read: u32,
        same: bool,
        out: &mut Vec<(FragId, Vec<u8>)>,
        pending: &mut VecDeque<Vec<u8>>,
    ) {
        let r = &self.reads[read as usize];
        let seq = if same {
            r.seq.clone()
        } else {
            reverse_complement(&r.seq)
        };
        out.push((r.frag, seq.clone()));
        pending.push_back(seq);
    }
}

/// Fragments of ordinary length, placed on `contig`, over the weakest base of `[from, to)`.
///
/// A walk can join two similar copies, or lose the copies between them, and every read
/// still fits one side or the other. A fragment reaches further than a read: placed by
/// the bases that occur once in the contig, its two reads lie about one fragment length
/// apart only if the sequence between them is really that long. Where no such fragment
/// crosses a base, the contig is unsupported there: either it is wrong, or a repeat
/// longer than a fragment hides what lies across it. Its length is then unknown.
pub fn bridging_fragments(
    contig: &[u8],
    reads: &[(FragId, &[u8])],
    (from, to): (usize, usize),
    span_range: (i64, i64),
    max_mismatch: f64,
) -> u32 {
    let mut places: HashMap<u64, Option<usize>> = HashMap::default();
    for (p, fw, _) in codes(contig) {
        places
            .entry(fw)
            .and_modify(|e| *e = None)
            .or_insert(Some(p));
    }
    // A read's place, if the k-mers occurring once in the contig agree on one, and it fits.
    let place = |seq: &[u8]| -> Option<(i64, i64)> {
        let mut diagonal = None;
        for (q, fw, _) in codes(seq) {
            let Some(&Some(p)) = places.get(&fw) else {
                continue;
            };
            let d = p as i64 - q as i64;
            if diagonal.is_some_and(|x| x != d) {
                return None;
            }
            diagonal = Some(d);
        }
        let d = diagonal?;
        let end = d + seq.len() as i64;
        if d < 0 || end > contig.len() as i64 {
            return None;
        }
        let bases = &contig[d as usize..end as usize];
        let wrong = bases.iter().zip(seq).filter(|(a, b)| a != b).count();
        (wrong as f64 <= seq.len() as f64 * max_mismatch).then_some((d, end))
    };
    let mut seen: HashSet<(FragId, &[u8])> = HashSet::default();
    let mut extents: HashMap<FragId, (i64, i64, u32)> = HashMap::default();
    for &(frag, seq) in reads {
        if !seen.insert((frag, seq)) {
            continue;
        }
        if let Some((a, b)) = place(seq) {
            let e = extents.entry(frag).or_insert((a, b, 0));
            e.0 = e.0.min(a);
            e.1 = e.1.max(b);
            e.2 += 1;
        }
    }
    // Coverage by a difference array over the contig. A fragment that merely stops at a
    // base does not cross it, so each must reach a k-mer beyond on both sides.
    let mut delta = vec![0i32; contig.len() + 1];
    for &(a, b, n) in extents.values() {
        let span = b - a;
        if n == 2 && span >= span_range.0.max(2 * K as i64) && span <= span_range.1 {
            delta[a as usize + K] += 1;
            delta[b as usize - K] -= 1;
        }
    }
    let mut depth = 0;
    let mut weakest = i32::MAX;
    for (i, d) in delta.iter().enumerate().take(to.min(contig.len())) {
        depth += d;
        if i >= from {
            weakest = weakest.min(depth);
        }
    }
    if weakest == i32::MAX {
        0
    } else {
        weakest as u32
    }
}

/// An allele read from a contig's flanks. Coordinates are on the window.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AnchoredAllele {
    pub start: i64,
    pub end: i64,
    pub alt: Vec<u8>,
    /// Where the allele's differing bases lie on the contig.
    pub on_contig: (usize, usize),
}

/// The allele a contig spells between its two flanks, found by k-mers unique in `window`
/// rather than by aligning, since a gap of many kilobases is out of reach of the aligner.
/// The contig must leave at most `max_free` bases unplaced at each end. Returns the
/// replaced range of `window`, its replacement, and the range of `contig` that replaces
/// it. Only a gain counts: bases that are missing need no reads recruited to explain
/// them, so a loss here is a walk that jumped between similar copies.
pub fn anchored_allele(
    contig: &[u8],
    window: &[u8],
    min_change: i64,
    max_free: usize,
) -> Option<AnchoredAllele> {
    let mut positions: HashMap<u64, Option<usize>> = HashMap::default();
    for (p, fw, _) in codes(window) {
        positions
            .entry(fw)
            .and_modify(|e| *e = None)
            .or_insert(Some(p));
    }
    // (contig position, diagonal) of each k-mer with one place in the window.
    let hits: Vec<(usize, i64)> = codes(contig)
        .filter_map(|(q, fw, _)| {
            let p = (*positions.get(&fw)?)?;
            Some((q, p as i64 - q as i64))
        })
        .collect();
    let (&(first_q, left), &(last_q, right)) = (hits.first()?, hits.last()?);
    if left == right || first_q > max_free || contig.len() - (last_q + K) > max_free {
        return None;
    }
    let at = |q: usize, d: i64| -> Option<u8> {
        window.get(usize::try_from(q as i64 + d).ok()?).copied()
    };
    // The left flank runs through the last k-mer on its diagonal, then as far as bases agree.
    let (from_left, _) = hits.iter().rfind(|h| h.1 == left)?;
    let mut q0 = from_left + K;
    while q0 < contig.len() && at(q0, left) == Some(contig[q0]) {
        q0 += 1;
    }
    let (from_right, _) = hits.iter().find(|h| h.1 == right)?;
    let mut q1 = *from_right;
    while q1 > 0 && at(q1 - 1, right) == Some(contig[q1 - 1]) {
        q1 -= 1;
    }
    // Bases both flanks claim belong to the left one.
    q1 = q1.max(q0);
    let r0 = q0 as i64 + left;
    let r1 = q1 as i64 + right;
    let mid = &contig[q0..q1];
    let (start, end, alt) = if r1 >= r0 {
        (r0, r1, mid.to_vec())
    } else {
        // The contig returns to bases it has already passed: those are present twice.
        let mut alt = mid.to_vec();
        alt.extend_from_slice(window.get(r1 as usize..r0 as usize)?);
        (r0, r0, alt)
    };
    let change = alt.len() as i64 - (end - start);
    (change >= min_change).then_some(AnchoredAllele {
        start,
        end,
        alt,
        on_contig: (q0, q1),
    })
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

    /// Paired reads tiled over `seq`: 100 bp reads from 250 bp fragments, stored as
    /// sequenced, so the second read of each pair is on the other strand.
    fn pairs(seq: &[u8], step: usize) -> Vec<PoolRead> {
        let mut out = Vec::new();
        for (i, at) in (0..seq.len() - 250).step_by(step).enumerate() {
            out.push(PoolRead {
                seq: seq[at..at + 100].to_vec(),
                frag: i as FragId,
            });
            out.push(PoolRead {
                seq: reverse_complement(&seq[at + 150..at + 250]),
                frag: i as FragId,
            });
        }
        out
    }

    #[test]
    fn recruiting_walks_through_an_insertion_and_orients_reads() {
        let window = random(800, 1);
        let inserted = random(2_000, 2);
        let reads = pairs(&inserted, 20);
        let index = PoolIndex::new(&reads, 100);
        let seed = inserted[..60].to_vec();
        let got = index.recruit([seed.as_slice()].into_iter(), &window, 10_000);
        assert_eq!(got.len(), reads.len());
        // Every read now lies along the insertion, and the walk could spell all of it.
        for (_, read) in &got {
            assert!(inserted.windows(read.len()).any(|w| w == read.as_slice()));
        }
    }

    #[test]
    fn recruiting_crosses_a_coverage_gap_through_a_mate() {
        let window = random(800, 3);
        let inserted = random(1_000, 4);
        // One pair bridges a stretch that no read overlaps by a k-mer.
        let reads = vec![
            PoolRead {
                seq: inserted[..100].to_vec(),
                frag: 1,
            },
            PoolRead {
                seq: reverse_complement(&inserted[150..250]),
                frag: 1,
            },
        ];
        let index = PoolIndex::new(&reads, 100);
        let got = index.recruit([&inserted[..60]].into_iter(), &window, 10);
        assert_eq!(got.len(), 2);
        assert_eq!(got[1].1, inserted[150..250]);
    }

    #[test]
    fn one_inverted_kmer_does_not_turn_a_read_round() {
        let window = random(800, 40);
        let inserted = random(600, 41);
        // The seed ends in a stretch that the read holds on the opposite strand, while the
        // rest of the read follows the seed on the seed's own strand.
        let inverted = reverse_complement(&inserted[100..140]);
        let mut seed = inserted[..100].to_vec();
        seed.extend_from_slice(&inverted);
        let mut sequenced = inserted[..100].to_vec();
        sequenced.extend_from_slice(&inserted[100..140]);
        sequenced.extend_from_slice(&inserted[140..200]);
        let reads = vec![PoolRead {
            seq: sequenced.clone(),
            frag: 1,
        }];
        let index = PoolIndex::new(&reads, 100);
        let got = index.recruit([seed.as_slice()].into_iter(), &window, 10);
        assert_eq!(got.len(), 1);
        assert_eq!(got[0].1, sequenced);
    }

    #[test]
    fn a_high_copy_kmer_recruits_nothing() {
        let window = random(800, 5);
        let inserted = random(300, 6);
        let reads: Vec<PoolRead> = (0..11)
            .map(|i| PoolRead {
                seq: inserted[..100].to_vec(),
                frag: i,
            })
            .collect();
        let few = PoolIndex::new(&reads, 11);
        let many = PoolIndex::new(&reads, 10);
        let seed = [&inserted[..60]];
        assert_eq!(few.recruit(seed.into_iter(), &window, 100).len(), 11);
        assert!(many.recruit(seed.into_iter(), &window, 100).is_empty());
    }

    #[test]
    fn bases_on_the_reference_recruit_nothing() {
        let window = random(800, 7);
        let reads = pairs(&window[..400], 20);
        let index = PoolIndex::new(&reads, 100);
        assert!(
            index
                .recruit([&window[..200]].into_iter(), &window, 100)
                .is_empty()
        );
    }

    #[test]
    fn an_insertion_is_read_from_flanks_far_beyond_the_aligner() {
        let window = random(1_000, 10);
        let inserted = random(20_000, 11);
        let mut contig = window[100..500].to_vec();
        contig.extend_from_slice(&inserted);
        contig.extend_from_slice(&window[500..900]);
        let a = anchored_allele(&contig, &window, 50, 100).unwrap();
        assert_eq!(a.alt.len() as i64 - (a.end - a.start), 20_000);
        let mut built = window[100..a.start as usize].to_vec();
        built.extend_from_slice(&a.alt);
        built.extend_from_slice(&window[a.end as usize..900]);
        assert_eq!(built, contig);
    }

    #[test]
    fn a_contig_returning_over_its_own_flank_holds_those_bases_twice() {
        let window = random(1_000, 12);
        let inserted = random(300, 13);
        let mut contig = window[100..500].to_vec();
        contig.extend_from_slice(&inserted);
        contig.extend_from_slice(&window[440..900]);
        let a = anchored_allele(&contig, &window, 50, 100).unwrap();
        assert_eq!(a.start, a.end);
        assert_eq!(a.alt.len(), 360);
        let mut built = window[100..a.start as usize].to_vec();
        built.extend_from_slice(&a.alt);
        built.extend_from_slice(&window[a.end as usize..900]);
        assert_eq!(built, contig);
    }

    #[test]
    fn a_contig_with_one_flank_or_a_free_end_gives_no_allele() {
        let window = random(1_000, 14);
        let inserted = random(300, 15);
        let mut one = window[100..500].to_vec();
        one.extend_from_slice(&inserted);
        assert_eq!(anchored_allele(&one, &window, 50, 100), None);
        assert_eq!(anchored_allele(&window[100..500], &window, 50, 100), None);
    }

    #[test]
    fn a_loss_is_not_read_from_recruited_contigs() {
        let window = random(1_000, 16);
        let mut contig = window[100..400].to_vec();
        contig.extend_from_slice(&window[600..900]);
        assert_eq!(anchored_allele(&contig, &window, 50, 100), None);
    }

    /// Pairs tiled along `seq`, oriented along it, with fragment ids.
    fn oriented(seq: &[u8], step: usize) -> Vec<(FragId, Vec<u8>)> {
        let mut out = Vec::new();
        for (i, at) in (0..seq.len() - 300).step_by(step).enumerate() {
            out.push((i as FragId, seq[at..at + 100].to_vec()));
            out.push((i as FragId, seq[at + 200..at + 300].to_vec()));
        }
        out
    }

    fn bridged(contig: &[u8], reads: &[(FragId, Vec<u8>)]) -> u32 {
        let refs: Vec<(FragId, &[u8])> = reads.iter().map(|(f, s)| (*f, s.as_slice())).collect();
        bridging_fragments(contig, &refs, (100, contig.len() - 100), (250, 350), 0.05)
    }

    #[test]
    fn fragments_bridge_a_correct_contig() {
        let truth = random(2_000, 17);
        assert!(bridged(&truth, &oriented(&truth, 10)) >= 5);
    }

    #[test]
    fn fragments_do_not_bridge_a_contig_that_lost_bases() {
        let truth = random(2_000, 18);
        let reads = oriented(&truth, 10);
        // Reads fit either side of the join, but fragments across it are 500 bp short of
        // their length on the true sequence.
        let mut lost = truth[..900].to_vec();
        lost.extend_from_slice(&truth[1_400..]);
        assert_eq!(bridged(&lost, &reads), 0);
    }

    #[test]
    fn fragments_do_not_bridge_a_repeat_longer_than_a_fragment() {
        let unit = random(600, 19);
        let mut truth = random(600, 20);
        truth.extend_from_slice(&unit);
        truth.extend(random(300, 21));
        truth.extend_from_slice(&unit);
        truth.extend(random(600, 22));
        // Reads inside either copy have no single place, so nothing crosses a copy.
        assert_eq!(bridged(&truth, &oriented(&truth, 10)), 0);
    }

    #[test]
    fn a_repeat_shorter_than_a_fragment_is_bridged() {
        let unit = random(120, 23);
        let mut truth = random(600, 24);
        truth.extend_from_slice(&unit);
        truth.extend(random(300, 25));
        truth.extend_from_slice(&unit);
        truth.extend(random(600, 26));
        assert!(bridged(&truth, &oriented(&truth, 10)) >= 2);
    }
}
