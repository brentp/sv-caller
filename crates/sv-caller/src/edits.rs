//! Reducing an allele to its minimal edits.
//!
//! A path through a locus spells whatever small variants its haplotype has, so the bases
//! between its first and last difference from the reference can be thousands long even when
//! only one of those differences is a structural change. A sample has an SV only if some
//! single edit in it is SV-sized.

/// Bases of a replaced range, and of the alternate sequence that replaces them. A gap written
/// as several nearby gaps, as in a repeat, is one edit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Edit {
    pub on_reference: (usize, usize),
    pub on_alt: (usize, usize),
}

/// Align two long, mostly shared haplotypes by unique exact k-mer anchors. Only the
/// intervening blocks are sent to the caller's bounded aligner. Ambiguous anchors and
/// unalignable blocks fail closed.
pub fn anchored_ops<F>(alt: &[u8], reference: &[u8], k: usize, mut align: F) -> Option<Vec<u8>>
where
    F: FnMut(&[u8], &[u8]) -> Option<Vec<u8>>,
{
    if k == 0 || alt.len() < k || reference.len() < k {
        return None;
    }
    let mut ref_pos = std::collections::HashMap::<&[u8], (usize, bool)>::new();
    for i in 0..=reference.len() - k {
        let key = &reference[i..i + k];
        ref_pos
            .entry(key)
            .and_modify(|x| x.1 = true)
            .or_insert((i, false));
    }
    let mut alt_counts = std::collections::HashMap::<&[u8], usize>::new();
    for i in 0..=alt.len() - k {
        *alt_counts.entry(&alt[i..i + k]).or_default() += 1;
    }
    let mut anchors = Vec::new();
    for i in 0..=alt.len() - k {
        let key = &alt[i..i + k];
        if alt_counts[key] == 1
            && let Some(&(j, repeated)) = ref_pos.get(key)
            && !repeated
            && anchors.last().is_none_or(|&(a, _)| a + k <= i)
        {
            anchors.push((i, j));
        }
    }
    // Longest increasing, non-overlapping chain in reference coordinates. This avoids
    // choosing a first common k-mer that crosses the true collinear chain.
    let mut tails: Vec<usize> = Vec::new();
    let mut prev = vec![None; anchors.len()];
    for (i, &(_, r)) in anchors.iter().enumerate() {
        let mut lo = 0;
        let mut hi = tails.len();
        while lo < hi {
            let mid = (lo + hi) / 2;
            if anchors[tails[mid]].1 + k <= r {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        if lo > 0 {
            prev[i] = Some(tails[lo - 1]);
        }
        if lo == tails.len() {
            tails.push(i);
        } else {
            tails[lo] = i;
        }
    }
    let mut chain = Vec::new();
    let mut cursor = tails.last().copied();
    while let Some(i) = cursor {
        chain.push(anchors[i]);
        cursor = prev[i];
    }
    chain.reverse();
    if chain.is_empty() {
        return None;
    }
    let mut ops = Vec::new();
    let (mut a, mut r) = (0, 0);
    for (ai, ri) in chain
        .into_iter()
        .chain(std::iter::once((alt.len(), reference.len())))
    {
        let (ab, rb) = (&alt[a..ai], &reference[r..ri]);
        if ab.is_empty() {
            ops.extend(std::iter::repeat_n(b'I', rb.len()));
        } else if rb.is_empty() {
            ops.extend(std::iter::repeat_n(b'D', ab.len()));
        } else {
            let prefix = ab.iter().zip(rb).take_while(|(a, r)| a == r).count();
            let (ab, rb) = (&ab[prefix..], &rb[prefix..]);
            let suffix = ab
                .iter()
                .rev()
                .zip(rb.iter().rev())
                .take_while(|(a, r)| a == r)
                .count();
            let (ab, rb) = (&ab[..ab.len() - suffix], &rb[..rb.len() - suffix]);
            ops.extend(std::iter::repeat_n(b'M', prefix));
            if ab.is_empty() {
                ops.extend(std::iter::repeat_n(b'I', rb.len()));
            } else if rb.is_empty() {
                ops.extend(std::iter::repeat_n(b'D', ab.len()));
            } else {
                ops.extend(align(ab, rb)?);
            }
            ops.extend(std::iter::repeat_n(b'M', suffix));
        }
        if ai < alt.len() {
            ops.extend(std::iter::repeat_n(b'M', k));
            a = ai + k;
            r = ri + k;
        } else {
            a = ai;
            r = ri;
        }
        if a > alt.len() || r > reference.len() {
            return None;
        }
    }
    Some(ops)
}

impl Edit {
    /// Net size change: positive for a gain.
    pub fn change(&self) -> i64 {
        (self.on_alt.1 - self.on_alt.0) as i64 - (self.on_reference.1 - self.on_reference.0) as i64
    }
}

/// The gaps in alignment operations, those within `join` columns of each other taken together,
/// and the fraction of aligned columns that mismatch. `M`/`X` consume both sequences, `I` the
/// reference only and `D` the alternate only.
pub fn gaps_of(ops: &[u8], join: usize) -> (Vec<Edit>, f64) {
    let (mut r, mut q) = (0usize, 0usize);
    let (mut aligned, mut mismatched) = (0usize, 0usize);
    let mut out: Vec<Edit> = Vec::new();
    for &op in ops {
        let (r0, q0) = (r, q);
        match op {
            b'M' | b'X' => {
                r += 1;
                q += 1;
                aligned += 1;
                mismatched += usize::from(op == b'X');
                continue;
            }
            b'I' => r += 1,
            b'D' => q += 1,
            _ => continue,
        }
        match out.last_mut() {
            Some(e) if r0 - e.on_reference.1 <= join => {
                e.on_reference.1 = r;
                e.on_alt.1 = q;
            }
            _ => out.push(Edit {
                on_reference: (r0, r),
                on_alt: (q0, q),
            }),
        }
    }
    (out, mismatched as f64 / aligned.max(1) as f64)
}

/// `alt` with each of `undone` put back to the reference, in order along both sequences.
pub fn with_undone(alt: &[u8], reference: &[u8], undone: &[Edit]) -> Vec<u8> {
    let mut out = Vec::with_capacity(alt.len().max(reference.len()));
    let mut q = 0;
    for e in undone {
        out.extend_from_slice(&alt[q..e.on_alt.0]);
        out.extend_from_slice(&reference[e.on_reference.0..e.on_reference.1]);
        q = e.on_alt.1;
    }
    out.extend_from_slice(&alt[q..]);
    out
}

/// An allele reduced to what a sample would have to carry for it to be true.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Reduced {
    /// Edits of at least the smallest size of an SV.
    pub structural: Vec<Edit>,
    /// Edits too large to be taken as background: the structural ones, and any of a size
    /// that could be a smaller reading of the event.
    pub undone: Vec<Edit>,
    /// The alternate sequence with `undone` back on the reference: only its small differences.
    pub no_event: Vec<u8>,
}

/// Mismatched columns beyond which two sequences are not one copy with small differences. They
/// are unrelated bases, a real replacement or a path joining distant copies, and their gaps say
/// nothing. Far above any rate of small variants between haplotypes.
const UNRELATED_MISMATCH: f64 = 0.10;

/// Reduce `alt`, which replaces `reference`, given operations aligning the two. `None` if the
/// two are unrelated.
pub fn reduce(
    ops: &[u8],
    alt: &[u8],
    reference: &[u8],
    join: usize,
    min_structural: i64,
    max_background: i64,
) -> Option<Reduced> {
    let (gaps, mismatch) = gaps_of(ops, join);
    if mismatch >= UNRELATED_MISMATCH {
        return None;
    }
    let undone: Vec<Edit> = gaps
        .into_iter()
        .filter(|e| e.change().abs() > max_background)
        .map(|e| trimmed(e, alt, reference))
        .collect();
    let structural = undone
        .iter()
        .copied()
        .filter(|e| e.change().abs() >= min_structural)
        .collect();
    let no_event = with_undone(alt, reference, &undone);
    Some(Reduced {
        structural,
        undone,
        no_event,
    })
}

/// Without bases an edit's two sides share at its ends.
fn trimmed(mut e: Edit, alt: &[u8], reference: &[u8]) -> Edit {
    while e.on_alt.0 < e.on_alt.1
        && e.on_reference.0 < e.on_reference.1
        && alt[e.on_alt.1 - 1] == reference[e.on_reference.1 - 1]
    {
        e.on_alt.1 -= 1;
        e.on_reference.1 -= 1;
    }
    while e.on_alt.0 < e.on_alt.1
        && e.on_reference.0 < e.on_reference.1
        && alt[e.on_alt.0] == reference[e.on_reference.0]
    {
        e.on_alt.0 += 1;
        e.on_reference.0 += 1;
    }
    e
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ops(spec: &[(usize, u8)]) -> Vec<u8> {
        spec.iter()
            .flat_map(|&(n, o)| std::iter::repeat_n(o, n))
            .collect()
    }

    fn random(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x & 3) as usize]
            })
            .collect()
    }

    #[test]
    fn nearby_gaps_are_one_edit_and_distant_gaps_are_not() {
        let o = ops(&[
            (10, b'M'),
            (2, b'D'),
            (5, b'M'),
            (3, b'I'),
            (40, b'M'),
            (1, b'D'),
        ]);
        let (gaps, _) = gaps_of(&o, 30);
        assert_eq!(gaps.len(), 2);
        assert_eq!(gaps[0].on_reference, (10, 18));
        assert_eq!(gaps[0].on_alt, (10, 17));
        assert_eq!(gaps[1].on_reference, (58, 58));
    }

    #[test]
    fn a_long_replacement_reduces_to_its_one_structural_edit() {
        let reference = random(1_000, 11);
        let mut alt = reference.clone();
        alt.drain(600..660);
        alt.splice(100..100, *b"GT");
        let o = ops(&[(100, b'M'), (2, b'D'), (500, b'M'), (60, b'I'), (340, b'M')]);
        let r = reduce(&o, &alt, &reference, 30, 50, 10).unwrap();
        assert_eq!(r.structural.len(), 1);
        assert_eq!(r.structural[0].on_reference, (600, 660));
        // The small insertion stays in the sample with no event, and the deletion does not.
        assert_eq!(r.no_event.len(), reference.len() + 2);
        assert_eq!(&r.no_event[100..102], b"GT");
        assert_eq!(&r.no_event[102..], &reference[100..]);
    }

    #[test]
    fn only_small_edits_are_no_structural_variant() {
        let reference = random(500, 12);
        let mut alt = reference.clone();
        alt.drain(200..204);
        let o = ops(&[(200, b'M'), (4, b'I'), (296, b'M')]);
        let r = reduce(&o, &alt, &reference, 30, 50, 10).unwrap();
        assert!(r.structural.is_empty());
        assert_eq!(r.no_event, alt);
    }

    #[test]
    fn an_edit_between_background_and_structural_size_is_undone_but_not_called() {
        let reference = random(500, 13);
        let mut alt = reference.clone();
        alt.drain(200..230);
        let o = ops(&[(200, b'M'), (30, b'I'), (270, b'M')]);
        let r = reduce(&o, &alt, &reference, 30, 50, 10).unwrap();
        assert!(r.structural.is_empty());
        assert_eq!(r.no_event, reference);
    }

    #[test]
    fn unrelated_sequences_are_not_reduced() {
        let o = ops(&[(80, b'M'), (20, b'X'), (60, b'I')]);
        let reference = random(160, 14);
        let alt = random(100, 15);
        assert_eq!(reduce(&o, &alt, &reference, 30, 50, 10), None);
    }

    #[test]
    fn undoing_one_edit_of_two_keeps_the_other() {
        let reference = random(600, 16);
        let mut alt = reference[..100].to_vec();
        alt.extend_from_slice(&reference[160..400]);
        alt.extend_from_slice(&reference[470..]);
        let o = ops(&[
            (100, b'M'),
            (60, b'I'),
            (240, b'M'),
            (70, b'I'),
            (130, b'M'),
        ]);
        let r = reduce(&o, &alt, &reference, 30, 50, 10).unwrap();
        assert_eq!(r.structural.len(), 2);
        let keep_second = with_undone(&alt, &reference, &r.undone[..1]);
        assert_eq!(keep_second.len(), reference.len() - 70);
        assert_eq!(&keep_second[..400], &reference[..400]);
    }

    #[test]
    fn unique_anchors_bound_a_long_single_gap() {
        let reference = b"ACGTTGCACTGATCGACCTGACTGACGTAGCTAGCA";
        let mut alt = reference[..17].to_vec();
        alt.extend_from_slice(&reference[25..]);
        let mut aligner = crate::assemble::ContigAligner::new(200);
        let ops = anchored_ops(&alt, reference, 6, |a, r| {
            aligner.end_to_end(a, r).map(<[u8]>::to_vec)
        })
        .unwrap();
        let (gaps, mismatch) = gaps_of(&ops, 0);
        assert_eq!(mismatch, 0.0);
        assert_eq!(gaps.len(), 1);
        assert_eq!(gaps[0].change(), -8);
        let reduced = reduce(&ops, &alt, reference, 0, 5, 2).unwrap();
        assert_eq!(reduced.structural.len(), 1);
        assert_eq!(reduced.no_event, reference);
    }

    #[test]
    fn anchored_operations_reconstruct_both_haplotypes() {
        for seed in 1..20 {
            let reference = random(4_000, seed);
            let mut alt = reference.clone();
            alt.drain(800..2_400);
            alt[100] = if alt[100] == b'A' { b'C' } else { b'A' };
            let mut aligner = crate::assemble::ContigAligner::new(1_024);
            let ops = anchored_ops(&alt, &reference, 31, |a, r| {
                aligner.end_to_end(a, r).map(<[u8]>::to_vec)
            })
            .unwrap();
            let (mut a, mut r) = (0, 0);
            for op in ops {
                match op {
                    b'M' => {
                        assert_eq!(alt[a], reference[r]);
                        a += 1;
                        r += 1;
                    }
                    b'X' => {
                        assert_ne!(alt[a], reference[r]);
                        a += 1;
                        r += 1;
                    }
                    b'D' => a += 1,
                    b'I' => r += 1,
                    _ => panic!("unexpected alignment operation"),
                }
            }
            assert_eq!((a, r), (alt.len(), reference.len()));
        }
    }

    #[test]
    fn repeated_anchors_are_not_used_to_choose_a_copy() {
        let reference = random(100, 999);
        let alt = reference.repeat(2);
        assert!(anchored_ops(&alt, &reference, 31, |_, _| panic!("no unique anchors")).is_none());
    }
}
