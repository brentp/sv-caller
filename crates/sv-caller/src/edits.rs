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
}
