//! Solid read k-mers the reference lacks, and whether a call's haplotypes explain them.
//!
//! Reads at a locus carry the sample's sequence. A canonical k-mer absent from the whole
//! contig, seen in at least `SOLID` fragments, is novel. It is explained when a chosen
//! haplotype holds it. A complete allele explains the novel k-mers of its reads; a wrong
//! representation of a real allele leaves unexplained the k-mers of what it lacks. A k-mer
//! that differs from the reference by one substitution inside an aligned block of its read
//! (a sample SNP) does not count.

use rustc_hash::FxHashSet;

use crate::asm::LocusRead;

/// K-mer length. Long enough to be unique in a human contig.
pub const K: usize = 31;
/// Fragments a novel k-mer needs to count as solid.
const SOLID: usize = 3;

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Novelty {
    /// Solid novel k-mers that no chosen haplotype holds.
    pub unx: u32,
    /// Solid novel k-mers that a chosen haplotype holds.
    pub exp: u32,
    /// Fragments carrying an unexplained k-mer.
    pub ufrag: u32,
}

/// The sequence of one contig, with its canonical k-mers sorted for lookup.
pub struct ContigKmers {
    pub seq: Vec<u8>,
    kmers: Vec<u64>,
}

impl ContigKmers {
    pub fn new(seq: Vec<u8>) -> Self {
        let mut kmers = Vec::with_capacity(seq.len());
        for_each_kmer(&seq, |_, kmer| kmers.push(kmer));
        kmers.sort_unstable();
        kmers.dedup();
        Self { seq, kmers }
    }

    pub fn contains(&self, kmer: u64) -> bool {
        self.kmers.binary_search(&kmer).is_ok()
    }
}

fn code(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Calls `f(start, canonical k-mer)` for each k-mer of `seq` without N.
fn for_each_kmer(seq: &[u8], mut f: impl FnMut(usize, u64)) {
    let mask = (1u64 << (2 * K)) - 1;
    let (mut fwd, mut rc, mut run) = (0u64, 0u64, 0usize);
    for (i, &b) in seq.iter().enumerate() {
        let Some(c) = code(b) else {
            run = 0;
            continue;
        };
        fwd = ((fwd << 2) | c) & mask;
        rc = (rc >> 2) | ((3 - c) << (2 * (K - 1)));
        run += 1;
        if run >= K {
            f(i + 1 - K, fwd.min(rc));
        }
    }
}

/// Whether the k-mer of `r` at `at` lies in one aligned block of the read, with at most one
/// mismatch against the reference: a sample SNP, not a novel sequence.
fn snp_like(r: &LocusRead, at: usize, refk: &ContigKmers) -> bool {
    if r.ref_pos.is_empty() {
        return false;
    }
    let start = r.ref_pos[at];
    if start < 0 {
        return false;
    }
    let mut mismatches = 0;
    for j in 0..K {
        let p = r.ref_pos[at + j];
        if p != start + j as i64 {
            return false;
        }
        match refk.seq.get(p as usize) {
            Some(&b) if b == r.seq[at + j] => {}
            Some(_) => {
                mismatches += 1;
                if mismatches > 1 {
                    return false;
                }
            }
            None => return false,
        }
    }
    true
}

/// Novel solid k-mers of `reads`, split by whether any of the `haps` holds them.
pub fn novelty(reads: &[LocusRead], refk: &ContigKmers, haps: &[&[u8]]) -> Novelty {
    // One entry per k-mer occurrence: (k-mer, read, offset, fragment), sorted by k-mer.
    let mut occ: Vec<(u64, u32, u32, u64)> = Vec::new();
    for (ri, r) in reads.iter().enumerate() {
        for_each_kmer(&r.seq, |i, kmer| occ.push((kmer, ri as u32, i as u32, r.frag)));
    }
    occ.sort_unstable();
    let mut hap_kmers: FxHashSet<u64> = FxHashSet::default();
    for h in haps {
        for_each_kmer(h, |_, kmer| {
            hap_kmers.insert(kmer);
        });
    }
    let mut out = Novelty::default();
    let mut unexplained: FxHashSet<u64> = FxHashSet::default();
    let mut i = 0;
    while i < occ.len() {
        let kmer = occ[i].0;
        let mut j = i;
        while j < occ.len() && occ[j].0 == kmer {
            j += 1;
        }
        if !refk.contains(kmer) {
            let mut frags: Vec<u64> = occ[i..j]
                .iter()
                .filter(|o| !snp_like(&reads[o.1 as usize], o.2 as usize, refk))
                .map(|o| o.3)
                .collect();
            frags.sort_unstable();
            frags.dedup();
            if frags.len() >= SOLID {
                if hap_kmers.contains(&kmer) {
                    out.exp += 1;
                } else {
                    out.unx += 1;
                    unexplained.extend(frags);
                }
            }
        }
        i = j;
    }
    out.ufrag = unexplained.len() as u32;
    out
}
