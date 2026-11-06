//! Generated alleles for symbolic catalogs such as gnomAD-SV.
//!
//! A gnomAD site gives a type and a size, not a sequence: `REF` is `N` and `ALT` is
//! `<DEL>`, `<DUP>`, `<INS>` or `<INS:ME:ALU>`. This module turns such a record into
//! an explicit [`Allele`] and records how any inserted sequence was obtained, so
//! results can be stratified by payload.
//!
//! | Record | Allele |
//! |---|---|
//! | `<DEL>` | delete `[POS, END)` (0-based; `POS` is the anchor base) |
//! | `<DUP>` | tandem duplication: insert a copy of `[POS, END)` at `POS` |
//! | `<INS:ME:*>` | insert `SVLEN` bases: a repeat copy found by [`RepeatIndex`], else as `<INS>` |
//! | `<INS>` | insert `SVLEN` bases: a reference copy or random bases, by a seeded coin |
//!
//! `BND`, `CPX`, `INV` and `CNV` records are reported as skips. Nothing here reads
//! the catalog's genotypes or allele counts, and nothing generated depends on
//! anything but the record's type, position, size, the reference and the seed.
//!
//! ## Mobile-element payloads
//!
//! RepeatMasker output and family consensus sequences are not available, so a
//! "plausible copy" is found in the contig itself by a documented rule:
//!
//! 1. Count canonical 12-mers over the contig. A position is *repeat-like* if its
//!    12-mer occurs at least `max(30, 10 x mean count)` times, which only
//!    interspersed repeats (Alu, L1, SVA, ...) and low-complexity runs do.
//! 2. Draw seeded random start positions. A window of `SVLEN` bases is accepted if
//!    - it starts at a repeat edge: at most 8 of the 25 positions before it, and at
//!      least 20 of its first 25 positions, are repeat-like;
//!    - at least 60% of its positions are repeat-like;
//!    - it has no `N`, and at least 80% of its 12-mers are distinct, which rejects
//!      microsatellites and homopolymers.
//! 3. The copy is inserted forward or reverse-complemented by a seeded coin.
//!
//! This finds real, high-copy repeat sequence of the requested length, but it does
//! not tell Alu from L1 apart beyond length, and it adds no poly-A tail. If no
//! window is accepted in 20,000 draws (common for 5 kb L1 insertions), the site
//! falls back to the plain `<INS>` payload and is labeled so.

use std::collections::{BTreeMap, HashMap};

use crate::case::{Allele, InsertSource, SvKind};
use crate::error::{Result, SkipReason};
use crate::reference::Reference;
use crate::rng::Stream;

/// Annotation key holding a generated site's `type/payload` stratum.
pub const STRATUM_KEY: &str = "stratum";

const K: usize = 12;
/// Window starts tried before falling back.
const TRIES: usize = 20_000;
/// Bases checked on each side of a breakpoint for `N`.
const N_CHECK_FLANK: u64 = 1_000;

/// What a symbolic record asks for.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Symbolic {
    /// The record's type: `DEL`, `DUP`, `INS` or `INS:ME:<family>`.
    pub class: String,
    pub plan: Plan,
    /// Deleted, duplicated or inserted bases.
    pub size: u64,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Plan {
    Deletion,
    TandemDuplication,
    /// A mobile-element insertion of the named family.
    MobileElement(String),
    /// An insertion with no family.
    Insertion,
}

impl Symbolic {
    pub fn kind(&self) -> SvKind {
        match self.plan {
            Plan::Deletion => SvKind::Del,
            _ => SvKind::Ins,
        }
    }
}

/// Parse a symbolic `ALT`. `Ok(None)` means the record is not symbolic. The error
/// names an unsupported type or a record with no usable size.
pub fn parse_symbolic(
    contig: &str,
    pos: u64,
    alt: &str,
    info: &str,
) -> std::result::Result<Option<(Allele, Symbolic)>, SkipReason> {
    let Some(inner) = alt.strip_prefix('<').and_then(|a| a.strip_suffix('>')) else {
        return Ok(None);
    };
    let unsupported = |detail: String| Err(SkipReason::UnsupportedAllele { detail });
    let (mut end, mut svlen) = (None, None);
    for kv in info.split(';') {
        match kv.split_once('=') {
            Some(("END", v)) => end = v.parse::<u64>().ok(),
            Some(("SVLEN", v)) => svlen = v.split(',').next().and_then(|v| v.parse::<i64>().ok()),
            _ => {}
        }
    }
    let span = match end {
        Some(e) if e > pos => Some(e - pos),
        _ => svlen.map(i64::unsigned_abs).filter(|&n| n > 0),
    };
    let head = inner.split(':').next().unwrap_or(inner);
    let (class, plan, size) = match head {
        // `<DEL:ME:LINE1>` and the like are still deletions of `[POS, END)`.
        "DEL" => (
            "DEL".to_owned(),
            Plan::Deletion,
            span.ok_or_else(|| no_size(alt))?,
        ),
        "DUP" => (
            "DUP".to_owned(),
            Plan::TandemDuplication,
            span.ok_or_else(|| no_size(alt))?,
        ),
        "INS" => {
            // For an insertion END is not the size; SVLEN is.
            let size = svlen
                .map(i64::unsigned_abs)
                .filter(|&n| n > 0)
                .ok_or_else(|| no_size(alt))?;
            match inner.strip_prefix("INS:ME:") {
                Some(family) if !family.is_empty() => (
                    inner.to_owned(),
                    Plan::MobileElement(family.to_owned()),
                    size,
                ),
                _ => ("INS".to_owned(), Plan::Insertion, size),
            }
        }
        _ => return unsupported(alt.to_owned()),
    };
    let allele = match plan {
        Plan::Deletion => Allele::deletion(contig, pos, size),
        // The payload is filled in against the reference.
        _ => Allele::insertion(contig, pos, Vec::new()),
    };
    Ok(Some((allele, Symbolic { class, plan, size })))
}

fn no_size(alt: &str) -> SkipReason {
    SkipReason::UnsupportedAllele {
        detail: format!("{alt} without END or SVLEN"),
    }
}

/// A generated allele and how its sequence was obtained.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Generated {
    pub allele: Allele,
    pub insert: Option<InsertSource>,
    /// `type/payload`, such as `INS:ME:ALU/mei_copy`.
    pub stratum: String,
    /// True if a mobile-element site fell back to the plain insertion payload.
    pub fallback: bool,
}

/// Builds alleles from symbolic sites against one reference.
pub struct Resolver<'a> {
    reference: &'a Reference,
    seed: u64,
    repeats: HashMap<String, RepeatMap>,
}

impl<'a> Resolver<'a> {
    pub fn new(reference: &'a Reference, seed: u64) -> Self {
        Self {
            reference,
            seed,
            repeats: HashMap::new(),
        }
    }

    /// Resolve one site. `id` keys its random streams, so a site's payload does not
    /// depend on which other sites were selected.
    pub fn resolve(
        &mut self,
        id: &str,
        placeholder: &Allele,
        sym: &Symbolic,
    ) -> Result<std::result::Result<Generated, SkipReason>> {
        let contig = placeholder.contig.as_str();
        let Some(len) = self.reference.contig_len(contig) else {
            return Ok(Err(SkipReason::ContigOutOfScope {
                contig: contig.to_owned(),
            }));
        };
        let (start, end) = (placeholder.start, placeholder.start + sym.size);
        let span_end = if matches!(sym.plan, Plan::Insertion | Plan::MobileElement(_)) {
            start
        } else {
            end
        };
        if span_end > len || start > len {
            return Ok(Err(SkipReason::UnsupportedAllele {
                detail: format!("{contig}:{start}-{span_end} is outside the contig"),
            }));
        }
        if self.n_rich(contig, start, span_end, len)? {
            return Ok(Err(SkipReason::UnsupportedAllele {
                detail: "reference is N-rich at the site".into(),
            }));
        }
        let mut rng = Stream::new(id, self.seed, "gnomad-payload");
        let class = &sym.class;
        let made = match &sym.plan {
            Plan::Deletion => Generated {
                allele: placeholder.clone(),
                insert: None,
                stratum: class.clone(),
                fallback: false,
            },
            Plan::TandemDuplication => {
                let seq = self.reference.fetch(contig, start, end)?;
                Generated {
                    allele: Allele::insertion(contig, start, seq),
                    insert: Some(InsertSource::TandemDuplication {
                        contig: contig.to_owned(),
                        start,
                        end,
                    }),
                    stratum: class.clone(),
                    fallback: false,
                }
            }
            Plan::MobileElement(family) => {
                let copy = self.mobile_copy(id, contig, sym.size, &mut rng)?;
                match copy {
                    Some((seq, from, reverse)) => Generated {
                        allele: Allele::insertion(contig, start, seq),
                        insert: Some(InsertSource::MobileElementCopy {
                            family: family.clone(),
                            contig: contig.to_owned(),
                            start: from,
                            end: from + sym.size,
                            reverse,
                        }),
                        stratum: format!("{class}/mei_copy"),
                        fallback: false,
                    },
                    None => {
                        let mut g = self.plain_insertion(contig, start, sym, &mut rng)?;
                        g.stratum = format!("{class}/{}", payload_label(&g.insert));
                        g.fallback = true;
                        g
                    }
                }
            }
            Plan::Insertion => {
                let mut g = self.plain_insertion(contig, start, sym, &mut rng)?;
                g.stratum = format!("{class}/{}", payload_label(&g.insert));
                g
            }
        };
        Ok(Ok(made))
    }

    /// More than 1% `N` in the core or in 1 kb on either side.
    fn n_rich(&self, contig: &str, start: u64, end: u64, len: u64) -> Result<bool> {
        let lo = start.saturating_sub(N_CHECK_FLANK);
        let hi = (end + N_CHECK_FLANK).min(len);
        let seq = self.reference.fetch(contig, lo, hi)?;
        let n = seq.iter().filter(|&&b| b == b'N').count();
        Ok(n * 100 > seq.len())
    }

    /// Reference bases from elsewhere on the contig, or random bases, by a coin.
    fn plain_insertion(
        &self,
        contig: &str,
        start: u64,
        sym: &Symbolic,
        rng: &mut Stream,
    ) -> Result<Generated> {
        let len = self.reference.contig_len(contig).unwrap_or(0);
        let size = sym.size;
        let copy = if rng.coin() && len > size {
            // Up to 50 draws for an N-free donor that is not the insertion point.
            let mut found = None;
            for _ in 0..50 {
                let from = rng.below(len - size);
                if from.abs_diff(start) < size + 1_000 {
                    continue;
                }
                let seq = self.reference.fetch(contig, from, from + size)?;
                if !seq.contains(&b'N') {
                    found = Some((seq, from));
                    break;
                }
            }
            found
        } else {
            None
        };
        let (seq, source) = match copy {
            Some((seq, from)) => (
                seq,
                InsertSource::ReferenceCopy {
                    contig: contig.to_owned(),
                    start: from,
                    end: from + size,
                },
            ),
            None => (
                (0..size).map(|_| rng.base()).collect(),
                InsertSource::Random,
            ),
        };
        Ok(Generated {
            allele: Allele::insertion(contig, start, seq),
            insert: Some(source),
            stratum: String::new(),
            fallback: false,
        })
    }

    /// A repeat copy of `size` bases from `contig`, with its start and strand.
    fn mobile_copy(
        &mut self,
        id: &str,
        contig: &str,
        size: u64,
        rng: &mut Stream,
    ) -> Result<Option<(Vec<u8>, u64, bool)>> {
        if !self.repeats.contains_key(contig) {
            let map = RepeatMap::build(self.reference, contig)?;
            self.repeats.insert(contig.to_owned(), map);
        }
        let map = &self.repeats[contig];
        let len = map.len;
        let mut search = Stream::new(id, self.seed, "gnomad-mei-search");
        if size < 2 * K as u64 || len < size + 100 {
            return Ok(None);
        }
        for _ in 0..TRIES {
            let from = 25 + search.below(len - size - 50);
            if map.ones(from - 25, from) > 8 || map.ones(from, from + 25) < 20 {
                continue;
            }
            if map.ones(from, from + size) * 10 < size * 6 {
                continue;
            }
            let seq = self.reference.fetch(contig, from, from + size)?;
            if seq.contains(&b'N') || distinct_fraction(&seq) < 0.8 {
                continue;
            }
            let reverse = rng.coin();
            let seq = if reverse { revcomp(&seq) } else { seq };
            return Ok(Some((seq, from, reverse)));
        }
        Ok(None)
    }
}

fn payload_label(insert: &Option<InsertSource>) -> &'static str {
    insert.as_ref().map_or("none", InsertSource::label)
}

/// Fraction of a sequence's 12-mers that are distinct.
fn distinct_fraction(seq: &[u8]) -> f64 {
    if seq.len() < K {
        return 0.0;
    }
    let mut seen = std::collections::HashSet::new();
    let n = seq.len() - K + 1;
    for w in seq.windows(K) {
        seen.insert(w);
    }
    seen.len() as f64 / n as f64
}

pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

/// Which positions of a contig start a high-copy 12-mer, as a bitset.
struct RepeatMap {
    len: u64,
    bits: Vec<u64>,
}

impl RepeatMap {
    fn build(reference: &Reference, contig: &str) -> Result<Self> {
        let len = reference.contig_len(contig).unwrap_or(0);
        let seq = reference.fetch(contig, 0, len)?;
        let codes = canonical_kmers(&seq);
        let mut counts = vec![0u16; 1 << (2 * K)];
        let mut valid = 0u64;
        for c in codes.iter().flatten() {
            let n = &mut counts[*c as usize];
            *n = n.saturating_add(1);
            valid += 1;
        }
        // Canonical codes occupy about half of the 4^12 space.
        let mean = valid as f64 / (1u64 << (2 * K - 1)) as f64;
        let threshold = (10.0 * mean).max(30.0).min(f64::from(u16::MAX)) as u16;
        let mut bits = vec![0u64; len as usize / 64 + 1];
        for (i, c) in codes.iter().enumerate() {
            if c.is_some_and(|c| counts[c as usize] >= threshold) {
                bits[i / 64] |= 1 << (i % 64);
            }
        }
        Ok(Self { len, bits })
    }

    /// Repeat-like positions in `[from, to)`.
    fn ones(&self, from: u64, to: u64) -> u64 {
        (from..to.min(self.len))
            .filter(|&i| self.bits[i as usize / 64] >> (i % 64) & 1 == 1)
            .count() as u64
    }
}

/// The canonical 12-mer starting at each position, or `None` if it holds a non-ACGT
/// base or runs past the end.
fn canonical_kmers(seq: &[u8]) -> Vec<Option<u32>> {
    let mask = (1u32 << (2 * K)) - 1;
    let mut out = vec![None; seq.len()];
    let (mut fwd, mut rev, mut run) = (0u32, 0u32, 0usize);
    for (i, &b) in seq.iter().enumerate() {
        let code = match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                run = 0;
                continue;
            }
        };
        fwd = ((fwd << 2) | code) & mask;
        rev = (rev >> 2) | ((3 - code) << (2 * (K - 1)));
        run += 1;
        if run >= K {
            out[i + 1 - K] = Some(fwd.min(rev));
        }
    }
    out
}

/// Counts of each kind of record seen while loading a symbolic catalog.
pub type Tally = BTreeMap<String, u64>;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::testing::write_fasta;

    fn info(end: Option<u64>, svlen: i64) -> String {
        match end {
            Some(e) => format!("END={e};SVLEN={svlen};SVTYPE=X"),
            None => format!("SVLEN={svlen};SVTYPE=X"),
        }
    }

    #[test]
    fn deletion_uses_end_and_falls_back_to_svlen() {
        let (a, s) = parse_symbolic("c", 1000, "<DEL>", &info(Some(1283), 283))
            .unwrap()
            .unwrap();
        assert_eq!((a.start, a.end, s.size), (1000, 1283, 283));
        assert_eq!(s.kind(), SvKind::Del);
        let (a, _) = parse_symbolic("c", 1000, "<DEL>", "SVLEN=-70")
            .unwrap()
            .unwrap();
        assert_eq!((a.start, a.end), (1000, 1070));
        assert!(parse_symbolic("c", 1000, "<DEL>", "SVTYPE=DEL").is_err());
    }

    #[test]
    fn insertion_size_is_svlen_not_end() {
        // gnomAD gives INS an END a few bases past POS; it is not the size.
        let (a, s) = parse_symbolic("c", 500, "<INS:ME:ALU>", &info(Some(550), 281))
            .unwrap()
            .unwrap();
        assert_eq!((a.start, a.end, s.size), (500, 500, 281));
        assert_eq!(s.plan, Plan::MobileElement("ALU".into()));
        assert_eq!(s.class, "INS:ME:ALU");
        let (_, s) = parse_symbolic("c", 500, "<INS>", &info(Some(550), 53))
            .unwrap()
            .unwrap();
        assert_eq!(s.plan, Plan::Insertion);
        assert!(parse_symbolic("c", 500, "<INS>", "END=550").is_err());
    }

    #[test]
    fn duplication_and_unsupported_types() {
        let (_, s) = parse_symbolic("c", 500, "<DUP>", &info(Some(611), 111))
            .unwrap()
            .unwrap();
        assert_eq!(
            (s.plan.clone(), s.size, s.kind()),
            (Plan::TandemDuplication, 111, SvKind::Ins)
        );
        for alt in ["<BND>", "<CPX>", "<INV>", "<CNV>"] {
            assert!(
                matches!(
                    parse_symbolic("c", 5, alt, "SVLEN=100"),
                    Err(SkipReason::UnsupportedAllele { .. })
                ),
                "{alt}"
            );
        }
        // Not symbolic at all.
        assert!(parse_symbolic("c", 5, "ACGT", "").unwrap().is_none());
    }

    #[test]
    fn canonical_kmers_match_across_strands() {
        let seq = b"ACGTTGCAAGCTTAGGCTA".to_vec();
        let rc = revcomp(&seq);
        let mut a: Vec<_> = canonical_kmers(&seq).into_iter().flatten().collect();
        let mut b: Vec<_> = canonical_kmers(&rc).into_iter().flatten().collect();
        a.sort_unstable();
        b.sort_unstable();
        assert_eq!(a, b);
        assert_eq!(canonical_kmers(b"ACGTNACGTACGTACG")[0], None);
    }

    fn random(rng: &mut Stream, n: usize) -> Vec<u8> {
        (0..n).map(|_| rng.base()).collect()
    }

    /// A contig of unique sequence with `copies` mutated copies of a 300 bp element,
    /// returning the contig and the copies' start positions.
    fn contig_with_repeats(copies: usize) -> (Vec<u8>, Vec<usize>) {
        let mut rng = Stream::new("repeats", 1, "test");
        let element = random(&mut rng, 300);
        let mut seq = Vec::new();
        let mut starts = Vec::new();
        for _ in 0..copies {
            seq.extend(random(&mut rng, 2_000));
            starts.push(seq.len());
            seq.extend(element.iter().map(|&b| {
                if rng.unit() < 0.03 {
                    b"ACGT"[rng.below(4) as usize]
                } else {
                    b
                }
            }));
        }
        seq.extend(random(&mut rng, 2_000));
        (seq, starts)
    }

    fn reference_of(seq: &[u8]) -> (tempfile::TempDir, Reference) {
        let dir = tempfile::tempdir().unwrap();
        let r = Reference::open(write_fasta(dir.path(), "r.fa", &[("c", seq)], 60)).unwrap();
        (dir, r)
    }

    #[test]
    fn mobile_element_copy_is_a_planted_repeat_and_is_deterministic() {
        let (seq, starts) = contig_with_repeats(120);
        let (_d, r) = reference_of(&seq);
        let sym = Symbolic {
            class: "INS:ME:ALU".into(),
            plan: Plan::MobileElement("ALU".into()),
            size: 300,
        };
        let site = Allele::insertion("c", 100_000, Vec::new());
        let one = Resolver::new(&r, 3)
            .resolve("site-a", &site, &sym)
            .unwrap()
            .unwrap();
        let again = Resolver::new(&r, 3)
            .resolve("site-a", &site, &sym)
            .unwrap()
            .unwrap();
        assert_eq!(one, again);
        assert!(!one.fallback, "{one:?}");
        assert_eq!(one.stratum, "INS:ME:ALU/mei_copy");
        let Some(InsertSource::MobileElementCopy {
            start,
            end,
            reverse,
            ..
        }) = one.insert
        else {
            panic!("{:?}", one.insert);
        };
        assert_eq!(end - start, 300);
        // The window sits on a planted copy, within a few k-mers of its edge.
        assert!(
            starts
                .iter()
                .any(|&s| (s as i64 - start as i64).abs() <= 60),
            "start {start} is not near a planted copy"
        );
        let fetched = r.fetch("c", start, end).unwrap();
        let expect = if reverse { revcomp(&fetched) } else { fetched };
        assert_eq!(one.allele.alt, expect);
        assert_eq!(one.allele.alt.len(), 300);
        // A different site draws a different payload.
        let other = Resolver::new(&r, 3)
            .resolve("site-b", &site, &sym)
            .unwrap()
            .unwrap();
        assert_ne!(one.allele.alt, other.allele.alt);
    }

    #[test]
    fn mobile_element_falls_back_when_the_contig_has_no_repeat() {
        let mut rng = Stream::new("unique", 1, "test");
        let seq = random(&mut rng, 60_000);
        let (_d, r) = reference_of(&seq);
        let sym = Symbolic {
            class: "INS:ME:LINE1".into(),
            plan: Plan::MobileElement("LINE1".into()),
            size: 400,
        };
        let g = Resolver::new(&r, 1)
            .resolve("x", &Allele::insertion("c", 30_000, Vec::new()), &sym)
            .unwrap()
            .unwrap();
        assert!(g.fallback);
        assert_eq!(g.allele.alt.len(), 400);
        assert!(
            g.stratum == "INS:ME:LINE1/ref_copy" || g.stratum == "INS:ME:LINE1/random",
            "{}",
            g.stratum
        );
    }

    #[test]
    fn plain_insertions_use_both_payloads_and_record_their_source() {
        let mut rng = Stream::new("unique", 2, "test");
        let seq = random(&mut rng, 60_000);
        let (_d, r) = reference_of(&seq);
        let sym = Symbolic {
            class: "INS".into(),
            plan: Plan::Insertion,
            size: 120,
        };
        let mut labels = std::collections::BTreeSet::new();
        for i in 0..40 {
            let g = Resolver::new(&r, 1)
                .resolve(
                    &format!("site-{i}"),
                    &Allele::insertion("c", 30_000, Vec::new()),
                    &sym,
                )
                .unwrap()
                .unwrap();
            assert_eq!(g.allele.alt.len(), 120);
            if let Some(InsertSource::ReferenceCopy { contig, start, end }) = &g.insert {
                assert_eq!(r.fetch(contig, *start, *end).unwrap(), g.allele.alt);
            }
            labels.insert(g.stratum);
        }
        assert_eq!(
            labels.into_iter().collect::<Vec<_>>(),
            ["INS/random", "INS/ref_copy"]
        );
    }

    #[test]
    fn tandem_duplication_inserts_the_span_at_its_start() {
        let mut rng = Stream::new("unique", 3, "test");
        let seq = random(&mut rng, 20_000);
        let (_d, r) = reference_of(&seq);
        let (placeholder, sym) = parse_symbolic("c", 10_000, "<DUP>", "END=10150;SVLEN=150")
            .unwrap()
            .unwrap();
        let g = Resolver::new(&r, 1)
            .resolve("d", &placeholder, &sym)
            .unwrap()
            .unwrap();
        assert_eq!((g.allele.start, g.allele.end), (10_000, 10_000));
        assert_eq!(g.allele.alt, r.fetch("c", 10_000, 10_150).unwrap());
        assert_eq!(g.stratum, "DUP");
        assert!(matches!(
            g.insert,
            Some(InsertSource::TandemDuplication {
                start: 10_000,
                end: 10_150,
                ..
            })
        ));
    }

    #[test]
    fn deletions_and_edges_are_checked_against_the_reference() {
        let mut seq = vec![b'N'; 3_000];
        let mut rng = Stream::new("unique", 4, "test");
        seq.extend(random(&mut rng, 20_000));
        let (_d, r) = reference_of(&seq);
        let del = |pos| {
            parse_symbolic("c", pos, "<DEL>", "SVLEN=-100")
                .unwrap()
                .unwrap()
        };
        let (a, s) = del(10_000);
        let g = Resolver::new(&r, 1).resolve("a", &a, &s).unwrap().unwrap();
        assert_eq!((g.allele.start, g.allele.end), (10_000, 10_100));
        // Inside the N block, and running off the contig end.
        for pos in [1_000, 22_950] {
            let (a, s) = del(pos);
            assert!(
                Resolver::new(&r, 1).resolve("b", &a, &s).unwrap().is_err(),
                "{pos}"
            );
        }
    }
}
