//! What to simulate: alleles, cases, and where they came from.
//!
//! All coordinates are 0-based half-open. A breakpoint lies between bases.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::error::{Result, SkipReason, invalid};

pub(crate) mod seq_serde {
    use serde::{Deserialize, Deserializer, Serializer};

    pub fn serialize<S: Serializer>(v: &[u8], s: S) -> Result<S::Ok, S::Error> {
        s.serialize_str(&String::from_utf8_lossy(v))
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<u8>, D::Error> {
        Ok(String::deserialize(d)?.into_bytes())
    }
}

/// The shape of an allele once it is minimally represented.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
pub enum SvKind {
    Del,
    Ins,
    /// Replaces reference bases with different bases.
    Complex,
}

impl SvKind {
    pub fn as_str(self) -> &'static str {
        match self {
            SvKind::Del => "DEL",
            SvKind::Ins => "INS",
            SvKind::Complex => "COMPLEX",
        }
    }
}

/// A sequence change: reference `[start, end)` is replaced by `alt`.
///
/// A deletion has an empty `alt`. An insertion has `start == end`. The anchor
/// base of a VCF record is not part of either.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Allele {
    pub contig: String,
    pub start: u64,
    pub end: u64,
    #[serde(with = "seq_serde")]
    pub alt: Vec<u8>,
}

impl Allele {
    pub fn deletion(contig: impl Into<String>, start: u64, len: u64) -> Self {
        Self {
            contig: contig.into(),
            start,
            end: start + len,
            alt: Vec::new(),
        }
    }

    pub fn insertion(contig: impl Into<String>, pos: u64, seq: impl Into<Vec<u8>>) -> Self {
        Self {
            contig: contig.into(),
            start: pos,
            end: pos,
            alt: seq.into(),
        }
    }

    /// Build a minimal allele from VCF `POS` (1-based), `REF` and one explicit
    /// `ALT`, trimming shared bases so the anchor is not part of the payload.
    pub fn from_vcf(
        contig: &str,
        pos_1based: u64,
        reference: &[u8],
        alt: &[u8],
    ) -> std::result::Result<Self, SkipReason> {
        let valid = |s: &[u8]| {
            !s.is_empty()
                && s.iter()
                    .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N'))
        };
        if !valid(reference) || !valid(alt) {
            let shown = String::from_utf8_lossy(&alt[..alt.len().min(32)]).into_owned();
            return Err(SkipReason::UnsupportedAllele { detail: shown });
        }
        if pos_1based == 0 {
            return Err(SkipReason::UnsupportedAllele {
                detail: "POS 0".into(),
            });
        }
        let r = reference.to_ascii_uppercase();
        let a = alt.to_ascii_uppercase();
        let suffix = r
            .iter()
            .rev()
            .zip(a.iter().rev())
            .take_while(|(x, y)| x == y)
            .count();
        let (r2, a2) = (&r[..r.len() - suffix], &a[..a.len() - suffix]);
        let prefix = r2.iter().zip(a2).take_while(|(x, y)| x == y).count();
        let (r3, a3) = (&r2[prefix..], &a2[prefix..]);
        if r3.is_empty() && a3.is_empty() {
            return Err(SkipReason::UnsupportedAllele {
                detail: "REF equals ALT".into(),
            });
        }
        let start = pos_1based - 1 + prefix as u64;
        Ok(Self {
            contig: contig.to_owned(),
            start,
            end: start + r3.len() as u64,
            alt: a3.to_vec(),
        })
    }

    pub fn kind(&self) -> SvKind {
        match (self.end == self.start, self.alt.is_empty()) {
            (true, false) => SvKind::Ins,
            (false, true) => SvKind::Del,
            _ => SvKind::Complex,
        }
    }

    pub fn ref_len(&self) -> u64 {
        self.end - self.start
    }

    /// Change in length: negative for deletions.
    pub fn sv_len(&self) -> i64 {
        self.alt.len() as i64 - self.ref_len() as i64
    }

    /// Absolute size used for stratification.
    pub fn size(&self) -> u64 {
        self.sv_len().unsigned_abs()
    }
}

/// How an inserted sequence was obtained. These behave differently once aligned:
/// random sequence has no mapping target, while a copy has a donor locus.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InsertSource {
    Explicit,
    Random,
    ReferenceCopy {
        contig: String,
        start: u64,
        end: u64,
    },
    /// A genomic copy of a high-copy interspersed repeat, found by the rule in
    /// [`crate::gnomad`], standing in for a mobile-element insertion. `family` is
    /// the label the catalog gave; the copy is not verified to belong to it.
    MobileElementCopy {
        family: String,
        contig: String,
        start: u64,
        end: u64,
        /// The copy is inserted as its reverse complement.
        reverse: bool,
    },
    /// The reference span that a tandem duplication repeats, inserted at its start.
    TandemDuplication {
        contig: String,
        start: u64,
        end: u64,
    },
}

impl InsertSource {
    /// A stable short label for stratifying results.
    pub fn label(&self) -> &'static str {
        match self {
            InsertSource::Explicit => "explicit",
            InsertSource::Random => "random",
            InsertSource::ReferenceCopy { .. } => "ref_copy",
            InsertSource::MobileElementCopy { .. } => "mei_copy",
            InsertSource::TandemDuplication { .. } => "tandem_dup",
        }
    }
}

/// Where a case came from.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "source", rename_all = "snake_case")]
pub enum CaseSource {
    /// A known site. Simulated as `0/1` whatever the sample's genotype was.
    KnownSite {
        catalog: String,
        site_id: String,
        input_genotype: String,
        annotations: BTreeMap<String, String>,
        /// How a symbolic record's inserted sequence was generated.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        insert: Option<InsertSource>,
    },
    Inline {
        insert: Option<InsertSource>,
    },
    Generated {
        generator_seed: u64,
        insert: Option<InsertSource>,
    },
    /// A requested region with no event in it.
    Region,
}

/// What a case simulates.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CaseKind {
    /// One haplotype carries the allele, the other is reference.
    Event(Allele),
    /// Both haplotypes are reference across this core interval.
    Null {
        contig: String,
        start: u64,
        end: u64,
    },
}

/// One event, or one deliberate absence of an event, in a local context.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Case {
    pub id: String,
    /// Random-stream key. A matching null shares its event's key, so the two
    /// have the same context and identical haplotype-A fragments.
    pub key: String,
    pub kind: CaseKind,
    pub source: CaseSource,
}

impl Case {
    pub fn new(id: impl Into<String>, allele: Allele, source: CaseSource) -> Self {
        let id = id.into();
        Self {
            key: id.clone(),
            id,
            kind: CaseKind::Event(allele),
            source,
        }
    }

    /// An inline event, named from its coordinates.
    pub fn inline(allele: Allele) -> Self {
        let id = format!(
            "{}-{}-{}-{}",
            allele.contig,
            allele.start,
            allele.kind().as_str(),
            allele.size()
        );
        let insert = (!allele.alt.is_empty()).then_some(InsertSource::Explicit);
        Self::new(id, allele, CaseSource::Inline { insert })
    }

    /// A region with nothing in it.
    pub fn null_region(contig: impl Into<String>, start: u64, end: u64) -> Self {
        let contig = contig.into();
        let id = format!("{contig}-{start}-{end}-NULL");
        Self {
            key: id.clone(),
            id,
            kind: CaseKind::Null { contig, start, end },
            source: CaseSource::Region,
        }
    }

    /// The matching null: same context, seed, profile and background variation,
    /// without the event. Returns `None` if this is already a null.
    pub fn matching_null(&self) -> Option<Self> {
        let CaseKind::Event(a) = &self.kind else {
            return None;
        };
        Some(Self {
            id: format!("{}.null", self.id),
            key: self.key.clone(),
            kind: CaseKind::Null {
                contig: a.contig.clone(),
                start: a.start,
                end: a.end,
            },
            source: self.source.clone(),
        })
    }

    pub fn allele(&self) -> Option<&Allele> {
        match &self.kind {
            CaseKind::Event(a) => Some(a),
            CaseKind::Null { .. } => None,
        }
    }

    pub fn is_null(&self) -> bool {
        self.allele().is_none()
    }

    pub fn contig(&self) -> &str {
        match &self.kind {
            CaseKind::Event(a) => &a.contig,
            CaseKind::Null { contig, .. } => contig,
        }
    }

    /// The reference interval the context is built around.
    pub fn core(&self) -> (u64, u64) {
        match &self.kind {
            CaseKind::Event(a) => (a.start, a.end),
            CaseKind::Null { start, end, .. } => (*start, *end),
        }
    }

    /// The sequence-context stratum from catalog annotations, for reports.
    pub fn context_class(&self) -> &str {
        if let CaseSource::KnownSite { annotations, .. } = &self.source {
            // Generated gnomAD alleles carry their own type/payload stratum.
            if let Some(stratum) = annotations.get(crate::gnomad::STRATUM_KEY) {
                return stratum;
            }
            if annotations.contains_key("TRF") {
                return "tandem";
            }
            if let Some(class) = annotations.get("RM_clsfam") {
                return class.split('/').next().unwrap_or(class);
            }
            return "other";
        }
        "unannotated"
    }
}

/// Size bins used for stratification.
pub fn size_bin(size: u64) -> &'static str {
    match size {
        0..=19 => "<20",
        20..=29 => "20-29",
        30..=39 => "30-39",
        40..=49 => "40-49",
        50..=99 => "50-99",
        100..=299 => "100-299",
        300..=999 => "300-999",
        1_000..=4_999 => "1k-5k",
        5_000..=49_999 => "5k-50k",
        _ => ">=50k",
    }
}

/// Parse an inline event: `DEL:chr19:1000000:500` removes 500 bases at 0-based
/// offset 1000000, and `INS:chr19:1000000:ACGT` inserts the bases at that
/// breakpoint. `INS:chr19:1000000:300` asks for 300 seeded random bases, which
/// [`crate::generate::InsertMaker`] fills in; its length is returned separately.
pub fn parse_inline(text: &str) -> Result<InlineEvent> {
    let bad = || invalid("event", format!("{text}: expected TYPE:contig:pos:len|seq"));
    let mut it = text.split(':');
    let (Some(kind), Some(contig), Some(pos), Some(arg), None) =
        (it.next(), it.next(), it.next(), it.next(), it.next())
    else {
        return Err(bad());
    };
    let pos: u64 = pos.parse().map_err(|_| bad())?;
    match kind {
        "DEL" => Ok(InlineEvent::Allele(Allele::deletion(
            contig,
            pos,
            arg.parse().map_err(|_| bad())?,
        ))),
        "INS" => match arg.parse::<u64>() {
            Ok(len) if len > 0 => Ok(InlineEvent::RandomInsertion {
                contig: contig.to_owned(),
                pos,
                len,
            }),
            _ if !arg.is_empty()
                && arg
                    .bytes()
                    .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')) =>
            {
                Ok(InlineEvent::Allele(Allele::insertion(
                    contig,
                    pos,
                    arg.to_ascii_uppercase(),
                )))
            }
            _ => Err(bad()),
        },
        _ => Err(bad()),
    }
}

/// A parsed `--event`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum InlineEvent {
    Allele(Allele),
    RandomInsertion { contig: String, pos: u64, len: u64 },
}

#[cfg(test)]
mod tests {
    use super::*;

    // Hand-checked against VCF semantics: POS 101 is 0-based 100, the anchor.
    #[test]
    fn vcf_deletion_excludes_anchor() {
        let a = Allele::from_vcf("c", 101, b"ACGTT", b"A").unwrap();
        assert_eq!((a.start, a.end), (101, 105));
        assert!(a.alt.is_empty());
        assert_eq!(a.kind(), SvKind::Del);
        assert_eq!(a.sv_len(), -4);
    }

    #[test]
    fn vcf_insertion_excludes_anchor() {
        let a = Allele::from_vcf("c", 101, b"A", b"ACGG").unwrap();
        assert_eq!((a.start, a.end), (101, 101));
        assert_eq!(a.alt, b"CGG");
        assert_eq!(a.kind(), SvKind::Ins);
    }

    #[test]
    fn vcf_replacement_is_complex_and_trims_both_ends() {
        let a = Allele::from_vcf("c", 11, b"AGGT", b"ACCCT").unwrap();
        assert_eq!((a.start, a.end), (11, 13));
        assert_eq!(a.alt, b"CCC");
        assert_eq!(a.kind(), SvKind::Complex);
    }

    #[test]
    fn symbolic_and_spanning_alts_are_skips() {
        for alt in [&b"<DEL>"[..], b"*", b"A[chr2:5["] {
            assert!(matches!(
                Allele::from_vcf("c", 1, b"A", alt),
                Err(SkipReason::UnsupportedAllele { .. })
            ));
        }
    }

    #[test]
    fn matching_null_shares_key_and_core() {
        let e = Case::inline(Allele::deletion("c", 100, 50));
        let n = e.matching_null().unwrap();
        assert_eq!(n.key, e.key);
        assert_ne!(n.id, e.id);
        assert_eq!(n.core(), (100, 150));
        assert!(n.is_null());
        assert!(n.matching_null().is_none());
    }

    #[test]
    fn inline_parsing() {
        assert_eq!(
            parse_inline("DEL:chr1:10:5").unwrap(),
            InlineEvent::Allele(Allele::deletion("chr1", 10, 5))
        );
        assert_eq!(
            parse_inline("INS:chr1:10:acg").unwrap(),
            InlineEvent::Allele(Allele::insertion("chr1", 10, b"ACG".to_vec()))
        );
        assert!(matches!(
            parse_inline("INS:chr1:10:300").unwrap(),
            InlineEvent::RandomInsertion { len: 300, .. }
        ));
        assert!(parse_inline("INS:chr1:10:0").is_err());
        assert!(parse_inline("INV:chr1:10:5").is_err());
        assert!(parse_inline("DEL:chr1:x:5").is_err());
    }
}
