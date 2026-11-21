//! Decoding alignments into the small form extraction uses.

use std::io::Read;

use noodles_bam as bam;
use noodles_sam::alignment::record::cigar::op::Kind;
use noodles_sam::alignment::record::data::field::{Tag, Value};

use crate::error::{Error, Result};

pub const PAIRED: u16 = 0x1;
pub const UNMAPPED: u16 = 0x4;
pub const MATE_UNMAPPED: u16 = 0x8;
pub const REVERSE: u16 = 0x10;
pub const MATE_REVERSE: u16 = 0x20;
pub const FIRST: u16 = 0x40;
pub const SECONDARY: u16 = 0x100;
pub const QC_FAIL: u16 = 0x200;
pub const DUPLICATE: u16 = 0x400;
pub const SUPPLEMENTARY: u16 = 0x800;

/// Eligible reads to see before the first mate-tag check, so a BAM without the tags
/// fails within seconds rather than after a whole-genome scan.
pub const MATE_TAG_EARLY_CHECK: u64 = 100_000;

/// A CIGAR operation, as its SAM letter and length.
pub type CigarOp = (u8, u32);

/// How many reads that could carry `MQ` and `MC` do.
///
/// Discordant pairs, outward-facing pairs and fragment spans need these tags, so a BAM
/// without them would run but silently lose that evidence.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct MateTagCoverage {
    /// Primary, mapped reads with a mapped mate that are not duplicates or QC failures.
    pub eligible: u64,
    pub mq: u64,
    pub mc: u64,
}

impl MateTagCoverage {
    pub fn observe(&mut self, a: &Alignment) {
        const IGNORED: u16 =
            UNMAPPED | MATE_UNMAPPED | SECONDARY | QC_FAIL | DUPLICATE | SUPPLEMENTARY;
        if !a.has(PAIRED) || a.has(IGNORED) {
            return;
        }
        self.eligible += 1;
        self.mq += u64::from(a.mate_mapq.is_some());
        self.mc += u64::from(a.mate_cigar.is_some());
    }

    /// Fail unless each tag is on most eligible reads, meaning more than half. A BAM with
    /// no eligible reads passes, since the tags have nothing to describe.
    pub fn check(&self) -> Result<()> {
        let missing: Vec<String> = [("MQ", self.mq), ("MC", self.mc)]
            .into_iter()
            .filter(|&(_, present)| present.saturating_mul(2) <= self.eligible && self.eligible > 0)
            .map(|(tag, present)| format!("{tag} on {present} of {}", self.eligible))
            .collect();
        if missing.is_empty() {
            return Ok(());
        }
        Err(Error::Invalid(format!(
            "most paired reads lack mate tags ({}). The caller needs MQ and MC for discordant \
             pairs, outward-facing pairs and fragment spans. Add both to the BAM, for example \
             with `dupblaster --add-mate-tags`",
            missing.join(", ")
        )))
    }
}

/// One alignment. Coordinates are 0-based. Sequence is in reference orientation,
/// as stored in BAM.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Alignment {
    pub name: Vec<u8>,
    pub flags: u16,
    pub tid: i32,
    pub pos: i64,
    pub mapq: u8,
    pub cigar: Vec<CigarOp>,
    pub seq: Vec<u8>,
    pub mate_tid: i32,
    pub mate_pos: i64,
    pub tlen: i64,
    /// `SA` tag text.
    pub sa: Option<String>,
    /// BWA alternative placements (`XA`), not supplementary splits.
    pub xa: Option<String>,
    /// Mate MAPQ from `MQ`. `None` is unknown, never low.
    pub mate_mapq: Option<u8>,
    /// Mate CIGAR from `MC`.
    pub mate_cigar: Option<String>,
    /// Edit distance from `NM`.
    pub edit_distance: Option<u32>,
}

impl Alignment {
    pub fn has(&self, flag: u16) -> bool {
        self.flags & flag != 0
    }

    /// Half-open reference end.
    pub fn ref_end(&self) -> i64 {
        self.pos + ref_span(&self.cigar)
    }
}

/// Reference bases consumed by a CIGAR.
pub fn ref_span(cigar: &[CigarOp]) -> i64 {
    cigar
        .iter()
        .filter(|(op, _)| matches!(op, b'M' | b'D' | b'N' | b'=' | b'X'))
        .map(|(_, l)| i64::from(*l))
        .sum()
}

/// Parse CIGAR text such as `10S20M`.
pub fn parse_cigar(text: &str) -> Option<Vec<CigarOp>> {
    let mut out = Vec::new();
    let mut n = 0u32;
    let mut any = false;
    for b in text.bytes() {
        if b.is_ascii_digit() {
            n = n.checked_mul(10)?.checked_add(u32::from(b - b'0'))?;
            any = true;
        } else {
            if !any || !b"MIDNSHP=X".contains(&b) {
                return None;
            }
            out.push((b, n));
            n = 0;
            any = false;
        }
    }
    (!any && !out.is_empty()).then_some(out)
}

/// Contig names and lengths from a BAM header.
pub type Contigs = Vec<(String, u64)>;

/// Decode a whole BAM from any reader into memory.
pub fn read_bam(reader: impl Read) -> Result<(Contigs, Vec<Alignment>)> {
    let mut scan = BamScan::open(reader)?;
    let mut out = Vec::new();
    scan.for_each(|a| {
        out.push(a);
        Ok(())
    })?;
    Ok((scan.contigs, out))
}

/// A sequential scan of one BAM.
pub struct BamScan<R: Read> {
    pub contigs: Contigs,
    reader: bam::io::Reader<noodles_bgzf::io::Reader<R>>,
}

impl<R: Read> BamScan<R> {
    pub fn open(reader: R) -> Result<Self> {
        let io = |e| Error::Io("BAM".to_owned(), e);
        let mut reader = bam::io::Reader::new(reader);
        let header = reader.read_header().map_err(io)?;
        let contigs = header
            .reference_sequences()
            .iter()
            .map(|(name, rs)| (name.to_string(), usize::from(rs.length()) as u64))
            .collect();
        Ok(Self { contigs, reader })
    }

    /// Pass each record on as it is read.
    pub fn for_each(&mut self, mut on_record: impl FnMut(Alignment) -> Result<()>) -> Result<()> {
        let io = |e| Error::Io("BAM".to_owned(), e);
        for record in self.reader.records() {
            on_record(decode(&record.map_err(io)?).map_err(io)?)?;
        }
        Ok(())
    }
}

fn decode(r: &bam::Record) -> std::io::Result<Alignment> {
    let cigar: Vec<CigarOp> = r
        .cigar()
        .iter()
        .map(|op| {
            let op = op?;
            let c = match op.kind() {
                Kind::Match => b'M',
                Kind::Insertion => b'I',
                Kind::Deletion => b'D',
                Kind::Skip => b'N',
                Kind::SoftClip => b'S',
                Kind::HardClip => b'H',
                Kind::Pad => b'P',
                Kind::SequenceMatch => b'=',
                Kind::SequenceMismatch => b'X',
            };
            Ok((c, op.len() as u32))
        })
        .collect::<std::io::Result<_>>()?;
    let tid = r
        .reference_sequence_id()
        .transpose()?
        .map_or(-1, |t| t as i32);
    let mate_tid = r
        .mate_reference_sequence_id()
        .transpose()?
        .map_or(-1, |t| t as i32);
    let pos = r
        .alignment_start()
        .transpose()?
        .map_or(-1, |p| usize::from(p) as i64 - 1);
    let mate_pos = r
        .mate_alignment_start()
        .transpose()?
        .map_or(-1, |p| usize::from(p) as i64 - 1);
    let data = r.data();
    let text = |tag: Tag| -> std::io::Result<Option<String>> {
        Ok(match data.get(&tag).transpose()? {
            Some(Value::String(s)) => Some(s.to_string()),
            _ => None,
        })
    };
    let mate_mapq = match data.get(&Tag::MATE_MAPPING_QUALITY).transpose()? {
        Some(v) => v.as_int().and_then(|q| u8::try_from(q).ok()),
        None => None,
    };
    let edit_distance = match data.get(&Tag::EDIT_DISTANCE).transpose()? {
        Some(v) => v.as_int().and_then(|n| u32::try_from(n).ok()),
        None => None,
    };
    Ok(Alignment {
        name: r.name().map_or_else(Vec::new, |n| n.to_vec()),
        flags: u16::from(r.flags()),
        tid,
        pos,
        mapq: r.mapping_quality().map_or(255, u8::from),
        cigar,
        seq: r.sequence().iter().collect(),
        mate_tid,
        mate_pos,
        tlen: i64::from(r.template_length()),
        sa: text(Tag::OTHER_ALIGNMENTS)?,
        xa: text(Tag::new(b'X', b'A'))?,
        mate_mapq,
        mate_cigar: text(Tag::MATE_CIGAR)?,
        edit_distance,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cigar_text() {
        assert_eq!(
            parse_cigar("10S20M5D3M"),
            Some(vec![(b'S', 10), (b'M', 20), (b'D', 5), (b'M', 3)])
        );
        assert_eq!(parse_cigar("10"), None);
        assert_eq!(parse_cigar("M"), None);
        assert_eq!(parse_cigar("3Q"), None);
        assert_eq!(parse_cigar(""), None);
    }

    #[test]
    fn spans_count_reference_operations_only() {
        let c = parse_cigar("5H10S20M5D3I2N4=1X").unwrap();
        assert_eq!(ref_span(&c), 20 + 5 + 2 + 4 + 1);
    }

    fn paired(mq: Option<u8>, mc: Option<&str>) -> Alignment {
        Alignment {
            flags: PAIRED,
            mate_mapq: mq,
            mate_cigar: mc.map(str::to_owned),
            ..Alignment::default()
        }
    }

    fn coverage(reads: &[Alignment]) -> MateTagCoverage {
        let mut c = MateTagCoverage::default();
        reads.iter().for_each(|a| c.observe(a));
        c
    }

    #[test]
    fn tagged_reads_pass_and_each_missing_tag_is_named() {
        let both = paired(Some(60), Some("151M"));
        assert!(coverage(&[both]).check().is_ok());

        let no_mq = coverage(&[paired(None, Some("151M"))]).check().unwrap_err();
        assert!(no_mq.to_string().contains("(MQ on 0 of 1)"), "{no_mq}");

        let no_mc = coverage(&[paired(Some(60), None)]).check().unwrap_err();
        assert!(no_mc.to_string().contains("(MC on 0 of 1)"), "{no_mc}");

        let neither = coverage(&[paired(None, None)]).check().unwrap_err();
        assert!(
            neither.to_string().contains("(MQ on 0 of 1, MC on 0 of 1)"),
            "{neither}"
        );
    }

    #[test]
    fn most_means_more_than_half_of_reads() {
        let tagged = paired(Some(60), Some("151M"));
        let bare = paired(None, None);
        assert!(coverage(&[tagged.clone(), bare.clone()]).check().is_err());
        assert!(coverage(&[tagged.clone(), tagged, bare]).check().is_ok());
    }

    #[test]
    fn only_reads_that_could_carry_the_tags_count() {
        for flags in [
            0,
            PAIRED | UNMAPPED,
            PAIRED | MATE_UNMAPPED,
            PAIRED | SECONDARY,
            PAIRED | SUPPLEMENTARY,
            PAIRED | DUPLICATE,
            PAIRED | QC_FAIL,
        ] {
            let read = Alignment {
                flags,
                ..Alignment::default()
            };
            let c = coverage(&[read]);
            assert_eq!(c.eligible, 0, "flags {flags:#x}");
            assert!(c.check().is_ok(), "flags {flags:#x}");
        }
        assert!(MateTagCoverage::default().check().is_ok());
    }
}
