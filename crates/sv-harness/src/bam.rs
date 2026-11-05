//! Harness-owned BAM handling.
//!
//! Aligners return packed BAM records. This module views them, sorts them, adds
//! what a caller needs, and reads and writes real BAM files. Evaluation uses this
//! parser rather than the caller's, so the two cannot share a decoding bug.

use std::collections::HashMap;
use std::io::{Read, Write};
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::error::{Error, Result, invalid, io_err};
use crate::profile::MateTags;

pub const FLAG_PAIRED: u16 = 0x1;
pub const FLAG_UNMAPPED: u16 = 0x4;
pub const FLAG_MATE_UNMAPPED: u16 = 0x8;
pub const FLAG_REVERSE: u16 = 0x10;
pub const FLAG_MATE_REVERSE: u16 = 0x20;
pub const FLAG_READ1: u16 = 0x40;
pub const FLAG_READ2: u16 = 0x80;
pub const FLAG_SECONDARY: u16 = 0x100;
pub const FLAG_SUPPLEMENTARY: u16 = 0x800;

/// The read group every simulated record belongs to.
pub const READ_GROUP: &str = "sim";

const FIXED_LEN: usize = 32;

/// A borrowed view of one BAM record body (without its `block_size` prefix).
#[derive(Debug, Clone, Copy)]
pub struct RawRecord<'a> {
    bytes: &'a [u8],
    name_len: usize,
    n_cigar: usize,
    seq_len: usize,
}

impl<'a> RawRecord<'a> {
    pub fn parse(bytes: &'a [u8]) -> Result<Self> {
        let bad = |d: &str| invalid("BAM record", d.to_owned());
        if bytes.len() < FIXED_LEN {
            return Err(bad("shorter than the fixed fields"));
        }
        let name_len = usize::from(bytes[8]);
        let n_cigar = usize::from(u16::from_le_bytes([bytes[12], bytes[13]]));
        let l_seq = i32::from_le_bytes(bytes[16..20].try_into().unwrap());
        let seq_len = usize::try_from(l_seq).map_err(|_| bad("negative l_seq"))?;
        let need = FIXED_LEN + name_len + 4 * n_cigar + seq_len.div_ceil(2) + seq_len;
        if bytes.len() < need || name_len == 0 {
            return Err(bad("truncated"));
        }
        Ok(Self {
            bytes,
            name_len,
            n_cigar,
            seq_len,
        })
    }

    fn i32_at(&self, at: usize) -> i32 {
        i32::from_le_bytes(self.bytes[at..at + 4].try_into().unwrap())
    }

    pub fn ref_id(&self) -> i32 {
        self.i32_at(0)
    }
    pub fn pos(&self) -> i32 {
        self.i32_at(4)
    }
    pub fn mapq(&self) -> u8 {
        self.bytes[9]
    }
    pub fn flag(&self) -> u16 {
        u16::from_le_bytes([self.bytes[14], self.bytes[15]])
    }
    pub fn next_ref_id(&self) -> i32 {
        self.i32_at(20)
    }
    pub fn next_pos(&self) -> i32 {
        self.i32_at(24)
    }
    pub fn tlen(&self) -> i32 {
        self.i32_at(28)
    }
    pub fn qname(&self) -> &'a [u8] {
        &self.bytes[FIXED_LEN..FIXED_LEN + self.name_len - 1]
    }
    pub fn seq_len(&self) -> usize {
        self.seq_len
    }
    pub fn has_flag(&self, f: u16) -> bool {
        self.flag() & f != 0
    }
    pub fn is_mapped(&self) -> bool {
        !self.has_flag(FLAG_UNMAPPED)
    }
    /// Neither secondary nor supplementary.
    pub fn is_primary(&self) -> bool {
        !self.has_flag(FLAG_SECONDARY | FLAG_SUPPLEMENTARY)
    }

    /// CIGAR as `(op, length)`, with `op` one of `MIDNSHP=X`.
    pub fn cigar(&self) -> impl Iterator<Item = (u8, u32)> + 'a {
        let start = FIXED_LEN + self.name_len;
        self.bytes[start..start + 4 * self.n_cigar]
            .chunks_exact(4)
            .map(|c| {
                let v = u32::from_le_bytes(c.try_into().unwrap());
                (b"MIDNSHP=X"[(v & 0xf).min(8) as usize], v >> 4)
            })
    }

    /// Reference bases covered by the alignment.
    pub fn ref_span(&self) -> u32 {
        self.cigar()
            .filter(|(op, _)| matches!(op, b'M' | b'D' | b'N' | b'=' | b'X'))
            .map(|(_, l)| l)
            .sum()
    }

    /// Half-open reference end.
    pub fn ref_end(&self) -> i64 {
        i64::from(self.pos()) + i64::from(self.ref_span())
    }

    /// CIGAR as text.
    pub fn cigar_string(&self) -> String {
        use std::fmt::Write;
        self.cigar().fold(String::new(), |mut s, (op, l)| {
            let _ = write!(s, "{l}{}", op as char);
            s
        })
    }

    /// Sequence as ASCII bases.
    pub fn seq(&self) -> Vec<u8> {
        let start = FIXED_LEN + self.name_len + 4 * self.n_cigar;
        (0..self.seq_len)
            .map(|i| {
                let b = self.bytes[start + i / 2];
                let code = if i % 2 == 0 { b >> 4 } else { b & 0xf };
                b"=ACMGRSVTWYHKDBN"[usize::from(code)]
            })
            .collect()
    }

    /// Phred base qualities.
    pub fn qual(&self) -> &'a [u8] {
        let start = FIXED_LEN + self.name_len + 4 * self.n_cigar + self.seq_len.div_ceil(2);
        &self.bytes[start..start + self.seq_len]
    }

    fn aux(&self) -> &'a [u8] {
        let start =
            FIXED_LEN + self.name_len + 4 * self.n_cigar + self.seq_len.div_ceil(2) + self.seq_len;
        &self.bytes[start..]
    }

    /// Aux tags as `(tag, type, raw value)`. Stops at malformed data.
    pub fn tags(&self) -> Vec<([u8; 2], u8, &'a [u8])> {
        let aux = self.aux();
        let mut out = Vec::new();
        let mut i = 0;
        while i + 3 <= aux.len() {
            let tag = [aux[i], aux[i + 1]];
            let ty = aux[i + 2];
            let start = i + 3;
            let size = |t: u8| match t {
                b'A' | b'c' | b'C' => Some(1),
                b's' | b'S' => Some(2),
                b'i' | b'I' | b'f' => Some(4),
                _ => None,
            };
            let len = match ty {
                b'Z' | b'H' => match aux[start..].iter().position(|&b| b == 0) {
                    Some(n) => n + 1,
                    None => break,
                },
                b'B' => {
                    if start + 5 > aux.len() {
                        break;
                    }
                    let Some(el) = size(aux[start]) else { break };
                    let n = u32::from_le_bytes(aux[start + 1..start + 5].try_into().unwrap());
                    5 + el * n as usize
                }
                t => match size(t) {
                    Some(n) => n,
                    None => break,
                },
            };
            if start + len > aux.len() {
                break;
            }
            out.push((tag, ty, &aux[start..start + len]));
            i = start + len;
        }
        out
    }

    pub fn has_tag(&self, tag: &[u8; 2]) -> bool {
        self.tags().iter().any(|(t, _, _)| t == tag)
    }

    /// An integer-typed tag's value, whatever width it was stored in.
    pub fn tag_int(&self, tag: &[u8; 2]) -> Option<i64> {
        self.tags()
            .into_iter()
            .find(|(t, _, _)| t == tag)
            .and_then(|(_, ty, v)| {
                Some(match ty {
                    b'c' => i64::from(v[0] as i8),
                    b'C' => i64::from(v[0]),
                    b's' => i64::from(i16::from_le_bytes(v.try_into().ok()?)),
                    b'S' => i64::from(u16::from_le_bytes(v.try_into().ok()?)),
                    b'i' => i64::from(i32::from_le_bytes(v.try_into().ok()?)),
                    b'I' => i64::from(u32::from_le_bytes(v.try_into().ok()?)),
                    _ => return None,
                })
            })
    }

    /// The mate's MAPQ from `MQ`. `None` means unknown, never low quality.
    pub fn mate_mapq(&self) -> Option<u8> {
        self.tag_int(b"MQ").and_then(|q| u8::try_from(q).ok())
    }

    /// The mate's CIGAR from `MC`, which gives its reference end and its clips.
    pub fn mate_cigar(&self) -> Option<&'a str> {
        self.tag_str(b"MC")
    }

    /// A `Z`-typed tag's text, without its terminator.
    pub fn tag_str(&self, tag: &[u8; 2]) -> Option<&'a str> {
        self.tags()
            .into_iter()
            .find(|(t, ty, _)| t == tag && *ty == b'Z')
            .and_then(|(_, _, v)| std::str::from_utf8(&v[..v.len() - 1]).ok())
    }
}

/// A contig in a BAM header.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct HeaderContig {
    pub name: String,
    pub len: u64,
}

/// A BAM header: its text and reference dictionary.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct BamHeader {
    pub text: String,
    pub contigs: Vec<HeaderContig>,
}

impl BamHeader {
    /// A coordinate-sorted header with the harness read group.
    pub fn for_simulation(contigs: Vec<HeaderContig>, program: &str) -> Self {
        let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n");
        for c in &contigs {
            text += &format!("@SQ\tSN:{}\tLN:{}\n", c.name, c.len);
        }
        text += &format!("@RG\tID:{READ_GROUP}\tSM:sim\tLB:sim\tPL:ILLUMINA\n");
        text += &format!("@PG\tID:aligner\tPN:{program}\n");
        Self { text, contigs }
    }

    pub fn contig_name(&self, ref_id: i32) -> Option<&str> {
        usize::try_from(ref_id)
            .ok()
            .and_then(|i| self.contigs.get(i))
            .map(|c| c.name.as_str())
    }
}

/// Coordinate-sorted alignments, as a caller receives them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AlignedSample {
    header: BamHeader,
    records: Vec<Vec<u8>>,
}

impl AlignedSample {
    /// Prepare raw aligner output: add the read group, optionally fill mate tags,
    /// and coordinate-sort. The sort order is total, so the result is deterministic.
    pub fn prepare(
        header: BamHeader,
        mut records: Vec<Vec<u8>>,
        mate_tags: MateTags,
    ) -> Result<Self> {
        for r in &records {
            RawRecord::parse(r)?;
        }
        match mate_tags {
            MateTags::Filled => fill_mate_tags(&mut records)?,
            MateTags::Absent => strip_mate_tags(&mut records)?,
        }
        for r in &mut records {
            if !RawRecord::parse(r)?.has_tag(b"RG") {
                r.extend_from_slice(b"RGZ");
                r.extend_from_slice(READ_GROUP.as_bytes());
                r.push(0);
            }
        }
        records.sort_by_cached_key(|r| {
            let v = RawRecord::parse(r).expect("validated above");
            // Unplaced records (ref_id -1) sort last, as the BAM spec requires.
            (
                v.ref_id() < 0,
                v.ref_id(),
                v.pos(),
                v.flag(),
                v.qname().to_vec(),
                r.clone(),
            )
        });
        Ok(Self { header, records })
    }

    pub fn header(&self) -> &BamHeader {
        &self.header
    }

    pub fn len(&self) -> usize {
        self.records.len()
    }

    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    /// Records in coordinate order.
    pub fn records(&self) -> impl Iterator<Item = RawRecord<'_>> {
        self.records
            .iter()
            .map(|r| RawRecord::parse(r).expect("validated when prepared"))
    }

    /// Write a real BGZF-compressed BAM.
    pub fn write_bam<W: Write>(&self, out: W) -> std::io::Result<()> {
        let mut w = noodles_bgzf::io::Writer::new(out);
        w.write_all(b"BAM\x01")?;
        w.write_all(&(self.header.text.len() as i32).to_le_bytes())?;
        w.write_all(self.header.text.as_bytes())?;
        w.write_all(&(self.header.contigs.len() as i32).to_le_bytes())?;
        for c in &self.header.contigs {
            w.write_all(&(c.name.len() as i32 + 1).to_le_bytes())?;
            w.write_all(c.name.as_bytes())?;
            w.write_all(&[0])?;
            w.write_all(&(c.len as i32).to_le_bytes())?;
        }
        for r in &self.records {
            w.write_all(&(r.len() as u32).to_le_bytes())?;
            w.write_all(r)?;
        }
        w.finish()?;
        Ok(())
    }

    /// The BAM bytes in memory, so a production reader over `impl Read` runs on
    /// the same decoding path it uses for real files.
    pub fn to_bam_bytes(&self) -> Vec<u8> {
        let mut out = Vec::new();
        self.write_bam(&mut out).expect("write to Vec cannot fail");
        out
    }

    pub fn write_bam_file(&self, path: impl AsRef<Path>) -> Result<()> {
        let path = path.as_ref();
        let f = std::fs::File::create(path).map_err(io_err(path))?;
        self.write_bam(std::io::BufWriter::new(f))
            .map_err(io_err(path))
    }

    /// Read a BAM written by this harness or any other tool.
    pub fn read_bam_file(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        let f = std::fs::File::open(path).map_err(io_err(path))?;
        let mut data = Vec::new();
        flate2::read::MultiGzDecoder::new(std::io::BufReader::new(f))
            .read_to_end(&mut data)
            .map_err(io_err(path))?;
        Self::parse_bam(&data).map_err(|e| invalid("BAM", format!("{}: {e}", path.display())))
    }

    fn parse_bam(data: &[u8]) -> Result<Self> {
        let mut cur = Cursor { data, at: 0 };
        if cur.take(4)? != b"BAM\x01" {
            return Err(invalid("BAM", "bad magic"));
        }
        let l_text = cur.i32()? as usize;
        let text = String::from_utf8_lossy(cur.take(l_text)?)
            .trim_end_matches('\0')
            .to_owned();
        let n_ref = cur.i32()?;
        let mut contigs = Vec::with_capacity(n_ref.max(0) as usize);
        for _ in 0..n_ref {
            let l = cur.i32()? as usize;
            let name = cur.take(l)?;
            let name = String::from_utf8_lossy(&name[..l.saturating_sub(1)]).into_owned();
            let len = cur.i32()? as u64;
            contigs.push(HeaderContig { name, len });
        }
        let mut records = Vec::new();
        while cur.at < data.len() {
            let n = cur.i32()? as usize;
            let body = cur.take(n)?;
            RawRecord::parse(body)?;
            records.push(body.to_vec());
        }
        Ok(Self {
            header: BamHeader { text, contigs },
            records,
        })
    }
}

struct Cursor<'a> {
    data: &'a [u8],
    at: usize,
}

impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let end = self
            .at
            .checked_add(n)
            .filter(|&e| e <= self.data.len())
            .ok_or_else(|| Error::Invalid {
                what: "BAM",
                detail: "truncated".into(),
            })?;
        let s = &self.data[self.at..end];
        self.at = end;
        Ok(s)
    }

    fn i32(&mut self) -> Result<i32> {
        Ok(i32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
}

/// Remove `MQ` and `MC`, which the aligner emits but many real BAMs lack.
fn strip_mate_tags(records: &mut [Vec<u8>]) -> Result<()> {
    for r in records.iter_mut() {
        let v = RawRecord::parse(r)?;
        if !(v.has_tag(b"MQ") || v.has_tag(b"MC")) {
            continue;
        }
        let fixed = r.len() - v.aux().len();
        let mut kept = Vec::with_capacity(v.aux().len());
        for (tag, ty, value) in v.tags() {
            if &tag != b"MQ" && &tag != b"MC" {
                kept.extend_from_slice(&tag);
                kept.push(ty);
                kept.extend_from_slice(value);
            }
        }
        r.truncate(fixed);
        r.extend_from_slice(&kept);
    }
    Ok(())
}

/// Add `MQ` and `MC` from each read's mate, where they are not present.
fn fill_mate_tags(records: &mut [Vec<u8>]) -> Result<()> {
    // Primary alignment of each read: (qname, is_read1) -> (mapq, cigar).
    let mut primary: HashMap<(Vec<u8>, bool), (u8, String)> = HashMap::new();
    for r in records.iter() {
        let v = RawRecord::parse(r)?;
        if v.is_primary() && v.is_mapped() {
            primary.insert(
                (v.qname().to_vec(), v.has_flag(FLAG_READ1)),
                (v.mapq(), v.cigar_string()),
            );
        }
    }
    for r in records.iter_mut() {
        let v = RawRecord::parse(r)?;
        let mate = (v.qname().to_vec(), !v.has_flag(FLAG_READ1));
        let Some((mq, mc)) = primary.get(&mate) else {
            continue;
        };
        let (has_mq, has_mc) = (v.has_tag(b"MQ"), v.has_tag(b"MC"));
        if !has_mq {
            r.extend_from_slice(b"MQi");
            r.extend_from_slice(&i32::from(*mq).to_le_bytes());
        }
        if !has_mc {
            r.extend_from_slice(b"MCZ");
            r.extend_from_slice(mc.as_bytes());
            r.push(0);
        }
    }
    Ok(())
}

/// Build a record body. Used by hand-written fixtures and tests, which need exact
/// records no aligner can be relied on to produce.
#[derive(Debug, Clone)]
pub struct RecordBuilder {
    pub qname: String,
    pub flag: u16,
    pub ref_id: i32,
    pub pos: i32,
    pub mapq: u8,
    pub cigar: Vec<(u8, u32)>,
    pub next_ref_id: i32,
    pub next_pos: i32,
    pub tlen: i32,
    pub seq: Vec<u8>,
    pub qual: u8,
    pub tags: Vec<u8>,
}

impl RecordBuilder {
    pub fn new(qname: &str, flag: u16, ref_id: i32, pos: i32, cigar: &[(u8, u32)]) -> Self {
        let seq_len: u32 = cigar
            .iter()
            .filter(|(op, _)| matches!(op, b'M' | b'I' | b'S' | b'=' | b'X'))
            .map(|(_, l)| l)
            .sum();
        Self {
            qname: qname.to_owned(),
            flag,
            ref_id,
            pos,
            mapq: 60,
            cigar: cigar.to_vec(),
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            seq: vec![b'A'; seq_len as usize],
            qual: 30,
            tags: Vec::new(),
        }
    }

    pub fn z_tag(mut self, tag: &[u8; 2], value: &str) -> Self {
        self.tags.extend_from_slice(tag);
        self.tags.push(b'Z');
        self.tags.extend_from_slice(value.as_bytes());
        self.tags.push(0);
        self
    }

    pub fn build(&self) -> Vec<u8> {
        let mut r = Vec::new();
        r.extend_from_slice(&self.ref_id.to_le_bytes());
        r.extend_from_slice(&self.pos.to_le_bytes());
        r.push(self.qname.len() as u8 + 1);
        r.push(self.mapq);
        r.extend_from_slice(&0u16.to_le_bytes()); // bin, ignored by this harness
        r.extend_from_slice(&(self.cigar.len() as u16).to_le_bytes());
        r.extend_from_slice(&self.flag.to_le_bytes());
        r.extend_from_slice(&(self.seq.len() as i32).to_le_bytes());
        r.extend_from_slice(&self.next_ref_id.to_le_bytes());
        r.extend_from_slice(&self.next_pos.to_le_bytes());
        r.extend_from_slice(&self.tlen.to_le_bytes());
        r.extend_from_slice(self.qname.as_bytes());
        r.push(0);
        for (op, len) in &self.cigar {
            let code = b"MIDNSHP=X".iter().position(|b| b == op).expect("cigar op") as u32;
            r.extend_from_slice(&(len << 4 | code).to_le_bytes());
        }
        for pair in self.seq.chunks(2) {
            let code = |b: u8| match b {
                b'A' => 1u8,
                b'C' => 2,
                b'G' => 4,
                b'T' => 8,
                _ => 15,
            };
            let lo = pair.get(1).map_or(0, |&b| code(b));
            r.push(code(pair[0]) << 4 | lo);
        }
        r.extend(std::iter::repeat_n(self.qual, self.seq.len()));
        r.extend_from_slice(&self.tags);
        r
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn header() -> BamHeader {
        BamHeader::for_simulation(
            vec![HeaderContig {
                name: "c".into(),
                len: 10_000,
            }],
            "test",
        )
    }

    #[test]
    fn parses_what_it_builds() {
        let body = RecordBuilder::new(
            "read1",
            FLAG_PAIRED | FLAG_READ1,
            0,
            100,
            &[(b'M', 10), (b'D', 5), (b'M', 3), (b'S', 2)],
        )
        .z_tag(b"SA", "c,500,+,10M,60,0;")
        .build();
        let v = RawRecord::parse(&body).unwrap();
        assert_eq!(v.qname(), b"read1");
        assert_eq!(v.pos(), 100);
        assert_eq!(v.ref_span(), 18);
        assert_eq!(v.ref_end(), 118);
        assert_eq!(v.cigar_string(), "10M5D3M2S");
        assert_eq!(v.seq().len(), 15);
        assert_eq!(v.qual().len(), 15);
        assert_eq!(v.tag_str(b"SA"), Some("c,500,+,10M,60,0;"));
        assert!(v.is_primary() && v.is_mapped());
    }

    #[test]
    fn odd_length_sequence_round_trips() {
        let mut b = RecordBuilder::new("r", 0, 0, 0, &[(b'M', 3)]);
        b.seq = b"ACG".to_vec();
        let body = b.build();
        assert_eq!(RawRecord::parse(&body).unwrap().seq(), b"ACG");
    }

    #[test]
    fn truncated_records_are_rejected() {
        let body = RecordBuilder::new("r", 0, 0, 0, &[(b'M', 20)]).build();
        assert!(RawRecord::parse(&body[..body.len() - 1]).is_err());
        assert!(RawRecord::parse(&body[..10]).is_err());
    }

    #[test]
    fn prepare_sorts_and_adds_read_group() {
        let recs = vec![
            RecordBuilder::new("c", FLAG_UNMAPPED, -1, -1, &[]).build(),
            RecordBuilder::new("b", 0, 0, 200, &[(b'M', 5)]).build(),
            RecordBuilder::new("a", 0, 0, 100, &[(b'M', 5)]).build(),
        ];
        let s = AlignedSample::prepare(header(), recs, MateTags::Absent).unwrap();
        let names: Vec<_> = s.records().map(|r| r.qname().to_vec()).collect();
        assert_eq!(names, vec![b"a".to_vec(), b"b".to_vec(), b"c".to_vec()]);
        assert!(s.records().all(|r| r.tag_str(b"RG") == Some(READ_GROUP)));
    }

    #[test]
    fn mate_tags_are_filled_only_when_requested() {
        let recs = || {
            let mut a = RecordBuilder::new("q", FLAG_PAIRED | FLAG_READ1, 0, 100, &[(b'M', 5)]);
            a.mapq = 13;
            let mut b = RecordBuilder::new("q", FLAG_PAIRED | FLAG_READ2, 0, 300, &[(b'M', 7)]);
            b.mapq = 44;
            vec![a.build(), b.build()]
        };
        let absent = AlignedSample::prepare(header(), recs(), MateTags::Absent).unwrap();
        assert!(absent.records().all(|r| !r.has_tag(b"MQ")));

        let filled = AlignedSample::prepare(header(), recs(), MateTags::Filled).unwrap();
        let v: Vec<_> = filled.records().collect();
        assert_eq!(v[0].tag_str(b"MC"), Some("7M"));
        assert_eq!(v[1].tag_str(b"MC"), Some("5M"));
        assert_eq!(v[0].mate_mapq(), Some(44));
        assert_eq!(v[1].mate_mapq(), Some(13));
        assert_eq!(v[0].mate_cigar(), Some("7M"));
        assert_eq!(absent.records().next().unwrap().mate_mapq(), None);
    }

    #[test]
    fn absent_removes_mate_tags_and_keeps_the_rest() {
        let r = RecordBuilder::new("q", 0, 0, 1, &[(b'M', 5)])
            .z_tag(b"NM", "x")
            .z_tag(b"MC", "5M")
            .z_tag(b"SA", "c,1,+,5M,60,0;")
            .build();
        let s = AlignedSample::prepare(header(), vec![r], MateTags::Absent).unwrap();
        let v = s.records().next().unwrap();
        assert!(!v.has_tag(b"MC"));
        assert_eq!(v.tag_str(b"NM"), Some("x"));
        assert_eq!(v.tag_str(b"SA"), Some("c,1,+,5M,60,0;"));
        assert_eq!(v.tag_str(b"RG"), Some(READ_GROUP));
    }

    #[test]
    fn bam_file_round_trip() {
        let dir = tempfile::tempdir().unwrap();
        let recs = vec![
            RecordBuilder::new("x", 0, 0, 10, &[(b'M', 50)]).build(),
            RecordBuilder::new("y", 0, 0, 20, &[(b'M', 50)])
                .z_tag(b"SA", "c,1,+,5M,60,0;")
                .build(),
        ];
        let s = AlignedSample::prepare(header(), recs, MateTags::Absent).unwrap();
        let p = dir.path().join("a.bam");
        s.write_bam_file(&p).unwrap();
        let back = AlignedSample::read_bam_file(&p).unwrap();
        assert_eq!(back.header().contigs, s.header().contigs);
        assert_eq!(back, s);
    }
}
