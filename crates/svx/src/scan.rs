//! One pass over a coordinate-sorted BAM, keeping only what calling needs, per contig.

use std::hash::{Hash, Hasher};
use std::io::Read;

use noodles_bam as bam;
use noodles_sam::alignment::record::data::field::{Tag, Value};

pub const PAIRED: u16 = 0x1;
pub const UNMAPPED: u16 = 0x4;
pub const MATE_UNMAPPED: u16 = 0x8;
pub const REVERSE: u16 = 0x10;
pub const MATE_REVERSE: u16 = 0x20;
pub const SECONDARY: u16 = 0x100;
pub const QC_FAIL: u16 = 0x200;
pub const DUPLICATE: u16 = 0x400;
pub const SUPPLEMENTARY: u16 = 0x800;

/// Depth bin width in bases.
pub const BIN: i64 = 100;

#[derive(Debug, Clone)]
pub struct ScanParams {
    /// Smallest gap, in deleted or inserted bases, kept as an observation.
    pub min_gap: u32,
    /// Gaps separated by at most this many aligned bases are one event.
    pub merge_gap: u32,
    /// Lowest MAPQ for a gap observation.
    pub min_gap_mapq: u8,
    /// Lowest MAPQ for pairs, splits, spans and depth.
    pub min_mapq: u8,
    /// Shortest soft clip that marks a locus for assembly.
    pub min_clip: u32,
    /// Lowest mean base quality of such a clip.
    pub min_clip_quality: f64,
    /// Shortest gap that marks a locus for assembly.
    pub min_signal_gap: u32,
    /// Fragments longer than this are discordant.
    pub discordant: i64,
    /// Fragments longer than this are not taken as deletions.
    pub max_fragment: i64,
    /// Shortest soft clip kept with its sequence for mobile-element calling; 0 keeps none.
    pub min_mei_clip: u32,
}

/// A read's CIGAR gap or chain of nearby gaps: reference `[start, end)` reads as `alt`.
#[derive(Debug, Clone)]
pub struct Gap {
    pub start: i64,
    pub end: i64,
    pub alt: Vec<u8>,
    pub frag: u64,
    pub mapq: u8,
}

/// A split read whose two parts join `start` to `end`, removing `[start, end)` and adding
/// `ins` between them.
#[derive(Debug, Clone)]
pub struct Split {
    pub start: i64,
    pub end: i64,
    pub ins: Vec<u8>,
    pub frag: u64,
}

/// A long inward-facing pair: the left read ends at `left_end`, the right starts at
/// `right_start`.
#[derive(Debug, Clone, Copy)]
pub struct Pair {
    pub left_end: i64,
    pub right_start: i64,
    pub tlen: i64,
    pub frag: u64,
}

/// A soft-clipped segment of a read at an insertion junction. `pos` is the reference
/// position where the aligned part ends (`right`) or begins; `seq` is the clipped bases in
/// reference orientation.
#[derive(Debug, Clone)]
pub struct Clip {
    pub pos: i64,
    pub right: bool,
    pub seq: Vec<u8>,
    pub frag: u64,
}

/// A read's aligned reference extent, for counting reads that span a breakpoint unchanged.
#[derive(Debug, Clone, Copy)]
pub struct Span {
    pub start: i64,
    pub end: i64,
    pub frag: u64,
}

#[derive(Debug, Default)]
pub struct ContigEvidence {
    pub tid: usize,
    pub spans: Vec<Span>,
    /// Concordant fragments, as (left read end, right read start).
    pub fragments: Vec<(i64, i64)>,
    pub gaps: Vec<Gap>,
    pub splits: Vec<Split>,
    pub pairs: Vec<Pair>,
    /// Aligned bases per `BIN`, from reads with MAPQ at least `min_mapq`.
    pub depth: Vec<u32>,
    /// Reference positions where a read is clipped or has a gap, which seed assembly.
    pub signals: Vec<(i64, u64)>,
    /// Soft clips at read ends, with sequence, for mobile-element calling.
    pub clips: Vec<Clip>,
    /// Quality soft clips from confidently placed reads, as (position, clip on the read's
    /// left, fragment), for reporting breakpoints that no call explains.
    pub clip_sides: Vec<(i64, bool, u64)>,
}

impl ContigEvidence {
    fn add_depth(&mut self, from: i64, to: i64) {
        let last = (to - 1) / BIN;
        if self.depth.len() <= last as usize {
            self.depth.resize(last as usize + 1, 0);
        }
        let mut p = from;
        while p < to {
            let b = p / BIN;
            let next = ((b + 1) * BIN).min(to);
            self.depth[b as usize] += (next - p) as u32;
            p = next;
        }
    }

    /// Median depth over bins with any reads.
    pub fn median_depth(&self) -> f64 {
        let mut d: Vec<u32> = self.depth.iter().copied().filter(|&v| v > 0).collect();
        if d.is_empty() {
            return 0.0;
        }
        let mid = d.len() / 2;
        let (_, m, _) = d.select_nth_unstable(mid);
        f64::from(*m) / BIN as f64
    }

    /// Mean depth over `[from, to)`, or `None` if it holds no whole bin.
    pub fn depth(&self, from: i64, to: i64) -> Option<f64> {
        let (a, b) = ((from.max(0) + BIN - 1) / BIN, to / BIN);
        if a >= b {
            return None;
        }
        let total: u64 = (a..b)
            .map(|i| u64::from(self.depth.get(i as usize).copied().unwrap_or(0)))
            .sum();
        Some(total as f64 / ((b - a) * BIN) as f64)
    }
}

#[derive(Debug, Default, Clone, Copy)]
pub struct ScanCounts {
    pub records: u64,
    pub used: u64,
    pub decoded: u64,
    pub gaps: u64,
    pub splits: u64,
    pub signals: u64,
    pub pairs: u64,
}

pub struct Header {
    pub contigs: Vec<(String, u64)>,
}

/// Parse CIGAR text such as `10S20M`.
fn parse_cigar(text: &str) -> Option<Vec<(u8, u32)>> {
    let mut out = Vec::new();
    let mut n: u32 = 0;
    let mut digits = false;
    for &c in text.as_bytes() {
        if c.is_ascii_digit() {
            n = n.checked_mul(10)?.checked_add(u32::from(c - b'0'))?;
            digits = true;
        } else {
            if !digits || !b"MIDNSHP=X".contains(&c) {
                return None;
            }
            out.push((c, n));
            n = 0;
            digits = false;
        }
    }
    (!digits && !out.is_empty()).then_some(out)
}

const OPS: &[u8; 9] = b"MIDNSHP=X";

/// Query extent `[start, end)` of the aligned part, counting clipped bases, and reference span.
fn extents(cigar: &[(u8, u32)]) -> (i64, i64, i64) {
    let lead: i64 = cigar
        .iter()
        .take_while(|(op, _)| matches!(op, b'S' | b'H'))
        .map(|&(_, l)| i64::from(l))
        .sum();
    let aligned: i64 = cigar
        .iter()
        .filter(|(op, _)| matches!(op, b'M' | b'I' | b'=' | b'X'))
        .map(|&(_, l)| i64::from(l))
        .sum();
    let span: i64 = cigar
        .iter()
        .filter(|(op, _)| matches!(op, b'M' | b'D' | b'N' | b'=' | b'X'))
        .map(|&(_, l)| i64::from(l))
        .sum();
    (lead, lead + aligned, span)
}

pub fn frag_id(name: &[u8]) -> u64 {
    let mut h = rustc_hash::FxHasher::default();
    name.hash(&mut h);
    h.finish()
}

/// Gap events in a CIGAR as (ref start, ref end, query start, query end).
fn gap_events(cigar: &[(u8, u32)], pos: i64, p: &ScanParams) -> Vec<(i64, i64, usize, usize)> {
    let mut out = Vec::new();
    let (mut r, mut q) = (pos, 0usize);
    // (ref start, query start, ref end, query end, deleted, inserted)
    let mut cur: Option<(i64, usize, i64, usize, u32, u32)> = None;
    let close = |c: Option<(i64, usize, i64, usize, u32, u32)>, out: &mut Vec<_>| {
        if let Some((rs, qs, re, qe, d, i)) = c
            && d.max(i) >= p.min_gap
        {
            out.push((rs, re, qs, qe));
        }
    };
    for &(op, len) in cigar {
        match op {
            b'M' | b'=' | b'X' => {
                if len > p.merge_gap {
                    close(cur.take(), &mut out);
                }
                r += i64::from(len);
                q += len as usize;
            }
            b'I' | b'D' => {
                let c = cur.get_or_insert((r, q, r, q, 0, 0));
                if op == b'I' {
                    q += len as usize;
                    c.5 += len;
                } else {
                    r += i64::from(len);
                    c.4 += len;
                }
                c.2 = r;
                c.3 = q;
            }
            b'S' => {
                close(cur.take(), &mut out);
                q += len as usize;
            }
            b'N' => {
                close(cur.take(), &mut out);
                r += i64::from(len);
            }
            _ => {}
        }
    }
    close(cur, &mut out);
    out
}

/// Scan `reader`, handing over each contig's evidence once the scan moves past it.
pub fn scan<R: Read>(
    reader: R,
    p: &ScanParams,
    mut on_contig: impl FnMut(ContigEvidence),
) -> std::io::Result<(Header, ScanCounts)> {
    let mut reader = bam::io::Reader::new(reader);
    let header = reader.read_header()?;
    let contigs: Vec<(String, u64)> = header
        .reference_sequences()
        .iter()
        .map(|(name, rs)| (name.to_string(), usize::from(rs.length()) as u64))
        .collect();
    let tid_of: rustc_hash::FxHashMap<&str, usize> =
        contigs.iter().enumerate().map(|(i, (n, _))| (n.as_str(), i)).collect();
    let mut counts = ScanCounts::default();
    let mut record = bam::Record::default();
    let mut ev: Option<ContigEvidence> = None;
    let mut cigar: Vec<(u8, u32)> = Vec::new();
    let started = std::time::Instant::now();
    while reader.read_record(&mut record)? != 0 {
        counts.records += 1;
        if counts.records.is_multiple_of(5_000_000) {
            eprintln!(
                "[{:>7.1}s] scanned {} records",
                started.elapsed().as_secs_f64(),
                counts.records
            );
        }
        let flags = u16::from(record.flags());
        if flags & (UNMAPPED | SECONDARY | QC_FAIL | DUPLICATE | SUPPLEMENTARY) != 0 {
            continue;
        }
        let Some(tid) = record.reference_sequence_id().transpose()? else {
            continue;
        };
        if ev.as_ref().is_none_or(|e| e.tid != tid) {
            if let Some(done) = ev.take() {
                on_contig(done);
            }
            ev = Some(ContigEvidence { tid, ..Default::default() });
        }
        let e = ev.as_mut().expect("just set");
        let Some(start) = record.alignment_start().transpose()? else {
            continue;
        };
        let pos = usize::from(start) as i64 - 1;
        let mapq = record.mapping_quality().map_or(255, u8::from);
        cigar.clear();
        for c in record.cigar().as_bytes().chunks_exact(4) {
            let v = u32::from_le_bytes([c[0], c[1], c[2], c[3]]);
            cigar.push((OPS.get((v & 0xf) as usize).copied().unwrap_or(b'M'), v >> 4));
        }
        counts.used += 1;
        let (_, _, span) = extents(&cigar);
        let end = pos + span;
        let name = record.name().map_or(&b""[..], |n| n.as_ref());
        let frag = frag_id(name);
        if mapq >= p.min_mapq {
            let mut r = pos;
            for &(op, len) in &cigar {
                let len = i64::from(len);
                match op {
                    b'M' | b'=' | b'X' => {
                        e.add_depth(r, r + len);
                        r += len;
                    }
                    b'D' | b'N' => r += len,
                    _ => {}
                }
            }
            e.spans.push(Span { start: pos, end, frag });
        }
        // Pairs, from the leftmost read of an inward-facing pair on one contig.
        if flags & PAIRED != 0
            && flags & MATE_UNMAPPED == 0
            && mapq >= p.min_mapq
            && record.mate_reference_sequence_id().transpose()? == Some(tid)
            && flags & REVERSE == 0
            && flags & MATE_REVERSE != 0
        {
            let tlen = i64::from(record.template_length());
            let mate_mapq = match record.data().get(&Tag::MATE_MAPPING_QUALITY).transpose()? {
                Some(v) => v.as_int().unwrap_or(0),
                None => 0,
            };
            if tlen > 0 && mate_mapq >= i64::from(p.min_mapq) {
                let mate = record
                    .mate_alignment_start()
                    .transpose()?
                    .map_or(pos, |m| usize::from(m) as i64 - 1);
                if tlen > p.discordant {
                    if tlen <= p.max_fragment {
                        e.pairs.push(Pair { left_end: end, right_start: mate, tlen, frag });
                        counts.pairs += 1;
                    }
                } else {
                    e.fragments.push((end, mate));
                }
            }
        }
        if mapq >= 1 {
            let mut r = pos;
            let mut q = 0usize;
            let last = cigar.len().saturating_sub(1);
            let mut clipped: Vec<(usize, usize, i64)> = Vec::new();
            for (i, &(op, len)) in cigar.iter().enumerate() {
                match op {
                    b'S' => {
                        if len >= p.min_clip && (i == 0 || i == last) {
                            clipped.push((q, q + len as usize, r));
                        }
                        q += len as usize;
                    }
                    b'I' => {
                        if len >= p.min_signal_gap {
                            e.signals.push((r, frag));
                        }
                        q += len as usize;
                    }
                    b'D' => {
                        if len >= p.min_signal_gap {
                            e.signals.push((r, frag));
                        }
                        r += i64::from(len);
                    }
                    b'M' | b'=' | b'X' => {
                        r += i64::from(len);
                        q += len as usize;
                    }
                    b'N' => r += i64::from(len),
                    _ => {}
                }
            }
            if !clipped.is_empty() {
                let quals = record.quality_scores();
                let quals = quals.as_ref();
                for (from, to, at) in clipped {
                    let Some(qs) = quals.get(from..to) else { continue };
                    let mean = qs.iter().map(|&b| f64::from(b)).sum::<f64>() / qs.len() as f64;
                    if mean >= p.min_clip_quality {
                        e.signals.push((at, frag));
                        counts.signals += 1;
                        if mapq >= p.min_mapq {
                            e.clip_sides.push((at, from == 0, frag));
                        }
                    }
                }
            }
        }
        let events = if mapq >= p.min_gap_mapq {
            gap_events(&cigar, pos, p)
        } else {
            Vec::new()
        };
        let sa = if mapq >= p.min_mapq {
            match record.data().get(&Tag::OTHER_ALIGNMENTS).transpose()? {
                Some(Value::String(s)) => Some(s.to_string()),
                _ => None,
            }
        } else {
            None
        };
        // End soft clips of a read with MAPQ at least `min_mapq`: junction and query range.
        let mut clip_ends: Vec<(i64, bool, usize, usize)> = Vec::new();
        if p.min_mei_clip > 0 && mapq >= p.min_mapq {
            let ops: Vec<(u8, u32)> = cigar.iter().copied().filter(|&(op, _)| op != b'H').collect();
            let qlen: usize = ops
                .iter()
                .filter(|(op, _)| matches!(op, b'M' | b'I' | b'S' | b'=' | b'X'))
                .map(|&(_, l)| l as usize)
                .sum();
            if let Some(&(b'S', len)) = ops.first()
                && len >= p.min_mei_clip
            {
                clip_ends.push((pos, false, 0, len as usize));
            }
            if let Some(&(b'S', len)) = ops.last()
                && len >= p.min_mei_clip
                && ops.len() > 1
            {
                clip_ends.push((end, true, qlen - len as usize, qlen));
            }
        }
        if events.is_empty() && sa.is_none() && clip_ends.is_empty() {
            continue;
        }
        counts.decoded += 1;
        let seq: Vec<u8> = record.sequence().iter().collect();
        for (rs, re, qs, qe) in events {
            e.gaps.push(Gap { start: rs, end: re, alt: seq[qs..qe].to_vec(), frag, mapq });
            counts.gaps += 1;
        }
        for (at, right, from, to) in clip_ends {
            if let Some(clipped) = seq.get(from..to) {
                e.clips.push(Clip { pos: at, right, seq: clipped.to_vec(), frag });
            }
        }
        let Some(sa) = sa else {
            continue;
        };
        let reverse = flags & REVERSE != 0;
        let (p_qs, p_qe, _) = extents(&cigar);
        let hard: i64 = cigar
            .iter()
            .take_while(|(op, _)| matches!(op, b'S' | b'H'))
            .filter(|(op, _)| *op == b'H')
            .map(|&(_, l)| i64::from(l))
            .sum();
        for entry in sa.split(';').filter(|s| !s.is_empty()) {
            let f: Vec<&str> = entry.split(',').collect();
            if f.len() < 5 || tid_of.get(f[0]) != Some(&tid) || (f[2] == "-") != reverse {
                continue;
            }
            let (Ok(spos), Some(scigar), Ok(smapq)) =
                (f[1].parse::<i64>(), parse_cigar(f[3]), f[4].parse::<u8>())
            else {
                continue;
            };
            if smapq < p.min_mapq {
                continue;
            }
            let spos = spos - 1;
            let (s_qs, s_qe, s_span) = extents(&scigar);
            // (query start, query end, ref start, ref end), first part of the read first.
            let mine = (p_qs, p_qe, pos, end);
            let other = (s_qs, s_qe, spos, spos + s_span);
            let (a, b) = if p_qs <= s_qs { (mine, other) } else { (other, mine) };
            let overlap = a.1 - b.0;
            let del_start = a.3 - overlap.max(0);
            let del_end = b.2;
            if del_end - del_start < i64::from(p.min_gap) {
                continue;
            }
            let ins = if overlap < 0 {
                let (from, to) = ((a.1 - hard) as usize, (b.0 - hard) as usize);
                seq.get(from..to).map(<[u8]>::to_vec).unwrap_or_default()
            } else {
                Vec::new()
            };
            e.splits.push(Split { start: del_start, end: del_end, ins, frag });
            counts.splits += 1;
        }
    }
    if let Some(done) = ev.take() {
        on_contig(done);
    }
    Ok((Header { contigs }, counts))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params() -> ScanParams {
        ScanParams {
            min_gap: 20,
            merge_gap: 8,
            min_gap_mapq: 5,
            min_mapq: 20,
            min_clip: 10,
            min_clip_quality: 20.0,
            min_signal_gap: 5,
            discordant: 1000,
            max_fragment: 1_000_000,
            min_mei_clip: 0,
        }
    }

    #[test]
    fn nearby_gaps_merge_into_one_event() {
        let cigar = parse_cigar("50M25D3M10I73M").unwrap();
        let ev = gap_events(&cigar, 1000, &params());
        // 25 deleted and 10 inserted, joined across 3 aligned bases.
        assert_eq!(ev, vec![(1050, 1078, 50, 63)]);
    }

    #[test]
    fn small_and_distant_gaps_are_dropped() {
        let cigar = parse_cigar("50M5D20M6I75M").unwrap();
        assert!(gap_events(&cigar, 0, &params()).is_empty());
        let cigar = parse_cigar("10S40M30D101M").unwrap();
        assert_eq!(gap_events(&cigar, 100, &params()), vec![(140, 170, 50, 50)]);
    }

    #[test]
    fn depth_is_per_base_within_bins() {
        let mut e = ContigEvidence::default();
        e.add_depth(50, 250);
        assert_eq!(e.depth, vec![50, 100, 50]);
        assert_eq!(e.depth(100, 200), Some(1.0));
        assert_eq!(e.depth(120, 180), None);
    }
}
