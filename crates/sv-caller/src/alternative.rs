//! Assembly-only recruitment from primary records' XA tags and MAPQ-zero placements.
//!
//! Read sequence is stored once, while placements are indexed after the initial scan.
//! Alternative placements nominate assembly input, never independent SV observations.

use std::collections::HashMap;

use crate::bam::{Alignment, REVERSE, parse_cigar, ref_span};
use crate::evidence::FragId;

#[derive(Debug, Clone)]
pub struct AlternativeRead {
    /// Sequence in the primary record's BAM orientation.
    pub seq: Vec<u8>,
    pub frag: FragId,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct AlternativeHit {
    pub tid: i32,
    pub start: i64,
    pub end: i64,
    pub read: usize,
    /// Reverse-complement the primary's sequence for this placement.
    pub flip: bool,
}

#[derive(Debug, Clone, Default)]
pub struct AlternativeIndex {
    pub reads: Vec<AlternativeRead>,
    /// Sorted by contig and start, independently of primary-record scan order.
    pub hits: Vec<AlternativeHit>,
    /// Maximum end up to each hit, reset at each contig.
    prefix_end: Vec<i64>,
}

impl AlternativeIndex {
    /// Collect once per eligible primary, before applying the anchor MAPQ cutoff.
    /// Return the number of unusable XA entries; one malformed entry does not hide others.
    pub fn collect(&mut self, a: &Alignment, frag: FragId, tids: &HashMap<String, i32>) -> u64 {
        if a.seq.is_empty() {
            return 0;
        }
        let read = self.reads.len();
        let first = self.hits.len();
        if a.mapq == 0 && a.tid >= 0 && a.pos >= 0 && a.ref_end() > a.pos {
            self.hits.push(AlternativeHit {
                tid: a.tid,
                start: a.pos,
                end: a.ref_end(),
                read,
                flip: false,
            });
        }
        let mut malformed = 0;
        for entry in
            a.xa.as_deref()
                .unwrap_or("")
                .split(';')
                .filter(|s| !s.is_empty())
        {
            if let Some((tid, start, end, reverse)) = parse_xa(entry, tids, a.seq.len()) {
                self.hits.push(AlternativeHit {
                    tid,
                    start,
                    end,
                    read,
                    flip: reverse != a.has(REVERSE),
                });
            } else {
                malformed += 1;
            }
        }
        if self.hits.len() > first {
            self.reads.push(AlternativeRead {
                seq: a.seq.clone(),
                frag,
            });
        }
        malformed
    }

    pub fn build(&mut self) {
        self.hits.sort_unstable();
        self.hits.dedup();
        self.prefix_end.clear();
        let (mut tid, mut end) = (-1, 0);
        for hit in &self.hits {
            end = if tid == hit.tid {
                end.max(hit.end)
            } else {
                hit.end
            };
            tid = hit.tid;
            self.prefix_end.push(end);
        }
    }

    /// All placements overlapping a half-open candidate-local assembly interval.
    pub fn overlapping(&self, tid: i32, start: i64, end: i64) -> Vec<usize> {
        if end <= start {
            return Vec::new();
        }
        let first = self.hits.partition_point(|h| h.tid < tid);
        let to = self.hits.partition_point(|h| (h.tid, h.start) < (tid, end));
        let from = first + self.prefix_end[first..to].partition_point(|&e| e <= start);
        (from..to).filter(|&i| self.hits[i].end > start).collect()
    }
}

/// BWA XA: reference name, signed 1-based position, CIGAR, edit distance.
fn parse_xa(
    entry: &str,
    tids: &HashMap<String, i32>,
    read_len: usize,
) -> Option<(i32, i64, i64, bool)> {
    let mut fields = entry.split(',');
    let tid = *tids.get(fields.next()?)?;
    let signed = fields.next()?;
    if !matches!(signed.as_bytes().first(), Some(b'+' | b'-')) {
        return None;
    }
    let position: i64 = signed.parse().ok()?;
    let start = position.checked_abs()?.checked_sub(1)?;
    if start < 0 {
        return None;
    }
    let cigar = parse_cigar(fields.next()?)?;
    let _: u32 = fields.next()?.parse().ok()?;
    if fields.next().is_some() || cigar.iter().any(|&(_, len)| len == 0) {
        return None;
    }
    let query_len: u64 = cigar
        .iter()
        .filter(|(op, _)| matches!(op, b'M' | b'I' | b'S' | b'=' | b'X'))
        .map(|(_, len)| u64::from(*len))
        .sum();
    if query_len != read_len as u64 {
        return None;
    }
    let span = ref_span(&cigar);
    let end = start.checked_add(span)?;
    (span > 0).then_some((tid, start, end, position < 0))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tids() -> HashMap<String, i32> {
        HashMap::from([("a".into(), 0), ("b".into(), 1)])
    }

    #[test]
    fn xa_coordinates_strands_and_cigar_spans_are_checked() {
        assert_eq!(
            parse_xa("b,-101,3S4M2D3M,2", &tids(), 10),
            Some((1, 100, 109, true))
        );
        for entry in [
            "a,+0,10M,0",
            "a,12,10M,0",
            "a,+1,9M,0",
            "a,+1,0M10S,0",
            "a,+1,10M,-1",
            "a,+1,10M,0,extra",
            "unknown,+1,10M,0",
            "a,-9223372036854775808,10M,0",
        ] {
            assert!(parse_xa(entry, &tids(), 10).is_none(), "{entry}");
        }
    }

    #[test]
    fn xa_orientation_is_relative_to_the_primary_bam_sequence() {
        let a = Alignment {
            flags: REVERSE,
            tid: 0,
            pos: 10,
            mapq: 60,
            seq: b"AACCGTTAGC".to_vec(),
            xa: Some("b,+21,10M,0;b,-41,10M,1;".into()),
            ..Alignment::default()
        };
        let mut index = AlternativeIndex::default();
        assert_eq!(index.collect(&a, 7, &tids()), 0);
        index.build();
        assert_eq!(index.reads.len(), 1);
        assert!(index.hits[0].flip);
        assert!(!index.hits[1].flip);
        assert_eq!(index.hits[0].read, index.hits[1].read);
    }

    #[test]
    fn index_handles_remote_primary_order_nested_intervals_and_boundaries() {
        let mut index = AlternativeIndex::default();
        for (tid, start, end) in [
            (1, 50, 80),
            (0, 100, 500),
            (0, 120, 130),
            (0, 400, 450),
            (0, 500, 600),
        ] {
            index.hits.push(AlternativeHit {
                tid,
                start,
                end,
                read: 0,
                flip: false,
            });
        }
        index.build();
        let hits = index.overlapping(0, 450, 500);
        assert_eq!(
            hits.iter()
                .map(|&i| index.hits[i].start)
                .collect::<Vec<_>>(),
            [100]
        );
        assert!(index.overlapping(2, 0, 1000).is_empty());
        assert_eq!(index.overlapping(1, 79, 81).len(), 1);
        assert!(index.overlapping(1, 80, 81).is_empty());
    }
}
