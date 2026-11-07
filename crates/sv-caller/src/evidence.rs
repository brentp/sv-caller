//! Extraction: turning alignments into compact observations, one record at a time.
//!
//! This holds no truth and knows nothing about any site. Every rule here applies to
//! all reads alike.

use std::collections::{HashMap, VecDeque};

use crate::alternative::AlternativeIndex;
use crate::assemble::reverse_complement;
use crate::bam::{
    Alignment, CigarOp, Contigs, DUPLICATE, FIRST, MATE_REVERSE, MATE_UNMAPPED, PAIRED, QC_FAIL,
    REVERSE, SECONDARY, SUPPLEMENTARY, UNMAPPED, parse_cigar, ref_span,
};
use crate::config::{Config, Library};
use crate::pool::PoolRead;

/// A mate further than this cannot share a fragment with a read, whatever the event.
const RESCUE_MATE_DISTANCE: i64 = 100_000;

/// Which family an observation came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Source {
    /// A long CIGAR insertion or deletion.
    Indel,
    /// A split read, from an `SA` tag.
    Split,
    /// A terminal soft clip.
    Clip,
    /// A discordant pair.
    Pair,
    /// A clip placed by local realignment to the reference.
    Realigned,
    /// An allele from local assembly, supported by reads that fit it.
    Assembly,
}

impl Source {
    pub fn as_str(self) -> &'static str {
        match self {
            Source::Indel => "indel",
            Source::Split => "sr",
            Source::Clip => "clip",
            Source::Pair => "pe",
            Source::Realigned => "realign",
            Source::Assembly => "asm",
        }
    }
}

/// A dense per-run fragment identity. Both mates and all supplementary records of a
/// fragment share it.
pub type FragId = u32;

/// A precise adjacency on one contig: reference `[start, end)` is replaced by
/// `inserted` bases. `start > end` means the flanks overlap: the sequence between
/// them is duplicated.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Junction {
    pub tid: i32,
    pub start: i64,
    pub end: i64,
    pub inserted: u32,
    /// Inserted bases when the read held them all.
    pub seq: Option<Vec<u8>>,
    pub source: Source,
    pub frag: FragId,
}

/// Which side of a breakpoint a clipped read keeps aligned.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Side {
    /// The read aligns to the left of the breakpoint; its right end is clipped.
    Left,
    /// The read aligns to the right of the breakpoint; its left end is clipped.
    Right,
}

/// A terminal clip at a breakpoint between bases.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Clip {
    pub tid: i32,
    pub pos: i64,
    pub side: Side,
    /// The clipped bases, in reference orientation.
    pub seq: Vec<u8>,
    pub frag: FragId,
}

/// A long-fragment pair: a deletion lies somewhere between the two inner anchor edges.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Pair {
    pub tid: i32,
    /// End of the left read's alignment.
    pub left: i64,
    /// Start of the right read's alignment.
    pub right: i64,
    /// Outer span of the fragment.
    pub span: i64,
    pub frag: FragId,
}

/// A pair facing away from each other, with the left read reversed and clear of the right
/// one. A fragment over a tandem duplication's junction looks like this: its right read lies
/// at the end of the copied interval and its left read at the start. Chimeric fragments look
/// like this too, one at a time, so on its own a pair establishes nothing.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OutwardPair {
    pub tid: i32,
    /// The left read's alignment.
    pub left: i64,
    pub left_end: i64,
    /// The right read's alignment.
    pub right: i64,
    pub right_end: i64,
    pub frag: FragId,
}

impl OutwardPair {
    /// The copied interval's length, if this fragment has the library's usual length. A
    /// fragment runs from the right read to the interval's end, then from its start to the
    /// left read's end, so the distance between the reads is what it leaves out.
    pub fn size(&self, median: f64) -> i64 {
        median as i64 + self.right - self.left_end
    }
}

/// Read starts per stretch of a contig, for comparing depth across long intervals.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Depth(Vec<Vec<u32>>);

impl Depth {
    /// Bases per bin: short enough to fit in small events, long enough to count many reads.
    pub const BIN: i64 = 512;

    fn add(&mut self, tid: i32, pos: i64) {
        let (Ok(t), Ok(p)) = (usize::try_from(tid), usize::try_from(pos / Self::BIN)) else {
            return;
        };
        if self.0.len() <= t {
            self.0.resize(t + 1, Vec::new());
        }
        let bins = &mut self.0[t];
        if bins.len() <= p {
            bins.resize(p + 1, 0);
        }
        bins[p] += 1;
    }

    #[cfg(test)]
    pub(crate) fn add_for_test(&mut self, tid: i32, pos: i64) {
        self.add(tid, pos);
    }

    /// Reads per bin over the whole bins inside `[from, to)`. `None` if it holds none.
    pub fn rate(&self, tid: i32, from: i64, to: i64) -> Option<f64> {
        let first = (from.max(0) + Self::BIN - 1) / Self::BIN;
        let last = to / Self::BIN;
        if first >= last {
            return None;
        }
        let bins = usize::try_from(tid).ok().and_then(|t| self.0.get(t));
        let total: u64 = (first..last)
            .map(|b| {
                bins.and_then(|v| v.get(b as usize))
                    .map_or(0, |&n| u64::from(n))
            })
            .sum();
        Some(total as f64 / (last - first) as f64)
    }
}

/// The unclipped outer extent of a properly oriented fragment near signal, whatever its
/// length. Such a fragment measures any event lying wholly between its ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Span {
    pub tid: i32,
    pub left: i64,
    pub right: i64,
}

/// A read with SV signal, kept for realignment to candidate alleles. Sequence is in
/// reference orientation, as in BAM.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RetainedRead {
    pub tid: i32,
    pub start: i64,
    pub end: i64,
    /// Soft-clipped bases before and after the aligned part, in reference orientation.
    pub lead_clip: u32,
    pub trail_clip: u32,
    pub seq: Vec<u8>,
    pub frag: FragId,
}

/// An ordinary read near signal. It takes part in assembly but says nothing by itself.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContextRead {
    pub frag: FragId,
    pub tid: i32,
    pub start: i64,
    pub end: i64,
    pub seq: Vec<u8>,
}

/// A read with no trustworthy place of its own, whose mate anchors it nearby: its bases
/// may hold what an insertion added. Sequence is oriented as it would be in the sample,
/// given the anchor's strand.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RescuedRead {
    pub tid: i32,
    /// The anchoring mate's position.
    pub pos: i64,
    pub seq: Vec<u8>,
    pub frag: FragId,
    pub unmapped: bool,
}

/// Counts of what extraction saw but could not use.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Diagnostics {
    pub records: u64,
    pub ineligible: u64,
    pub low_mapq: u64,
    pub malformed_sa: u64,
    pub malformed_xa: u64,
    /// Pairs that looked discordant but whose mate MAPQ is unknown.
    pub unresolved_pairs: u64,
    /// Pairs whose orientation or contigs imply a topology not yet called.
    pub other_topology_pairs: u64,
    pub mate_unmapped: u64,
}

/// Everything extraction produced.
#[derive(Debug, Clone, Default)]
pub struct Evidence {
    pub junctions: Vec<Junction>,
    pub clips: Vec<Clip>,
    pub pairs: Vec<Pair>,
    /// Outward-facing pairs, in coordinate order.
    pub outward: Vec<OutwardPair>,
    /// Depth along each contig from reads with confident places.
    pub depth: Depth,
    /// Outer extents of the fragments near signal, of any length.
    pub spans: Vec<Span>,
    /// In coordinate order, because records are scanned in coordinate order.
    pub reads: Vec<RetainedRead>,
    /// Ordinary reads near a read with signal, for assembly only.
    pub context: Vec<ContextRead>,
    /// Reads anchored only by their mates, for assembly.
    pub rescued: Vec<RescuedRead>,
    /// XA and MAPQ-zero placements, indexed after the initial scan, for assembly only.
    pub alternatives: AlternativeIndex,
    /// Reads the reference does not explain, wherever they mapped, for assembly only.
    pub pool: Vec<PoolRead>,
    pub names: Vec<Vec<u8>>,
    pub diagnostics: Diagnostics,
}

/// One-record-at-a-time extraction.
pub struct Extractor<'a> {
    config: &'a Config,
    library: &'a Library,
    tids: HashMap<String, i32>,
    ids: HashMap<Vec<u8>, FragId>,
    evidence: Evidence,
    /// Ordinary reads awaiting a decision, which is whether signal appears close by.
    waiting: VecDeque<ContextRead>,
    /// Fragment extents awaiting the same decision.
    waiting_spans: VecDeque<Span>,
    /// Where the most recent read with signal ended.
    last_signal: Option<(i32, i64)>,
}

/// One aligned piece of a read, in the read's own orientation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Segment {
    tid: i32,
    start: i64,
    end: i64,
    reverse: bool,
    query_start: i64,
    query_end: i64,
    mapq: u8,
}

impl<'a> Extractor<'a> {
    pub fn new(config: &'a Config, library: &'a Library, contigs: &Contigs) -> Self {
        let tids = contigs
            .iter()
            .enumerate()
            .map(|(i, (name, _))| (name.clone(), i as i32))
            .collect();
        Self {
            config,
            library,
            tids,
            ids: HashMap::new(),
            evidence: Evidence::default(),
            waiting: VecDeque::new(),
            waiting_spans: VecDeque::new(),
            last_signal: None,
        }
    }

    pub fn finish(mut self) -> Evidence {
        self.evidence.alternatives.build();
        self.evidence
            .spans
            .sort_unstable_by_key(|s| (s.tid, s.left, s.right));
        self.evidence
    }

    fn frag(&mut self, name: &[u8]) -> FragId {
        if let Some(&id) = self.ids.get(name) {
            return id;
        }
        let id = self.evidence.names.len() as FragId;
        self.evidence.names.push(name.to_vec());
        self.ids.insert(name.to_vec(), id);
        id
    }

    /// Process one record.
    pub fn push(&mut self, a: &Alignment) {
        self.evidence.diagnostics.records += 1;
        if self.config.assemble {
            self.rescue(a);
            if self.config.asm_pool
                && !a.has(SECONDARY | SUPPLEMENTARY | QC_FAIL | DUPLICATE)
                && (a.has(UNMAPPED) || a.mapq < self.config.min_mapq || self.disagrees(a))
            {
                let frag = self.frag(&a.name);
                self.evidence.pool.push(PoolRead::new(a, frag));
            }
            if self.config.asm_recruit_alternatives
                && !a.has(UNMAPPED | SECONDARY | SUPPLEMENTARY | QC_FAIL | DUPLICATE)
                && (a.mapq == 0 || a.xa.is_some())
            {
                let frag = self.frag(&a.name);
                self.evidence.diagnostics.malformed_xa +=
                    self.evidence.alternatives.collect(a, frag, &self.tids);
            }
        }
        // Supplementary records are described by the primary's `SA`, so a split is
        // emitted once no matter which records are present.
        if a.has(UNMAPPED | SECONDARY | SUPPLEMENTARY | QC_FAIL | DUPLICATE) {
            self.evidence.diagnostics.ineligible += 1;
            return;
        }
        if a.mapq < self.config.min_mapq {
            self.evidence.diagnostics.low_mapq += 1;
            return;
        }
        let frag = self.frag(&a.name);
        self.evidence.depth.add(a.tid, a.pos);
        let signal = a.sa.is_some()
            || a.cigar.iter().any(|&(op, len)| {
                (op == b'S' && len >= self.config.min_clip)
                    || (matches!(op, b'I' | b'D') && len >= self.config.min_sv_len)
            })
            || (self.config.assemble && self.disagrees(a))
            || self.faces_away(a);
        if self.config.assemble {
            self.keep_context(a, signal, frag);
        }
        self.keep_span(a, signal);
        if signal {
            self.evidence.reads.push(RetainedRead {
                tid: a.tid,
                start: a.pos,
                end: a.ref_end(),
                lead_clip: match a.cigar.first() {
                    Some(&(b'S', l)) => l,
                    _ => 0,
                },
                trail_clip: match a.cigar.last() {
                    Some(&(b'S', l)) if a.cigar.len() > 1 => l,
                    _ => 0,
                },
                seq: a.seq.clone(),
                frag,
            });
        }
        self.indels(a, frag);
        let (left_explained, right_explained) = self.splits(a, frag);
        self.clips(a, frag, left_explained, right_explained);
        self.pair(a, frag);
    }

    /// Where a read's mate ends on the reference.
    fn mate_end(&self, a: &Alignment) -> i64 {
        let span = a.mate_cigar.as_deref().and_then(parse_cigar);
        a.mate_pos + span.map_or(i64::from(self.library.read_len), |cigar| ref_span(&cigar))
    }

    /// Whether this read and its confidently placed mate form an outward-facing pair.
    fn faces_away(&self, a: &Alignment) -> bool {
        if !a.has(PAIRED)
            || a.has(MATE_UNMAPPED)
            || a.tid != a.mate_tid
            || a.has(REVERSE) == a.has(MATE_REVERSE)
            || a.mate_mapq.is_none_or(|q| q < self.config.min_mapq)
        {
            return false;
        }
        // Reads that overlap are a short fragment's ends, which also face away.
        if a.has(REVERSE) {
            a.ref_end() <= a.mate_pos
        } else {
            self.mate_end(a) <= a.pos
        }
    }

    /// A read whose alignment shows more difference from the reference than sequencing
    /// errors explain, even if nothing in it is long enough to place an event.
    fn disagrees(&self, a: &Alignment) -> bool {
        let mut gap_bases = 0;
        for &(op, len) in &a.cigar {
            match op {
                b'S' if len >= self.config.asm_min_clip => return true,
                b'I' | b'D' => {
                    if len >= self.config.asm_min_indel {
                        return true;
                    }
                    gap_bases += len;
                }
                _ => {}
            }
        }
        a.edit_distance
            .is_some_and(|nm| nm.saturating_sub(gap_bases) >= self.config.asm_min_mismatch)
    }

    /// Keep ordinary reads within reach of signal, on either side. Those seen before the
    /// signal wait in a buffer bounded by the context distance.
    fn keep_context(&mut self, a: &Alignment, signal: bool, frag: FragId) {
        let reach = self.config.asm_context;
        while self
            .waiting
            .front()
            .is_some_and(|r| r.tid != a.tid || r.end + reach < a.pos)
        {
            self.waiting.pop_front();
        }
        if signal {
            self.evidence.context.extend(self.waiting.drain(..));
            self.last_signal = Some((a.tid, a.ref_end()));
            return;
        }
        let read = ContextRead {
            frag,
            tid: a.tid,
            start: a.pos,
            end: a.ref_end(),
            seq: a.seq.clone(),
        };
        match self.last_signal {
            Some((tid, end)) if tid == a.tid && a.pos <= end + reach => {
                self.evidence.context.push(read);
            }
            _ => self.waiting.push_back(read),
        }
    }

    /// Keep the extents of fragments that reach signal. Each is recorded once, from its
    /// left read, using both reads' clips so that a read crossing a junction still
    /// reports where its fragment ends. Unknown mate tags give no observation.
    fn keep_span(&mut self, a: &Alignment, signal: bool) {
        let reach = self.config.asm_context;
        let longest = self.longest_span();
        while self
            .waiting_spans
            .front()
            .is_some_and(|s| s.tid != a.tid || s.left + longest + reach < a.pos)
        {
            self.waiting_spans.pop_front();
        }
        if signal {
            let (near, far): (Vec<Span>, Vec<Span>) = self
                .waiting_spans
                .drain(..)
                .partition(|s| s.right + reach >= a.pos);
            self.evidence.spans.extend(near);
            self.waiting_spans.extend(far);
        }
        let Some(span) = self.outer_span(a) else {
            return;
        };
        match self.last_signal {
            Some((tid, end)) if tid == a.tid && a.pos <= end + reach => {
                self.evidence.spans.push(span);
            }
            _ => self.waiting_spans.push_back(span),
        }
    }

    fn longest_span(&self) -> i64 {
        (self.library.median + 6.0 * self.library.sigma) as i64 + self.config.span_reach
    }

    fn outer_span(&self, a: &Alignment) -> Option<Span> {
        if !a.has(PAIRED)
            || a.has(MATE_UNMAPPED | REVERSE)
            || !a.has(MATE_REVERSE)
            || a.tid != a.mate_tid
            || a.pos > a.mate_pos
            || a.mate_mapq? < self.config.min_mapq
        {
            return None;
        }
        let mate = parse_cigar(a.mate_cigar.as_deref()?)?;
        let lead = match a.cigar.first() {
            Some(&(b'S', l)) => i64::from(l),
            _ => 0,
        };
        let trail = match mate.last() {
            Some(&(b'S', l)) if mate.len() > 1 => i64::from(l),
            _ => 0,
        };
        let left = a.pos - lead;
        let right = a.mate_pos + ref_span(&mate) + trail;
        (right > left && right - left <= self.longest_span()).then_some(Span {
            tid: a.tid,
            left,
            right,
        })
    }

    /// Keep a read that has no reliable place of its own but a mate to say where it is.
    fn rescue(&mut self, a: &Alignment) {
        if a.has(SECONDARY | SUPPLEMENTARY | QC_FAIL | DUPLICATE)
            || !a.has(PAIRED)
            || a.has(MATE_UNMAPPED)
            || a.mate_tid < 0
            || a.mate_mapq.is_some_and(|q| q < self.config.min_mapq)
        {
            return;
        }
        let unmapped = a.has(UNMAPPED);
        // A same-strand pair or a very distant mate cannot be a simple fragment here.
        let strange = !unmapped
            && (a.tid != a.mate_tid
                || a.has(REVERSE) == a.has(MATE_REVERSE)
                || (a.pos - a.mate_pos).abs() > RESCUE_MATE_DISTANCE);
        if !(unmapped || a.mapq < self.config.min_mapq || strange) {
            return;
        }
        // In the sample, a read lies on the strand opposite its mate. BAM holds a mapped
        // read in the orientation it mapped, and an unmapped one as sequenced.
        let flip = if a.has(REVERSE) {
            a.has(MATE_REVERSE)
        } else {
            !a.has(MATE_REVERSE)
        };
        let seq = if flip {
            reverse_complement(&a.seq)
        } else {
            a.seq.clone()
        };
        let frag = self.frag(&a.name);
        self.evidence.rescued.push(RescuedRead {
            tid: a.mate_tid,
            pos: a.mate_pos,
            seq,
            frag,
            unmapped,
        });
    }

    fn indels(&mut self, a: &Alignment, frag: FragId) {
        let min_len = self.config.min_sv_len;
        let min_flank = self.config.min_flank;
        let (mut r, mut q) = (a.pos, 0usize);
        for (i, &(op, len)) in a.cigar.iter().enumerate() {
            if matches!(op, b'I' | b'D') && len >= min_len {
                let flanked = aligned_before(&a.cigar, i) >= min_flank
                    && aligned_after(&a.cigar, i) >= min_flank;
                if flanked {
                    let (end, inserted, seq) = if op == b'D' {
                        (r + i64::from(len), 0, None)
                    } else {
                        let s = a.seq.get(q..q + len as usize).map(<[u8]>::to_vec);
                        (r, len, s)
                    };
                    self.evidence.junctions.push(Junction {
                        tid: a.tid,
                        start: r,
                        end,
                        inserted,
                        seq,
                        source: Source::Indel,
                        frag,
                    });
                }
            }
            if matches!(op, b'M' | b'D' | b'N' | b'=' | b'X') {
                r += i64::from(len);
            }
            if matches!(op, b'M' | b'I' | b'S' | b'=' | b'X') {
                q += len as usize;
            }
        }
    }

    /// Emit junctions between adjacent query segments. Returns whether this record's
    /// left and right reference edges were explained by an accepted junction.
    fn splits(&mut self, a: &Alignment, frag: FragId) -> (bool, bool) {
        let Some(sa) = &a.sa else {
            return (false, false);
        };
        let this = segment_of(a.tid, a.pos, a.has(REVERSE), &a.cigar, a.mapq);
        let mut segments = vec![this];
        for entry in sa.split(';').filter(|e| !e.is_empty()) {
            match parse_sa(entry, &self.tids) {
                Some(s) => segments.push(s),
                None => self.evidence.diagnostics.malformed_sa += 1,
            }
        }
        segments.sort_by_key(|s| (s.query_start, s.query_end, s.start));
        segments.dedup();

        let (mut left, mut right) = (false, false);
        for w in segments.windows(2) {
            let (x, y) = (w[0], w[1]);
            let usable = |s: &Segment| {
                s.mapq >= self.config.min_mapq
                    && s.end - s.start >= i64::from(self.config.min_flank)
            };
            if !usable(&x) || !usable(&y) || x.tid != y.tid || x.reverse != y.reverse {
                continue;
            }
            // In reference order: `l` ends at the junction and `r` starts after it.
            let (l, r) = if x.reverse { (y, x) } else { (x, y) };
            let gap = y.query_start - x.query_end;
            // Overlapping query bases are ambiguous, so give them to the right flank.
            let start = if gap < 0 { l.end + gap } else { l.end };
            let inserted = gap.max(0);
            let end = r.start;
            let change = (end - start - inserted).abs();
            if change < i64::from(self.config.min_sv_len) {
                continue;
            }
            // A positive query gap holds the inserted bases, when this read has them.
            let seq = (inserted > 0).then(|| gap_bases(a, x, y)).flatten();
            self.evidence.junctions.push(Junction {
                tid: a.tid,
                start,
                end,
                inserted: inserted as u32,
                seq,
                source: Source::Split,
                frag,
            });
            if l == this {
                right = true;
            }
            if r == this {
                left = true;
            }
        }
        (left, right)
    }

    fn clips(&mut self, a: &Alignment, frag: FragId, left_done: bool, right_done: bool) {
        let min_clip = self.config.min_clip;
        let aligned: u32 = a
            .cigar
            .iter()
            .filter(|(op, _)| matches!(op, b'M' | b'=' | b'X'))
            .map(|(_, l)| *l)
            .sum();
        if aligned < self.config.min_flank {
            return;
        }
        if let Some(&(b'S', len)) = a.cigar.first()
            && len >= min_clip
            && !left_done
        {
            self.evidence.clips.push(Clip {
                tid: a.tid,
                pos: a.pos,
                side: Side::Right,
                seq: a.seq.get(..len as usize).unwrap_or_default().to_vec(),
                frag,
            });
        }
        if let Some(&(b'S', len)) = a.cigar.last()
            && len >= min_clip
            && !right_done
            && a.cigar.len() > 1
        {
            let from = a.seq.len().saturating_sub(len as usize);
            self.evidence.clips.push(Clip {
                tid: a.tid,
                pos: a.ref_end(),
                side: Side::Left,
                seq: a.seq[from..].to_vec(),
                frag,
            });
        }
    }

    fn pair(&mut self, a: &Alignment, frag: FragId) {
        if !a.has(PAIRED) {
            return;
        }
        if a.has(MATE_UNMAPPED) {
            self.evidence.diagnostics.mate_unmapped += 1;
            return;
        }
        // Emit once per fragment, from whichever read is on the left. Ties go to the
        // first read of the pair.
        let leftmost =
            a.pos < a.mate_pos || (a.pos == a.mate_pos && a.has(FIRST)) || a.tid != a.mate_tid;
        if !leftmost {
            return;
        }
        let fr = !a.has(REVERSE) && a.has(MATE_REVERSE);
        if a.tid != a.mate_tid || !fr {
            if a.has(REVERSE) && self.faces_away(a) {
                self.evidence.outward.push(OutwardPair {
                    tid: a.tid,
                    left: a.pos,
                    left_end: a.ref_end(),
                    right: a.mate_pos,
                    right_end: self.mate_end(a),
                    frag,
                });
            } else {
                self.evidence.diagnostics.other_topology_pairs += 1;
            }
            return;
        }
        let span = a.tlen.abs();
        let z = (span as f64 - self.library.median) / self.library.sigma;
        if z < self.config.pe_z {
            return;
        }
        match a.mate_mapq {
            None => self.evidence.diagnostics.unresolved_pairs += 1,
            Some(q) if q < self.config.min_mapq => {}
            Some(_) => self.evidence.pairs.push(Pair {
                tid: a.tid,
                left: a.ref_end(),
                right: a.mate_pos,
                span,
                frag,
            }),
        }
    }
}

fn aligned_before(cigar: &[CigarOp], i: usize) -> u32 {
    cigar[..i]
        .iter()
        .rev()
        .take_while(|(op, _)| matches!(op, b'M' | b'=' | b'X'))
        .map(|(_, l)| *l)
        .sum()
}

fn aligned_after(cigar: &[CigarOp], i: usize) -> u32 {
    cigar[i + 1..]
        .iter()
        .take_while(|(op, _)| matches!(op, b'M' | b'=' | b'X'))
        .map(|(_, l)| *l)
        .sum()
}

/// Describe an aligned segment in the read's own orientation.
fn segment_of(tid: i32, pos: i64, reverse: bool, cigar: &[CigarOp], mapq: u8) -> Segment {
    let is_clip = |op: u8| matches!(op, b'S' | b'H');
    let lead = cigar
        .iter()
        .take_while(|(op, _)| is_clip(*op))
        .map(|(_, l)| i64::from(*l))
        .sum::<i64>();
    let trail = cigar
        .iter()
        .rev()
        .take_while(|(op, _)| is_clip(*op))
        .map(|(_, l)| i64::from(*l))
        .sum::<i64>();
    let total: i64 = cigar
        .iter()
        .filter(|(op, _)| matches!(op, b'M' | b'I' | b'S' | b'H' | b'=' | b'X'))
        .map(|(_, l)| i64::from(*l))
        .sum();
    let (query_start, query_end) = if reverse {
        (trail, total - lead)
    } else {
        (lead, total - trail)
    };
    Segment {
        tid,
        start: pos,
        end: pos + ref_span(cigar),
        reverse,
        query_start,
        query_end,
        mapq,
    }
}

/// `contig,pos,strand,cigar,mapq,nm`. A segment on another contig stays in the chain,
/// where it breaks adjacency, because junctions need both segments on one contig.
fn parse_sa(entry: &str, tids: &HashMap<String, i32>) -> Option<Segment> {
    let mut f = entry.split(',');
    let contig = f.next()?;
    let pos: i64 = f.next()?.parse().ok()?;
    let reverse = match f.next()? {
        "+" => false,
        "-" => true,
        _ => return None,
    };
    let cigar = parse_cigar(f.next()?)?;
    let mapq: u8 = f.next()?.parse().ok()?;
    if pos < 1 {
        return None;
    }
    let tid = *tids.get(contig)?;
    Some(segment_of(tid, pos - 1, reverse, &cigar, mapq))
}

/// The query bases between two adjacent segments, in reference orientation, if the
/// record in hand has them.
fn gap_bases(a: &Alignment, x: Segment, y: Segment) -> Option<Vec<u8>> {
    let len = a.seq.len() as i64;
    // Read-orientation offsets of the gap.
    let (from, to) = (x.query_end, y.query_start);
    // Convert to stored orientation.
    let (s, e) = if a.has(REVERSE) {
        (len - to, len - from)
    } else {
        (from, to)
    };
    // A hard-clipped record does not hold the whole read.
    let whole: i64 = a
        .cigar
        .iter()
        .filter(|(op, _)| matches!(op, b'M' | b'I' | b'S' | b'=' | b'X'))
        .map(|(_, l)| i64::from(*l))
        .sum();
    if whole != len || s < 0 || e > len || s >= e {
        return None;
    }
    Some(a.seq[s as usize..e as usize].to_vec())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam::{MATE_REVERSE, PAIRED};

    const LIB: Library = Library {
        median: 350.0,
        sigma: 50.0,
        read_len: 150,
    };

    fn contigs() -> Contigs {
        vec![("c".to_owned(), 1_000_000), ("d".to_owned(), 1_000_000)]
    }

    fn read(name: &str, pos: i64, cigar: &str) -> Alignment {
        let cigar = parse_cigar(cigar).unwrap();
        let len: u32 = cigar
            .iter()
            .filter(|(op, _)| matches!(op, b'M' | b'I' | b'S' | b'=' | b'X'))
            .map(|(_, l)| *l)
            .sum();
        Alignment {
            name: name.as_bytes().to_vec(),
            flags: 0,
            tid: 0,
            pos,
            mapq: 60,
            cigar,
            seq: (0..len).map(|i| b"ACGT"[i as usize % 4]).collect(),
            mate_tid: -1,
            mate_pos: -1,
            ..Alignment::default()
        }
    }

    fn outward_record(name: &str, pos: i64, mate: i64, reverse: bool) -> Alignment {
        let mut a = read(name, pos, "150M");
        a.flags = PAIRED | if reverse { REVERSE } else { MATE_REVERSE };
        a.mate_tid = 0;
        a.mate_pos = mate;
        a.mate_mapq = Some(60);
        a.mate_cigar = Some("150M".to_owned());
        a
    }

    #[test]
    fn outward_pairs_are_kept_once_with_both_reads_as_signal() {
        let e = extract(&[
            outward_record("x", 1_000, 9_000, true),
            outward_record("x", 9_000, 1_000, false),
        ]);
        assert_eq!(
            e.outward,
            vec![OutwardPair {
                tid: 0,
                left: 1_000,
                left_end: 1_150,
                right: 9_000,
                right_end: 9_150,
                frag: 0,
            }]
        );
        assert_eq!(e.outward[0].size(350.0), 350 + 9_000 - 1_150);
        assert_eq!(e.reads.len(), 2);
        assert_eq!(e.diagnostics.other_topology_pairs, 0);
    }

    #[test]
    fn overlapping_ends_of_a_short_fragment_are_not_outward_pairs() {
        // The reverse read starts first only because the fragment is shorter than a read.
        let e = extract(&[
            outward_record("x", 1_000, 1_020, true),
            outward_record("x", 1_020, 1_000, false),
        ]);
        assert!(e.outward.is_empty());
        assert!(e.reads.is_empty());
    }

    #[test]
    fn a_low_quality_mate_makes_no_outward_pair() {
        let mut left = outward_record("x", 1_000, 9_000, true);
        left.mate_mapq = Some(3);
        assert!(extract(&[left]).outward.is_empty());
    }

    #[test]
    fn depth_counts_whole_bins_only() {
        let mut d = Depth::default();
        let b = Depth::BIN;
        for pos in [b, b + 1, 2 * b, 5 * b] {
            d.add(0, pos);
        }
        assert_eq!(d.rate(0, b, 3 * b), Some(1.5));
        // Part of a bin says nothing.
        assert_eq!(d.rate(0, b + 1, 2 * b), None);
        // Beyond anything seen, there were no reads.
        assert_eq!(d.rate(0, 100 * b, 102 * b), Some(0.0));
        assert_eq!(d.rate(3, 0, 2 * b), Some(0.0));
    }

    fn extract(records: &[Alignment]) -> Evidence {
        let config = Config::default();
        let contigs = contigs();
        let mut x = Extractor::new(&config, &LIB, &contigs);
        for r in records {
            x.push(r);
        }
        x.finish()
    }

    #[test]
    fn the_pool_holds_reads_the_reference_does_not_explain() {
        let clean = read("clean", 100, "100M");
        let mut low = read("low", 100, "100M");
        low.mapq = 5;
        let mut unmapped = read("unmapped", 100, "100M");
        unmapped.flags = crate::bam::UNMAPPED;
        let mut mismatched = read("mismatched", 100, "100M");
        mismatched.edit_distance = Some(3);
        let mut secondary = read("secondary", 100, "100M");
        secondary.flags = crate::bam::SECONDARY;
        secondary.mapq = 0;
        let e = extract(&[clean, low, unmapped, mismatched, secondary]);
        let names: Vec<&[u8]> = e
            .pool
            .iter()
            .map(|r| e.names[r.frag as usize].as_slice())
            .collect();
        assert_eq!(names, [&b"low"[..], b"unmapped", b"mismatched"]);
    }

    #[test]
    fn pooled_reads_are_stored_as_sequenced() {
        let mut r = read("a", 100, "100M");
        r.mapq = 0;
        r.flags = crate::bam::REVERSE;
        let e = extract(std::slice::from_ref(&r));
        assert_eq!(e.pool[0].seq, reverse_complement(&r.seq));
    }

    #[test]
    fn cigar_indels_at_the_size_boundary() {
        assert!(extract(&[read("a", 100, "50M49D50M")]).junctions.is_empty());
        let e = extract(&[read("a", 100, "50M50D50M")]);
        assert_eq!(e.junctions.len(), 1);
        assert_eq!((e.junctions[0].start, e.junctions[0].end), (150, 200));
        assert_eq!(e.junctions[0].inserted, 0);

        assert!(extract(&[read("a", 100, "50M49I50M")]).junctions.is_empty());
        let e = extract(&[read("a", 100, "50M50I50M")]);
        let j = &e.junctions[0];
        assert_eq!((j.start, j.end, j.inserted), (150, 150, 50));
        assert_eq!(j.seq.as_ref().unwrap().len(), 50);
    }

    #[test]
    fn indels_need_aligned_flanks_and_skips_are_not_deletions() {
        assert!(extract(&[read("a", 100, "19M60D50M")]).junctions.is_empty());
        assert!(extract(&[read("a", 100, "50M60N50M")]).junctions.is_empty());
    }

    #[test]
    fn clips_at_the_size_boundary_with_side_and_position() {
        assert!(extract(&[read("a", 100, "100M11S")]).clips.is_empty());
        let e = extract(&[read("a", 100, "100M12S")]);
        assert_eq!(e.clips[0].pos, 200);
        assert_eq!(e.clips[0].side, Side::Left);
        assert_eq!(e.clips[0].seq.len(), 12);
        let e = extract(&[read("a", 100, "20S100M")]);
        assert_eq!(e.clips[0].pos, 100);
        assert_eq!(e.clips[0].side, Side::Right);
        assert_eq!(e.clips[0].seq.len(), 20);
    }

    #[test]
    fn duplicates_secondary_qc_fail_and_low_mapq_are_excluded() {
        for flag in [DUPLICATE, SECONDARY, QC_FAIL, UNMAPPED, SUPPLEMENTARY] {
            let mut r = read("a", 100, "50M60D50M");
            r.flags = flag;
            assert!(extract(&[r]).junctions.is_empty(), "flag {flag:#x}");
        }
        let mut r = read("a", 100, "50M60D50M");
        r.mapq = 19;
        assert!(extract(&[r]).junctions.is_empty());
        let mut r = read("a", 100, "50M60D50M");
        r.mapq = 20;
        assert_eq!(extract(&[r]).junctions.len(), 1);
    }

    #[test]
    fn a_forward_split_read_gives_one_deletion_and_explains_its_clip() {
        // 60 bases at 1000, then 90 bases at 2000: no query gap, same strand.
        let mut r = read("a", 1000, "60M90S");
        r.sa = Some("c,2001,+,60S90M,60,0;".to_owned());
        let e = extract(&[r]);
        assert_eq!(e.junctions.len(), 1);
        assert_eq!((e.junctions[0].start, e.junctions[0].end), (1060, 2000));
        assert!(e.clips.is_empty(), "the split explains this edge");
    }

    #[test]
    fn a_reverse_split_read_gives_the_same_deletion() {
        // The same adjacency from a read on the other strand. Query order is reversed,
        // so the segment first in the read is the rightmost on the reference. CIGARs
        // stay in reference orientation.
        let mut r = read("a", 2000, "60S90M");
        r.flags = REVERSE;
        r.sa = Some("c,1001,-,60M90S,60,0;".to_owned());
        let e = extract(&[r]);
        assert_eq!(e.junctions.len(), 1);
        assert_eq!((e.junctions[0].start, e.junctions[0].end), (1060, 2000));
        assert!(e.clips.is_empty());
    }

    #[test]
    fn overlapping_query_bases_are_microhomology_not_a_longer_deletion() {
        // Both segments claim 5 read bases, which could belong to either side.
        let mut r = read("a", 1000, "65M85S");
        r.sa = Some("c,2001,+,60S90M,60,0;".to_owned());
        let e = extract(&[r]);
        assert_eq!((e.junctions[0].start, e.junctions[0].end), (1060, 2000));
        assert_eq!(e.junctions[0].inserted, 0);
    }

    #[test]
    fn a_query_gap_holds_inserted_bases() {
        let mut r = read("a", 1000, "60M90S");
        r.sa = Some("c,1061,+,120S30M,60,0;".to_owned());
        let expected = r.seq[60..120].to_vec();
        let e = extract(&[r]);
        let j = &e.junctions[0];
        assert_eq!((j.start, j.end, j.inserted), (1060, 1060, 60));
        assert_eq!(j.seq.as_deref(), Some(&expected[..]));
    }

    #[test]
    fn other_contigs_and_strand_switches_are_not_simple_junctions() {
        let mut r = read("a", 1000, "60M90S");
        r.sa = Some("d,2001,+,60S90M,60,0;".to_owned());
        let e = extract(&[r]);
        assert!(e.junctions.is_empty());
        assert_eq!(e.clips.len(), 1, "the clip is still evidence");

        let mut r = read("a", 1000, "60M90S");
        r.sa = Some("c,2001,-,90M60S,60,0;".to_owned());
        assert!(extract(&[r]).junctions.is_empty());
    }

    #[test]
    fn low_quality_and_malformed_sa_entries_do_not_make_junctions() {
        let mut r = read("a", 1000, "60M90S");
        r.sa = Some("c,2001,+,60S90M,10,0;".to_owned());
        assert!(extract(&[r]).junctions.is_empty());
        let mut r = read("a", 1000, "60M90S");
        r.sa = Some("c,notanumber,+,60S90M,60,0;".to_owned());
        let e = extract(&[r]);
        assert!(e.junctions.is_empty());
        assert_eq!(e.diagnostics.malformed_sa, 1);
        assert_eq!(e.clips.len(), 1, "a bad tag does not suppress the clip");
    }

    fn pair_read(name: &str, pos: i64, mate_pos: i64, tlen: i64, mq: Option<u8>) -> Alignment {
        let mut r = read(name, pos, "150M");
        r.flags = PAIRED | MATE_REVERSE | FIRST;
        r.mate_tid = 0;
        r.mate_pos = mate_pos;
        r.tlen = tlen;
        r.mate_mapq = mq;
        r
    }

    #[test]
    fn discordant_pairs_at_the_z_threshold() {
        // z = (span - 350) / 50, and z >= 4 means a span of at least 550.
        assert!(
            extract(&[pair_read("a", 100, 500, 549, Some(60))])
                .pairs
                .is_empty()
        );
        let e = extract(&[pair_read("a", 100, 500, 550, Some(60))]);
        assert_eq!(e.pairs.len(), 1);
        assert_eq!((e.pairs[0].left, e.pairs[0].right), (250, 500));
    }

    #[test]
    fn a_pair_is_emitted_once_from_its_left_read() {
        let left = pair_read("a", 100, 900, 950, Some(60));
        let mut right = pair_read("a", 900, 100, -950, Some(60));
        right.flags = PAIRED | REVERSE;
        assert_eq!(extract(&[left, right]).pairs.len(), 1);
    }

    #[test]
    fn unknown_mate_quality_is_unresolved_never_good_or_bad() {
        let e = extract(&[pair_read("a", 100, 900, 950, None)]);
        assert!(e.pairs.is_empty());
        assert_eq!(e.diagnostics.unresolved_pairs, 1);
        let e = extract(&[pair_read("a", 100, 900, 950, Some(10))]);
        assert!(e.pairs.is_empty());
        assert_eq!(e.diagnostics.unresolved_pairs, 0);
    }

    #[test]
    fn other_orientations_are_counted_not_called() {
        let mut r = pair_read("a", 100, 900, 950, Some(60));
        r.flags = PAIRED | FIRST | REVERSE | MATE_REVERSE;
        let e = extract(&[r]);
        assert!(e.pairs.is_empty() && e.outward.is_empty());
        assert_eq!(e.diagnostics.other_topology_pairs, 1);
    }

    #[test]
    fn both_mates_share_one_fragment_identity() {
        let e = extract(&[read("q", 100, "100M20S"), read("q", 400, "20S100M")]);
        assert_eq!(e.clips.len(), 2);
        assert_eq!(e.clips[0].frag, e.clips[1].frag);
    }
}
