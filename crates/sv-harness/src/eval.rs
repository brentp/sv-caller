//! Scoring a caller's output against the simulated truth.
//!
//! Beyond match or miss, each case tracks informative fragments through the
//! pipeline, and a miss is labeled with the first stage that lost it. Real
//! alignment is a new way to lose evidence, so aligner behavior has to be
//! separated from caller behavior.

use std::collections::{BTreeMap, HashMap, HashSet};

use serde::{Deserialize, Serialize};

use crate::bam::{
    AlignedSample, FLAG_MATE_REVERSE, FLAG_MATE_UNMAPPED, FLAG_READ1, FLAG_REVERSE, RawRecord,
};
use crate::caller::{Call, CallerOutput, TracedCandidate};
use crate::case::Allele;
use crate::profile::LibraryModel;
use crate::sim::{FragmentOrigin, ReadOrigin, Region, Relation};

/// How a call is compared with the truth.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MatchRules {
    /// Largest difference at each breakpoint for a non-equivalent match.
    pub breakpoint_tolerance: u64,
    /// Largest fractional size difference for a non-equivalent match.
    pub size_fraction: f64,
    /// Fragments needed at a stage for it to count as reached. The first stage
    /// below this is the one blamed for a miss.
    pub min_fragments: u32,
    /// A read must cross a junction by this many bases to be informative.
    pub min_overhang: u32,
    /// How far from the event a call may be and still be called imprecise.
    pub near_window: u64,
    /// Calls this close to a context edge are reported apart from extra calls,
    /// because simulation edges are not representative.
    pub edge_exclusion: u64,
    /// How far from a read's true origin its alignment may land and still count.
    pub origin_slack: u64,
    /// Diagnostic CIGAR indel minimum. Does not change matching or informative fragments.
    #[serde(default = "default_signal_min_indel")]
    pub signal_min_indel: u32,
}

impl Default for MatchRules {
    fn default() -> Self {
        Self {
            breakpoint_tolerance: 10,
            size_fraction: 0.1,
            min_fragments: 2,
            min_overhang: 12,
            near_window: 1_000,
            edge_exclusion: 1_000,
            origin_slack: 25,
            signal_min_indel: SIGNAL_INDEL,
        }
    }
}

impl MatchRules {
    /// Diagnostic signal extraction can differ between caller size settings without
    /// changing the truth matcher. All scoring and context-edge rules must agree.
    pub fn same_scoring(&self, other: &Self) -> bool {
        let mut comparable = self.clone();
        comparable.signal_min_indel = other.signal_min_indel;
        comparable == *other
    }
}

/// How closely a call matched.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MatchClass {
    /// Identical coordinates, and sequence when the call has it.
    Exact,
    /// Different coordinates that produce the same haplotype, as in microhomology.
    Equivalent,
    /// Within the declared tolerances.
    Tolerance,
    /// An insertion at the right place whose call gives no length or sequence. It
    /// finds the event but does not describe it, so it is reported apart.
    LengthUnknown,
}

/// The first place a case's evidence was lost, or how far it got.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Outcome {
    /// A passing call matched the truth.
    Matched,
    /// Too few informative fragments existed: neither a pass nor a miss.
    Uninformative,
    /// Informative fragments did not align near their origin.
    AlignerLostFragments,
    /// Fragments aligned, but with nothing an SV caller could see.
    NoAlignerSignal,
    /// The caller gave no trace, so the loss is somewhere inside it.
    CallerMiss,
    /// Signal was present but the caller extracted too little of it.
    NotObserved,
    /// Observations existed but did not reach a candidate.
    NotInCandidate,
    /// A candidate existed but produced no call.
    CandidateNotCalled,
    /// A nearby call has the wrong type.
    WrongType,
    /// A nearby call of the right type is outside the tolerances.
    Imprecise,
    /// A matching call was filtered.
    Filtered,
}

impl Outcome {
    pub fn as_str(self) -> &'static str {
        match self {
            Outcome::Matched => "matched",
            Outcome::Uninformative => "uninformative",
            Outcome::AlignerLostFragments => "aligner_lost_fragments",
            Outcome::NoAlignerSignal => "no_aligner_signal",
            Outcome::CallerMiss => "caller_miss",
            Outcome::NotObserved => "not_observed",
            Outcome::NotInCandidate => "not_in_candidate",
            Outcome::CandidateNotCalled => "candidate_not_called",
            Outcome::WrongType => "wrong_type",
            Outcome::Imprecise => "imprecise",
            Outcome::Filtered => "filtered",
        }
    }
}

/// Informative fragments surviving each stage.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Funnel {
    pub simulated: u32,
    pub aligned_near_origin: u32,
    pub aligner_signal: u32,
    /// `None` if the caller gave no trace.
    pub observed: Option<u32>,
    pub in_candidate: Option<u32>,
}

/// Fragments whose alignments show each kind of SV signal. These thresholds are
/// diagnostics about the aligner's output, not caller defaults.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Signals {
    pub fragments: u32,
    pub cigar_del: u32,
    pub cigar_ins: u32,
    pub clip: u32,
    pub split: u32,
    pub discordant: u32,
    pub mate_unmapped: u32,
    pub mismapped: u32,
    pub any: u32,
}

impl Signals {
    pub fn add(&mut self, o: &Signals) {
        self.fragments += o.fragments;
        self.cigar_del += o.cigar_del;
        self.cigar_ins += o.cigar_ins;
        self.clip += o.clip;
        self.split += o.split;
        self.discordant += o.discordant;
        self.mate_unmapped += o.mate_unmapped;
        self.mismapped += o.mismapped;
        self.any += o.any;
    }
}

/// What the alignments show, independent of any caller.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct AlignmentReport {
    /// Fragments that can support the event.
    pub informative: Signals,
    /// Fragments that cannot: the aligner's false signal.
    pub background: Signals,
}

/// The full evaluation of one case.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Evaluation {
    /// `None` for a null, which has no truth to match.
    pub outcome: Option<Outcome>,
    pub match_class: Option<MatchClass>,
    pub matched_call: Option<usize>,
    pub breakpoint_error: Option<(u64, u64)>,
    pub funnel: Funnel,
    pub alignment: AlignmentReport,
    /// Passing calls that match nothing, away from context edges.
    pub extra_calls: Vec<usize>,
    /// Passing calls within the edge exclusion.
    pub edge_calls: Vec<usize>,
    /// Observations from fragments that cannot support the event.
    pub false_observations: Option<u32>,
    /// Informative fragments with an observation, by evidence family.
    #[serde(default)]
    pub observed_by_source: BTreeMap<String, u32>,
    /// A passing call of the right type within 500 bp and 30% of the size, or of
    /// unknown size. Similar to common SV benchmark defaults. It is reported beside the
    /// outcome and does not change it.
    #[serde(default)]
    pub benchmark_like_match: bool,
    /// The context was clipped by a contig end.
    pub truncated_context: bool,
}

/// Lengths that decide signals. Diagnostics only.
const SIGNAL_INDEL: u32 = 50;
fn default_signal_min_indel() -> u32 {
    SIGNAL_INDEL
}
const SIGNAL_CLIP: u32 = 12;
const SIGNAL_DISCORDANT_Z: f64 = 4.0;

/// Everything evaluation needs about a simulated case.
pub struct EvalInput<'a> {
    pub truth: Option<&'a Allele>,
    pub context: &'a Region,
    /// Reference bases of `context`, for allele equivalence.
    pub context_seq: &'a [u8],
    pub truncated: bool,
    pub origins: &'a [FragmentOrigin],
    pub library: &'a LibraryModel,
    pub alignments: &'a AlignedSample,
    pub output: &'a CallerOutput,
    pub rules: &'a MatchRules,
}

pub fn evaluate(input: &EvalInput<'_>) -> Evaluation {
    let rules = input.rules;
    let by_name: HashMap<&[u8], &FragmentOrigin> = input
        .origins
        .iter()
        .map(|o| (o.qname.as_bytes(), o))
        .collect();
    let informative_names: HashSet<&[u8]> = input
        .origins
        .iter()
        .filter(|o| is_informative(o, rules))
        .map(|o| o.qname.as_bytes())
        .collect();

    // Group each fragment's records.
    let mut groups: HashMap<&[u8], Vec<RawRecord<'_>>> = HashMap::new();
    for r in input.alignments.records() {
        groups.entry(r.qname()).or_default().push(r);
    }

    let mut alignment = AlignmentReport::default();
    let mut funnel = Funnel {
        simulated: informative_names.len() as u32,
        ..Funnel::default()
    };
    for origin in input.origins {
        let records = groups
            .get(origin.qname.as_bytes())
            .map_or(&[][..], Vec::as_slice);
        let signal = fragment_signals(records, input.library, rules.signal_min_indel);
        let near = aligned_near_origin(origin, records, input, rules);
        let informative = informative_names.contains(origin.qname.as_bytes());
        let bucket = if informative {
            &mut alignment.informative
        } else {
            &mut alignment.background
        };
        bucket.fragments += 1;
        bucket.cigar_del += u32::from(signal.cigar_del);
        bucket.cigar_ins += u32::from(signal.cigar_ins);
        bucket.clip += u32::from(signal.clip);
        bucket.split += u32::from(signal.split);
        bucket.discordant += u32::from(signal.discordant);
        bucket.mate_unmapped += u32::from(signal.mate_unmapped);
        bucket.mismapped += u32::from(!near);
        bucket.any += u32::from(signal.any());
        if informative {
            funnel.aligned_near_origin += u32::from(near);
            funnel.aligner_signal += u32::from(near && signal.any());
        }
    }

    // Trace stages, counted over informative fragments only.
    let mut false_observations = None;
    let mut observed_by_source: BTreeMap<String, u32> = BTreeMap::new();
    if let Some(trace) = &input.output.trace {
        let mut observed: HashSet<&[u8]> = HashSet::new();
        let mut false_obs = 0u32;
        for o in &trace.observations {
            let name = o.qname.as_bytes();
            if informative_names.contains(name) {
                observed.insert(name);
            } else if !by_name.get(name).is_some_and(|origin| can_support(origin)) {
                false_obs += 1;
            }
        }
        let in_candidate: HashSet<&[u8]> = trace
            .candidates
            .iter()
            .flat_map(|c: &TracedCandidate| c.fragments.iter())
            .map(|f| f.as_bytes())
            .filter(|n| informative_names.contains(n))
            .collect();
        let mut seen: HashSet<(&str, &[u8])> = HashSet::new();
        for o in &trace.observations {
            let name = o.qname.as_bytes();
            if informative_names.contains(name) && seen.insert((o.source.as_str(), name)) {
                *observed_by_source.entry(o.source.clone()).or_default() += 1;
            }
        }
        funnel.observed = Some(observed.len() as u32);
        funnel.in_candidate = Some(in_candidate.len() as u32);
        false_observations = Some(false_obs);
    }

    let calls = &input.output.calls;
    let mut best: Option<(MatchClass, u64, usize)> = None;
    if let Some(truth) = input.truth {
        for (i, call) in calls.iter().enumerate().filter(|(_, c)| c.is_pass()) {
            if let Some((class, dist)) = classify(call, truth, input, rules) {
                let cand = (class, dist, i);
                if best.is_none_or(|b| cand < b) {
                    best = Some(cand);
                }
            }
        }
    }
    let matched_call = best.map(|(_, _, i)| i);

    // One-to-one: every other passing call is extra, including duplicates of the
    // truth, unless it sits at a context edge.
    let (mut extra_calls, mut edge_calls) = (Vec::new(), Vec::new());
    for (i, call) in calls.iter().enumerate().filter(|(_, c)| c.is_pass()) {
        if Some(i) == matched_call {
            continue;
        }
        let edge = rules.edge_exclusion;
        let near_edge =
            call.start < input.context.start + edge || call.end + edge > input.context.end;
        if near_edge {
            edge_calls.push(i);
        } else {
            extra_calls.push(i);
        }
    }

    let outcome = input
        .truth
        .map(|truth| decide_outcome(truth, &funnel, matched_call, input, rules));

    let benchmark_like_match = input.truth.is_some_and(|t| {
        calls.iter().filter(|c| c.is_pass()).any(|c| {
            c.contig == t.contig
                && c.kind.matches(t.kind())
                && c.start.abs_diff(t.start) <= 500
                && c.sv_len()
                    .is_none_or(|l| (l - t.sv_len()).unsigned_abs() as f64 <= 0.3 * t.size() as f64)
        })
    });

    Evaluation {
        benchmark_like_match,
        outcome,
        match_class: best.map(|(c, _, _)| c),
        matched_call,
        breakpoint_error: matched_call.zip(input.truth).map(|(i, t)| {
            let c = &calls[i];
            (c.start.abs_diff(t.start), c.end.abs_diff(t.end))
        }),
        funnel,
        alignment,
        extra_calls,
        edge_calls,
        false_observations,
        observed_by_source,
        truncated_context: input.truncated,
    }
}

fn is_informative(o: &FragmentOrigin, rules: &MatchRules) -> bool {
    match o.relation {
        Relation::AltSpan => true,
        // A read may barely cross the junction, yet the pair still anchors both
        // sides of the change and so is discordant even without a usable clip.
        Relation::AltRead => {
            o.r1.junction_overhang >= rules.min_overhang
                || o.r2.junction_overhang >= rules.min_overhang
                || o.span_anchor >= rules.min_overhang
        }
        Relation::RefSpanning | Relation::Background => false,
    }
}

/// A short-overhang read still comes from the event's haplotype, so evidence from
/// it is not false, even though it is not counted as informative.
fn can_support(o: &FragmentOrigin) -> bool {
    matches!(o.relation, Relation::AltRead | Relation::AltSpan)
}

fn decide_outcome(
    truth: &Allele,
    funnel: &Funnel,
    matched: Option<usize>,
    input: &EvalInput<'_>,
    rules: &MatchRules,
) -> Outcome {
    if matched.is_some() {
        return Outcome::Matched;
    }
    let min = rules.min_fragments;
    if funnel.simulated < min {
        return Outcome::Uninformative;
    }

    // A nearby call shows how far evidence got, so it outranks the stage counts.
    let near = |c: &&Call| {
        c.contig == truth.contig
            && c.start < truth.end + rules.near_window
            && c.end + rules.near_window > truth.start
    };
    let calls = &input.output.calls;
    let right_type = |c: &&Call| c.kind.matches(truth.kind());
    if calls
        .iter()
        .filter(|c| !c.is_pass())
        .any(|c| classify(c, truth, input, rules).is_some())
    {
        return Outcome::Filtered;
    }
    if calls
        .iter()
        .filter(near)
        .any(|c| c.is_pass() && right_type(&c))
    {
        return Outcome::Imprecise;
    }
    if calls.iter().filter(near).any(|c| c.is_pass()) {
        return Outcome::WrongType;
    }

    if funnel.aligned_near_origin < min {
        return Outcome::AlignerLostFragments;
    }
    if funnel.aligner_signal < min {
        return Outcome::NoAlignerSignal;
    }
    match (funnel.observed, funnel.in_candidate) {
        (None, _) | (_, None) => Outcome::CallerMiss,
        (Some(o), _) if o < min => Outcome::NotObserved,
        (_, Some(c)) if c < min => Outcome::NotInCandidate,
        _ => Outcome::CandidateNotCalled,
    }
}

/// How `call` relates to the truth, and a distance for picking the best call.
fn classify(
    call: &Call,
    truth: &Allele,
    input: &EvalInput<'_>,
    rules: &MatchRules,
) -> Option<(MatchClass, u64)> {
    if call.contig != truth.contig || !call.kind.matches(truth.kind()) {
        return None;
    }
    let dist = call.start.abs_diff(truth.start) + call.end.abs_diff(truth.end);
    let same_alt = call.alt.as_ref().is_none_or(|a| a == &truth.alt);
    if call.start == truth.start
        && call.end == truth.end
        && same_alt
        && call.sv_len() == Some(truth.sv_len())
    {
        return Some((MatchClass::Exact, 0));
    }
    if equivalent(call, truth, input) {
        return Some((MatchClass::Equivalent, dist));
    }

    let within = call.start.abs_diff(truth.start) <= rules.breakpoint_tolerance
        && call.end.abs_diff(truth.end) <= rules.breakpoint_tolerance;
    let size_ok = call.sv_len().is_none_or(|l| {
        let allowed =
            (rules.size_fraction * truth.size() as f64).max(rules.breakpoint_tolerance as f64);
        (l - truth.sv_len()).unsigned_abs() as f64 <= allowed
    });
    let class = if call.sv_len().is_some() {
        MatchClass::Tolerance
    } else {
        MatchClass::LengthUnknown
    };
    (within && size_ok).then_some((class, dist))
}

/// True if applying the call to the context gives the same haplotype as the truth.
fn equivalent(call: &Call, truth: &Allele, input: &EvalInput<'_>) -> bool {
    let alt: &[u8] = match (&call.alt, call.kind) {
        (Some(a), _) => a,
        (None, crate::caller::CallKind::Del) => &[],
        _ => return false,
    };
    let (Some(a), Some(b)) = (
        apply(input.context, input.context_seq, call.start, call.end, alt),
        apply(
            input.context,
            input.context_seq,
            truth.start,
            truth.end,
            &truth.alt,
        ),
    ) else {
        return false;
    };
    a == b
}

fn apply(ctx: &Region, seq: &[u8], start: u64, end: u64, alt: &[u8]) -> Option<Vec<u8>> {
    if start < ctx.start || end > ctx.end || start > end {
        return None;
    }
    let (l, r) = ((start - ctx.start) as usize, (end - ctx.start) as usize);
    let mut out = Vec::with_capacity(seq.len() + alt.len());
    out.extend_from_slice(&seq[..l]);
    out.extend_from_slice(alt);
    out.extend_from_slice(&seq[r..]);
    Some(out)
}

#[derive(Debug, Clone, Copy, Default)]
struct FragmentSignal {
    cigar_del: bool,
    cigar_ins: bool,
    clip: bool,
    split: bool,
    discordant: bool,
    mate_unmapped: bool,
}

impl FragmentSignal {
    fn any(self) -> bool {
        self.cigar_del
            || self.cigar_ins
            || self.clip
            || self.split
            || self.discordant
            || self.mate_unmapped
    }
}

fn fragment_signals(
    records: &[RawRecord<'_>],
    library: &LibraryModel,
    min_indel: u32,
) -> FragmentSignal {
    let mut s = FragmentSignal::default();
    for r in records.iter().filter(|r| r.is_mapped()) {
        for (op, len) in r.cigar() {
            match op {
                b'D' if len >= min_indel => s.cigar_del = true,
                b'I' if len >= min_indel => s.cigar_ins = true,
                b'S' | b'H' if len >= SIGNAL_CLIP => s.clip = true,
                _ => {}
            }
        }
        if r.has_tag(b"SA") {
            s.split = true;
        }
        if r.is_primary() {
            if r.has_flag(FLAG_MATE_UNMAPPED) {
                s.mate_unmapped = true;
            } else {
                let limit = f64::from(library.median) + SIGNAL_DISCORDANT_Z * library.sigma;
                let far = f64::from(r.tlen().unsigned_abs()) > limit;
                let other_contig = r.next_ref_id() != r.ref_id();
                let same_strand = r.has_flag(FLAG_REVERSE) == r.has_flag(FLAG_MATE_REVERSE);
                if far || other_contig || same_strand {
                    s.discordant = true;
                }
            }
        }
    }
    s
}

/// True if at least one read has an alignment overlapping where it came from. A
/// read entirely inside an insertion has no true position, so it cannot count.
fn aligned_near_origin(
    origin: &FragmentOrigin,
    records: &[RawRecord<'_>],
    input: &EvalInput<'_>,
    rules: &MatchRules,
) -> bool {
    let header = input.alignments.header();
    let check = |read: &ReadOrigin, is_r1: bool| {
        records
            .iter()
            .filter(|r| r.is_mapped() && r.has_flag(FLAG_READ1) == is_r1)
            .filter(|r| header.contig_name(r.ref_id()) == Some(input.context.contig.as_str()))
            .any(|r| {
                read.segments.iter().any(|seg| {
                    i64::from(r.pos()) < (seg.end + rules.origin_slack) as i64
                        && r.ref_end() + rules.origin_slack as i64 > seg.start as i64
                })
            })
    };
    check(&origin.r1, true) || check(&origin.r2, false)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam::{
        BamHeader, FLAG_PAIRED, FLAG_READ2, FLAG_SUPPLEMENTARY, FLAG_UNMAPPED, HeaderContig,
        RecordBuilder,
    };
    use crate::caller::{CallKind, CallerTrace, TracedObservation};
    use crate::profile::{MateTags, SimProfile};
    use crate::sim::{Hap, RefSegment};

    fn origin(name: &str, relation: Relation, start: u64, overhang: u32) -> FragmentOrigin {
        let read = |s: u64, reverse| ReadOrigin {
            segments: vec![RefSegment {
                start: s,
                end: s + 150,
            }],
            inserted_bases: 0,
            junction_overhang: overhang,
            reverse,
        };
        FragmentOrigin {
            qname: name.to_owned(),
            hap: Hap::B,
            hap_start: start,
            hap_end: start + 350,
            relation,
            span_anchor: 0,
            r1: read(start, false),
            r2: read(start + 200, true),
        }
    }

    struct Fixture {
        context: Region,
        seq: Vec<u8>,
        rules: MatchRules,
        library: LibraryModel,
        alignments: AlignedSample,
    }

    fn fixture(records: Vec<Vec<u8>>) -> Fixture {
        let header = BamHeader::for_simulation(
            vec![HeaderContig {
                name: "c".into(),
                len: 100_000,
            }],
            "t",
        );
        // Bases chosen so the deletion at 5000 has a 2 bp microhomology: deleting
        // [5000,5004) and [5002,5006) give the same haplotype.
        let mut seq = crate::sim::testing::random_seq(10_000, "eval");
        seq[5000..5006].copy_from_slice(b"ACGTAC");
        seq[5006] = b'G';
        seq[5007] = b'A';
        Fixture {
            context: Region {
                contig: "c".into(),
                start: 0,
                end: 10_000,
            },
            seq,
            rules: MatchRules::default(),
            library: SimProfile::default().library_model(),
            alignments: AlignedSample::prepare(header, records, MateTags::Absent).unwrap(),
        }
    }

    fn run(
        f: &Fixture,
        truth: Option<&Allele>,
        origins: &[FragmentOrigin],
        output: &CallerOutput,
    ) -> Evaluation {
        evaluate(&EvalInput {
            truth,
            context: &f.context,
            context_seq: &f.seq,
            truncated: false,
            origins,
            library: &f.library,
            alignments: &f.alignments,
            output,
            rules: &f.rules,
        })
    }

    fn call(kind: CallKind, start: u64, end: u64) -> Call {
        Call {
            contig: "c".into(),
            start,
            end,
            kind,
            alt: None,
            inserted_len: None,
            support: Some(5),
            repeat_span_log_likelihood: None,
            alt_fit: None,
            filters: vec![],
        }
    }

    fn calls(v: Vec<Call>) -> CallerOutput {
        CallerOutput {
            calls: v,
            trace: None,
        }
    }

    /// A read pair aligned at its origin, optionally with a clip on read 1.
    fn pair(name: &str, start: i32, clip: bool) -> Vec<Vec<u8>> {
        let cigar1: &[(u8, u32)] = if clip {
            &[(b'M', 120), (b'S', 30)]
        } else {
            &[(b'M', 150)]
        };
        let mut r1 = RecordBuilder::new(name, FLAG_PAIRED | FLAG_READ1, 0, start, cigar1);
        r1.next_ref_id = 0;
        r1.next_pos = start + 200;
        r1.tlen = 350;
        r1.flag |= FLAG_MATE_REVERSE;
        let mut r2 = RecordBuilder::new(
            name,
            FLAG_PAIRED | FLAG_READ2 | FLAG_REVERSE,
            0,
            start + 200,
            &[(b'M', 150)],
        );
        r2.next_ref_id = 0;
        r2.next_pos = start;
        r2.tlen = -350;
        vec![r1.build(), r2.build()]
    }

    #[test]
    fn exact_call_matches_one_to_one_and_duplicates_are_extra() {
        let f = fixture(vec![]);
        let truth = Allele::deletion("c", 3000, 200);
        let e = run(
            &f,
            Some(&truth),
            &[],
            &calls(vec![
                call(CallKind::Del, 3000, 3200),
                call(CallKind::Del, 3001, 3201),
            ]),
        );
        assert_eq!(e.match_class, Some(MatchClass::Exact));
        assert_eq!(e.matched_call, Some(0));
        assert_eq!(e.extra_calls, vec![1], "a duplicate cannot also be a TP");
        assert_eq!(e.outcome, Some(Outcome::Matched));
    }

    #[test]
    fn microhomology_shift_is_equivalent_not_a_tolerance_match() {
        let mut f = fixture(vec![]);
        f.rules.breakpoint_tolerance = 0;
        let truth = Allele::deletion("c", 5000, 4);
        let e = run(
            &f,
            Some(&truth),
            &[],
            &calls(vec![call(CallKind::Del, 5002, 5006)]),
        );
        assert_eq!(e.match_class, Some(MatchClass::Equivalent));

        // One further: the repeat still covers this shift.
        let e = run(
            &f,
            Some(&truth),
            &[],
            &calls(vec![call(CallKind::Del, 5003, 5007)]),
        );
        assert_eq!(e.match_class, Some(MatchClass::Equivalent));

        // Beyond the repeat it is a different haplotype, so with no tolerance it
        // does not match.
        let e = run(
            &f,
            Some(&truth),
            &[],
            &calls(vec![call(CallKind::Del, 5004, 5008)]),
        );
        assert_eq!(e.matched_call, None);
    }

    #[test]
    fn tolerance_and_size_limits_are_enforced() {
        let f = fixture(vec![]);
        let truth = Allele::deletion("c", 3000, 200);
        let at = |s, e| {
            run(
                &f,
                Some(&truth),
                &[],
                &calls(vec![call(CallKind::Del, s, e)]),
            )
            .match_class
        };
        assert_eq!(at(3008, 3205), Some(MatchClass::Tolerance));
        assert_eq!(at(3011, 3200), None, "start beyond tolerance");
        assert_eq!(at(3000, 3211), None, "end beyond tolerance");
    }

    #[test]
    fn wrong_inserted_sequence_is_not_an_exact_match() {
        let f = fixture(vec![]);
        let seq = crate::sim::testing::random_seq(100, "ins");
        let truth = Allele::insertion("c", 3000, seq.clone());
        let mut same = call(CallKind::Ins, 3000, 3000);
        same.alt = Some(seq);
        assert_eq!(
            run(&f, Some(&truth), &[], &calls(vec![same])).match_class,
            Some(MatchClass::Exact)
        );
        let mut other = call(CallKind::Ins, 3000, 3000);
        other.alt = Some(crate::sim::testing::random_seq(100, "other"));
        // Right place and length, different bases: a tolerance match only.
        assert_eq!(
            run(&f, Some(&truth), &[], &calls(vec![other])).match_class,
            Some(MatchClass::Tolerance)
        );
    }

    #[test]
    fn nulls_have_no_outcome_and_every_call_is_extra() {
        let f = fixture(vec![]);
        let e = run(
            &f,
            None,
            &[],
            &calls(vec![
                call(CallKind::Del, 5000, 5100),
                call(CallKind::Del, 100, 200),
            ]),
        );
        assert_eq!(e.outcome, None);
        assert_eq!(e.extra_calls, vec![0]);
        assert_eq!(e.edge_calls, vec![1], "near the edge is reported apart");
    }

    fn event_origins() -> Vec<FragmentOrigin> {
        vec![
            origin("a", Relation::AltRead, 2900, 50),
            origin("b", Relation::AltRead, 2850, 40),
            origin("c", Relation::AltSpan, 2800, 0),
            origin("bg", Relation::Background, 1000, 0),
        ]
    }

    #[test]
    fn misses_are_attributed_to_the_first_losing_stage() {
        let truth = Allele::deletion("c", 3000, 200);
        let origins = event_origins();
        let empty = calls(vec![]);

        // Too few informative fragments.
        let f = fixture(vec![]);
        let e = run(&f, Some(&truth), &origins[3..], &empty);
        assert_eq!(e.outcome, Some(Outcome::Uninformative));

        // No alignments at all.
        let e = run(&f, Some(&truth), &origins, &empty);
        assert_eq!(e.funnel.simulated, 3);
        assert_eq!(e.outcome, Some(Outcome::AlignerLostFragments));

        // Aligned at origin, but clean: nothing a caller could see.
        let mut clean = pair("a", 2900, false);
        clean.extend(pair("b", 2850, false));
        clean.extend(pair("c", 2800, false));
        let f = fixture(clean);
        let e = run(&f, Some(&truth), &origins, &empty);
        assert_eq!(e.funnel.aligned_near_origin, 3);
        assert_eq!(e.funnel.aligner_signal, 0);
        assert_eq!(e.outcome, Some(Outcome::NoAlignerSignal));

        // Signal exists, caller gave no trace.
        let mut clipped = pair("a", 2900, true);
        clipped.extend(pair("b", 2850, true));
        clipped.extend(pair("c", 2800, false));
        let f = fixture(clipped);
        let e = run(&f, Some(&truth), &origins, &empty);
        assert_eq!(e.funnel.aligner_signal, 2);
        assert_eq!(e.alignment.informative.clip, 2);
        assert_eq!(e.outcome, Some(Outcome::CallerMiss));

        // With a trace, each later stage is separated.
        let trace = |obs: &[&str], cand: &[&str]| CallerOutput {
            calls: vec![],
            trace: Some(CallerTrace {
                observations: obs
                    .iter()
                    .map(|q| TracedObservation {
                        qname: (*q).into(),
                        source: "clip".into(),
                    })
                    .collect(),
                candidates: vec![TracedCandidate {
                    id: "c0".into(),
                    kind: CallKind::Del,
                    fragments: cand.iter().map(|s| (*s).to_owned()).collect(),
                    filters: vec![],
                    call: None,
                }],
            }),
        };
        let at = |o: &CallerOutput| run(&f, Some(&truth), &origins, o).outcome;
        assert_eq!(at(&trace(&["a"], &[])), Some(Outcome::NotObserved));
        assert_eq!(
            at(&trace(&["a", "b"], &["a"])),
            Some(Outcome::NotInCandidate)
        );
        assert_eq!(
            at(&trace(&["a", "b"], &["a", "b"])),
            Some(Outcome::CandidateNotCalled)
        );
    }

    #[test]
    fn nearby_calls_outrank_stage_counts() {
        let truth = Allele::deletion("c", 3000, 200);
        let f = fixture(vec![]);
        let origins = event_origins();
        let at = |c: Call| run(&f, Some(&truth), &origins, &calls(vec![c])).outcome;

        assert_eq!(
            at(call(CallKind::Del, 3300, 3500)),
            Some(Outcome::Imprecise)
        );
        assert_eq!(
            at(call(CallKind::Ins, 3000, 3000)),
            Some(Outcome::WrongType)
        );
        let mut filtered = call(CallKind::Del, 3000, 3200);
        filtered.filters = vec!["LowSupport".into()];
        assert_eq!(at(filtered), Some(Outcome::Filtered));
    }

    #[test]
    fn evidence_from_reference_fragments_is_counted_as_false() {
        let truth = Allele::deletion("c", 3000, 200);
        let f = fixture(vec![]);
        let origins = event_origins();
        let output = CallerOutput {
            calls: vec![],
            trace: Some(CallerTrace {
                observations: vec![
                    TracedObservation {
                        qname: "a".into(),
                        source: "sr".into(),
                    },
                    TracedObservation {
                        qname: "bg".into(),
                        source: "clip".into(),
                    },
                    TracedObservation {
                        qname: "bg".into(),
                        source: "pe".into(),
                    },
                ],
                candidates: vec![],
            }),
        };
        let e = run(&f, Some(&truth), &origins, &output);
        assert_eq!(e.funnel.observed, Some(1));
        assert_eq!(e.false_observations, Some(2));
    }

    #[test]
    fn small_indel_diagnostics_do_not_relax_matching() {
        let records = ["a", "b"].map(|name| {
            let mut r = RecordBuilder::new(
                name,
                FLAG_PAIRED | FLAG_READ1 | FLAG_MATE_REVERSE,
                0,
                900,
                &[(b'M', 100), (b'D', 20), (b'M', 50)],
            );
            r.next_ref_id = 0;
            r.next_pos = 1100;
            r.tlen = 350;
            r.build()
        });
        let mut f = fixture(records.to_vec());
        let truth = Allele::deletion("c", 1000, 20);
        let origins = [
            origin("a", Relation::AltRead, 900, 30),
            origin("b", Relation::AltRead, 900, 30),
        ];
        let no_calls = CallerOutput::default();
        assert_eq!(
            run(&f, Some(&truth), &origins, &no_calls).outcome,
            Some(Outcome::NoAlignerSignal)
        );
        f.rules.signal_min_indel = 20;
        assert_eq!(
            run(&f, Some(&truth), &origins, &no_calls).outcome,
            Some(Outcome::CallerMiss)
        );
        let wrong_size = calls(vec![call(CallKind::Del, 1000, 1026)]);
        assert_eq!(
            run(&f, Some(&truth), &origins, &wrong_size).outcome,
            Some(Outcome::Matched)
        );
        f.rules.breakpoint_tolerance = 2;
        assert_ne!(
            run(&f, Some(&truth), &origins, &wrong_size).outcome,
            Some(Outcome::Matched)
        );
        let right_size = calls(vec![call(CallKind::Del, 1000, 1020)]);
        assert_eq!(
            run(&f, Some(&truth), &origins, &right_size).outcome,
            Some(Outcome::Matched)
        );
    }

    #[test]
    fn alignment_signals_are_tallied_per_fragment() {
        let mut del = RecordBuilder::new(
            "del",
            FLAG_PAIRED | FLAG_READ1,
            0,
            100,
            &[(b'M', 50), (b'D', 60), (b'M', 100)],
        )
        .build();
        let split = RecordBuilder::new(
            "split",
            FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY,
            0,
            500,
            &[(b'H', 40), (b'M', 110)],
        )
        .z_tag(b"SA", "c,1,+,110M40S,60,0;")
        .build();
        let mut lost = RecordBuilder::new(
            "lost",
            FLAG_PAIRED | FLAG_READ1 | FLAG_MATE_UNMAPPED,
            0,
            800,
            &[(b'M', 150)],
        );
        lost.next_ref_id = 0;
        let unmapped = RecordBuilder::new(
            "gone",
            FLAG_PAIRED | FLAG_READ1 | FLAG_UNMAPPED,
            -1,
            -1,
            &[],
        );
        let f = fixture(vec![
            std::mem::take(&mut del),
            split,
            lost.build(),
            unmapped.build(),
        ]);
        let origins = vec![
            origin("del", Relation::AltRead, 100, 50),
            origin("split", Relation::AltRead, 500, 40),
            origin("lost", Relation::AltRead, 800, 40),
            origin("gone", Relation::AltRead, 1200, 40),
        ];
        let truth = Allele::deletion("c", 3000, 200);
        let e = run(&f, Some(&truth), &origins, &calls(vec![]));
        let s = e.alignment.informative;
        assert_eq!(s.fragments, 4);
        assert_eq!(s.cigar_del, 1);
        assert_eq!(s.split, 1);
        assert_eq!(s.clip, 1, "hard clip on the supplementary");
        assert_eq!(s.mate_unmapped, 1);
        assert_eq!(s.mismapped, 1, "the unmapped fragment");
    }
}
