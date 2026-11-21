//! Clustering observations into candidates, typing them, and applying filters.
//!
//! This reads no alignments. It uses observations and local reference sequence, and
//! every rule applies to all sites alike.

use std::collections::{BTreeMap, BTreeSet};

use crate::allele::{AlleleBalance, ReadScorer, allele_balance, alt_support};
use crate::assemble::assembled_alleles;
use crate::bam::Contigs;
use crate::clips::{ClipCluster, assemble_insertion, cluster_clips, realign};
use crate::config::{Config, Library};
use crate::error::Result;
use crate::evidence::{Depth, Evidence, FragId, Junction, OutwardPair, Pair, Side, Source};
use crate::fit::read_fit;
use crate::genotype::{LocusGenotype, RescuedIndex, genotype_locus};
use crate::reference::RefSource;
use crate::repeat::best_period_identity;
use crate::spans::{best_change, log_likelihood, repeat_extent};

/// A called type.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Kind {
    Del,
    Ins,
    /// Evidence for a breakpoint with no resolved type. Never a call.
    Unresolved,
}

/// How the retained alternate-allele fit evidence was calculated.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AltFitMethod {
    /// Ungapped reads anchored at a called junction; penalty is mismatch count.
    Anchored,
    /// Gapped read-to-allele scores; penalty is each supporting score divided by four.
    AlleleWfa,
    /// Repeat-expansion scoring; penalty is WFA score divided by four per supporting read.
    RepeatWfa,
}

impl AltFitMethod {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Anchored => "ANCHORED",
            Self::AlleleWfa => "ALLELE_WFA",
            Self::RepeatWfa => "REPEAT_WFA",
        }
    }
}

/// Raw evidence for one chosen complete allele, not a calibrated confidence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AltFit {
    pub fragments: u32,
    pub penalty: u32,
    pub method: AltFitMethod,
}

/// What the diploid model concluded about a chosen allele.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CallGenotype {
    /// Copies of this allele in the likeliest pair.
    pub copies: u8,
    /// The likeliest pair's other haplotype is a different alternate allele.
    pub compound: bool,
    /// `-10 log10 P(reference homozygote | reads)`.
    pub qual: f64,
    /// `-10 log10 P(the likeliest pair is wrong | reads)`.
    pub gq: f64,
    /// `-10 log10 P(no haplotype carries this allele | reads)`.
    pub allele_gq: f64,
}

/// One candidate and its supporting fragments. Unresolved candidates stay here for
/// inspection even though they produce no call.
#[derive(Debug, Clone, PartialEq)]
pub struct Candidate {
    pub kind: Kind,
    pub tid: i32,
    pub start: i64,
    pub end: i64,
    pub inserted: Option<u32>,
    pub seq: Option<Vec<u8>>,
    /// Reference interval present twice in the sample, for overlapping flanks.
    pub duplicated: Option<(i64, i64)>,
    /// Bases between overlapping flanks, when known.
    pub gap_seq: Option<Vec<u8>>,
    pub fragments: BTreeSet<FragId>,
    pub sources: BTreeMap<Source, u32>,
    pub precise: bool,
    /// Fragments credited by the configured allele-fit test; `None` if untested.
    pub alt_support: Option<u32>,
    /// Method-specific raw fit penalty over the reads credited by `alt_support`.
    pub alt_mismatches: u32,
    /// Which fit test produced these values; absent for untested hypotheses.
    pub alt_fit_method: Option<AltFitMethod>,
    /// Proposed by assembly rather than by a read's own alignment.
    pub assembled: bool,
    /// Fragment-span log likelihood ratio for a repeat-derived proposal, not a probability.
    pub repeat_span_log_likelihood: Option<f64>,
    /// Ordinary-length fragments crossing the allele's weakest base, when measured.
    pub bridging: u32,
    /// The anchored search's likeliest allele at its locus.
    pub anchored: bool,
    /// Its log likelihood relative to that allele, when compared with it. Orders the alleles
    /// the diploid model gets to see, of which it scores only so many.
    pub lead: Option<i64>,
    /// Fragments that fit an assembled allele much better than the reference, wherever
    /// their reads were aligned.
    pub preferring: Vec<FragId>,
    /// Bounded assembly carriers and their background-only competitors, in local context.
    pub context_alt: Vec<Vec<u8>>,
    pub context_ref: Vec<Vec<u8>>,
    /// The diploid model's verdict, when it ran.
    pub genotype: Option<CallGenotype>,
    /// Outward-facing pairs agreeing with a tandem duplication long enough to have them.
    pub outward: Option<u32>,
    /// Depth across a long tandem duplication relative to its flanks, where both have reads.
    pub depth_ratio: Option<f64>,
    pub filters: Vec<&'static str>,
}

impl Candidate {
    pub(crate) fn new(kind: Kind, tid: i32, start: i64, end: i64) -> Self {
        Self {
            kind,
            tid,
            start,
            end,
            inserted: None,
            seq: None,
            duplicated: None,
            gap_seq: None,
            fragments: BTreeSet::new(),
            sources: BTreeMap::new(),
            precise: false,
            alt_support: None,
            alt_mismatches: 0,
            alt_fit_method: None,
            assembled: false,
            repeat_span_log_likelihood: None,
            bridging: 0,
            anchored: false,
            lead: None,
            preferring: Vec::new(),
            context_alt: Vec::new(),
            context_ref: Vec::new(),
            genotype: None,
            outward: None,
            depth_ratio: None,
            filters: Vec::new(),
        }
    }

    /// The reference interval a tandem duplication copies, when the sample holds it twice
    /// in a row with nothing between the copies. Such an allele has one junction the
    /// reference lacks, joining the interval's end to its start. An interval too long to
    /// resolve is usually reads mapping to a distant copy, so it is no allele to test.
    pub(crate) fn tandem(&self) -> Option<(i64, i64)> {
        match (self.kind, self.duplicated, &self.gap_seq, &self.seq) {
            (Kind::Ins, Some(span), Some(gap), Some(_)) if gap.is_empty() => Some(span),
            _ => None,
        }
    }

    /// Only expose fit for the complete allele that was tested. A later span or
    /// read-balance veto may have withheld an insertion's sequence and length.
    fn alt_fit(&self) -> Option<AltFit> {
        if self.kind == Kind::Ins && self.seq.is_none() {
            return None;
        }
        Some(AltFit {
            fragments: self.alt_support?,
            penalty: self.alt_mismatches,
            method: self.alt_fit_method?,
        })
    }

    fn add(&mut self, frag: FragId, source: Source) {
        self.fragments.insert(frag);
        *self.sources.entry(source).or_default() += 1;
    }
}

/// A call as written to the VCF. `[start, end)` is replaced; an insertion has
/// `start == end`.
#[derive(Debug, Clone, PartialEq)]
pub struct SvCall {
    pub contig: String,
    pub start: u64,
    pub end: u64,
    pub kind: Kind,
    /// Inserted bases, when observed.
    pub seq: Option<Vec<u8>>,
    pub inserted: Option<u32>,
    pub support: u32,
    pub sources: BTreeMap<Source, u32>,
    pub precise: bool,
    /// Fragment-span log likelihood ratio for a repeat-derived proposal, not a probability.
    pub repeat_span_log_likelihood: Option<f64>,
    /// Advisory raw fit of the selected, still-complete allele.
    pub alt_fit: Option<AltFit>,
    /// The diploid model's verdict, when it ran.
    pub genotype: Option<CallGenotype>,
    /// The reference interval present twice in a row, for a tandem duplication.
    pub duplicated: Option<(u64, u64)>,
    /// Depth across a long tandem duplication relative to its flanks.
    pub depth_ratio: Option<f64>,
    pub filters: Vec<&'static str>,
}

impl SvCall {
    pub fn is_pass(&self) -> bool {
        self.filters.is_empty()
    }
}

/// Everything a run produces, including the internals needed to explain a miss.
#[derive(Debug, Clone, Default)]
pub struct CallSet {
    pub calls: Vec<SvCall>,
    pub candidates: Vec<Candidate>,
    /// For each candidate, its index in `calls`.
    pub candidate_calls: Vec<Option<usize>>,
    pub evidence: Evidence,
}

/// Run clustering and typing.
pub fn call_evidence(
    evidence: Evidence,
    contigs: &Contigs,
    reference: &dyn RefSource,
    config: &Config,
    library: &Library,
) -> Result<CallSet> {
    let name_of = |tid: i32| {
        usize::try_from(tid)
            .ok()
            .and_then(|t| contigs.get(t))
            .map(|c| c.0.as_str())
    };
    let clusters = cluster_clips(&evidence.clips, config.cluster_radius as i64);
    let consensus: Vec<Vec<u8>> = clusters.iter().map(ClipCluster::consensus).collect();

    // Clips whose far side is on the local reference become junctions.
    let mut junctions = evidence.junctions.clone();
    let mut placed = vec![false; clusters.len()];
    for (i, cluster) in clusters.iter().enumerate() {
        let Some(contig) = name_of(cluster.tid) else {
            continue;
        };
        if let Some(p) = realign(cluster, &consensus[i], contig, reference, config)? {
            placed[i] = true;
            for clip in &cluster.clips {
                junctions.push(Junction {
                    tid: cluster.tid,
                    start: p.start,
                    end: p.end,
                    inserted: 0,
                    seq: None,
                    source: Source::Realigned,
                    frag: clip.frag,
                });
            }
        }
    }
    for j in &mut junctions {
        if let Some(contig) = name_of(j.tid) {
            left_normalize(j, contig, reference)?;
        }
    }

    let mut candidates = cluster_junctions(&junctions, config);
    let rest: Vec<usize> = (0..clusters.len()).filter(|&i| !placed[i]).collect();
    let used = two_sided_insertions(
        &clusters,
        &consensus,
        &rest,
        config,
        library,
        &mut candidates,
    );
    if config.assemble {
        let owned_name = |tid: i32| name_of(tid).map(str::to_owned);
        let alleles = assembled_alleles(&evidence, &owned_name, reference, config, library)?;
        for a in alleles {
            let Some(alt) = a.alt else {
                let mut c = Candidate::new(Kind::Ins, a.tid, a.start, a.end);
                c.precise = true;
                c.assembled = true;
                candidates.push(c);
                continue;
            };
            let change = alt.len() as i64 - (a.end - a.start);
            let mut j = Junction {
                tid: a.tid,
                start: a.start,
                end: a.end,
                inserted: alt.len() as u32,
                seq: (!alt.is_empty()).then(|| alt.clone()),
                source: Source::Assembly,
                frag: 0,
            };
            if let Some(contig) = name_of(a.tid) {
                left_normalize(&mut j, contig, reference)?;
            }
            let kind = if change < 0 { Kind::Del } else { Kind::Ins };
            let mut c = Candidate::new(kind, j.tid, j.start, j.end);
            c.precise = true;
            c.assembled = true;
            c.bridging = a.bridging;
            c.anchored = a.anchored;
            c.lead = a.compared.then_some(a.lead);
            c.preferring = a.preferring;
            c.context_alt = a.context_alt;
            c.context_ref = a.context_ref;
            c.seq = j.seq.clone();
            if kind == Kind::Ins {
                c.inserted = Some(change as u32);
                if let Some(contig) = name_of(a.tid) {
                    mark_tandem(&mut c, contig, reference)?;
                }
            }
            candidates.push(c);
        }
    }
    attach_or_cluster_pairs(&mut candidates, &evidence.pairs, config, library);
    let mut scorer = ReadScorer::new(config.max_read_score);
    for c in &mut candidates {
        resolve_duplicated_sequence(c, contigs, reference, config)?;
        weigh_tandem_evidence(c, &evidence.outward, &evidence.depth, config, library);
        if config.deletion_support_check {
            weigh_deletion_evidence(c, &evidence.pairs, &evidence.depth, config, library);
        }
        if !c.precise {
            continue;
        }
        let Some(contig) = name_of(c.tid) else {
            continue;
        };
        let fit = if config.score_alleles {
            alt_support(
                c,
                contig,
                &evidence.reads,
                reference,
                &mut scorer,
                config,
                library,
            )?
        } else {
            read_fit(c, contig, &evidence.reads, reference, config, library)?
        };
        if let Some(mut fit) = fit {
            fit.fragments.extend(c.preferring.iter().copied());
            c.alt_support = Some(fit.fragments.len() as u32);
            c.alt_mismatches = fit.mismatches;
            c.alt_fit_method = Some(if config.score_alleles {
                AltFitMethod::AlleleWfa
            } else {
                AltFitMethod::Anchored
            });
            // An assembled allele has no evidence of its own but the reads that fit it.
            if c.assembled {
                for &f in &fit.fragments {
                    c.add(f, Source::Assembly);
                }
            }
        }
    }
    if config.expand_repeats {
        let owned_name = |tid: i32| name_of(tid).map(str::to_owned);
        let more = crate::expand::expanded_alleles(
            &evidence,
            &owned_name,
            reference,
            &candidates,
            &mut scorer,
            config,
            library,
        )?;
        candidates.extend(more);
    }
    // In a repeat, evidence for one insertion scatters across the block, because any
    // copy can absorb the bases. So insertions join if the span between them repeats.
    let same_repeat = |tid: i32, a: i64, b: i64| {
        b - a <= config.max_repeat_span
            && name_of(tid)
                .and_then(|contig| {
                    reference
                        .fetch(contig, a.max(0) as u64, b.max(0) as u64)
                        .ok()
                })
                .is_some_and(|seq| {
                    best_period_identity(&seq, config.max_repeat_period)
                        >= config.min_repeat_identity
                })
    };
    // Fragments at a locus that span it and any repeat around it, by their outer lengths.
    let spans_at = |tid: i32, start: i64, end: i64| -> Vec<i64> {
        let Some(contig) = name_of(tid) else {
            return Vec::new();
        };
        let pad = 2 * config.max_repeat_period as i64 + config.span_reach;
        let lo = (start - pad).max(0);
        let Ok(seq) = reference.fetch(contig, lo as u64, (end + pad).max(0) as u64) else {
            return Vec::new();
        };
        let extent = |at: i64| repeat_extent(&seq, (at - lo) as usize, config.max_repeat_period);
        let (a, _) = extent(start);
        let (_, b) = extent(end);
        let (a, b) = (start.min(lo + a as i64), end.max(lo + b as i64));
        let anchor = config.span_anchor as i64;
        let from = evidence
            .spans
            .partition_point(|s| (s.tid, s.left) < (tid, a - pad));
        evidence.spans[from..]
            .iter()
            .take_while(|s| s.tid == tid && s.left < a)
            .filter(|s| s.left + anchor <= a && s.right - anchor >= b)
            .map(|s| s.right - s.left)
            .collect()
    };
    let mut read_test = |c: &Candidate, alternatives: &[&Candidate]| {
        let Some(contig) = name_of(c.tid) else {
            return Ok(None);
        };
        allele_balance(
            c,
            alternatives,
            contig,
            &evidence,
            reference,
            &mut scorer,
            config,
            library,
        )
    };
    // A hypothesis already unable to pass local ALT preference must not win a
    // genotype competition and absorb a supported neighbor before being filtered.
    for c in &mut candidates {
        if c.alt_support.is_some_and(|n| n < config.min_support) {
            c.filters.push("NoAltSupport");
        }
    }
    let mut candidates = if config.genotype {
        let rescued = RescuedIndex::new(&evidence);
        let mut genotyper = |alleles: &[&Candidate]| {
            let Some(contig) = alleles.first().and_then(|c| name_of(c.tid)) else {
                return Ok(None);
            };
            genotype_locus(
                alleles, contig, &evidence, &rescued, reference, config, library,
            )
        };
        merge_by_genotype(
            candidates,
            &same_repeat,
            &spans_at,
            &mut read_test,
            &mut genotyper,
            config,
            library,
        )?
    } else {
        merge_same_locus_scored(
            candidates,
            &same_repeat,
            &spans_at,
            &mut read_test,
            config,
            library,
        )?
    };
    for &i in &rest {
        if !used.contains(&i) {
            candidates.push(unresolved(&clusters[i]));
        }
    }

    for c in &mut candidates {
        apply_filters(c, config);
    }
    candidates.sort_by_key(|c| (c.tid, c.start, c.end, c.kind, c.inserted));

    let mut calls = Vec::new();
    let mut candidate_calls = Vec::with_capacity(candidates.len());
    for c in &candidates {
        if c.kind == Kind::Unresolved {
            candidate_calls.push(None);
            continue;
        }
        let contig = name_of(c.tid).unwrap_or_default().to_owned();
        candidate_calls.push(Some(calls.len()));
        calls.push(SvCall {
            contig,
            start: c.start.max(0) as u64,
            end: c.end.max(c.start).max(0) as u64,
            kind: c.kind,
            seq: c.seq.clone(),
            inserted: c.inserted,
            support: c.fragments.len() as u32,
            sources: c.sources.clone(),
            precise: c.precise,
            repeat_span_log_likelihood: c.repeat_span_log_likelihood,
            alt_fit: c.alt_fit(),
            genotype: c.genotype,
            duplicated: c.tandem().map(|(a, b)| (a.max(0) as u64, b.max(0) as u64)),
            depth_ratio: c.depth_ratio,
            filters: c.filters.clone(),
        });
    }
    Ok(CallSet {
        calls,
        candidates,
        candidate_calls,
        evidence,
    })
}

/// An insertion made of duplicated reference bases has known sequence.
fn resolve_duplicated_sequence(
    c: &mut Candidate,
    contigs: &Contigs,
    reference: &dyn RefSource,
    config: &Config,
) -> Result<()> {
    let (Some((from, to)), Some(gap)) = (c.duplicated, &c.gap_seq) else {
        return Ok(());
    };
    let Some(contig) = usize::try_from(c.tid).ok().and_then(|t| contigs.get(t)) else {
        return Ok(());
    };
    if to - from > config.max_allele_seq {
        return Ok(());
    }
    let mut seq = reference.fetch(&contig.0, from.max(0) as u64, to.max(0) as u64)?;
    seq.extend_from_slice(gap);
    if gap.is_empty() {
        // A copy placed after the interval and one placed before it spell one haplotype, so
        // it has one place: the leftmost, like any other insertion. Evidence from the two
        // ends then meets at one locus, instead of reporting the allele once from each.
        let shift = insertion_shift(&seq, from, &contig.0, reference)?;
        rotate_insertion(&mut seq, shift);
        c.start = from - shift;
        c.end = c.start;
        c.duplicated = Some((from - shift, to - shift));
    }
    c.seq = Some(seq);
    Ok(())
}

/// Note when a left-normalized insertion is a copy of the reference that follows it.
fn mark_tandem(c: &mut Candidate, contig: &str, reference: &dyn RefSource) -> Result<()> {
    let Some(seq) = &c.seq else {
        return Ok(());
    };
    if c.start != c.end || seq.is_empty() || c.start < 0 {
        return Ok(());
    }
    let to = c.start + seq.len() as i64;
    if reference.fetch(contig, c.start as u64, to as u64)? == *seq {
        c.duplicated = Some((c.start, to));
        c.gap_seq = Some(Vec::new());
    }
    Ok(())
}

fn apply_filters(c: &mut Candidate, config: &Config) {
    // Assembly can join two tails into a replacement smaller than the discovery
    // threshold. Apply the configured minimum to its net change, as for direct
    // CIGAR/split observations. Unknown insertion length remains unknown.
    let size = match c.kind {
        Kind::Del => Some(c.end - c.start - c.seq.as_ref().map_or(0, |s| s.len() as i64)),
        Kind::Ins => c
            .inserted
            .map(i64::from)
            .or_else(|| c.seq.as_ref().map(|s| s.len() as i64 - (c.end - c.start))),
        Kind::Unresolved => None,
    };
    if size.is_some_and(|size| size < i64::from(config.min_sv_len)) {
        c.filters.push("SmallEvent");
    }
    let support = c.fragments.len() as u32;
    let min = if c.precise {
        config.min_support
    } else {
        config.min_pe_only_support
    };
    if support < min {
        c.filters.push("LowSupport");
    }
    // Pair spans nominate an interval, but do not establish a sample junction.
    // Keep these candidates for assembly and inspection rather than treating an
    // unvalidated fragment-length cluster as a passing variant.
    if !c.precise && c.kind != Kind::Unresolved {
        c.filters.push("UnresolvedJunction");
    }
    // A duplication this long is not an insertion of known bases, and without its
    // sequence it cannot be tested. Reads usually reach it by mapping to a distant copy.
    if c.duplicated
        .is_some_and(|(a, b)| b - a > config.max_allele_seq)
    {
        c.filters.push("TooLong");
    }
    if c.alt_support.is_some_and(|n| n < config.min_support) && !c.filters.contains(&"NoAltSupport")
    {
        c.filters.push("NoAltSupport");
    }
    // Reads over a junction can be chimeras or come from a similar copy elsewhere, so a
    // tandem duplication needs a second, independent kind of evidence: fragments facing away
    // from each other across it, or more reads inside it than beside it.
    if c.outward.is_some_and(|n| n < config.dup_min_outward)
        && c.depth_ratio.is_none_or(|r| r < config.dup_min_depth_ratio)
    {
        c.filters.push("NoOutwardPairs");
    }
    // Mismapped reads can make both a junction and outward-facing pairs, as an insertion's do
    // when they map to a similar copy nearby. They cannot add reads across the whole interval.
    if c.kind == Kind::Ins
        && c.depth_ratio
            .is_some_and(|r| r < config.dup_flat_depth_ratio)
    {
        c.filters.push("FlatDepth");
    }
    // High P(any ALT) does not imply high P(this precise allele). Competing
    // repeat sizes can leave one winner with very little posterior support.
    if config.require_allele_confidence && c.filters.is_empty() && has_allele(c)
        && c.genotype.as_ref().is_some_and(|g| g.allele_gq < config.genotype_min_gq)
    {
        c.filters.push("LowAlleleGQ");
    }
}

/// True if a fragment with these outward-facing reads could lie across this junction.
fn outward_supports(
    p: &OutwardPair,
    from: i64,
    to: i64,
    config: &Config,
    library: &Library,
) -> bool {
    p.left + config.pair_overrun >= from
        && p.right_end <= to + config.pair_overrun
        && ((to - from - p.size(library.median)).abs() as f64) <= config.pe_z * library.sigma
}

/// A large claimed loss should lower depth or stretch fragments. Apply this only
/// where full interior bins exist and the claimed loss removes at least half of
/// the replacement interval, so a heterozygote is expected to lower depth by >=25%.
fn weigh_deletion_evidence(
    c: &mut Candidate,
    pairs: &[Pair],
    depth: &Depth,
    config: &Config,
    library: &Library,
) {
    if c.kind != Kind::Del || !c.precise {
        return;
    }
    let loss = -net_change(c);
    let span = c.end - c.start;
    if loss < 2 * Depth::BIN || loss * 2 < span {
        return;
    }
    let Some(inside) = depth.rate(c.tid, c.start, c.end) else {
        return;
    };
    let Some(left) = depth.rate(c.tid, c.start - span, c.start) else {
        return;
    };
    let Some(right) = depth.rate(c.tid, c.end, c.end + span) else {
        return;
    };
    if left <= 0.0 || right <= 0.0 {
        return;
    }
    let ratio = inside / (0.5 * (left + right));
    c.depth_ratio = Some(ratio);
    if ratio < 0.8 {
        return;
    }
    let reach = (library.median + config.pe_z * library.sigma) as i64;
    let first =
        pairs.partition_point(|p| (p.tid, p.left) < (c.tid, c.start - config.pair_overrun - reach));
    let support: BTreeSet<_> = pairs[first..]
        .iter()
        .take_while(|p| p.tid == c.tid && p.left <= c.start + config.pair_overrun)
        .filter(|p| {
            p.right + config.pair_overrun >= c.end
                && ((p.span as f64 - library.median) - loss as f64).abs()
                    <= config.pe_z * library.sigma
        })
        .map(|p| p.frag)
        .collect();
    if support.len() < 2 {
        c.filters.push("NoDeletionSupport");
    }
}

/// Count what lines of evidence besides the junction's own reads a tandem duplication has. An
/// interval shorter than a long fragment gives no outward-facing pairs to expect.
fn weigh_tandem_evidence(
    c: &mut Candidate,
    pairs: &[OutwardPair],
    depth: &Depth,
    config: &Config,
    library: &Library,
) {
    let Some((from, to)) = c.tandem() else {
        return;
    };
    let reach = library.median + config.pe_z * library.sigma;
    if ((to - from) as f64) < reach {
        return;
    }
    let first = pairs.partition_point(|p| (p.tid, p.left) < (c.tid, from - config.pair_overrun));
    let mut n = 0;
    for p in &pairs[first..] {
        if p.tid != c.tid || (p.left as f64) > from as f64 + reach {
            break;
        }
        if outward_supports(p, from, to, config, library) {
            c.add(p.frag, Source::Pair);
            n += 1;
        }
    }
    c.outward = Some(n);
    c.depth_ratio = depth_ratio(depth, c.tid, from, to);
}

/// Reads inside an interval relative to those beside it. `None` where they cannot be compared:
/// an interval or flank without whole bins of depth, or a side with no reads, as at a contig
/// end or next to a gap in the assembly, where a low count does not mean low depth.
fn depth_ratio(depth: &Depth, tid: i32, from: i64, to: i64) -> Option<f64> {
    const MIN_BINS: i64 = 4;
    let flank = to - from;
    if flank < MIN_BINS * Depth::BIN {
        return None;
    }
    let inside = depth.rate(tid, from, to)?;
    let left = depth.rate(tid, from - flank, from)?;
    let right = depth.rate(tid, to, to + flank)?;
    (left > 0.0 && right > 0.0).then(|| inside / (0.5 * (left + right)))
}

/// The net size change of a junction: positive for a gain.
fn net(j: &Junction) -> i64 {
    i64::from(j.inserted) - (j.end - j.start)
}

/// Group precise junctions around a representative, without chaining: each joins
/// a cluster only if it is close to that cluster's first member.
fn cluster_junctions(junctions: &[Junction], config: &Config) -> Vec<Candidate> {
    let radius = config.cluster_radius as i64;
    let mut sorted: Vec<&Junction> = junctions.iter().collect();
    sorted.sort_by_key(|j| (j.tid, j.start, j.end, j.inserted, j.frag));

    let mut clusters: Vec<Vec<&Junction>> = Vec::new();
    // Clusters still within reach of the sweep.
    let mut open: Vec<usize> = Vec::new();
    for j in sorted {
        open.retain(|&i| {
            let seed = clusters[i][0];
            seed.tid == j.tid && j.start - seed.start <= radius
        });
        let found = open.iter().copied().find(|&i| {
            let seed = clusters[i][0];
            let size_gap = (net(seed) - net(j)).abs();
            (seed.end - j.end).abs() <= radius && size_gap <= radius.max(net(seed).abs() / 10)
        });
        match found {
            Some(i) => clusters[i].push(j),
            None => {
                clusters.push(vec![j]);
                open.push(clusters.len() - 1);
            }
        }
    }
    clusters.iter().map(|c| candidate_of(c)).collect()
}

fn candidate_of(group: &[&Junction]) -> Candidate {
    // Modal placement. The sort before clustering makes ties deterministic.
    let mut votes: BTreeMap<(i64, i64, u32), u32> = BTreeMap::new();
    for j in group {
        *votes.entry((j.start, j.end, j.inserted)).or_default() += 1;
    }
    let (&(start, end, inserted), _) = votes
        .iter()
        .max_by_key(|(k, v)| (**v, std::cmp::Reverse(**k)))
        .expect("a cluster is not empty");
    let modal = |j: &&&Junction| j.start == start && j.end == end && j.inserted == inserted;
    let modal_seq = group.iter().find(modal).and_then(|j| j.seq.clone());

    let change = i64::from(inserted) - (end - start);
    let kind = if change < 0 { Kind::Del } else { Kind::Ins };
    let mut c = Candidate::new(kind, group[0].tid, start, end.max(start));
    c.precise = true;
    if change >= 0 {
        c.inserted = Some(change as u32);
        // Overlapping flanks mean the reference between them is present twice. That
        // is an insertion of those bases, and any gap bases, at the left flank's end.
        if end < start {
            c.duplicated = Some((end, start));
            c.gap_seq = if inserted == 0 {
                Some(Vec::new())
            } else {
                modal_seq
            };
        } else {
            c.seq = modal_seq;
        }
    }
    for j in group {
        c.add(j.frag, j.source);
    }
    c
}

/// True if a long-fragment pair is consistent with deleting `[start, end)`.
fn pair_supports(p: &Pair, start: i64, end: i64, library: &Library, config: &Config) -> bool {
    let expected = p.span as f64 - library.median;
    let size = (end - start) as f64;
    let slack = config.pe_z * library.sigma;
    p.left <= start + config.pair_overrun
        && p.right + config.pair_overrun >= end
        && (size - expected).abs() <= slack
}

/// Attach pairs to compatible precise deletions, then cluster the rest into imprecise
/// deletions. Pairs never move a precise breakpoint.
fn attach_or_cluster_pairs(
    candidates: &mut Vec<Candidate>,
    pairs: &[Pair],
    config: &Config,
    library: &Library,
) {
    let mut free: Vec<&Pair> = Vec::new();
    for p in pairs {
        let hit = candidates.iter_mut().find(|c| {
            c.kind == Kind::Del
                && c.tid == p.tid
                && pair_supports(p, c.start, c.end, library, config)
        });
        match hit {
            Some(c) => c.add(p.frag, Source::Pair),
            None => free.push(p),
        }
    }

    free.sort_by_key(|p| (p.tid, p.left, p.right, p.frag));
    let tolerance = library.median + config.pe_z * library.sigma;
    let size_slack = config.pe_z * library.sigma;
    let mut groups: Vec<Vec<&Pair>> = Vec::new();
    for p in free {
        let size = p.span as f64 - library.median;
        let found = groups.iter_mut().rev().find(|g| {
            let seed = g[0];
            seed.tid == p.tid
                && ((p.left - seed.left) as f64) <= tolerance
                && ((seed.span as f64 - library.median) - size).abs() <= size_slack
        });
        match found {
            Some(g) => g.push(p),
            None => groups.push(vec![p]),
        }
    }
    for g in groups {
        let left = g.iter().map(|p| p.left).max().expect("not empty");
        let right = g.iter().map(|p| p.right).min().expect("not empty");
        let mut sizes: Vec<i64> = g.iter().map(|p| p.span).collect();
        sizes.sort_unstable();
        let size = (sizes[sizes.len() / 2] as f64 - library.median).max(0.0) as i64;
        // The deletion lies between the anchors; center it there.
        let room = (right - left - size).max(0);
        let start = left + room / 2;
        let end = start + size;
        // A cluster covering most of a precise deletion is the same event, whose pairs
        // were pushed outside the attachment limits by size noise.
        let same = candidates.iter_mut().find(|c| {
            c.kind == Kind::Del && c.precise && c.tid == g[0].tid && {
                let overlap = c.end.min(end) - c.start.max(start);
                overlap * 2 > (c.end - c.start).max(end - start)
            }
        });
        if let Some(c) = same {
            for p in &g {
                c.add(p.frag, Source::Pair);
            }
            continue;
        }
        let mut c = Candidate::new(Kind::Del, g[0].tid, start, end);
        for p in &g {
            c.add(p.frag, Source::Pair);
        }
        candidates.push(c);
    }
}

type ReadBalanceTest<'a> =
    dyn FnMut(&Candidate, &[&Candidate]) -> Result<Option<AlleleBalance>> + 'a;

/// Join same-type candidates at one locus into the best-supported of them, keeping
/// every supporting fragment. Each group is anchored on its first member, so a run of
/// candidates cannot chain across a region.
fn merge_same_locus_scored(
    candidates: Vec<Candidate>,
    same_repeat: &dyn Fn(i32, i64, i64) -> bool,
    spans_at: &dyn Fn(i32, i64, i64) -> Vec<i64>,
    read_test: &mut ReadBalanceTest<'_>,
    config: &Config,
    library: &Library,
) -> Result<Vec<Candidate>> {
    // Failed confidence checks must not seed merge groups, lend fragments to
    // a passing call, or displace an established allele. Keep them separately
    // as diagnostic hypotheses for downstream filtering and inspection.
    let (mut candidates, mut prefiltered): (Vec<_>, Vec<_>) =
        candidates.into_iter().partition(|c| c.filters.is_empty());
    let window = (config.locus_window * library.median) as i64;
    candidates.sort_by_key(|c| (c.tid, c.kind, c.start, c.end));
    let mut groups: Vec<Vec<Candidate>> = Vec::new();
    for c in candidates {
        let same = groups.last().is_some_and(|g| {
            let seed = &g[0];
            seed.tid == c.tid
                && seed.kind == c.kind
                && if c.kind == Kind::Ins {
                    c.start - seed.start <= window || same_repeat(seed.tid, seed.start, c.start)
                } else {
                    let overlap = seed.end.min(c.end) - seed.start.max(c.start);
                    c.start - seed.start <= window
                        && overlap * 2 > (seed.end - seed.start).max(c.end - c.start)
                }
        });
        if same {
            groups.last_mut().expect("checked above").push(c);
        } else {
            groups.push(vec![c]);
        }
    }
    let balances = if config.unexplained_score > 0 {
        // Index both breakpoints so a long allele ending near this locus is
        // available without scanning genome-wide hypotheses for every call.
        let mut hypothesis_anchors: Vec<_> = groups
            .iter()
            .flatten()
            .enumerate()
            .flat_map(|(id, other)| [other.start, other.end].map(|at| (other.tid, at, id, other)))
            .collect();
        hypothesis_anchors.sort_unstable_by_key(|&(tid, at, id, _)| (tid, at, id));
        let flank = i64::from(library.read_len) * 2;
        groups
            .iter()
            .map(|g| {
                let c = &g[best_at_locus(g, config)];
                if c.filters.is_empty()
                    && c.precise
                    && c.alt_support.is_some_and(|n| n >= config.min_support)
                    && c.fragments.len() >= config.min_support as usize
                    && net_change(c) != i64::MIN
                    && net_change(c).abs() >= i64::from(config.min_sv_len)
                {
                    let mut nearby = Vec::new();
                    for at in [c.start, c.end] {
                        let first = hypothesis_anchors
                            .partition_point(|&(tid, pos, _, _)| (tid, pos) < (c.tid, at - flank));
                        let last = hypothesis_anchors
                            .partition_point(|&(tid, pos, _, _)| (tid, pos) <= (c.tid, at + flank));
                        nearby.extend(
                            hypothesis_anchors[first..last]
                                .iter()
                                .map(|&(_, _, id, other)| (id, other)),
                        );
                    }
                    nearby.sort_unstable_by_key(|&(id, _)| id);
                    nearby.dedup_by_key(|&mut (id, _)| id);
                    let hypotheses: Vec<_> = nearby.into_iter().map(|(_, other)| other).collect();
                    read_test(c, &hypotheses)
                } else {
                    Ok(None)
                }
            })
            .collect::<Result<Vec<_>>>()?
    } else {
        vec![None; groups.len()]
    };
    let mut merged: Vec<_> = groups
        .into_iter()
        .zip(balances)
        .map(|(mut g, balance)| {
            let best = best_at_locus(&g, config);
            // Whether assembly and read alignments themselves disagree about the size.
            let chosen = net_change(&g[best]);
            let competing = g
                .iter()
                .map(net_change)
                .any(|n| n != i64::MIN && (n - chosen).abs() > config.cluster_radius as i64);
            let mut keep = g.swap_remove(best);
            if competing {
                reject_contradicted_length(&mut keep, spans_at, config, library);
            }
            // A fragment-span veto may already have made an insertion unresolved.
            // Do not turn that deliberately retained positional observation into an
            // invented, independently validated complete allele.
            if (keep.kind == Kind::Del || keep.seq.is_some())
                && let Some(balance) = balance
            {
                apply_read_balance(&mut keep, &balance, config);
            }
            for other in g {
                keep.fragments.extend(other.fragments);
                for (source, n) in other.sources {
                    *keep.sources.entry(source).or_default() += n;
                }
            }
            keep
        })
        .collect();
    merged.append(&mut prefiltered);
    Ok(merged)
}

type Genotyper<'a> = dyn FnMut(&[&Candidate]) -> Result<Option<LocusGenotype>> + 'a;

/// Whether a candidate proposes a complete allele the diploid model can test.
fn has_allele(c: &Candidate) -> bool {
    c.precise && (c.kind == Kind::Del || c.seq.is_some())
}

/// Decide each locus with the diploid model, across types: a deletion and an insertion at one
/// place are competing explanations of the same reads. A locus keeps the alternate alleles of
/// its likeliest pair of haplotypes. The rest give up their fragments to what was kept.
///
/// Candidates with no allele to test take the usual merge, then yield to a called allele at
/// their locus. Alone they stand, as nothing can be said about a sequence that is unknown.
#[allow(clippy::too_many_arguments)]
fn merge_by_genotype(
    candidates: Vec<Candidate>,
    same_repeat: &dyn Fn(i32, i64, i64) -> bool,
    spans_at: &dyn Fn(i32, i64, i64) -> Vec<i64>,
    read_test: &mut ReadBalanceTest<'_>,
    genotyper: &mut Genotyper<'_>,
    config: &Config,
    library: &Library,
) -> Result<Vec<Candidate>> {
    let (candidates, mut prefiltered): (Vec<_>, Vec<_>) =
        candidates.into_iter().partition(|c| c.filters.is_empty());
    let (mut testable, others): (Vec<_>, Vec<_>) = candidates.into_iter().partition(has_allele);
    let others =
        merge_same_locus_scored(others, same_repeat, spans_at, read_test, config, library)?;

    let window = (config.locus_window * library.median) as i64;
    testable.sort_by_key(|c| (c.tid, c.start, c.end, c.kind));
    let mut groups: Vec<Vec<Candidate>> = Vec::new();
    for c in testable {
        let same = groups.last().is_some_and(|g| {
            let seed = &g[0];
            seed.tid == c.tid
                && (c.start - seed.start <= window || same_repeat(seed.tid, seed.start, c.start))
        });
        if same {
            groups.last_mut().expect("checked above").push(c);
        } else {
            groups.push(vec![c]);
        }
    }

    let mut merged: Vec<Candidate> = Vec::new();
    // The called alleles' positions, for the candidates with nothing to test.
    let mut called: Vec<usize> = Vec::new();
    for mut group in groups {
        rank_at_locus(&mut group, config);
        let view: Vec<&Candidate> = group.iter().collect();
        let verdict = genotyper(&view)?;
        // A balance test sees the other proposals at this locus.
        let balances: Vec<Option<AlleleBalance>> = match &verdict {
            Some(v) if config.genotype_read_balance => {
                let mut out = vec![None; group.len()];
                for i in [v.pair.0, v.pair.1].into_iter().flatten() {
                    let c = &group[i];
                    if c.alt_support.is_some_and(|n| n >= config.min_support)
                        && c.fragments.len() >= config.min_support as usize
                        && net_change(c).abs() >= i64::from(config.min_sv_len)
                    {
                        out[i] = read_test(c, &view)?;
                    }
                }
                out
            }
            _ => vec![None; group.len()],
        };
        let start = merged.len();
        let competing = group.len() > 1;
        // Winners first, then the losers' fragments go to them.
        let winners: Vec<usize> = match &verdict {
            Some(v) => {
                let mut w: Vec<usize> = [v.pair.0, v.pair.1].into_iter().flatten().collect();
                w.dedup();
                w
            }
            None => Vec::new(),
        };
        let keep: Vec<usize> = if winners.is_empty() {
            vec![0]
        } else {
            winners.clone()
        };
        let mut losers = Vec::new();
        for (i, mut c) in group.into_iter().enumerate() {
            if !keep.contains(&i) {
                losers.push(c);
                continue;
            }
            if let Some(v) = &verdict {
                let copies = [v.pair.0, v.pair.1]
                    .iter()
                    .filter(|&&x| x == Some(i))
                    .count() as u8;
                c.genotype = Some(CallGenotype {
                    copies,
                    compound: v.pair.0.is_some() && v.pair.0 != v.pair.1,
                    qual: v.qual,
                    gq: v.gq,
                    allele_gq: v.allele_gq[i],
                });
                if winners.is_empty() {
                    c.filters.push("GenotypeRef");
                } else if v.qual < config.genotype_min_gq {
                    c.filters.push("LowGQ");
                }
                if config.genotype_span_veto && competing {
                    reject_contradicted_length(&mut c, spans_at, config, library);
                }
                if (c.kind == Kind::Del || c.seq.is_some())
                    && let Some(balance) = &balances[i]
                {
                    apply_read_balance(&mut c, balance, config);
                }
            }
            merged.push(c);
        }
        for other in losers {
            let target = (start..merged.len())
                .find(|&m| merged[m].kind == other.kind)
                .unwrap_or(start);
            let keep = &mut merged[target];
            keep.fragments.extend(other.fragments);
            for (source, n) in other.sources {
                *keep.sources.entry(source).or_default() += n;
            }
        }
        if !winners.is_empty() {
            called.extend(start..merged.len());
        }
    }

    for other in others {
        let absorbed = called.iter().copied().find(|&m| {
            let w = &merged[m];
            if w.tid != other.tid || !w.filters.is_empty() {
                return false;
            }
            if other.kind == Kind::Del {
                let overlap = w.end.min(other.end) - w.start.max(other.start);
                return w.kind == Kind::Del
                    && overlap * 2 > (w.end - w.start).max(other.end - other.start);
            }
            let (a, b) = (w.start.min(other.start), w.start.max(other.start));
            // A tandem duplication's evidence gathers at both ends of the copied interval.
            let at_far_end = w
                .tandem()
                .is_some_and(|(_, to)| (to - other.start).abs() <= window);
            b - a <= window || at_far_end || same_repeat(w.tid, a, b)
        });
        match absorbed {
            Some(m) => {
                let keep = &mut merged[m];
                keep.fragments.extend(other.fragments);
                for (source, n) in other.sources {
                    *keep.sources.entry(source).or_default() += n;
                }
            }
            None => merged.push(other),
        }
    }
    merged.append(&mut prefiltered);
    Ok(merged)
}

/// Order a locus's candidates from most to least preferred by [`best_at_locus`], so the
/// allele limit and the model's ties keep the old preference.
fn rank_at_locus(group: &mut Vec<Candidate>, config: &Config) {
    let mut rest = std::mem::take(group);
    while !rest.is_empty() {
        let best = best_at_locus(&rest, config);
        group.push(rest.remove(best));
    }
}

/// Keep the original merge interface for policy fixtures, without reference scoring.
#[cfg(test)]
fn merge_same_locus(
    candidates: Vec<Candidate>,
    same_repeat: &dyn Fn(i32, i64, i64) -> bool,
    spans_at: &dyn Fn(i32, i64, i64) -> Vec<i64>,
    config: &Config,
    library: &Library,
) -> Vec<Candidate> {
    merge_same_locus_scored(
        candidates,
        same_repeat,
        spans_at,
        &mut |_, _| Ok(None),
        config,
        library,
    )
    .expect("the fixture's read test cannot fail")
}

fn best_at_locus(g: &[Candidate], config: &Config) -> usize {
    let top = g.iter().filter_map(|c| c.alt_support).max().unwrap_or(0);
    (0..g.len())
        .max_by_key(|&i| {
            // The allele that reads actually prefer, when one can be tested.
            let c = &g[i];
            let tested = c.alt_support.unwrap_or(0);
            // Reads crossing one junction fit any copy count of a repeat, so similar
            // support does not choose among them. Fragments crossing every base do speak to
            // the size, so they come first. Without them, assembly errs by collapsing
            // copies, so the allele that keeps the most sequence is the likeliest.
            let close = f64::from(tested) >= config.allele_support_fraction * f64::from(top);
            (
                c.filters.is_empty(),
                tested >= config.min_support,
                c.lead,
                close,
                if close { c.bridging } else { 0 },
                if close { net_change(c) } else { i64::MIN },
                tested,
                std::cmp::Reverse(c.alt_mismatches),
                c.precise,
                c.assembled,
                c.fragments.len(),
                std::cmp::Reverse(i),
            )
        })
        .expect("a group is not empty")
}

/// Negative evidence is conditional on the known local haplotype hypotheses.
/// Unknown insertion alleles receive no additional requirement on mate tags or
/// library pairing. Another supported ALT can explain otherwise unmatched reads.
fn apply_read_balance(c: &mut Candidate, balance: &AlleleBalance, config: &Config) {
    if balance.alt.len() < config.min_support as usize {
        c.filters.push("NoAltPreference");
    } else if balance.contradicts(config) {
        if c.kind == Kind::Del {
            c.filters.push("UnexplainedReads");
        } else if c.kind == Kind::Ins {
            c.seq = None;
            c.inserted = None;
        }
    }
}

/// An insertion whose size the spanning fragments contradict reports an unknown length.
/// Spans are a noisy witness inside a repeat, so this is for a locus that also proposed
/// other sizes: two independent signs that its size is unsettled.
fn reject_contradicted_length(
    c: &mut Candidate,
    spans_at: &dyn Fn(i32, i64, i64) -> Vec<i64>,
    config: &Config,
    library: &Library,
) {
    if config.span_reject <= 0.0 || c.kind != Kind::Ins || !c.precise {
        return;
    }
    // A size below the reporting minimum stays known, so that it stays filtered.
    let n = net_change(c);
    if n < i64::from(config.min_sv_len) {
        return;
    }
    // Fragments crossing either end of a long tandem copy have ordinary lengths whether or
    // not it is there, so their lengths say nothing about its size.
    if c.tandem().is_some() && n > config.span_reach {
        return;
    }
    let spans = spans_at(c.tid, c.start, c.end);
    if spans.len() < config.span_min_fragments {
        return;
    }
    let ll = log_likelihood(&spans, n, library, config.span_anchor);
    // The inserted bases come from reads, so the question is which gain, not whether one.
    // A loss fitting better means that fragments are misplaced, not that the size is wrong.
    let (_, top) = best_change(
        &spans,
        library,
        config.span_anchor,
        i64::from(config.min_sv_len),
        config.span_reach,
    );
    if top - ll >= config.span_reject {
        c.seq = None;
        c.inserted = None;
    }
}

/// The size change a candidate proposes, positive for a gain, when its sequence is known.
fn net_change(c: &Candidate) -> i64 {
    match (c.kind, &c.seq) {
        (Kind::Ins, None) => i64::MIN,
        (_, Some(s)) => s.len() as i64 - (c.end - c.start),
        (_, None) => -(c.end - c.start),
    }
}

/// A one-sided pile is kept for inspection, but it is not a call.
fn unresolved(cluster: &ClipCluster<'_>) -> Candidate {
    let mut c = Candidate::new(Kind::Unresolved, cluster.tid, cluster.pos, cluster.pos);
    for clip in &cluster.clips {
        c.add(clip.frag, Source::Clip);
    }
    c
}

/// Lazily cache the repeated clip-payload score while resolving opposing clusters.
/// The cache is only allocated when the opt-in check is enabled.
fn repeated_payload_supported(
    cache: &mut [Option<f64>],
    clusters: &[ClipCluster<'_>],
    index: usize,
) -> bool {
    *cache[index].get_or_insert_with(|| clusters[index].repeated_payload_share(21)) >= 0.10
}

/// Clips from opposite sides meeting at one place, with bases that are not on the
/// local reference, establish an insertion's anchors and non-reference payload. Its
/// sequence and length are known only if the two sides overlap.
fn two_sided_insertions(
    clusters: &[ClipCluster<'_>],
    consensus: &[Vec<u8>],
    rest: &[usize],
    config: &Config,
    library: &Library,
    candidates: &mut Vec<Candidate>,
) -> BTreeSet<usize> {
    let window = (config.insertion_pair_reads * f64::from(library.read_len)) as i64;
    let mut payload_share_cache = config
        .validate_unknown_insertions
        .then(|| vec![None; clusters.len()]);
    let mut used = BTreeSet::new();
    for &l in rest {
        let left = &clusters[l];
        if left.side != Side::Left {
            continue;
        }
        // The closest unused opposing cluster.
        let found = rest
            .iter()
            .copied()
            .filter(|i| !used.contains(i))
            .filter(|&r| {
                let right = &clusters[r];
                right.side == Side::Right
                    && right.tid == left.tid
                    && (right.pos - left.pos).abs() <= window
            })
            .filter(|&r| {
                let right = &clusters[r];
                if let Some(seq) = assemble_insertion(
                    &consensus[l],
                    &consensus[r],
                    config.insertion_min_overlap as usize,
                ) {
                    return seq.len() as i64 - (right.pos - left.pos)
                        >= i64::from(config.min_sv_len);
                }
                let left_support: BTreeSet<_> = left.clips.iter().map(|c| c.frag).collect();
                let right_support: BTreeSet<_> = right.clips.iter().map(|c| c.frag).collect();
                left_support.len() >= config.min_support as usize
                    && right_support.len() >= config.min_support as usize
                    && payload_share_cache.as_mut().is_none_or(|cache| {
                        repeated_payload_supported(cache, clusters, l)
                            && repeated_payload_supported(cache, clusters, r)
                    })
            })
            .min_by_key(|&r| ((clusters[r].pos - left.pos).abs(), r));
        let Some(r) = found else {
            continue;
        };
        let right = &clusters[r];
        let seq = assemble_insertion(
            &consensus[l],
            &consensus[r],
            config.insertion_min_overlap as usize,
        );
        // With no complete allele to validate, each flank must independently have
        // enough fragments. Two isolated clips on opposite sides are not two-sided
        // support for an insertion, even though their union has two fragments.
        if seq.is_none() {
            let left_support: BTreeSet<_> = left.clips.iter().map(|c| c.frag).collect();
            let right_support: BTreeSet<_> = right.clips.iter().map(|c| c.frag).collect();
            if left_support.len() < config.min_support as usize
                || right_support.len() < config.min_support as usize
            {
                continue;
            }
            if let Some(cache) = payload_share_cache.as_mut()
                && (!repeated_payload_supported(cache, clusters, l)
                    || !repeated_payload_supported(cache, clusters, r))
            {
                continue;
            }
        }
        // A resolved payload replaces the interval between the two anchors. When
        // they overlap, that reference interval is duplicated before the payload.
        // Ignoring either span biases the reported insertion length.
        let at = left.pos.min(right.pos);
        let mut c = Candidate::new(Kind::Ins, left.tid, at, at);
        c.precise = true;
        if let Some(seq) = seq {
            let change = seq.len() as i64 - (right.pos - left.pos);
            if change < i64::from(config.min_sv_len) {
                continue;
            }
            c.inserted = Some(change as u32);
            if left.pos > right.pos {
                c.duplicated = Some((right.pos, left.pos));
                c.gap_seq = Some(seq);
            } else {
                c.start = left.pos;
                c.end = right.pos;
                c.seq = Some(seq);
            }
        }
        used.insert(l);
        used.insert(r);
        for clip in left.clips.iter().chain(&right.clips) {
            c.add(clip.frag, Source::Clip);
        }
        candidates.push(c);
    }
    used
}

/// Furthest a breakpoint moves through a repeat when normalized.
const MAX_SHIFT: i64 = 5_000;

/// How far left an insertion at `at` can move and still spell the same haplotype. Stopping
/// inside a tandem copy would leave a place no read supports, so the bound is measured from
/// beyond one whole copy.
fn insertion_shift(seq: &[u8], at: i64, contig: &str, reference: &dyn RefSource) -> Result<i64> {
    if seq.is_empty() {
        return Ok(0);
    }
    let from = (at - MAX_SHIFT - seq.len() as i64).max(0);
    let bases = reference.fetch(contig, from as u64, at.max(0) as u64)?;
    let shift = bases
        .iter()
        .rev()
        .zip(seq.iter().rev().cycle())
        .take_while(|(a, b)| a == b)
        .count();
    Ok(shift as i64)
}

/// Give an insertion moved left by `shift` the bases it has at its new place.
fn rotate_insertion(seq: &mut [u8], shift: i64) {
    if !seq.is_empty() {
        seq.rotate_right(shift as usize % seq.len());
    }
}

/// Move a junction as far left as its bases allow, so that equivalent placements in
/// a repeat become identical and cluster together.
fn left_normalize(j: &mut Junction, contig: &str, reference: &dyn RefSource) -> Result<()> {
    if j.inserted > 0 && j.seq.is_none() {
        return Ok(());
    }
    if let Some(seq) = &mut j.seq {
        // An insertion: rotate its bases along with the breakpoint.
        if j.start != j.end || seq.is_empty() {
            return Ok(());
        }
        let shift = insertion_shift(seq, j.start, contig, reference)?;
        rotate_insertion(seq, shift);
        j.start -= shift;
        j.end -= shift;
        return Ok(());
    }
    let from = (j.start.min(j.end) - MAX_SHIFT).max(0);
    let bases = reference.fetch(contig, from as u64, j.start.max(j.end) as u64)?;
    let at = |p: i64| {
        usize::try_from(p - from)
            .ok()
            .and_then(|i| bases.get(i))
            .copied()
    };
    let mut shift = 0;
    while shift < MAX_SHIFT {
        match (at(j.start - shift - 1), at(j.end - shift - 1)) {
            (Some(a), Some(b)) if a == b && a != b'N' => shift += 1,
            _ => break,
        }
    }
    j.start -= shift;
    j.end -= shift;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::MemoryRef;
    use std::collections::HashMap;

    fn reference(seq: &[u8]) -> MemoryRef {
        MemoryRef(HashMap::from([("c".to_owned(), seq.to_vec())]))
    }

    fn junction(start: i64, end: i64) -> Junction {
        Junction {
            tid: 0,
            start,
            end,
            inserted: 0,
            seq: None,
            source: Source::Split,
            frag: 0,
        }
    }

    #[test]
    fn left_normalize_unifies_deletions_in_a_repeat() {
        // Deleting any two copies of AT from the run gives the same haplotype.
        let r = reference(b"GGGCATATATATATCCC");
        let mut a = junction(6, 10);
        let mut b = junction(8, 12);
        left_normalize(&mut a, "c", &r).unwrap();
        left_normalize(&mut b, "c", &r).unwrap();
        assert_eq!((a.start, a.end), (b.start, b.end));
        assert_eq!(a.start, 4);
    }

    #[test]
    fn left_normalize_rotates_an_insertion() {
        let r = reference(b"GGGCATATCCC");
        let mut j = junction(8, 8);
        j.inserted = 2;
        j.seq = Some(b"AT".to_vec());
        left_normalize(&mut j, "c", &r).unwrap();
        assert_eq!((j.start, j.end), (4, 4));
        assert_eq!(j.seq.as_deref(), Some(&b"AT"[..]));
    }

    #[test]
    fn left_normalize_stops_at_a_mismatch_and_leaves_unknown_sequence() {
        let r = reference(b"AAAACGTTTT");
        let mut j = junction(4, 6);
        left_normalize(&mut j, "c", &r).unwrap();
        assert_eq!((j.start, j.end), (4, 6));
        let mut unknown = junction(4, 6);
        unknown.inserted = 3;
        left_normalize(&mut unknown, "c", &r).unwrap();
        assert_eq!((unknown.start, unknown.end), (4, 6));
    }

    #[test]
    fn fragments_are_counted_once_per_candidate() {
        let mut a = junction(100, 200);
        a.frag = 1;
        let mut b = junction(100, 200);
        b.frag = 1;
        b.source = Source::Indel;
        let mut c = junction(100, 200);
        c.frag = 2;
        let out = cluster_junctions(&[a, b, c], &Config::default());
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].fragments.len(), 2);
        assert_eq!(out[0].kind, Kind::Del);
    }

    #[test]
    fn distinct_nearby_alleles_are_not_merged_and_do_not_chain() {
        let mut v = Vec::new();
        for i in 0..20 {
            let mut j = junction(1000 + i * 8, 2000 + i * 8);
            j.frag = i as u32;
            v.push(j);
        }
        assert!(cluster_junctions(&v, &Config::default()).len() > 5);
        // Same breakpoint start, very different ends.
        let out = cluster_junctions(
            &[junction(100, 200), junction(100, 900)],
            &Config::default(),
        );
        assert_eq!(out.len(), 2);
    }

    fn random_bases(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 60) as usize & 3]
            })
            .collect()
    }

    fn outward_pair(left: i64, right: i64, frag: u32) -> OutwardPair {
        OutwardPair {
            tid: 0,
            left,
            left_end: left + 150,
            right,
            right_end: right + 150,
            frag,
        }
    }

    /// Pairs from a fragment of 350 across the junction of `[from, to)`.
    fn pairs_across(from: i64, to: i64, n: u32) -> Vec<OutwardPair> {
        (0..n)
            .map(|i| {
                // The fragment leaves `i` bases of its length to the right of the junction.
                let part = 160 + i64::from(i) % 30;
                outward_pair(from + part - 150, to - (350 - part), i + 100)
            })
            .collect()
    }

    fn tandem_candidate(from: i64, to: i64) -> Candidate {
        let mut c = Candidate::new(Kind::Ins, 0, from, from);
        c.precise = true;
        c.duplicated = Some((from, to));
        c.gap_seq = Some(Vec::new());
        c.seq = Some(Vec::new());
        c.inserted = Some((to - from) as u32);
        c
    }

    #[test]
    fn outward_pairs_support_only_a_junction_they_agree_with() {
        let pairs = pairs_across(10_000, 30_000, 5);
        let (config, library) = (Config::default(), lib());
        let mut right = tandem_candidate(10_000, 30_000);
        weigh_tandem_evidence(&mut right, &pairs, &Depth::default(), &config, &library);
        assert_eq!(right.outward, Some(5));
        assert_eq!(right.sources.get(&Source::Pair), Some(&5));
        // A similar interval further along, or one much larger, has none of them.
        for (from, to) in [(10_500, 30_500), (10_000, 31_000)] {
            let mut wrong = tandem_candidate(from, to);
            weigh_tandem_evidence(&mut wrong, &pairs, &Depth::default(), &config, &library);
            assert_eq!(wrong.outward, Some(0));
        }
        // Too short to expect outward-facing pairs: nothing is asked of it.
        let mut short = tandem_candidate(10_000, 10_300);
        weigh_tandem_evidence(&mut short, &pairs, &Depth::default(), &config, &library);
        assert_eq!(short.outward, None);
    }

    #[test]
    fn a_long_tandem_call_needs_a_second_line_of_evidence() {
        let config = Config::default();
        let filtered = |outward: Option<u32>, depth: Option<f64>| {
            let mut c = tandem_candidate(10_000, 30_000);
            c.add(1, Source::Split);
            c.add(2, Source::Split);
            c.outward = outward;
            c.depth_ratio = depth;
            apply_filters(&mut c, &config);
            c.filters.contains(&"NoOutwardPairs")
        };
        assert!(filtered(Some(0), None), "a junction alone");
        assert!(filtered(Some(1), Some(1.0)), "one pair, flat depth");
        assert!(!filtered(Some(2), None), "pairs");
        assert!(!filtered(Some(0), Some(1.5)), "depth");
        assert!(!filtered(None, None), "nothing is expected of a short copy");

        let flat = |depth: Option<f64>| {
            let mut c = tandem_candidate(10_000, 30_000);
            c.add(1, Source::Split);
            c.add(2, Source::Split);
            c.outward = Some(9);
            c.depth_ratio = depth;
            apply_filters(&mut c, &config);
            c.filters.contains(&"FlatDepth")
        };
        assert!(flat(Some(1.0)), "pairs do not outweigh flat depth");
        assert!(!flat(Some(1.5)));
        assert!(!flat(None), "depth that cannot be compared says nothing");
    }

    #[test]
    fn a_lone_chimeric_pair_is_not_a_second_line_of_evidence() {
        let (config, library) = (Config::default(), lib());
        let mut c = tandem_candidate(10_000, 30_000);
        c.add(1, Source::Split);
        c.add(2, Source::Split);
        weigh_tandem_evidence(
            &mut c,
            &pairs_across(10_000, 30_000, 1),
            &Depth::default(),
            &config,
            &library,
        );
        assert_eq!(c.outward, Some(1));
        apply_filters(&mut c, &config);
        assert!(c.filters.contains(&"NoOutwardPairs"));
    }

    #[test]
    fn depth_ratio_needs_reads_on_both_sides() {
        let b = Depth::BIN;
        let rate = |left: u32, inside: u32, right: u32| {
            let mut d = Evidence::default().depth;
            let mut add = |range: std::ops::Range<i64>, n: u32| {
                for bin in range {
                    for _ in 0..n {
                        d.add_for_test(0, bin * b);
                    }
                }
            };
            add(0..20, left);
            add(20..40, inside);
            add(40..60, right);
            depth_ratio(&d, 0, 20 * b, 40 * b)
        };
        assert_eq!(rate(10, 15, 10), Some(1.5));
        assert_eq!(rate(10, 10, 10), Some(1.0));
        // As where the sample runs out of reads past the interval: nothing to compare with.
        assert_eq!(rate(10, 15, 0), None);
        // Too short to measure.
        let d = Depth::default();
        assert_eq!(depth_ratio(&d, 0, 0, 3 * b), None);
    }

    #[test]
    fn a_tandem_copy_of_any_length_has_one_place_at_the_start_of_the_interval() {
        // Longer than any bound on moving through a repeat.
        let seq = random_bases(60_000, 3);
        let r = reference(&seq);
        let contigs = vec![("c".to_owned(), 60_000)];
        let mut j = junction(40_000, 20_000);
        j.source = Source::Split;
        let mut c = cluster_junctions(&[j], &Config::default()).remove(0);
        resolve_duplicated_sequence(&mut c, &contigs, &r, &Config::default()).unwrap();
        assert_eq!((c.start, c.end), (20_000, 20_000));
        assert_eq!(c.tandem(), Some((20_000, 40_000)));
        assert_eq!(c.seq.as_deref(), Some(&seq[20_000..40_000]));

        // Spelled by an assembly as an insertion after the interval, it moves to the same place.
        let mut a = Junction {
            tid: 0,
            start: 40_000,
            end: 40_000,
            inserted: 20_000,
            seq: Some(seq[20_000..40_000].to_vec()),
            source: Source::Assembly,
            frag: 0,
        };
        left_normalize(&mut a, "c", &r).unwrap();
        assert_eq!((a.start, a.end), (20_000, 20_000));
        assert_eq!(a.seq.as_deref(), Some(&seq[20_000..40_000]));
        let mut assembled = Candidate::new(Kind::Ins, 0, a.start, a.end);
        assembled.seq = a.seq;
        mark_tandem(&mut assembled, "c", &r).unwrap();
        assert_eq!(assembled.tandem(), c.tandem());
    }

    #[test]
    fn a_duplication_too_long_to_resolve_stays_untestable() {
        let seq = random_bases(5_000, 7);
        let config = Config {
            max_allele_seq: 1_000,
            ..Config::default()
        };
        let mut j = junction(4_000, 1_000);
        j.source = Source::Split;
        let mut c = cluster_junctions(&[j], &config).remove(0);
        resolve_duplicated_sequence(
            &mut c,
            &vec![("c".to_owned(), 5_000)],
            &reference(&seq),
            &config,
        )
        .unwrap();
        assert_eq!(c.tandem(), None);
        assert_eq!(c.seq, None);
        assert_eq!((c.start, c.end), (4_000, 4_000));
        apply_filters(&mut c, &config);
        assert!(c.filters.contains(&"TooLong"));
    }

    #[test]
    fn an_insertion_unlike_what_follows_it_is_not_a_tandem_copy() {
        let seq = random_bases(5_000, 4);
        let r = reference(&seq);
        let mut c = Candidate::new(Kind::Ins, 0, 1_000, 1_000);
        c.seq = Some(random_bases(300, 5));
        mark_tandem(&mut c, "c", &r).unwrap();
        assert_eq!(c.tandem(), None);
    }

    #[test]
    fn duplicated_bases_with_more_between_the_copies_stay_after_the_interval() {
        let mut c = Candidate::new(Kind::Ins, 0, 1_020, 1_020);
        c.duplicated = Some((1_000, 1_020));
        c.gap_seq = Some(b"ACGT".to_vec());
        c.seq = Some(Vec::new());
        assert_eq!(c.tandem(), None);
        c.seq = None;
        let seq = random_bases(2_000, 6);
        resolve_duplicated_sequence(
            &mut c,
            &vec![("c".to_owned(), 2_000)],
            &reference(&seq),
            &Config::default(),
        )
        .unwrap();
        assert_eq!(c.start, 1_020);
        assert_eq!(c.seq.as_ref().unwrap().len(), 24);
    }

    #[test]
    fn overlapping_flanks_become_an_insertion_of_the_duplicated_bases() {
        let mut j = junction(500, 300);
        j.source = Source::Split;
        let mut c = cluster_junctions(&[j], &Config::default()).remove(0);
        assert_eq!(c.kind, Kind::Ins);
        assert_eq!(c.inserted, Some(200));
        let seq: Vec<u8> = b"ACGT".iter().copied().cycle().take(1000).collect();
        let r = reference(&seq);
        let contigs = vec![("c".to_owned(), 1000)];
        resolve_duplicated_sequence(&mut c, &contigs, &r, &Config::default()).unwrap();
        assert_eq!(c.seq.as_deref(), Some(&seq[300..500]));
    }

    fn lib() -> Library {
        Library {
            median: 350.0,
            sigma: 50.0,
            read_len: 150,
        }
    }

    fn paired_clips(left: i64, right: i64, payload_len: usize) -> Candidate {
        let mut state = 17_u64;
        let payload: Vec<u8> = (0..payload_len)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 60) as usize & 3]
            })
            .collect();
        let clips = [
            crate::evidence::Clip {
                tid: 0,
                pos: left,
                side: Side::Left,
                seq: payload[..payload_len - 20].to_vec(),
                frag: 1,
            },
            crate::evidence::Clip {
                tid: 0,
                pos: right,
                side: Side::Right,
                seq: payload[20..].to_vec(),
                frag: 2,
            },
        ];
        let clusters = cluster_clips(&clips, 0);
        let consensus = clusters
            .iter()
            .map(ClipCluster::consensus)
            .collect::<Vec<_>>();
        let mut out = Vec::new();
        two_sided_insertions(
            &clusters,
            &consensus,
            &[0, 1],
            &Config::default(),
            &lib(),
            &mut out,
        );
        out.remove(0)
    }

    #[test]
    fn unknown_insertions_need_independent_support_on_each_clip_flank() {
        use crate::evidence::Clip;
        let clips = [
            Clip {
                tid: 0,
                pos: 1000,
                side: Side::Left,
                seq: vec![b'A'; 60],
                frag: 1,
            },
            Clip {
                tid: 0,
                pos: 1000,
                side: Side::Right,
                seq: vec![b'T'; 60],
                frag: 2,
            },
            Clip {
                tid: 0,
                pos: 1000,
                side: Side::Left,
                seq: vec![b'A'; 60],
                frag: 3,
            },
            Clip {
                tid: 0,
                pos: 1000,
                side: Side::Right,
                seq: vec![b'T'; 60],
                frag: 4,
            },
        ];
        let call = |clips: &[Clip]| {
            let clusters = cluster_clips(clips, 0);
            let consensus = clusters
                .iter()
                .map(ClipCluster::consensus)
                .collect::<Vec<_>>();
            let mut out = Vec::new();
            two_sided_insertions(
                &clusters,
                &consensus,
                &[0, 1],
                &Config::default(),
                &lib(),
                &mut out,
            );
            out
        };
        assert!(call(&clips[..2]).is_empty());
        let out = call(&clips);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].inserted, None);
        assert_eq!(out[0].fragments.len(), 4);
        let duplicates = [
            clips[0].clone(),
            clips[0].clone(),
            clips[1].clone(),
            clips[1].clone(),
        ];
        assert!(call(&duplicates).is_empty());
    }

    #[test]
    fn optional_unknown_insertion_payload_check_rejects_unrelated_piles() {
        use crate::evidence::Clip;
        let clips = [
            Clip {
                tid: 0,
                pos: 1000,
                side: Side::Left,
                seq: b"ACGTACGTACGTACGTACGTACGTACGT".to_vec(),
                frag: 1,
            },
            Clip {
                tid: 0,
                pos: 1000,
                side: Side::Left,
                seq: b"ACGTACGTACGTACGTACGTACGTACGT".to_vec(),
                frag: 2,
            },
            Clip {
                tid: 0,
                pos: 1000,
                side: Side::Right,
                seq: b"TTTTCCCCAAAAGGGGTTTTCCCCAAAA".to_vec(),
                frag: 3,
            },
            Clip {
                tid: 0,
                pos: 1000,
                side: Side::Right,
                seq: b"GGGGAAAACCCCTTTTGGGGAAAACCCC".to_vec(),
                frag: 4,
            },
        ];
        let clusters = cluster_clips(&clips, 0);
        let consensus = clusters
            .iter()
            .map(ClipCluster::consensus)
            .collect::<Vec<_>>();
        let mut config = Config::default();
        config.validate_unknown_insertions = true;
        let mut out = Vec::new();
        two_sided_insertions(&clusters, &consensus, &[0, 1], &config, &lib(), &mut out);
        assert!(out.is_empty());

        // Repeated sequence on both flanks supports an unknown insertion even
        // when the opposing clips do not overlap enough to assemble its full size.
        let good = [
            clips[0].clone(),
            clips[1].clone(),
            Clip {
                tid: 0,
                pos: 1000,
                side: Side::Right,
                seq: b"TGCATGCATGCATGCATGCATGCATGCA".to_vec(),
                frag: 3,
            },
            Clip {
                tid: 0,
                pos: 1000,
                side: Side::Right,
                seq: b"TGCATGCATGCATGCATGCATGCATGCA".to_vec(),
                frag: 4,
            },
        ];
        let clusters = cluster_clips(&good, 0);
        let consensus = clusters
            .iter()
            .map(ClipCluster::consensus)
            .collect::<Vec<_>>();
        two_sided_insertions(&clusters, &consensus, &[0, 1], &config, &lib(), &mut out);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].inserted, None);
    }

    #[test]
    fn incoherent_nearest_flank_does_not_hide_coherent_unknown_insertion() {
        use crate::evidence::Clip;
        let left_payload = b"ACGTACGTACGTACGTACGTACGTACGT";
        let far_payload = b"TGCATGCATGCATGCATGCATGCATGCA";
        let clips = [
            Clip {
                tid: 0,
                pos: 1000,
                side: Side::Left,
                seq: left_payload.to_vec(),
                frag: 1,
            },
            Clip {
                tid: 0,
                pos: 1000,
                side: Side::Left,
                seq: left_payload.to_vec(),
                frag: 2,
            },
            Clip {
                tid: 0,
                pos: 1010,
                side: Side::Right,
                seq: b"TTTTCCCCAAAAGGGGTTTTCCCCAAAA".to_vec(),
                frag: 3,
            },
            Clip {
                tid: 0,
                pos: 1010,
                side: Side::Right,
                seq: b"GGGGAAAACCCCTTTTGGGGAAAACCCC".to_vec(),
                frag: 4,
            },
            Clip {
                tid: 0,
                pos: 1040,
                side: Side::Right,
                seq: far_payload.to_vec(),
                frag: 5,
            },
            Clip {
                tid: 0,
                pos: 1040,
                side: Side::Right,
                seq: far_payload.to_vec(),
                frag: 6,
            },
        ];
        let clusters = cluster_clips(&clips, 0);
        let consensus = clusters
            .iter()
            .map(ClipCluster::consensus)
            .collect::<Vec<_>>();
        let mut config = Config::default();
        config.validate_unknown_insertions = true;
        let mut out = Vec::new();
        two_sided_insertions(&clusters, &consensus, &[0, 1, 2], &config, &lib(), &mut out);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].start, 1000);
        assert_eq!(out[0].fragments, BTreeSet::from([1, 2, 5, 6]));
    }

    #[test]
    fn weak_nearest_clip_does_not_hide_a_supported_opposing_cluster() {
        use crate::evidence::Clip;
        let clips = [
            Clip {
                tid: 0,
                pos: 1000,
                side: Side::Left,
                seq: vec![b'A'; 60],
                frag: 1,
            },
            Clip {
                tid: 0,
                pos: 1000,
                side: Side::Left,
                seq: vec![b'A'; 60],
                frag: 2,
            },
            Clip {
                tid: 0,
                pos: 1010,
                side: Side::Right,
                seq: vec![b'T'; 60],
                frag: 3,
            },
            Clip {
                tid: 0,
                pos: 1040,
                side: Side::Right,
                seq: vec![b'T'; 60],
                frag: 4,
            },
            Clip {
                tid: 0,
                pos: 1040,
                side: Side::Right,
                seq: vec![b'T'; 60],
                frag: 5,
            },
        ];
        let clusters = cluster_clips(&clips, 0);
        let consensus = clusters
            .iter()
            .map(ClipCluster::consensus)
            .collect::<Vec<_>>();
        let mut out = Vec::new();
        two_sided_insertions(
            &clusters,
            &consensus,
            &[0, 1, 2],
            &Config::default(),
            &lib(),
            &mut out,
        );
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].fragments, BTreeSet::from([1, 2, 4, 5]));
    }

    #[test]
    fn opposing_clips_account_for_reference_removed_between_anchors() {
        let c = paired_clips(1000, 1020, 100);
        assert_eq!((c.start, c.end, c.inserted), (1000, 1020, Some(80)));
        assert_eq!(c.seq.as_ref().unwrap().len(), 100);
        assert_eq!(c.fragments.len(), 2);
    }

    #[test]
    fn opposing_clips_account_for_duplicated_reference_between_anchors() {
        let mut c = paired_clips(1020, 1000, 100);
        assert_eq!((c.start, c.end, c.inserted), (1000, 1000, Some(120)));
        assert_eq!(c.duplicated, Some((1000, 1020)));
        let gap = c.gap_seq.clone().unwrap();
        let seq: Vec<u8> = b"ACGT".iter().copied().cycle().take(2000).collect();
        resolve_duplicated_sequence(
            &mut c,
            &vec![("c".to_owned(), 2000)],
            &reference(&seq),
            &Config::default(),
        )
        .unwrap();
        let expected: Vec<_> = seq[1000..1020].iter().chain(&gap).copied().collect();
        assert_eq!(c.seq.as_ref().unwrap(), &expected);
    }

    #[test]
    fn insertions_at_one_locus_merge_and_keep_all_fragments() {
        let mk = |start, frags: &[u32]| {
            let mut c = Candidate::new(Kind::Ins, 0, start, start);
            c.precise = true;
            for f in frags {
                c.add(*f, Source::Clip);
            }
            c
        };
        let out = merge_same_locus(
            vec![mk(1000, &[1, 2]), mk(1100, &[2, 3, 4]), mk(5000, &[9, 10])],
            &|_, _, _| false,
            &|_, _, _| Vec::new(),
            &Config::default(),
            &lib(),
        );
        assert_eq!(out.len(), 2);
        assert_eq!(out[0].start, 1100, "best supported placement");
        assert_eq!(out[0].fragments.len(), 4, "fragment 2 is counted once");
        assert_eq!(out[1].start, 5000);
    }

    #[test]
    fn insertion_size_is_dropped_only_when_spanning_fragments_contradict_it() {
        let library = Library {
            median: 350.0,
            sigma: 50.0,
            read_len: 150,
        };
        let config = Config {
            span_reject: 10.8,
            ..Config::default()
        };
        // Half the fragments show the reference, half a 60 bp gain.
        let mut mixture: Vec<i64> = (0..20).map(|i| 300 + 5 * i).collect();
        mixture.extend((0..20).map(|i| 240 + 5 * i));
        let call = |size: usize, spans: Vec<i64>| {
            let mut c = Candidate::new(Kind::Ins, 0, 1000, 1000);
            c.precise = true;
            c.seq = Some(vec![b'A'; size]);
            c.inserted = Some(size as u32);
            reject_contradicted_length(&mut c, &|_, _, _| spans.clone(), &config, &library);
            c.inserted
        };
        assert_eq!(call(60, mixture.clone()), Some(60), "consistent size kept");
        assert_eq!(
            call(240, mixture.clone()),
            None,
            "contradicted size dropped"
        );
        assert_eq!(
            call(240, mixture[..3].to_vec()),
            Some(240),
            "too few fragments to contradict anything"
        );
        assert_eq!(call(30, mixture), Some(30), "stays known below the minimum");
        // Far longer spans fit a loss best, which says fragments are misplaced. No gain
        // fits them better than another, so a size supported by reads is kept.
        let long: Vec<i64> = (0..30).map(|i| 500 + 5 * i).collect();
        assert_eq!(
            call(120, long),
            Some(120),
            "a better loss is no contradiction"
        );
    }

    #[test]
    fn a_contradicted_size_is_dropped_only_where_sizes_compete() {
        let library = lib();
        let config = Config {
            span_reject: 10.8,
            ..Config::default()
        };
        let mk = |size: usize, f: u32| {
            let mut c = Candidate::new(Kind::Ins, 0, 1000, 1000);
            c.precise = true;
            c.seq = Some(vec![b'A'; size]);
            c.inserted = Some(size as u32);
            c.alt_support = Some(10);
            c.add(f, Source::Assembly);
            c
        };
        let mut spans: Vec<i64> = (0..30).map(|i| 300 + 4 * i).collect();
        spans.extend((0..30).map(|i| 240 + 4 * i));
        let merged = |group: Vec<Candidate>| {
            merge_same_locus(
                group,
                &|_, _, _| false,
                &|_, _, _| spans.clone(),
                &config,
                &library,
            )
        };
        let alone = merged(vec![mk(240, 1)]);
        assert_eq!(
            alone[0].inserted,
            Some(240),
            "no disagreement to corroborate"
        );
        let competing = merged(vec![mk(240, 1), mk(120, 2)]);
        assert_eq!(competing.len(), 1);
        assert_eq!(
            competing[0].inserted, None,
            "two signs the size is unsettled"
        );
    }

    #[test]
    fn deletions_merge_only_if_they_mostly_overlap() {
        let mk = |start, end, f| {
            let mut c = Candidate::new(Kind::Del, 0, start, end);
            c.precise = true;
            c.add(f, Source::Split);
            c
        };
        let merged = merge_same_locus(
            vec![mk(1000, 2000, 1), mk(1010, 2010, 2)],
            &|_, _, _| false,
            &|_, _, _| Vec::new(),
            &Config::default(),
            &lib(),
        );
        assert_eq!(merged.len(), 1);
        let distinct = merge_same_locus(
            vec![mk(1000, 1100, 1), mk(1050, 3000, 2)],
            &|_, _, _| false,
            &|_, _, _| Vec::new(),
            &Config::default(),
            &lib(),
        );
        assert_eq!(distinct.len(), 2);
    }

    /// A precise allele with one fragment of its own.
    fn proposal(kind: Kind, start: i64, end: i64, seq: Option<usize>, frag: u32) -> Candidate {
        let mut c = Candidate::new(kind, 0, start, end);
        c.precise = true;
        c.seq = seq.map(|n| vec![b'A'; n]);
        c.inserted = seq.map(|n| n as u32);
        c.alt_support = Some(5);
        c.add(frag, Source::Assembly);
        c
    }

    fn verdict(pair: (Option<usize>, Option<usize>), qual: f64, n: usize) -> LocusGenotype {
        LocusGenotype {
            pair,
            qual,
            gq: 30.0,
            allele_gq: vec![30.0; n],
        }
    }

    /// Run the merge with a fixed verdict, recording which alleles were offered.
    fn by_genotype(
        candidates: Vec<Candidate>,
        verdict: LocusGenotype,
    ) -> (Vec<Candidate>, Vec<usize>) {
        let mut offered = Vec::new();
        let merged = merge_by_genotype(
            candidates,
            &|_, _, _| false,
            &|_, _, _| Vec::new(),
            &mut |_, _| Ok(None),
            &mut |alleles| {
                offered.push(alleles.len());
                Ok(Some(verdict.clone()))
            },
            &Config::default(),
            &lib(),
        )
        .unwrap();
        (merged, offered)
    }

    #[test]
    fn one_locus_spans_types_and_keeps_only_the_likeliest_pair() {
        let (merged, offered) = by_genotype(
            vec![
                proposal(Kind::Del, 1000, 1100, None, 1),
                proposal(Kind::Ins, 1010, 1010, Some(100), 2),
                proposal(Kind::Ins, 1020, 1020, Some(60), 3),
            ],
            verdict((None, Some(0)), 100.0, 3),
        );
        assert_eq!(offered, vec![3], "a deletion and insertions compete");
        assert_eq!(merged.len(), 1);
        let genotype = merged[0].genotype.unwrap();
        assert_eq!((genotype.copies, genotype.compound), (1, false));
        assert_eq!(
            merged[0].fragments.len(),
            3,
            "the rest give up their fragments"
        );
        assert!(merged[0].filters.is_empty());
    }

    #[test]
    fn two_different_alleles_can_both_be_kept() {
        let (merged, _) = by_genotype(
            vec![
                proposal(Kind::Ins, 1000, 1000, Some(100), 1),
                proposal(Kind::Ins, 1000, 1000, Some(60), 2),
            ],
            verdict((Some(0), Some(1)), 100.0, 2),
        );
        assert_eq!(merged.len(), 2);
        assert!(merged.iter().all(|c| c.genotype.unwrap().compound));
    }

    #[test]
    fn a_reference_verdict_or_low_confidence_filters_the_call() {
        let one = || vec![proposal(Kind::Del, 1000, 1100, None, 1)];
        let (reference, _) = by_genotype(one(), verdict((None, None), 0.0, 1));
        assert_eq!(reference[0].filters, ["GenotypeRef"]);
        let (low, _) = by_genotype(one(), verdict((None, Some(0)), 19.0, 1));
        assert_eq!(low[0].filters, ["LowGQ"]);
        let (enough, _) = by_genotype(one(), verdict((None, Some(0)), 20.0, 1));
        assert!(enough[0].filters.is_empty());
    }

    #[test]
    fn distant_alleles_are_separate_loci() {
        let (merged, offered) = by_genotype(
            vec![
                proposal(Kind::Del, 1000, 1100, None, 1),
                proposal(Kind::Del, 9000, 9100, None, 2),
            ],
            verdict((None, Some(0)), 100.0, 1),
        );
        assert_eq!(offered, vec![1, 1]);
        assert_eq!(merged.len(), 2);
    }

    #[test]
    fn an_insertion_of_unknown_sequence_yields_only_to_a_called_allele() {
        let unknown = || {
            let mut c = Candidate::new(Kind::Ins, 0, 1005, 1005);
            c.precise = true;
            c.add(7, Source::Clip);
            c.add(8, Source::Clip);
            c
        };
        let del = || proposal(Kind::Del, 1000, 1100, None, 1);
        let (called, _) = by_genotype(vec![del(), unknown()], verdict((None, Some(0)), 100.0, 1));
        assert_eq!(called.len(), 1);
        assert_eq!(called[0].fragments.len(), 3);
        let (rejected, _) = by_genotype(vec![del(), unknown()], verdict((None, None), 0.0, 1));
        assert_eq!(rejected.len(), 2, "it stands when nothing was called");
        let (alone, offered) = by_genotype(vec![unknown()], verdict((None, None), 0.0, 0));
        assert!(offered.is_empty(), "there is nothing to test");
        assert_eq!(alone.len(), 1);
    }

    #[test]
    fn fragments_crossing_an_allele_outrank_the_longest_allele() {
        let ins = |len: usize, bridging: u32| {
            let mut c = Candidate::new(Kind::Ins, 0, 1000, 1000);
            c.precise = true;
            c.assembled = true;
            c.seq = Some(vec![b'A'; len]);
            c.inserted = Some(len as u32);
            c.alt_support = Some(10);
            c.bridging = bridging;
            c
        };
        let chosen = |candidates| {
            let merged = merge_same_locus(
                candidates,
                &|_, _, _| false,
                &|_, _, _| Vec::new(),
                &Config::default(),
                &lib(),
            );
            assert_eq!(merged.len(), 1);
            merged[0].inserted
        };
        // Without that evidence the longest stands, as assembly errs by collapsing copies.
        assert_eq!(chosen(vec![ins(446, 0), ins(1090, 0)]), Some(1090));
        assert_eq!(chosen(vec![ins(446, 12), ins(1090, 2)]), Some(446));
        assert_eq!(chosen(vec![ins(446, 12), ins(1090, 0)]), Some(446));
    }

    #[test]
    fn configured_minimum_enables_twenty_base_indels_without_split_tags() {
        let mut state = 47_u64;
        let seq: Vec<u8> = (0..4000)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 60) as usize & 3]
            })
            .collect();
        let reference = reference(&seq);
        let contigs = vec![("c".to_owned(), seq.len() as u64)];
        for (kind, cigar, payload) in [
            (
                Kind::Del,
                vec![(b'M', 50), (b'D', 20), (b'M', 100)],
                [seq[950..1000].to_vec(), seq[1020..1120].to_vec()].concat(),
            ),
            (
                Kind::Ins,
                vec![(b'M', 50), (b'I', 20), (b'M', 80)],
                [
                    seq[950..1000].to_vec(),
                    seq[3000..3020].to_vec(),
                    seq[1000..1080].to_vec(),
                ]
                .concat(),
            ),
            (
                Kind::Del,
                vec![(b'M', 50), (b'S', 100)],
                [seq[950..1000].to_vec(), seq[1020..1120].to_vec()].concat(),
            ),
        ] {
            let reads: Vec<_> = [1, 2]
                .map(|frag| crate::Alignment {
                    name: format!("fragment{frag}").into_bytes(),
                    tid: 0,
                    pos: 950,
                    mapq: 60,
                    cigar: cigar.clone(),
                    seq: payload.clone(),
                    ..crate::Alignment::default()
                })
                .to_vec();
            let original = Config {
                assemble: false,
                ..Config::default()
            };
            assert!(
                crate::call_records(&reads, &contigs, &reference, &original, &lib())
                    .unwrap()
                    .calls
                    .is_empty()
            );
            let small = Config {
                min_sv_len: 20,
                ..original
            };
            let calls = crate::call_records(&reads, &contigs, &reference, &small, &lib()).unwrap();
            if cigar.iter().any(|(op, _)| *op == b'S') {
                assert!(
                    calls
                        .calls
                        .iter()
                        .any(|c| c.is_pass() && c.sources.contains_key(&Source::Realigned)),
                    "soft clips establish a junction without any SA tag"
                );
            }
            assert!(calls.calls.iter().any(|c| c.kind == kind
                && c.is_pass()
                && if kind == Kind::Del {
                    c.end - c.start == 20
                } else {
                    c.inserted == Some(20)
                }));
        }
    }

    #[test]
    fn minimum_event_size_uses_net_change_and_preserves_unknown_lengths() {
        let config = Config {
            min_sv_len: 100,
            ..Config::default()
        };
        let check = |kind, start, end, inserted, seq, small| {
            let mut c = Candidate::new(kind, 0, start, end);
            c.precise = true;
            c.fragments.extend([1, 2]);
            c.inserted = inserted;
            c.seq = seq;
            apply_filters(&mut c, &config);
            assert_eq!(c.filters.contains(&"SmallEvent"), small);
        };
        check(Kind::Del, 1000, 1100, None, None, false);
        check(Kind::Del, 1000, 1100, None, Some(vec![b'A'; 1]), true);
        check(Kind::Ins, 1000, 1000, Some(99), None, true);
        check(Kind::Ins, 1000, 1000, Some(100), None, false);
        check(Kind::Ins, 1000, 1020, None, Some(vec![b'A'; 119]), true);
        check(Kind::Ins, 1000, 1020, None, Some(vec![b'A'; 120]), false);
        check(Kind::Ins, 1000, 1000, None, None, false);
    }

    #[test]
    fn advisory_fit_requires_method_and_a_still_complete_allele() {
        let mut c = Candidate::new(Kind::Ins, 0, 10, 10);
        c.seq = Some(b"ACGT".to_vec());
        c.alt_support = Some(3);
        c.alt_mismatches = 2;
        assert_eq!(c.alt_fit(), None); // Unspecified scoring method is not interpretable.
        c.alt_fit_method = Some(AltFitMethod::Anchored);
        assert_eq!(
            c.alt_fit(),
            Some(AltFit {
                fragments: 3,
                penalty: 2,
                method: AltFitMethod::Anchored
            })
        );
        c.seq = None; // Simulates a downstream insertion-length veto.
        assert_eq!(c.alt_fit(), None);
        c.kind = Kind::Del; // A pure deletion's absent replacement sequence is valid.
        assert_eq!(c.alt_fit().unwrap().fragments, 3);
    }

    #[test]
    fn low_support_is_filtered_with_a_stricter_floor_for_pairs_alone() {
        let library = Library {
            median: 350.0,
            sigma: 50.0,
            read_len: 150,
        };
        let config = Config::default();
        let pair = |f, left| Pair {
            tid: 0,
            left,
            right: left + 1000,
            span: 1600,
            frag: f,
        };
        let mut only_two = Vec::new();
        attach_or_cluster_pairs(
            &mut only_two,
            &[pair(1, 100), pair(2, 110)],
            &config,
            &library,
        );
        assert_eq!(only_two.len(), 1);
        assert!(!only_two[0].precise);
        apply_filters(&mut only_two[0], &config);
        assert_eq!(
            only_two[0].filters,
            vec!["LowSupport", "UnresolvedJunction"]
        );

        let mut three = Vec::new();
        attach_or_cluster_pairs(
            &mut three,
            &[pair(1, 100), pair(2, 110), pair(3, 120)],
            &config,
            &library,
        );
        let mut resolved = three[0].clone();
        apply_filters(&mut three[0], &config);
        assert_eq!(three[0].filters, vec!["UnresolvedJunction"]);
        // A soft-clip realignment can supply the junction; a split-read tag is not needed.
        resolved.precise = true;
        resolved.sources.insert(Source::Realigned, 2);
        resolved.alt_support = Some(2);
        apply_filters(&mut resolved, &config);
        assert!(resolved.filters.is_empty());
    }
    #[test]
    fn confident_nonreference_locus_does_not_validate_an_uncertain_allele() {
        let mut c = Candidate::new(Kind::Del, 0, 1000, 1200);
        c.precise = true;
        c.fragments.extend([1, 2, 3]);
        c.alt_support = Some(3);
        c.genotype = Some(CallGenotype {
            copies: 1,
            compound: false,
            qual: 100.0,
            gq: 0.8,
            allele_gq: 0.8,
        });
        let config = Config {
            require_allele_confidence: true,
            ..Config::default()
        };
        apply_filters(&mut c, &config);
        assert_eq!(c.filters, ["LowAlleleGQ"]);
        c.filters.clear();
        c.genotype.as_mut().unwrap().allele_gq = 100.0;
        // Uncertain 0/1 versus 1/1 is harmless if the allele itself is certain.
        apply_filters(&mut c, &config);
        assert!(c.filters.is_empty());
        c.seq = None;
        c.kind = Kind::Ins;
        c.genotype.as_mut().unwrap().allele_gq = 0.8;
        apply_filters(&mut c, &config);
        assert!(!c.filters.contains(&"LowAlleleGQ"));
    }

    #[test]
    fn deletion_veto_requires_two_contradicting_witnesses() {
        let make_depth = |interior| {
            let mut d = Depth::default();
            for bin in 0..12 {
                let n = if (4..8).contains(&bin) { interior } else { 50 };
                for _ in 0..n {
                    d.add_for_test(0, bin * Depth::BIN);
                }
            }
            d
        };
        let candidate = || {
            let mut c = Candidate::new(Kind::Del, 0, 2048, 4096);
            c.precise = true;
            c
        };
        let flat = make_depth(50);
        let mut c = candidate();
        weigh_deletion_evidence(&mut c, &[], &flat, &Config::default(), &lib());
        assert_eq!(c.filters, ["NoDeletionSupport"]);
        let mut c = candidate();
        weigh_deletion_evidence(&mut c, &[], &make_depth(25), &Config::default(), &lib());
        assert!(c.filters.is_empty());
        apply_filters(&mut c, &Config::default());
        assert!(!c.filters.contains(&"FlatDepth"));
        let p = |frag| Pair {
            tid: 0,
            left: 2000,
            right: 4100,
            span: 2398,
            frag,
        };
        let mut c = candidate();
        weigh_deletion_evidence(&mut c, &[p(1), p(2)], &flat, &Config::default(), &lib());
        assert!(c.filters.is_empty());
        let mut c = candidate();
        weigh_deletion_evidence(&mut c, &[p(1), p(1)], &flat, &Config::default(), &lib());
        assert_eq!(c.filters, ["NoDeletionSupport"]);
        let mut c = candidate();
        weigh_deletion_evidence(&mut c, &[], &Depth::default(), &Config::default(), &lib());
        assert!(c.filters.is_empty());
        let mut c = Candidate::new(Kind::Ins, 0, 1000, 1000);
        weigh_deletion_evidence(&mut c, &[], &flat, &Config::default(), &lib());
        assert!(c.filters.is_empty());
    }

    #[test]
    fn read_balance_failures_propagate_without_silently_using_an_untested_allele() {
        let mut c = Candidate::new(Kind::Del, 0, 1000, 1060);
        c.precise = true;
        c.alt_support = Some(2);
        c.fragments.extend([1, 2]);
        let result = merge_same_locus_scored(
            vec![c],
            &|_, _, _| false,
            &|_, _, _| Vec::new(),
            &mut |_, _| Err(crate::error::Error::Invalid("failed reference read".into())),
            &Config::default(),
            &Library {
                median: 350.0,
                sigma: 50.0,
                read_len: 100,
            },
        );
        assert!(result.is_err());
    }

    #[test]
    fn independent_nearby_events_are_not_limited_by_a_two_call_window() {
        let calls = [1000, 1100, 1200].map(|start| {
            let mut c = Candidate::new(Kind::Del, 0, start, start + 60);
            c.precise = true;
            c.alt_support = Some(2);
            c.fragments.extend([1, 2]);
            c
        });
        let out = merge_same_locus_scored(
            calls.to_vec(),
            &|_, _, _| false,
            &|_, _, _| Vec::new(),
            &mut |_, _| {
                Ok(Some(AlleleBalance {
                    alt: BTreeSet::from([1, 2]),
                    examined: 2,
                    ..AlleleBalance::default()
                }))
            },
            &Config::default(),
            &Library {
                median: 350.0,
                sigma: 50.0,
                read_len: 100,
            },
        )
        .unwrap();
        assert_eq!(out.len(), 3);
        assert!(out.iter().all(|c| c.filters.is_empty()));
    }

    #[test]
    fn unexplained_reads_filter_deletions_but_only_withhold_insertion_size() {
        let config = Config::default();
        let balance = AlleleBalance {
            alt: BTreeSet::from([1, 2]),
            neither: BTreeSet::from([3, 4]),
            examined: 4,
            ..AlleleBalance::default()
        };
        let mut del = Candidate::new(Kind::Del, 0, 1000, 1060);
        apply_read_balance(&mut del, &balance, &config);
        assert_eq!(del.filters, ["UnexplainedReads"]);
        let mut ins = Candidate::new(Kind::Ins, 0, 1000, 1000);
        ins.seq = Some(vec![b'A'; 60]);
        ins.inserted = Some(60);
        apply_read_balance(&mut ins, &balance, &config);
        assert!(ins.filters.is_empty());
        assert_eq!(ins.seq, None);
        assert_eq!(ins.inserted, None);
    }
    #[test]
    fn a_filtered_discovery_hypothesis_cannot_replace_a_passing_allele() {
        let mut established = Candidate::new(Kind::Del, 0, 1000, 1090);
        established.precise = true;
        established.alt_support = Some(2);
        established.fragments.extend([1, 2]);
        let mut weak = Candidate::new(Kind::Del, 0, 1000, 1120);
        weak.precise = true;
        weak.alt_support = Some(10);
        weak.fragments.extend(1..=10);
        weak.repeat_span_log_likelihood = Some(4.0);
        weak.filters.push("LowRepeatSpanEvidence");
        let selected = merge_same_locus(
            vec![established, weak],
            &|_, _, _| false,
            &|_, _, _| vec![],
            &Config::default(),
            &Library {
                median: 350.0,
                sigma: 50.0,
                read_len: 150,
            },
        );
        assert_eq!(selected.len(), 2);
        let passing: Vec<_> = selected.iter().filter(|c| c.filters.is_empty()).collect();
        assert_eq!(passing.len(), 1);
        assert_eq!(passing[0].end, 1090);
        assert_eq!(
            passing[0].fragments.len(),
            2,
            "Weak hypotheses do not lend support"
        );
        assert!(
            selected
                .iter()
                .any(|c| c.repeat_span_log_likelihood == Some(4.0))
        );
    }

    #[test]
    fn filtered_hypotheses_do_not_change_the_merge_group_anchor() {
        let make = |start, end| {
            let mut c = Candidate::new(Kind::Del, 0, start, end);
            c.precise = true;
            c.alt_support = Some(2);
            c.fragments.extend([1, 2]);
            c
        };
        let passing = vec![make(1000, 1500), make(1200, 1600)];
        let mut with_weak = passing.clone();
        let mut weak = make(750, 1350);
        weak.filters.push("LowRepeatSpanEvidence");
        with_weak.push(weak);
        let run = |c| {
            merge_same_locus(
                c,
                &|_, _, _| false,
                &|_, _, _| vec![],
                &Config::default(),
                &Library {
                    median: 350.0,
                    sigma: 50.0,
                    read_len: 150,
                },
            )
        };
        let expected = run(passing);
        let actual: Vec<_> = run(with_weak)
            .into_iter()
            .filter(|c| c.filters.is_empty())
            .collect();
        assert_eq!(actual, expected);
    }

    #[test]
    fn unresolved_insertion_does_not_require_mate_tags_or_extra_allele_scoring() {
        let mut c = Candidate::new(Kind::Ins, 0, 1000, 1000);
        c.precise = true;
        c.fragments.extend([1, 2]);
        let out = merge_same_locus_scored(
            vec![c],
            &|_, _, _| false,
            &|_, _, _| Vec::new(),
            &mut |_, _| panic!("unknown sequence cannot be tested as a complete haplotype"),
            &Config::default(),
            &Library {
                median: 350.0,
                sigma: 50.0,
                read_len: 100,
            },
        )
        .unwrap();
        assert!(out[0].filters.is_empty());
        assert_eq!(out[0].seq, None);
    }
}
