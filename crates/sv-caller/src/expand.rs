//! Expanding alleles at tandem repeats found in the reference, and letting reads pick.
//!
//! A repeat's alternate alleles differ by whole copies. Each such allele has exactly one
//! junction that the reference lacks: a read on it follows one diagonal up to the
//! junction and another `k * period` away after it. So all of them, at every placement,
//! can be scored by asking each read for its best pair of diagonals, without building
//! any allele. That bounds the search by reads rather than by the number of alleles.
//! Only alleles that reads vote for are built, and those are scored with gapped
//! alignment against every confidently placed read near the junction.
//!
//! Gains are off by default. A deletion's allele comes exactly from the reference, but a
//! gain's bases are only inferred from reference copies, and a read crossing one end of
//! a larger gain fits a smaller one, so gains mostly proposed alleles that were too short.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::allele::{MISMATCH, ReadScorer};
use crate::assemble::reverse_complement;
use crate::calling::{AltFitMethod, Candidate, Kind};
use crate::config::{Config, Library};
use crate::error::Result;
use crate::evidence::{Evidence, FragId, Source};
use crate::reference::RefSource;
use crate::repeat::{TandemRepeat, find_tandem_repeats};
use crate::spans::log_likelihood;

/// A read in reference orientation, with the diagonals its alignment suggests.
struct PoolRead {
    seq: Vec<u8>,
    frag: FragId,
    start: i64,
    end: i64,
    diagonals: [i64; 2],
}

/// `[start, end)` deleted if `delta > 0`. Otherwise the `-delta` bases before `start`
/// are present twice. Either way the sample goes from `start - 1` to `start + delta`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct Allele {
    start: i64,
    delta: i64,
}

/// Confidently placed reads near a repeat. Reads placed only by `XA` or MAPQ 0 are left
/// out: they may come from elsewhere, and then they fit an allele here better than the
/// reference here without saying anything about this locus.
fn pool_reads(evidence: &Evidence, tid: i32, lo: i64, hi: i64, max_span: i64) -> Vec<PoolRead> {
    let mut pool = Vec::new();
    let first = evidence
        .reads
        .partition_point(|r| (r.tid, r.start) < (tid, lo - max_span));
    for r in evidence.reads[first..]
        .iter()
        .take_while(|r| (r.tid, r.start) < (tid, hi))
        .filter(|r| r.end > lo)
    {
        let len = r.seq.len() as i64;
        pool.push(PoolRead {
            seq: r.seq.clone(),
            frag: r.frag,
            start: r.start,
            end: r.end,
            diagonals: [
                r.start - i64::from(r.lead_clip),
                r.end + i64::from(r.trail_clip) - len,
            ],
        });
    }
    let first = evidence
        .context
        .partition_point(|r| (r.tid, r.start) < (tid, lo - max_span));
    for r in evidence.context[first..]
        .iter()
        .take_while(|r| r.tid == tid && r.start < hi)
        .filter(|r| r.end > lo)
    {
        let len = r.seq.len() as i64;
        pool.push(PoolRead {
            seq: r.seq.clone(),
            frag: r.frag,
            start: r.start,
            end: r.end,
            diagonals: [r.start, r.end - len],
        });
    }
    pool
}

/// Size changes in whole copies, at most `max_changes` of them per sign.
fn copy_changes(repeat: &TandemRepeat, config: &Config) -> Vec<i64> {
    let (period, span) = (repeat.period as i64, repeat.end - repeat.start);
    let first = (i64::from(config.min_sv_len) + period - 1) / period;
    let last = span / period;
    if first > last {
        return Vec::new();
    }
    let step = ((last - first + 1) as usize).div_ceil(config.expand_max_changes) as i64;
    (first..=last)
        .step_by(step.max(1) as usize)
        .flat_map(|k| {
            let gain = config.expand_gains.then_some(-k * period);
            std::iter::once(k * period).chain(gain)
        })
        .collect()
}

/// Mismatches of a read on a diagonal, as a running total over read bases. Bases off the
/// window count as mismatches.
fn prefix_mismatches(read: &[u8], diagonal: i64, window: &[u8], window_start: i64) -> Vec<u16> {
    let mut out = Vec::with_capacity(read.len() + 1);
    let mut total = 0u16;
    out.push(0);
    for (i, &b) in read.iter().enumerate() {
        let at = diagonal + i as i64 - window_start;
        let same = usize::try_from(at).ok().and_then(|at| window.get(at)) == Some(&b);
        total += u16::from(!same);
        out.push(total);
    }
    out
}

/// Move a junction left while that gives the same sample sequence.
fn normalize(mut a: Allele, window: &[u8], window_start: i64) -> Allele {
    let at = |p: i64| {
        usize::try_from(p - window_start)
            .ok()
            .and_then(|i| window.get(i))
            .copied()
    };
    while let (Some(x), Some(y)) = (at(a.start - 1), at(a.start + a.delta - 1)) {
        if x != y || x == b'N' {
            break;
        }
        a.start -= 1;
    }
    a
}

/// The alleles each read prefers to the reference, and the fragments behind them.
fn votes(
    pool: &[PoolRead],
    repeat: &TandemRepeat,
    changes: &[i64],
    window: &[u8],
    window_start: i64,
    config: &Config,
) -> BTreeMap<Allele, BTreeSet<FragId>> {
    let period = repeat.period as i64;
    let overhang = config.expand_min_overhang;
    let mut out: BTreeMap<Allele, BTreeSet<FragId>> = BTreeMap::new();
    let mut lines: HashMap<i64, Vec<u16>> = HashMap::new();
    for r in pool {
        if r.end <= repeat.start || r.start >= repeat.end || r.seq.len() < 2 * overhang {
            continue;
        }
        lines.clear();
        // A read in a repeat can sit a copy away from its true diagonal.
        let bases: BTreeSet<i64> = r
            .diagonals
            .iter()
            .flat_map(|&d| [d - period, d, d + period])
            .collect();
        for &d in &bases {
            lines.insert(d, prefix_mismatches(&r.seq, d, window, window_start));
        }
        let on_reference = lines
            .values()
            .map(|l| *l.last().unwrap())
            .min()
            .unwrap_or(0);
        if on_reference == 0 {
            continue;
        }
        let allowed = (r.seq.len() as f64 * config.fit_max_mismatch) as u16;
        let mut best = on_reference.min(allowed + 1);
        let mut found: Vec<Allele> = Vec::new();
        for &anchor in &bases {
            for &delta in changes {
                // The anchored diagonal is on the left of the junction, or on the right.
                for (left, right) in [(anchor, anchor + delta), (anchor - delta, anchor)] {
                    for d in [left, right] {
                        lines
                            .entry(d)
                            .or_insert_with(|| prefix_mismatches(&r.seq, d, window, window_start));
                    }
                    let (l, x) = (&lines[&left], &lines[&right]);
                    let total = *x.last().unwrap();
                    let (mut least, mut at) = (u16::MAX, 0);
                    for q in overhang..=r.seq.len() - overhang {
                        let m = l[q] + total - x[q];
                        if m < least {
                            (least, at) = (m, q);
                        }
                    }
                    if least > allowed {
                        continue;
                    }
                    if least < best {
                        best = least;
                        found.clear();
                    }
                    if least == best && best < on_reference {
                        found.push(normalize(
                            Allele {
                                start: left + at as i64,
                                delta,
                            },
                            window,
                            window_start,
                        ));
                    }
                }
            }
        }
        for a in found {
            out.entry(a).or_default().insert(r.frag);
        }
    }
    out
}

/// How reads compare on one allele and the reference.
#[derive(Debug, Default)]
struct Scored {
    fragments: BTreeSet<FragId>,
    mismatches: u32,
    /// Log-likelihood of a heterozygous allele against the reference alone.
    log_ratio: f64,
    /// Fragments with a read that fits neither the allele nor the reference.
    unexplained: BTreeSet<FragId>,
    /// Indices into the pool of the reads that support the allele.
    supporting_reads: Vec<usize>,
}

fn slice(window: &[u8], window_start: i64, from: i64, to: i64) -> &[u8] {
    let n = window.len() as i64;
    let a = (from - window_start).clamp(0, n) as usize;
    let b = (to - window_start).clamp(0, n) as usize;
    &window[a..b.max(a)]
}

/// One mismatch in log-likelihood, for a per-base error near 1%.
const LOG_MISMATCH: f64 = 4.6;
/// More difference than this says the read fits neither allele, not how much better.
const MAX_READ_GAIN: f64 = 5.0;
/// A read this many mismatches from both alleles comes from neither. At a base error of
/// 1/500, about 1 read of 150 bases in 300 reaches this by chance.
const UNEXPLAINED_MISMATCHES: i32 = 3;

/// Log-likelihood of one read under a heterozygous allele relative to the reference
/// alone, given how many mismatches fewer it has on the allele. A read that prefers the
/// reference costs only `ln 2`, because half of a heterozygous sample's reads should;
/// a read with no preference costs nothing.
fn het_log_ratio(gain: f64) -> f64 {
    let g = gain.min(MAX_READ_GAIN) * LOG_MISMATCH;
    (0.5 * g.exp() + 0.5).ln()
}

/// The allele's sequence with flanks, and the reference interval it replaces.
fn allele_contig(a: Allele, window: &[u8], window_start: i64, flank: i64) -> (Vec<u8>, i64, i64) {
    let resume = a.start + a.delta;
    let mut alt = slice(window, window_start, a.start - flank, a.start).to_vec();
    alt.extend_from_slice(slice(
        window,
        window_start,
        resume,
        resume + flank.max(-a.delta + flank),
    ));
    (alt, a.start.min(resume), a.start.max(resume))
}

#[allow(clippy::too_many_arguments)]
fn score_contig(
    alt: &[u8],
    span_lo: i64,
    span_hi: i64,
    pool: &[PoolRead],
    window: &[u8],
    window_start: i64,
    scorer: &mut ReadScorer,
    config: &Config,
    library: &Library,
) -> Scored {
    let flank = i64::from(library.read_len) * 2;
    let read_len = i64::from(library.read_len);
    let (near_lo, near_hi) = (span_lo - read_len, span_hi + read_len);
    // Every placement of one read is one observation. The reference it is compared with
    // must hold whatever the allele contig holds, or a read that comes from the allele's
    // far flank looks better on the allele merely because it was left out of the
    // reference contig.
    let mut per_read: BTreeMap<(FragId, Vec<u8>), (i32, i32, usize)> = BTreeMap::new();
    for (i, r) in pool
        .iter()
        .enumerate()
        .filter(|(_, r)| r.end > near_lo && r.start < near_hi)
    {
        let rc = reverse_complement(&r.seq);
        let key = (r.frag, if rc < r.seq { rc } else { r.seq.clone() });
        let on_alt = scorer.score(&r.seq, alt);
        let reference = slice(
            window,
            window_start,
            r.start.min(span_lo) - flank,
            r.end.max(span_hi) + flank,
        );
        let on_ref = scorer.score(&r.seq, reference);
        let e = per_read.entry(key).or_insert((on_alt, on_ref, i));
        e.0 = e.0.min(on_alt);
        e.1 = e.1.min(on_ref);
    }
    let mut out = Scored::default();
    for ((frag, _), (on_alt, on_ref, i)) in per_read {
        let len = pool[i].seq.len();
        if on_alt.min(on_ref) >= UNEXPLAINED_MISMATCHES * MISMATCH {
            out.unexplained.insert(frag);
        }
        out.log_ratio += het_log_ratio(f64::from(on_ref - on_alt) / f64::from(MISMATCH));
        // On the right allele a read differs only by sequencing errors. Allowing more lets
        // a wrong allele that explains part of a read through.
        let allowed = (len as f64 * config.fit_max_mismatch).floor() as i32 * MISMATCH;
        if on_alt <= allowed && on_alt + config.alt_margin <= on_ref {
            out.fragments.insert(frag);
            out.mismatches += (on_alt / MISMATCH) as u32;
            out.supporting_reads.push(i);
        }
    }
    out
}

/// The most bases any supporting read has on the left and on the right of a junction at
/// `junction` in the allele contig. A read in a repeat can have several equally good
/// placements, and each one counts. A read with an indel has no good ungapped placement
/// and says nothing here.
fn sides_reached(
    supporting: &[usize],
    pool: &[PoolRead],
    alt: &[u8],
    junction: i64,
    config: &Config,
) -> (i64, i64) {
    let (mut left, mut right) = (0, 0);
    for r in supporting.iter().map(|&i| &pool[i]) {
        let len = r.seq.len();
        if len > alt.len() {
            continue;
        }
        let allowed = (len as f64 * config.fit_max_mismatch).floor() as usize;
        let mut placements = Vec::new();
        let mut best = allowed + 1;
        for at in 0..=alt.len().saturating_sub(len) {
            let mut found = 0;
            for (x, y) in r.seq.iter().zip(&alt[at..]) {
                found += usize::from(x != y);
                if found > allowed {
                    break;
                }
            }
            if found > allowed {
                continue;
            }
            if found < best {
                best = found;
                placements.clear();
            }
            if found == best {
                placements.push(at as i64);
            }
        }
        for at in placements {
            if at >= junction || at + len as i64 <= junction {
                continue;
            }
            let before = (junction - at).clamp(0, len as i64);
            left = left.max(before);
            right = right.max(len as i64 - before);
        }
    }
    (left, right)
}

/// Fragment-span log likelihood of ALT versus reference. A deletion stretches
/// observed reference spans; an insertion shrinks them. With no spans, this is zero.
/// It is a model score, not a calibrated probability.
fn span_log_likelihood_ratio(
    a: Allele,
    tid: i32,
    evidence: &Evidence,
    config: &Config,
    library: &Library,
) -> f64 {
    let anchor = config.span_anchor as i64;
    let (from, to) = (a.start, a.start + a.delta.max(0));
    let longest = (library.median + 6.0 * library.sigma) as i64 + config.span_reach;
    let first = evidence
        .spans
        .partition_point(|s| (s.tid, s.left) < (tid, from - longest));
    let spans: Vec<i64> = evidence.spans[first..]
        .iter()
        .take_while(|s| (s.tid, s.left) < (tid, from))
        .filter(|s| s.left + anchor <= from && s.right - anchor >= to)
        .map(|s| s.right - s.left)
        .collect();
    log_likelihood(&spans, -a.delta, library, config.span_anchor)
        - log_likelihood(&spans, 0, library, config.span_anchor)
}

/// Whether local reads reach both sides and are explained by the allele.
/// An insertion whose bases resemble another copy of a repeat is the usual way to fail. Reads
/// ending inside the inserted bases fit a deletion up to that copy, but only from one side of
/// the junction, fragments there are short rather than long, and the reads crossing the
/// insertion's other end fit neither the deletion nor the reference.
fn locus_agrees(
    s: &Scored,
    alt: &[u8],
    junction: i64,
    pool: &[PoolRead],
    config: &Config,
    library: &Library,
) -> bool {
    let needed = (config.expand_min_side * f64::from(library.read_len)) as i64;
    let (left, right) = sides_reached(&s.supporting_reads, pool, alt, junction, config);
    left >= needed && right >= needed && s.unexplained.len() < s.fragments.len()
}

/// Regions with signal reads, as half-open intervals with their contigs.
fn active_regions(evidence: &Evidence, config: &Config, library: &Library) -> Vec<(i32, i64, i64)> {
    let gap = i64::from(library.read_len);
    let mut out: Vec<(i32, i64, i64, BTreeSet<FragId>)> = Vec::new();
    for r in &evidence.reads {
        match out.last_mut() {
            Some(g)
                if g.0 == r.tid
                    && r.start <= g.2 + gap
                    && r.end - g.1 <= config.expand_max_region =>
            {
                g.2 = g.2.max(r.end);
                g.3.insert(r.frag);
            }
            _ => out.push((r.tid, r.start, r.end, BTreeSet::from([r.frag]))),
        }
    }
    out.retain(|g| g.3.len() >= config.expand_min_signal as usize);
    out.into_iter().map(|g| (g.0, g.1, g.2)).collect()
}

/// Alleles at repeats near signal which reads prefer to the reference and to neighbouring
/// copy counts, with their fragments attached. Repeats where one of the `existing`
/// candidates already has support are skipped: this looks for what nothing else found.
pub fn expanded_alleles(
    evidence: &Evidence,
    name_of: &dyn Fn(i32) -> Option<String>,
    reference: &dyn RefSource,
    existing: &[Candidate],
    scorer: &mut ReadScorer,
    config: &Config,
    library: &Library,
) -> Result<Vec<Candidate>> {
    if !config.expand_min_span_log_likelihood.is_finite() {
        return Err(crate::Error::Invalid(
            "repeat span threshold must be finite".into(),
        ));
    }
    let mut out = Vec::new();
    // Ends are not coordinate-sorted. Seek by start using a safe per-contig span,
    // then retain actual interval overlaps for both signal and context reads.
    let mut max_spans: HashMap<i32, i64> = HashMap::new();
    for (tid, start, end) in evidence
        .reads
        .iter()
        .map(|r| (r.tid, r.start, r.end))
        .chain(evidence.context.iter().map(|r| (r.tid, r.start, r.end)))
    {
        let span = max_spans.entry(tid).or_default();
        *span = (*span).max(end - start);
    }
    let flank = i64::from(library.read_len) * 2;
    for (tid, lo, hi) in active_regions(evidence, config, library) {
        let Some(contig) = name_of(tid) else {
            continue;
        };
        let window_start = (lo - config.expand_pad).max(0);
        let window = reference.fetch(
            &contig,
            window_start as u64,
            (hi + config.expand_pad).max(0) as u64,
        )?;
        let mut repeats: Vec<TandemRepeat> = find_tandem_repeats(
            &window,
            config.expand_max_period,
            config.expand_min_repeat_identity,
        )
        .into_iter()
        .map(|mut t| {
            t.start += window_start;
            t.end += window_start;
            t
        })
        .filter(|t| t.start < hi && t.end > lo && t.end - t.start >= i64::from(config.min_sv_len))
        .collect();
        repeats.sort_by_key(|t| std::cmp::Reverse(t.end - t.start));
        repeats.truncate(config.expand_max_repeats);
        for repeat in &repeats {
            let explained = existing.iter().any(|c| {
                c.tid == tid
                    && c.precise
                    && c.alt_support.is_some_and(|n| n >= config.min_support)
                    && c.start < repeat.end
                    && c.end >= repeat.start
            });
            let changes = copy_changes(repeat, config);
            if explained || changes.is_empty() {
                continue;
            }
            let pool = pool_reads(
                evidence,
                tid,
                repeat.start - 500,
                repeat.end + 500,
                max_spans.get(&tid).copied().unwrap_or(0),
            );
            let voted = votes(&pool, repeat, &changes, &window, window_start, config);
            // The best placement of each copy change, so that many placements of one
            // change do not crowd out the others.
            let mut by_change: BTreeMap<i64, (Allele, usize)> = BTreeMap::new();
            for (a, f) in voted
                .iter()
                .filter(|(_, f)| f.len() >= config.min_support as usize)
            {
                let e = by_change.entry(a.delta).or_insert((*a, f.len()));
                if f.len() > e.1 {
                    *e = (*a, f.len());
                }
            }
            let mut top: Vec<(Allele, usize)> = by_change.into_values().collect();
            top.sort_by_key(|&(a, n)| (std::cmp::Reverse(n), a));
            top.truncate(config.expand_max_scored);
            let score = |a: Allele, scorer: &mut ReadScorer| {
                let (alt, from, to) = allele_contig(a, &window, window_start, flank);
                score_contig(
                    &alt,
                    from,
                    to,
                    &pool,
                    &window,
                    window_start,
                    scorer,
                    config,
                    library,
                )
            };
            let mut best: Option<(Allele, Scored)> = None;
            for (allele, _) in top {
                let s = score(allele, scorer);
                if best.as_ref().is_none_or(|b| s.log_ratio > b.1.log_ratio) {
                    best = Some((allele, s));
                }
            }
            let Some((a, s)) = best else {
                continue;
            };
            if s.fragments.len() < config.expand_min_support as usize || s.log_ratio <= 0.0 {
                continue;
            }
            // Reads crossing one end of a larger change fit several copy counts alike. An
            // allele's size is known only if reads prefer it to one copy more and one fewer.
            let period = repeat.period as i64;
            let clear = [a.delta.abs() - period, a.delta.abs() + period]
                .into_iter()
                .filter(|&size| size > 0)
                .flat_map(|size| {
                    // The same junction, or one copy along, since either can be the fit.
                    [a.start, a.start - period].map(|start| Allele {
                        start,
                        delta: a.delta.signum() * size,
                    })
                })
                .all(|n| s.log_ratio >= score(n, scorer).log_ratio + 2.0 * LOG_MISMATCH);
            if !clear {
                continue;
            }
            let (alt, _, _) = allele_contig(a, &window, window_start, flank);
            let junction = slice(&window, window_start, a.start - flank, a.start).len() as i64;
            if !locus_agrees(&s, &alt, junction, &pool, config, library) {
                continue;
            }
            let mut c = if a.delta > 0 {
                Candidate::new(Kind::Del, tid, a.start, a.start + a.delta)
            } else {
                let mut c = Candidate::new(Kind::Ins, tid, a.start, a.start);
                c.seq = Some(slice(&window, window_start, a.start + a.delta, a.start).to_vec());
                c.inserted = Some(-a.delta as u32);
                c
            };
            c.precise = true;
            c.assembled = true;
            c.alt_support = Some(s.fragments.len() as u32);
            c.alt_mismatches = s.mismatches;
            c.alt_fit_method = Some(AltFitMethod::RepeatWfa);
            let span_score = span_log_likelihood_ratio(a, tid, evidence, config, library);
            annotate_repeat_span(&mut c, span_score, config);
            for &f in &s.fragments {
                c.fragments.insert(f);
                *c.sources.entry(Source::Assembly).or_default() += 1;
            }
            out.push(c);
        }
    }
    Ok(out)
}

/// Preserve discovery hypotheses while separating final PASS confidence.
fn annotate_repeat_span(c: &mut Candidate, score: f64, config: &Config) {
    c.repeat_span_log_likelihood = score.is_finite().then_some(score);
    if !score.is_finite() || score <= config.expand_min_span_log_likelihood {
        c.filters.push("LowRepeatSpanEvidence");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::MemoryRef;

    fn random(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 60) as usize & 3]
            })
            .collect()
    }

    /// 2 kb of unique sequence, then copies of a 30 base unit, each with one
    /// private change so copies can be told apart, then 2 kb more.
    fn genome(copies: usize) -> (Vec<u8>, i64, i64) {
        let unit = random(30, 11);
        let mut seq = random(2000, 5);
        let start = seq.len() as i64;
        for c in 0..copies {
            let mut u = unit.clone();
            let at = c % 30;
            u[at] = if u[at] == b'A' { b'C' } else { b'A' };
            seq.extend_from_slice(&u);
        }
        let end = seq.len() as i64;
        seq.extend(random(2000, 6));
        (seq, start, end)
    }

    fn library() -> Library {
        Library {
            median: 350.0,
            sigma: 50.0,
            read_len: 150,
        }
    }

    fn run_with(
        config: &Config,
        reference_seq: &[u8],
        sample: &[u8],
        from: i64,
        to: i64,
    ) -> Vec<Candidate> {
        let mut evidence = Evidence::default();
        for (i, p) in (from..to).step_by(10).enumerate() {
            // Mapped in place, as an aligner would with no better idea.
            evidence.reads.push(crate::evidence::RetainedRead {
                tid: 0,
                start: p,
                end: p + 150,
                lead_clip: 0,
                trail_clip: 0,
                seq: sample[p as usize..p as usize + 150].to_vec(),
                frag: i as u32,
            });
        }
        // Independent fragment spans agree with the sample's known net change.
        // The production guard must have evidence beyond a repeat-junction fit.
        let loss = reference_seq.len() as i64 - sample.len() as i64;
        for jitter in [-70, -45, -25, -10, 10, 25, 45, 70]
            .into_iter()
            .cycle()
            .take(32)
        {
            evidence.spans.push(crate::evidence::Span {
                tid: 0,
                left: from + 100,
                right: from + 100 + 350 + loss + jitter,
            });
        }
        let r = MemoryRef(HashMap::from([("c".to_owned(), reference_seq.to_vec())]));
        let mut scorer = ReadScorer::new(config.max_read_score);
        expanded_alleles(
            &evidence,
            &|_| Some("c".to_owned()),
            &r,
            &[],
            &mut scorer,
            config,
            &library(),
        )
        .unwrap()
        .into_iter()
        .filter(|c| c.filters.is_empty())
        .collect()
    }

    fn run(reference_seq: &[u8], sample: &[u8], from: i64, to: i64) -> Vec<Candidate> {
        run_with(&Config::default(), reference_seq, sample, from, to)
    }

    #[test]
    fn overhangs_require_full_fitting_reads_crossing_the_junction() {
        let config = Config::default();
        let make = |seq: &[u8]| PoolRead {
            seq: seq.to_vec(),
            frag: 1,
            start: 0,
            end: seq.len() as i64,
            diagonals: [0, 0],
        };
        let alt = random(100, 81);
        assert_eq!(
            sides_reached(&[0], &[make(&random(150, 82))], &alt, 50, &config),
            (0, 0)
        );
        let mut bad = alt[20..80].to_vec();
        bad[15] = if bad[15] == b'A' { b'C' } else { b'A' };
        // Sixty bases allow zero mismatches, so a one-mismatch placement is not support.
        assert_eq!(
            sides_reached(&[0], &[make(&bad)], &alt, 50, &config),
            (0, 0)
        );
        assert_eq!(
            sides_reached(&[0], &[make(&alt[20..80])], &alt, 50, &config),
            (30, 30)
        );
        assert_eq!(
            sides_reached(&[0], &[make(&alt[..40])], &alt, 50, &config),
            (0, 0)
        );
    }

    #[test]
    fn repeat_read_pool_uses_start_order_with_unsorted_ends() {
        let read = |start, end, frag| crate::evidence::RetainedRead {
            tid: 0,
            start,
            end,
            lead_clip: 0,
            trail_clip: 0,
            seq: vec![b'A'; 50],
            frag,
        };
        let evidence = Evidence {
            reads: vec![read(0, 500, 1), read(100, 150, 2), read(200, 250, 3)],
            ..Evidence::default()
        };
        let pool = pool_reads(&evidence, 0, 400, 450, 500);
        assert_eq!(pool.len(), 1);
        assert_eq!(pool[0].frag, 1);
    }

    #[test]
    fn nonfinite_span_evidence_cannot_pass_or_escape_to_vcf() {
        for score in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut candidate = Candidate::new(Kind::Del, 0, 1000, 1090);
            annotate_repeat_span(&mut candidate, score, &Config::default());
            assert_eq!(candidate.repeat_span_log_likelihood, None);
            assert_eq!(candidate.filters, ["LowRepeatSpanEvidence"]);
        }
    }

    #[test]
    fn span_threshold_filters_without_discarding_the_same_discovery_hypothesis() {
        let candidate = Candidate::new(Kind::Del, 0, 1000, 1090);
        let mut strict = candidate.clone();
        let mut permissive = candidate;
        annotate_repeat_span(&mut strict, 4.0, &Config::default());
        let config = Config {
            expand_min_span_log_likelihood: 0.0,
            ..Config::default()
        };
        annotate_repeat_span(&mut permissive, 4.0, &config);
        assert_eq!(strict.repeat_span_log_likelihood, Some(4.0));
        assert_eq!(permissive.repeat_span_log_likelihood, Some(4.0));
        assert_eq!(
            (strict.start, strict.end),
            (permissive.start, permissive.end)
        );
        assert_eq!(strict.filters, ["LowRepeatSpanEvidence"]);
        assert!(permissive.filters.is_empty());
    }

    #[test]
    fn a_weak_positive_span_shift_does_not_validate_an_enumerated_allele() {
        let config = Config::default();
        let library = library();
        let allele = Allele {
            start: 1000,
            delta: 90,
        };
        let evidence = Evidence {
            spans: vec![crate::evidence::Span {
                tid: 0,
                left: 900,
                right: 1340,
            }],
            ..Evidence::default()
        };
        let gain = log_likelihood(&[440], -90, &library, config.span_anchor)
            - log_likelihood(&[440], 0, &library, config.span_anchor);
        assert!(gain > 0.0 && gain < config.span_reject);
        assert!(
            span_log_likelihood_ratio(allele, 0, &evidence, &config, &library)
                < config.expand_min_span_log_likelihood
        );
    }

    #[test]
    fn repeat_junction_fit_needs_consistent_fragments_and_reads() {
        let config = Config::default();
        let library = library();
        let alt = random(200, 91);
        let pool: Vec<_> = (1..=3)
            .map(|frag| PoolRead {
                seq: alt[50..150].to_vec(),
                frag,
                start: 950,
                end: 1050,
                diagonals: [950, 950],
            })
            .collect();
        let mut scored = Scored {
            fragments: BTreeSet::from([1, 2, 3]),
            supporting_reads: vec![0, 1, 2],
            ..Scored::default()
        };
        let allele = Allele {
            start: 1000,
            delta: 90,
        };
        let mut evidence = Evidence::default();
        let agrees = |score: &Scored, evidence: &Evidence| {
            locus_agrees(score, &alt, 100, &pool, &config, &library)
                && span_log_likelihood_ratio(allele, 0, evidence, &config, &library)
                    > config.expand_min_span_log_likelihood
        };
        assert!(
            !agrees(&scored, &evidence),
            "No fragment spans support the repeat hypothesis"
        );
        evidence.spans = [420, 430, 440, 450, 460]
            .into_iter()
            .cycle()
            .take(20)
            .map(|span| crate::evidence::Span {
                tid: 0,
                left: 900,
                right: 900 + span,
            })
            .collect();
        assert!(agrees(&scored, &evidence));
        scored.unexplained = BTreeSet::from([4, 5, 6]);
        assert!(
            !agrees(&scored, &evidence),
            "Other reads contradict the deletion"
        );
        scored.unexplained.clear();
        evidence.spans = [330, 340, 350, 360, 370]
            .into_iter()
            .map(|span| crate::evidence::Span {
                tid: 0,
                left: 900,
                right: 900 + span,
            })
            .collect();
        assert!(
            !agrees(&scored, &evidence),
            "Reference-sized fragments contradict the deletion"
        );
    }

    #[test]
    fn a_whole_copy_deletion_is_found_with_its_size() {
        let (seq, start, end) = genome(10);
        // Remove copies 3 to 5.
        let (a, b) = (start as usize + 90, start as usize + 180);
        let mut sample = seq[..a].to_vec();
        sample.extend_from_slice(&seq[b..]);
        let found = run(&seq, &sample, start - 100, end - 200);
        let del: Vec<_> = found.iter().filter(|c| c.kind == Kind::Del).collect();
        assert_eq!(del.len(), 1, "{found:?}");
        assert_eq!(del[0].end - del[0].start, 90);
        assert!((del[0].start - a as i64).abs() <= 30, "{}", del[0].start);
    }

    #[test]
    fn a_whole_copy_gain_is_found_with_its_size() {
        let (seq, start, end) = genome(10);
        // Copies 3 to 5 again, after themselves.
        let (a, b) = (start as usize + 90, start as usize + 180);
        let mut sample = seq[..b].to_vec();
        sample.extend_from_slice(&seq[a..]);
        let gains = Config {
            expand_gains: true,
            ..Config::default()
        };
        let found = run_with(&gains, &seq, &sample, start - 100, end - 100);
        assert!(run(&seq, &sample, start - 100, end - 100).is_empty());
        let ins: Vec<_> = found.iter().filter(|c| c.kind == Kind::Ins).collect();
        assert_eq!(ins.len(), 1, "{found:?}");
        assert_eq!(ins[0].inserted, Some(90));
        assert_eq!(ins[0].seq.as_ref().map(Vec::len), Some(90));
    }

    #[test]
    fn reference_reads_at_a_repeat_call_nothing() {
        let (seq, start, end) = genome(10);
        assert!(run(&seq, &seq, start - 100, end).is_empty());
    }

    #[test]
    fn a_read_preferring_the_reference_costs_little_and_a_tie_costs_nothing() {
        assert!(het_log_ratio(0.0).abs() < 1e-9);
        // A heterozygous allele expects half its reads on the reference.
        assert!((het_log_ratio(-30.0) + 2f64.ln()).abs() < 1e-6);
        assert!(het_log_ratio(2.0) > 8.0);
        // Past a few mismatches, more gain says nothing more.
        assert_eq!(het_log_ratio(50.0), het_log_ratio(MAX_READ_GAIN));
    }

    #[test]
    fn a_read_from_the_alleles_far_flank_is_not_support() {
        // A read's true place is on the far side of the deletion, but it is placed by
        // mistake on the near side. The allele contig holds its true place, so the
        // reference it is compared with must too.
        let (seq, start, _) = genome(10);
        let a = Allele {
            start: start + 90,
            delta: 90,
        };
        let (alt, from, to) = allele_contig(a, &seq, 0, 300);
        let origin = (start + 200) as usize;
        let pool = [PoolRead {
            seq: seq[origin..origin + 150].to_vec(),
            frag: 1,
            start: start - 200,
            end: start - 50,
            diagonals: [start - 200, start - 200],
        }];
        let config = Config::default();
        let mut scorer = ReadScorer::new(config.max_read_score);
        let s = score_contig(
            &alt,
            from,
            to,
            &pool,
            &seq,
            0,
            &mut scorer,
            &config,
            &library(),
        );
        // It was scored, and it ties: it fits both, so it is no evidence either way.
        assert_eq!(s.log_ratio, 0.0, "{s:?}");
        assert!(s.fragments.is_empty(), "{s:?}");
    }

    #[test]
    fn a_perfect_repeat_too_long_to_span_calls_nothing() {
        // Every read inside fits the reference, and any read crossing one end fits every
        // copy count, so no size can be established.
        let unit = random(30, 11);
        let mut seq = random(2000, 5);
        let start = seq.len();
        seq.extend(unit.iter().copied().cycle().take(30 * 30));
        let end = seq.len();
        seq.extend(random(2000, 6));
        let mut sample = seq[..start + 300].to_vec();
        sample.extend_from_slice(&seq[start + 390..]);
        let found = run(&seq, &sample, start as i64 - 100, end as i64 - 300);
        assert!(found.is_empty(), "{found:?}");
    }

    #[test]
    fn only_deletions_are_proposed_by_default() {
        let repeat = TandemRepeat {
            start: 0,
            end: 300,
            period: 30,
            identity: 1.0,
        };
        let config = Config::default();
        assert!(copy_changes(&repeat, &config).iter().all(|&d| d > 0));
        let gains = Config {
            expand_gains: true,
            ..config
        };
        assert!(copy_changes(&repeat, &gains).iter().any(|&d| d < 0));
    }
}
