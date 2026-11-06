//! Aggregating case results into one screen and one JSON document.

use std::collections::BTreeMap;
use std::fmt::Write;

use serde::{Deserialize, Serialize};

use crate::align::AlignerIdentity;
use crate::case::{SvKind, size_bin};
use crate::error::SkipReason;
use crate::eval::{Outcome, Signals};
use crate::harness::{CaseResult, CaseStatus, Timing};
use crate::profile::SimProfile;

/// Tally for one stratum.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Stratum {
    pub events: u32,
    pub matched: u32,
    pub uninformative: u32,
    pub signals: SignalTally,
}

/// Informative fragments and the signals they show, summed over a stratum.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SignalTally(pub Signals);

impl Stratum {
    /// Recall over cases that had enough evidence to be testable.
    pub fn recall(&self) -> Option<f64> {
        let testable = self.events - self.uninformative;
        (testable > 0).then(|| f64::from(self.matched) / f64::from(testable))
    }
}

/// Results of one panel. Results are keyed to one scope, by construction: a report
/// holds a single scope ID, so scopes cannot be mixed in an aggregate.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PanelReport {
    pub caller: String,
    /// Algorithm settings; differences are allowed when comparing the same panel.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub caller_parameters: BTreeMap<String, String>,
    pub scope: String,
    pub profile: SimProfile,
    pub seed: u64,
    pub aligner: AlignerIdentity,
    pub wall_seconds: f64,
    /// Evaluation settings, so changed matching tolerances cannot pass a comparison gate.
    #[serde(default)]
    pub match_rules: crate::eval::MatchRules,
    pub results: Vec<CaseResult>,
    /// Requested sites dropped before simulation, with why.
    #[serde(default)]
    pub skipped_sites: Vec<(String, SkipReason)>,
}

/// Counts over a whole panel.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct PanelSummary {
    pub events: u32,
    pub nulls: u32,
    pub skipped: BTreeMap<String, u32>,
    pub caller_failures: u32,
    pub outcomes: BTreeMap<String, u32>,
    pub extra_in_events: u32,
    /// Event windows containing at least one unmatched, non-edge passing call.
    #[serde(default)]
    pub event_windows_with_extras: u32,
    pub extra_in_nulls: u32,
    pub nulls_with_calls: u32,
    pub edge_calls: u32,
    pub false_observations: u32,
    pub truncated_contexts: u32,
    pub timing: Timing,
    pub match_classes: BTreeMap<String, u32>,
    /// Informative fragments observed by each evidence family, and those simulated.
    pub observed_by_source: BTreeMap<String, u32>,
    pub informative_fragments: u64,
    /// Events a typical SV benchmark would count: see `Evaluation`.
    pub benchmark_like_matches: u32,
    pub by_stratum: BTreeMap<String, Stratum>,
    pub by_context: BTreeMap<String, Stratum>,
    /// False signal in null cases, a floor for what a caller must reject.
    pub null_background: Signals,
}

impl PanelSummary {
    /// Reference-only windows with any passing non-edge call. This is a window
    /// false-positive rate, not a per-base or whole-genome error rate.
    pub fn null_false_positive_rate(&self) -> Option<f64> {
        (self.nulls > 0).then(|| f64::from(self.nulls_with_calls) / f64::from(self.nulls))
    }

    pub fn null_specificity(&self) -> Option<f64> {
        self.null_false_positive_rate().map(|rate| 1.0 - rate)
    }

    /// One-to-one primary matches divided by primary matches plus non-edge extras
    /// in events and nulls. Excluded edge/outside calls are reported separately.
    pub fn scored_precision(&self) -> Option<f64> {
        let matched = self.outcomes.get("matched").copied().unwrap_or(0);
        let total =
            u64::from(matched) + u64::from(self.extra_in_events) + u64::from(self.extra_in_nulls);
        (total > 0).then(|| f64::from(matched) / total as f64)
    }
}

impl PanelReport {
    pub fn new(
        caller: &str,
        scope: &str,
        profile: &SimProfile,
        seed: u64,
        aligner: AlignerIdentity,
        results: Vec<CaseResult>,
        wall_seconds: f64,
    ) -> Self {
        Self {
            caller: caller.to_owned(),
            caller_parameters: BTreeMap::new(),
            scope: scope.to_owned(),
            profile: profile.clone(),
            seed,
            aligner,
            wall_seconds,
            match_rules: crate::eval::MatchRules::default(),
            results,
            skipped_sites: Vec::new(),
        }
    }

    pub fn summary(&self) -> PanelSummary {
        let mut s = PanelSummary::default();
        for (_, reason) in &self.skipped_sites {
            *s.skipped.entry(reason.label().to_owned()).or_default() += 1;
        }
        for r in &self.results {
            s.timing.add(&r.timing);
            let is_null = r.case.is_null();
            match &r.status {
                CaseStatus::Skipped(reason) => {
                    *s.skipped.entry(reason.label().to_owned()).or_default() += 1;
                }
                CaseStatus::CallerFailed { .. } => s.caller_failures += 1,
                CaseStatus::Evaluated(e) => {
                    s.edge_calls += e.edge_calls.len() as u32;
                    s.truncated_contexts += u32::from(e.truncated_context);
                    s.false_observations += e.false_observations.unwrap_or(0);
                    if is_null {
                        s.nulls += 1;
                        s.extra_in_nulls += e.extra_calls.len() as u32;
                        s.nulls_with_calls += u32::from(!e.extra_calls.is_empty());
                        s.null_background.add(&e.alignment.background);
                        continue;
                    }
                    s.events += 1;
                    if let Some(class) = e.match_class {
                        let label = format!("{class:?}").to_lowercase();
                        *s.match_classes.entry(label).or_default() += 1;
                    }
                    s.benchmark_like_matches += u32::from(e.benchmark_like_match);
                    s.informative_fragments += u64::from(e.funnel.simulated);
                    for (source, n) in &e.observed_by_source {
                        *s.observed_by_source.entry(source.clone()).or_default() += n;
                    }
                    s.extra_in_events += e.extra_calls.len() as u32;
                    s.event_windows_with_extras += u32::from(!e.extra_calls.is_empty());
                    let outcome = e.outcome.unwrap_or(Outcome::Uninformative);
                    *s.outcomes.entry(outcome.as_str().to_owned()).or_default() += 1;

                    let a = r.case.allele().expect("not a null");
                    let order = match a.kind() {
                        SvKind::Del => 0,
                        SvKind::Ins => 1,
                        SvKind::Complex => 2,
                    };
                    let key = format!(
                        "{order}{:>7}|{} {}",
                        bin_order(a.size()),
                        a.kind().as_str(),
                        size_bin(a.size())
                    );
                    for stratum in [
                        s.by_stratum.entry(key).or_default(),
                        s.by_context
                            .entry(r.case.context_class().to_owned())
                            .or_default(),
                    ] {
                        stratum.events += 1;
                        stratum.matched += u32::from(outcome == Outcome::Matched);
                        stratum.uninformative += u32::from(outcome == Outcome::Uninformative);
                        stratum.signals.0.add(&e.alignment.informative);
                    }
                }
            }
        }
        s
    }

    /// True if any case failed. Skips and uninformative cases do not count.
    pub fn has_failures(&self) -> bool {
        self.results.iter().any(CaseResult::is_failure)
    }

    /// One screen of results.
    pub fn render(&self) -> String {
        let s = self.summary();
        let mut o = String::new();
        let _ = writeln!(
            o,
            "caller {}   scope {}   seed {}",
            self.caller, self.scope, self.seed
        );
        let _ = writeln!(o, "profile {}", self.profile.summary());
        if let Some(m) = &self.aligner.insert_model {
            let _ = writeln!(
                o,
                "aligner {} {}   insert model {:.1}+/-{:.1} [{}, {}]",
                self.aligner.name, self.aligner.version, m.mean, m.std, m.low, m.high
            );
        }
        let _ = writeln!(
            o,
            "{} events, {} nulls, {} skipped, {} caller failures, {:.1}s wall",
            s.events,
            s.nulls,
            s.skipped.values().sum::<u32>(),
            s.caller_failures,
            self.wall_seconds
        );

        if !s.by_stratum.is_empty() {
            let _ = writeln!(o, "\nrecall by type and size");
            render_strata(
                &mut o,
                s.by_stratum
                    .iter()
                    .map(|(k, v)| (k.split_once('|').map_or(k.as_str(), |x| x.1), v)),
            );
        }
        if s.by_context.len() > 1 {
            let _ = writeln!(o, "\nrecall by sequence context");
            render_strata(&mut o, s.by_context.iter().map(|(k, v)| (k.as_str(), v)));
        }

        if !s.outcomes.is_empty() {
            let _ = writeln!(
                o,
                "\nevents by outcome (first stage that lost the evidence)"
            );
            let mut v: Vec<_> = s.outcomes.iter().collect();
            v.sort_by(|a, b| b.1.cmp(a.1).then(a.0.cmp(b.0)));
            for (k, n) in v {
                let _ = writeln!(o, "  {k:<26}{n:>6}");
            }
        }

        if !s.match_classes.is_empty() {
            let _ = write!(o, "\nmatches by class:");
            for (k, n) in &s.match_classes {
                let _ = write!(o, " {k} {n}");
            }
            let _ = writeln!(o);
        }
        if s.events > 0 {
            let _ = writeln!(
                o,
                "benchmark-like matches (500 bp, 30% size; not the primary score): {} of {}",
                s.benchmark_like_matches, s.events
            );
        }
        if let Some(precision) = s.scored_precision() {
            let _ = writeln!(
                o,
                "scored precision (primary matches / matches + non-edge extras): {:.2}%",
                100.0 * precision
            );
        }
        if let Some(rate) = s.null_false_positive_rate() {
            let _ = writeln!(
                o,
                "reference-only window FPR: {}/{} ({:.3}%); specificity {:.3}%",
                s.nulls_with_calls,
                s.nulls,
                100.0 * rate,
                100.0 * (1.0 - rate)
            );
        }
        let _ = writeln!(
            o,
            "event windows with extras: {}/{}; excluded edge/outside calls: {}",
            s.event_windows_with_extras, s.events, s.edge_calls
        );
        if !s.observed_by_source.is_empty() && s.informative_fragments > 0 {
            let _ = write!(o, "informative fragments observed by source:");
            for (k, n) in &s.observed_by_source {
                let pct = 100.0 * f64::from(*n) / s.informative_fragments as f64;
                let _ = write!(o, " {k} {pct:.1}%");
            }
            let _ = writeln!(o);
        }

        let _ = writeln!(o, "\nextra calls");
        let _ = writeln!(o, "  in events {:>6}", s.extra_in_events);
        let _ = writeln!(
            o,
            "  in nulls  {:>6}   ({} of {} nulls have a call)",
            s.extra_in_nulls, s.nulls_with_calls, s.nulls
        );
        if s.edge_calls > 0 {
            let _ = writeln!(o, "  at edges  {:>6}   (excluded)", s.edge_calls);
        }
        if s.false_observations > 0 {
            let _ = writeln!(
                o,
                "  observations from fragments that cannot support an event: {}",
                s.false_observations
            );
        }
        if s.null_background.fragments > 0 {
            let b = &s.null_background;
            let pct = |n: u32| 100.0 * f64::from(n) / f64::from(b.fragments);
            let _ = writeln!(
                o,
                "  aligner signal in null fragments: {:.2}% any ({:.2}% clip, {:.2}% split, {:.2}% discordant, {:.2}% mate-unmapped), {:.2}% mismapped",
                pct(b.any),
                pct(b.clip),
                pct(b.split),
                pct(b.discordant),
                pct(b.mate_unmapped),
                pct(b.mismapped)
            );
        }

        if !s.skipped.is_empty() {
            let _ = writeln!(o, "\nskipped");
            for (k, n) in &s.skipped {
                let _ = writeln!(o, "  {k:<26}{n:>6}");
            }
        }
        if s.truncated_contexts > 0 {
            let _ = writeln!(
                o,
                "\n{} contexts were clipped by a contig end",
                s.truncated_contexts
            );
        }

        let t = &s.timing;
        let _ = writeln!(
            o,
            "\ntime (summed case s): simulate {:.1}, align {:.1}, prepare {:.1}, call {:.1}, evaluate {:.1}",
            t.simulate, t.align, t.prepare, t.call, t.evaluate
        );
        let _ = writeln!(
            o,
            "results are specific to scope {}; do not combine across scopes",
            self.scope
        );
        o
    }
}

/// How two runs of the same panel differ.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Comparison {
    /// Baseline event matches retained by the new caller. Unknown-length matches
    /// count here, but also have a separate resolved-only denominator below.
    pub baseline_matches: u32,
    pub retained_matches: u32,
    pub baseline_resolved_matches: u32,
    pub retained_resolved_matches: u32,
    pub baseline_benchmark_matches: u32,
    pub retained_benchmark_matches: u32,
    /// First loss stage among baseline matches the new caller misses.
    pub missed_outcomes: BTreeMap<String, u32>,
    pub gained: Vec<String>,
    pub lost: Vec<String>,
    pub extra_added: Vec<String>,
    pub extra_removed: Vec<String>,
    pub missing_from_new: u32,
    pub missing_from_base: u32,
}

impl PanelReport {
    /// Check that the two reports describe the same experiment, allowing caller and
    /// timing to differ. Per-case seeds and alleles matter as well as panel settings.
    pub fn same_panel(&self, other: &Self) -> bool {
        fn index(r: &PanelReport) -> BTreeMap<&String, (&crate::case::Case, u64)> {
            r.results
                .iter()
                .map(|c| (&c.case.id, (&c.case, c.seed)))
                .collect::<BTreeMap<_, _>>()
        }
        self.scope == other.scope
            && self.seed == other.seed
            && self.profile == other.profile
            && self.aligner == other.aligner
            && self.match_rules.same_scoring(&other.match_rules)
            && self.results.len() == other.results.len()
            && index(self).len() == self.results.len()
            && index(self) == index(other)
            && self.skipped_sites == other.skipped_sites
    }

    /// Compare this report (the baseline) with `new`, case by case.
    pub fn compare(&self, new: &PanelReport) -> Comparison {
        let index = |r: &PanelReport| -> BTreeMap<String, (bool, usize)> {
            r.results
                .iter()
                .map(|c| {
                    let e = c.evaluation();
                    (
                        c.case.id.clone(),
                        (
                            e.is_some_and(|e| e.outcome == Some(Outcome::Matched)),
                            e.map_or(0, |e| e.extra_calls.len()),
                        ),
                    )
                })
                .collect()
        };
        let (a, b) = (index(self), index(new));
        let mut d = Comparison::default();
        for (id, &(matched, extra)) in &a {
            let Some(&(new_matched, new_extra)) = b.get(id) else {
                d.missing_from_new += 1;
                if matched {
                    d.lost.push(id.clone());
                }
                continue;
            };
            if !matched && new_matched {
                d.gained.push(id.clone());
            }
            if matched && !new_matched {
                d.lost.push(id.clone());
            }
            if new_extra > extra {
                d.extra_added.push(id.clone());
            }
            if new_extra < extra {
                d.extra_removed.push(id.clone());
            }
        }
        d.missing_from_base = b.keys().filter(|k| !a.contains_key(*k)).count() as u32;
        let new_cases: BTreeMap<_, _> = new.results.iter().map(|c| (&c.case.id, c)).collect();
        for c in &self.results {
            if c.case.is_null() {
                continue;
            }
            let Some(e) = c.evaluation() else {
                continue;
            };
            let next = new_cases.get(&c.case.id);
            let ne = next.and_then(|c| c.evaluation());
            if e.benchmark_like_match {
                d.baseline_benchmark_matches += 1;
                d.retained_benchmark_matches +=
                    u32::from(ne.is_some_and(|e| e.benchmark_like_match));
            }
            if e.outcome != Some(Outcome::Matched) {
                continue;
            }
            let retained = ne.is_some_and(|e| e.outcome == Some(Outcome::Matched));
            d.baseline_matches += 1;
            d.retained_matches += u32::from(retained);
            if e.match_class
                .is_some_and(|m| m != crate::eval::MatchClass::LengthUnknown)
            {
                d.baseline_resolved_matches += 1;
                d.retained_resolved_matches += u32::from(
                    retained
                        && ne.is_some_and(|e| {
                            e.match_class
                                .is_some_and(|m| m != crate::eval::MatchClass::LengthUnknown)
                        }),
                );
            }
            if !retained {
                let reason = match next {
                    None => "missing_case",
                    Some(c) => match &c.status {
                        CaseStatus::Skipped(_) => "skipped",
                        CaseStatus::CallerFailed { .. } => "caller_failed",
                        CaseStatus::Evaluated(e) => e.outcome.map_or("no_outcome", Outcome::as_str),
                    },
                };
                *d.missed_outcomes.entry(reason.to_owned()).or_default() += 1;
            }
        }
        d
    }
}

impl Comparison {
    /// One screen describing the difference, with up to `show` case IDs per list.
    pub fn render(&self, base: &PanelSummary, new: &PanelSummary, show: usize) -> String {
        let matched = |s: &PanelSummary| s.outcomes.get("matched").copied().unwrap_or(0);
        let mut o = String::new();
        let _ = writeln!(
            o,
            "matched {} -> {} of {}   extra in events {} -> {}   extra in nulls {} -> {}",
            matched(base),
            matched(new),
            new.events,
            base.extra_in_events,
            new.extra_in_events,
            base.extra_in_nulls,
            new.extra_in_nulls
        );
        if let (Some(a), Some(b)) = (base.scored_precision(), new.scored_precision()) {
            let _ = writeln!(
                o,
                "scored precision (excluding edge/outside calls): {:.2}% -> {:.2}%",
                100.0 * a,
                100.0 * b
            );
        }
        if let (Some(a), Some(b)) = (
            base.null_false_positive_rate(),
            new.null_false_positive_rate(),
        ) {
            let _ = writeln!(
                o,
                "reference-only window FPR: {:.3}% -> {:.3}%",
                100.0 * a,
                100.0 * b
            );
        }
        let mut coverage = |label: &str, retained: u32, total: u32| {
            if total > 0 {
                let _ = writeln!(
                    o,
                    "{label}: {retained}/{total} ({:.1}%)",
                    100.0 * f64::from(retained) / f64::from(total)
                );
            }
        };
        coverage(
            "baseline matches retained",
            self.retained_matches,
            self.baseline_matches,
        );
        coverage(
            "baseline resolved matches retained with length",
            self.retained_resolved_matches,
            self.baseline_resolved_matches,
        );
        coverage(
            "baseline benchmark-like matches retained",
            self.retained_benchmark_matches,
            self.baseline_benchmark_matches,
        );
        if !self.missed_outcomes.is_empty() {
            let _ = writeln!(
                o,
                "missed baseline matches by outcome: {:?}",
                self.missed_outcomes
            );
        }
        let mut list = |name: &str, v: &[String]| {
            let _ = writeln!(o, "{name}: {}", v.len());
            for id in v.iter().take(show) {
                let _ = writeln!(o, "  {id}");
            }
        };
        list("gained", &self.gained);
        list("lost", &self.lost);
        list("cases with more extra calls", &self.extra_added);
        list("cases with fewer extra calls", &self.extra_removed);
        if self.missing_from_new + self.missing_from_base > 0 {
            let _ = writeln!(
                o,
                "WARNING: panels differ ({} only in base, {} only in new); this is not a like-for-like comparison",
                self.missing_from_new, self.missing_from_base
            );
        }
        o
    }
}

fn bin_order(size: u64) -> u64 {
    match size_bin(size) {
        "<20" => 0,
        "20-29" => 1,
        "30-39" => 2,
        "40-49" => 3,
        "50-99" => 4,
        "100-299" => 5,
        "300-999" => 6,
        "1k-5k" => 7,
        "5k-50k" => 8,
        _ => 9,
    }
}

fn render_strata<'a>(o: &mut String, rows: impl Iterator<Item = (&'a str, &'a Stratum)>) {
    let _ = writeln!(
        o,
        "  {:<18}{:>6}{:>9}{:>8}{:>7}   % of informative fragments with signal",
        "", "events", "matched", "recall", "uninf"
    );
    let _ = writeln!(
        o,
        "  {:<18}{:>6}{:>9}{:>8}{:>7}   {:>6}{:>6}{:>6}{:>7}{:>7}{:>8}",
        "", "", "", "", "", "del", "ins", "clip", "split", "disc", "mate-un"
    );
    for (name, s) in rows {
        let recall = s
            .recall()
            .map_or_else(|| "-".to_owned(), |r| format!("{:.1}%", 100.0 * r));
        let g = &s.signals.0;
        let pct = |n: u32| {
            if g.fragments == 0 {
                0.0
            } else {
                100.0 * f64::from(n) / f64::from(g.fragments)
            }
        };
        let _ = writeln!(
            o,
            "  {name:<18}{:>6}{:>9}{recall:>8}{:>7}   {:>6.1}{:>6.1}{:>6.1}{:>7.1}{:>7.1}{:>8.1}",
            s.events,
            s.matched,
            s.uninformative,
            pct(g.cigar_del),
            pct(g.cigar_ins),
            pct(g.clip),
            pct(g.split),
            pct(g.discordant),
            pct(g.mate_unmapped),
        );
    }
}
