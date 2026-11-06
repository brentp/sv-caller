//! Running cases: simulate, align, call, evaluate.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::align::{Aligner, AlignerIdentity};
use crate::artifact::{ArtifactPolicy, write_case_artifacts};
use crate::bam::AlignedSample;
use crate::caller::{Call, CallKind, Caller, CallerInput, CallerOutput};
use crate::case::{Case, SvKind};
use crate::error::{Result, SkipReason};
use crate::eval::{EvalInput, Evaluation, MatchRules, evaluate};
use crate::profile::{LibraryModel, SimProfile};
use crate::report::PanelReport;
use crate::scope::ScopedReference;
use crate::sim::{FragmentOrigin, Region, SimulatedCase, simulate};

/// Seconds spent in each phase of one case.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct Timing {
    pub simulate: f64,
    pub align: f64,
    pub prepare: f64,
    pub call: f64,
    pub evaluate: f64,
}

impl Timing {
    pub fn total(&self) -> f64 {
        self.simulate + self.align + self.prepare + self.call + self.evaluate
    }

    pub fn add(&mut self, o: &Timing) {
        self.simulate += o.simulate;
        self.align += o.align;
        self.prepare += o.prepare;
        self.call += o.call;
        self.evaluate += o.evaluate;
    }
}

/// How a case ended.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum CaseStatus {
    /// The caller ran and was evaluated.
    Evaluated(Box<Evaluation>),
    /// The case cannot be represented. Never counted as a pass.
    Skipped(SkipReason),
    /// The caller returned an error.
    CallerFailed { message: String },
}

/// The result of one case. Serializes to the JSON an agent consumes.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseResult {
    pub case: Case,
    pub seed: u64,
    pub status: CaseStatus,
    pub calls: Vec<Call>,
    pub timing: Timing,
    pub fragments: u32,
    pub records: u32,
}

impl CaseResult {
    pub fn evaluation(&self) -> Option<&Evaluation> {
        match &self.status {
            CaseStatus::Evaluated(e) => Some(e),
            _ => None,
        }
    }

    /// True if an event was not matched or a null has calls, or the caller failed.
    /// Skips and uninformative cases are not failures, and are reported separately.
    pub fn is_failure(&self) -> bool {
        match &self.status {
            CaseStatus::Skipped(_) => false,
            CaseStatus::CallerFailed { .. } => true,
            CaseStatus::Evaluated(e) => {
                !e.extra_calls.is_empty()
                    || e.outcome.is_some_and(|o| {
                        !matches!(
                            o,
                            crate::eval::Outcome::Matched | crate::eval::Outcome::Uninformative
                        )
                    })
            }
        }
    }
}

/// A case simulated and aligned, ready for a caller.
///
/// This is the seam for a caller's own tests: [`Materialized::input`] is exactly
/// what a [`Caller`] receives, and it holds no truth.
#[derive(Debug, Clone)]
pub struct Materialized {
    pub sim: SimulatedCase,
    pub alignments: AlignedSample,
    pub timing: Timing,
    library: LibraryModel,
}

/// Progress of a running panel, for a command line or log.
#[derive(Debug, Clone, Copy)]
pub struct Progress<'a> {
    pub done: usize,
    pub total: usize,
    pub case_id: &'a str,
    pub seconds: f64,
    pub elapsed: f64,
}

/// Options for a panel run.
pub struct RunOptions<'a> {
    /// Add each event's matching null.
    pub include_nulls: bool,
    pub artifacts: ArtifactPolicy,
    /// Directory for per-case artifacts. Required unless the policy is `None`.
    pub out_dir: Option<std::path::PathBuf>,
    /// The command line, saved so a failure can be rerun exactly.
    pub command: Option<String>,
    pub on_progress: Option<&'a (dyn Fn(Progress<'_>) + Sync)>,
}

impl Default for RunOptions<'_> {
    fn default() -> Self {
        Self {
            include_nulls: true,
            artifacts: ArtifactPolicy::None,
            out_dir: None,
            command: None,
            on_progress: None,
        }
    }
}

/// Runs cases against one scope, aligner, profile and seed.
///
/// Holding the aligner here keeps its loaded index and insert-size model for every
/// case. One case aligns on one thread, and cases run in parallel, so results do
/// not depend on worker count.
pub struct Harness<'a> {
    scope: &'a ScopedReference,
    aligner: &'a dyn Aligner,
    profile: SimProfile,
    rules: MatchRules,
    seed: u64,
}

impl<'a> Harness<'a> {
    pub fn new(
        scope: &'a ScopedReference,
        aligner: &'a dyn Aligner,
        profile: SimProfile,
        seed: u64,
    ) -> Result<Self> {
        profile.validate()?;
        Ok(Self {
            scope,
            aligner,
            profile,
            rules: MatchRules::default(),
            seed,
        })
    }

    pub fn with_rules(mut self, rules: MatchRules) -> Self {
        self.rules = rules;
        self
    }

    pub fn scope(&self) -> &ScopedReference {
        self.scope
    }

    pub fn profile(&self) -> &SimProfile {
        &self.profile
    }

    pub fn rules(&self) -> &MatchRules {
        &self.rules
    }

    pub fn aligner_identity(&self) -> AlignerIdentity {
        self.aligner.identity()
    }

    /// Simulate and align without calling. `Ok(Err(_))` is a skip.
    pub fn materialize(
        &self,
        case: &Case,
    ) -> Result<std::result::Result<Materialized, SkipReason>> {
        let mut timing = Timing::default();
        let t = Instant::now();
        let sim = match simulate(case, self.scope.reference(), &self.profile, self.seed)? {
            Ok(sim) => sim,
            Err(reason) => return Ok(Err(reason)),
        };
        timing.simulate = t.elapsed().as_secs_f64();

        let t = Instant::now();
        let records = self.aligner.align(&sim.fragments)?;
        timing.align = t.elapsed().as_secs_f64();

        let t = Instant::now();
        let alignments =
            AlignedSample::prepare(self.aligner.header(), records, self.profile.mate_tags)?;
        timing.prepare = t.elapsed().as_secs_f64();

        Ok(Ok(Materialized {
            sim,
            alignments,
            timing,
            library: self.profile.library_model(),
        }))
    }

    /// Run one case through `caller`.
    pub fn run_case(&self, case: &Case, caller: &dyn Caller) -> Result<CaseResult> {
        Ok(self
            .run_one(case, Subject::Caller(caller), &RunOptions::default())?
            .0)
    }

    /// Run cases through `caller` in parallel and collect a report.
    pub fn run_panel(
        &self,
        cases: &[Case],
        caller: &dyn Caller,
        options: &RunOptions<'_>,
    ) -> Result<PanelReport> {
        self.run_all(cases, Subject::Caller(caller), caller.name(), options)
    }

    /// Calibrate the harness: score the truth as if a caller had produced it. Every
    /// event must match and every null must be clean, or the evaluator is wrong.
    ///
    /// This is a harness method rather than a [`Caller`], because no `Caller` is
    /// allowed access to truth.
    pub fn run_oracle_panel(
        &self,
        cases: &[Case],
        options: &RunOptions<'_>,
    ) -> Result<PanelReport> {
        self.run_all(cases, Subject::Oracle, "oracle", options)
    }

    fn run_all(
        &self,
        cases: &[Case],
        subject: Subject<'_>,
        name: &str,
        options: &RunOptions<'_>,
    ) -> Result<PanelReport> {
        let expanded: Vec<Case> = cases
            .iter()
            .flat_map(|c| {
                let null = options.include_nulls.then(|| c.matching_null()).flatten();
                std::iter::once(c.clone()).chain(null)
            })
            .collect();

        let start = Instant::now();
        let done = AtomicUsize::new(0);
        let results: Result<Vec<CaseResult>> = expanded
            .par_iter()
            .map(|case| {
                let t = Instant::now();
                let (result, sample) = self.run_one(case, subject, options)?;
                if let (Some(sample), Some(dir)) = (&sample, &options.out_dir)
                    && options.artifacts.should_write(&result)
                {
                    let caller = match subject {
                        Subject::Caller(c) => Some(c),
                        Subject::Oracle => None,
                    };
                    write_case_artifacts(
                        dir,
                        self,
                        &result,
                        sample,
                        options.command.as_deref(),
                        caller,
                    )?;
                }
                let finished = done.fetch_add(1, Ordering::Relaxed) + 1;
                if let Some(report) = options.on_progress {
                    report(Progress {
                        done: finished,
                        total: expanded.len(),
                        case_id: &case.id,
                        seconds: t.elapsed().as_secs_f64(),
                        elapsed: start.elapsed().as_secs_f64(),
                    });
                }
                Ok(result)
            })
            .collect();

        let mut report = PanelReport::new(
            name,
            self.scope.id(),
            &self.profile,
            self.seed,
            self.aligner.identity(),
            results?,
            start.elapsed().as_secs_f64(),
        );
        report.match_rules = self.rules.clone();
        report.caller_parameters = match subject {
            Subject::Caller(c) => c.parameters(),
            Subject::Oracle => Default::default(),
        };
        Ok(report)
    }

    fn run_one(
        &self,
        case: &Case,
        subject: Subject<'_>,
        options: &RunOptions<'_>,
    ) -> Result<(CaseResult, Option<Materialized>)> {
        let m = match self.materialize(case)? {
            Ok(m) => m,
            Err(reason) => {
                let result = CaseResult {
                    case: case.clone(),
                    seed: self.seed,
                    status: CaseStatus::Skipped(reason),
                    calls: Vec::new(),
                    timing: Timing::default(),
                    fragments: 0,
                    records: 0,
                };
                return Ok((result, None));
            }
        };
        let result = self.call_and_evaluate(&m, subject)?;
        let keep = options.artifacts != ArtifactPolicy::None;
        Ok((result, keep.then_some(m)))
    }

    fn call_and_evaluate(&self, m: &Materialized, subject: Subject<'_>) -> Result<CaseResult> {
        score(m, subject, self.scope.reference(), &self.rules, m.timing)
    }
}

/// What produces calls. Private so truth never reaches a [`Caller`].
#[derive(Clone, Copy)]
enum Subject<'a> {
    Caller(&'a dyn Caller),
    Oracle,
}

fn oracle_output(case: &Case) -> CallerOutput {
    let calls = case
        .allele()
        .map(|a| Call {
            contig: a.contig.clone(),
            start: a.start,
            end: a.end,
            kind: match a.kind() {
                SvKind::Del => CallKind::Del,
                SvKind::Ins => CallKind::Ins,
                SvKind::Complex => CallKind::Other,
            },
            alt: Some(a.alt.clone()),
            inserted_len: (a.kind() == SvKind::Ins).then_some(a.alt.len() as u64),
            support: None,
            repeat_span_log_likelihood: None,
            alt_fit: None,
            filters: Vec::new(),
        })
        .into_iter()
        .collect();
    CallerOutput { calls, trace: None }
}

fn score(
    m: &Materialized,
    subject: Subject<'_>,
    reference: &crate::reference::Reference,
    rules: &MatchRules,
    mut timing: Timing,
) -> Result<CaseResult> {
    let case = &m.sim.case;
    let t = Instant::now();
    let output = match subject {
        Subject::Oracle => Ok(oracle_output(case)),
        Subject::Caller(caller) => caller.call(&m.input(reference)),
    };
    timing.call = t.elapsed().as_secs_f64();

    let base = |status, calls, timing| CaseResult {
        case: case.clone(),
        seed: m.sim.seed,
        status,
        calls,
        timing,
        fragments: m.sim.origins.len() as u32,
        records: m.alignments.len() as u32,
    };
    let output = match output {
        Ok(o) => o,
        Err(e) => {
            let status = CaseStatus::CallerFailed {
                message: e.to_string(),
            };
            return Ok(base(status, Vec::new(), timing));
        }
    };

    let t = Instant::now();
    let c = &m.sim.context;
    let context_seq = reference.fetch(&c.contig, c.start, c.end)?;
    let evaluation = evaluate(&EvalInput {
        truth: case.allele(),
        context: c,
        context_seq: &context_seq,
        truncated: m.sim.truncated,
        origins: &m.sim.origins,
        library: &m.library,
        alignments: &m.alignments,
        output: &output,
        rules,
    });
    timing.evaluate = t.elapsed().as_secs_f64();
    Ok(base(
        CaseStatus::Evaluated(Box::new(evaluation)),
        output.calls,
        timing,
    ))
}

impl Materialized {
    /// Exactly what a caller receives.
    pub fn input<'a>(&'a self, reference: &'a crate::reference::Reference) -> CallerInput<'a> {
        CallerInput {
            alignments: &self.alignments,
            reference,
            region: &self.sim.context,
            library: Some(&self.library),
        }
    }

    pub fn origins(&self) -> &[FragmentOrigin] {
        &self.sim.origins
    }

    pub fn context(&self) -> &Region {
        &self.sim.context
    }

    /// Rebuild from saved parts, for replay without an aligner or index.
    pub(crate) fn from_saved(
        sim: SimulatedCase,
        alignments: AlignedSample,
        profile: &SimProfile,
    ) -> Self {
        Self {
            sim,
            alignments,
            timing: Timing::default(),
            library: profile.library_model(),
        }
    }

    /// Run `caller` and evaluate, as a panel would.
    pub fn evaluate_with(
        &self,
        caller: &dyn Caller,
        reference: &crate::reference::Reference,
        rules: &MatchRules,
    ) -> Result<CaseResult> {
        score(self, Subject::Caller(caller), reference, rules, self.timing)
    }
}
