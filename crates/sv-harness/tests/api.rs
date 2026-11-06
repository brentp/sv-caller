//! The public API works with any `Aligner` and `Caller`, with no C++.

use std::collections::HashSet;

use sv_harness::bam::{FLAG_PAIRED, FLAG_READ1, FLAG_READ2, FLAG_UNMAPPED};
use sv_harness::rng::Stream;
use sv_harness::sim::SimFragment;
use sv_harness::{
    Aligner, AlignerIdentity, Allele, BamHeader, Call, CallKind, Caller, CallerError, CallerInput,
    CallerOutput, Case, CaseStatus, Harness, HeaderContig, Outcome, RecordBuilder, Reference,
    Result, RunOptions, ScopeSpec, ScopedReference, SimProfile,
};

/// Leaves every read unmapped, the way a real mapper might in a hostile region.
struct UnmappingAligner;

impl Aligner for UnmappingAligner {
    fn identity(&self) -> AlignerIdentity {
        AlignerIdentity {
            name: "unmapping".into(),
            version: "0".into(),
            options: String::new(),
            insert_model: None,
        }
    }

    fn header(&self) -> BamHeader {
        BamHeader::for_simulation(
            vec![HeaderContig {
                name: "c".into(),
                len: 40_000,
            }],
            "unmapping",
        )
    }

    fn align(&self, fragments: &[SimFragment]) -> Result<Vec<Vec<u8>>> {
        let mut out = Vec::new();
        for f in fragments {
            for read in [FLAG_READ1, FLAG_READ2] {
                let flag = FLAG_PAIRED | FLAG_UNMAPPED | read;
                let mut r = RecordBuilder::new(&f.qname, flag, -1, -1, &[]);
                r.seq.clone_from(&f.seq1);
                out.push(r.build());
            }
        }
        Ok(out)
    }
}

/// Records what it saw: the only input a caller gets is the input type.
struct Spy {
    claim_truth: Option<Call>,
}

impl Caller for Spy {
    fn name(&self) -> &str {
        "spy"
    }
    fn call(&self, input: &CallerInput<'_>) -> std::result::Result<CallerOutput, CallerError> {
        let names: HashSet<&[u8]> = input.alignments.records().map(|r| r.qname()).collect();
        assert!(!names.is_empty());
        // Names carry no event information.
        for n in names {
            let text = String::from_utf8_lossy(n);
            assert!(!text.contains("DEL") && !text.contains("20000"), "{text}");
        }
        // The region is the broad context, not the event.
        assert!(input.region.len() > 10_000);
        assert!(input.library.is_some());
        Ok(CallerOutput {
            calls: self.claim_truth.clone().into_iter().collect(),
            trace: None,
        })
    }
}

struct FailingCaller;

impl Caller for FailingCaller {
    fn name(&self) -> &str {
        "failing"
    }
    fn call(&self, _: &CallerInput<'_>) -> std::result::Result<CallerOutput, CallerError> {
        Err("boom".into())
    }
}

fn scope(dir: &std::path::Path) -> ScopedReference {
    let mut s = Stream::new("api", 0, "seq");
    let seq: Vec<u8> = (0..40_000).map(|_| s.base()).collect();
    let fasta = dir.join("api.fa");
    let mut text = String::from(">c\n");
    for line in seq.chunks(60) {
        text += std::str::from_utf8(line).unwrap();
        text.push('\n');
    }
    std::fs::write(&fasta, text).unwrap();
    std::fs::write(dir.join("api.fa.fai"), "c\t40000\t3\t60\t61\n").unwrap();
    let source = Reference::open(&fasta).unwrap();
    ScopedReference::prepare(&source, ScopeSpec::Contigs(vec!["c".into()]), dir.join("w")).unwrap()
}

fn profile() -> SimProfile {
    SimProfile {
        flank: 8_000,
        ..SimProfile::default()
    }
}

#[test]
fn lost_alignments_are_blamed_on_the_aligner_not_the_caller() {
    let dir = tempfile::tempdir().unwrap();
    let s = scope(dir.path());
    let h = Harness::new(&s, &UnmappingAligner, profile(), 1).unwrap();
    let case = Case::inline(Allele::deletion("c", 20_000, 500));
    let r = h.run_case(&case, &Spy { claim_truth: None }).unwrap();
    let CaseStatus::Evaluated(e) = r.status else {
        panic!("{:?}", r.status);
    };
    assert_eq!(e.outcome, Some(Outcome::AlignerLostFragments));
    assert!(e.funnel.simulated > 10);
    assert_eq!(e.funnel.aligned_near_origin, 0);
}

#[test]
fn a_correct_call_matches_even_with_lost_alignments() {
    let dir = tempfile::tempdir().unwrap();
    let s = scope(dir.path());
    let h = Harness::new(&s, &UnmappingAligner, profile(), 1).unwrap();
    let case = Case::inline(Allele::deletion("c", 20_000, 500));
    let spy = Spy {
        claim_truth: Some(Call {
            contig: "c".into(),
            start: 20_000,
            end: 20_500,
            kind: CallKind::Del,
            alt: None,
            inserted_len: None,
            support: Some(9),
            repeat_span_log_likelihood: None,
            alt_fit: None,
            filters: vec![],
        }),
    };
    let r = h.run_case(&case, &spy).unwrap();
    assert_eq!(r.evaluation().unwrap().outcome, Some(Outcome::Matched));
    assert!(!r.is_failure());
}

#[test]
fn a_caller_failure_is_reported_and_does_not_stop_the_panel() {
    let dir = tempfile::tempdir().unwrap();
    let s = scope(dir.path());
    let h = Harness::new(&s, &UnmappingAligner, profile(), 1).unwrap();
    let cases = [
        Case::inline(Allele::deletion("c", 20_000, 500)),
        Case::inline(Allele::deletion("c", 22_000, 500)),
    ];
    let report = h
        .run_panel(&cases, &FailingCaller, &RunOptions::default())
        .unwrap();
    assert_eq!(report.results.len(), 4, "two events and their nulls");
    assert_eq!(report.summary().caller_failures, 4);
    assert!(report.has_failures());
}

#[test]
fn skips_appear_in_the_report_and_are_not_passes_or_failures() {
    let dir = tempfile::tempdir().unwrap();
    let s = scope(dir.path());
    let h = Harness::new(&s, &UnmappingAligner, profile(), 1).unwrap();
    let cases = [Case::inline(Allele::deletion("elsewhere", 20_000, 500))];
    let report = h
        .run_panel(&cases, &FailingCaller, &RunOptions::default())
        .unwrap();
    let summary = report.summary();
    assert_eq!(summary.skipped.get("contig_out_of_scope"), Some(&2));
    assert_eq!(summary.events, 0);
    assert!(!report.has_failures());
    assert!(report.render().contains("contig_out_of_scope"));
}

#[test]
fn reports_serialize_for_agents() {
    let dir = tempfile::tempdir().unwrap();
    let s = scope(dir.path());
    let h = Harness::new(&s, &UnmappingAligner, profile(), 1).unwrap();
    let cases = [Case::inline(Allele::insertion("c", 20_000, vec![b'A'; 80]))];
    let report = h
        .run_panel(&cases, &Spy { claim_truth: None }, &RunOptions::default())
        .unwrap();
    let text = serde_json::to_string(&report).unwrap();
    assert!(
        text.contains("aligner_lost_fragments") || text.contains("AlignerLost"),
        "{text:.300}"
    );
    let back: sv_harness::PanelReport = serde_json::from_str(&text).unwrap();
    assert_eq!(back.results.len(), report.results.len());
    assert!(report.render().contains("scope api.c."));
}

fn comparison_baseline(dir: &std::path::Path) -> sv_harness::PanelReport {
    let s = scope(dir);
    let h = Harness::new(&s, &UnmappingAligner, profile(), 1).unwrap();
    let case = Case::inline(Allele::insertion("c", 20_000, vec![b'A'; 80]));
    h.run_panel(
        &[case],
        &Spy {
            claim_truth: Some(Call {
                contig: "c".into(),
                start: 20_000,
                end: 20_000,
                kind: CallKind::Ins,
                alt: Some(vec![b'A'; 80]),
                inserted_len: Some(80),
                support: Some(9),
                repeat_span_log_likelihood: None,
                alt_fit: None,
                filters: vec![],
            }),
        },
        &RunOptions::default(),
    )
    .unwrap()
}

#[test]
fn comparison_keeps_failed_and_missing_cases_in_the_baseline_denominator() {
    let dir = tempfile::tempdir().unwrap();
    let baseline = comparison_baseline(dir.path());
    assert_eq!(baseline.summary().outcomes.get("matched"), Some(&1));
    let mut next = baseline.clone();
    let event = next.results.iter_mut().find(|c| !c.case.is_null()).unwrap();
    event.status = CaseStatus::CallerFailed {
        message: "boom".into(),
    };
    assert!(baseline.same_panel(&next));
    let comparison = baseline.compare(&next);
    assert_eq!(comparison.baseline_matches, 1);
    assert_eq!(comparison.retained_matches, 0);
    assert_eq!(comparison.lost.len(), 1);
    assert_eq!(comparison.missed_outcomes.get("caller_failed"), Some(&1));
    next.results.retain(|c| c.case.is_null());
    assert!(!baseline.same_panel(&next));
    let comparison = baseline.compare(&next);
    assert_eq!(comparison.baseline_matches, 1);
    assert_eq!(comparison.retained_matches, 0);
    assert_eq!(comparison.missing_from_new, 1);
    assert_eq!(comparison.missed_outcomes.get("missing_case"), Some(&1));
}

#[test]
fn comparison_reports_length_resolution_and_checks_experiment_inputs() {
    let dir = tempfile::tempdir().unwrap();
    let baseline = comparison_baseline(dir.path());
    let mut next = baseline.clone();
    let event = next.results.iter_mut().find(|c| !c.case.is_null()).unwrap();
    let CaseStatus::Evaluated(e) = &mut event.status else {
        unreachable!()
    };
    e.match_class = Some(sv_harness::MatchClass::LengthUnknown);
    let comparison = baseline.compare(&next);
    assert_eq!(
        (comparison.retained_matches, comparison.baseline_matches),
        (1, 1)
    );
    assert_eq!(
        (
            comparison.retained_resolved_matches,
            comparison.baseline_resolved_matches
        ),
        (0, 1)
    );
    assert_eq!(
        (
            comparison.retained_benchmark_matches,
            comparison.baseline_benchmark_matches
        ),
        (1, 1)
    );
    assert!(baseline.same_panel(&next));
    next.results.reverse();
    assert!(
        baseline.same_panel(&next),
        "case ordering does not change a panel"
    );
    next.results[0].seed += 1;
    assert!(!baseline.same_panel(&next));
    next = baseline.clone();
    next.profile.depth += 1.0;
    assert!(!baseline.same_panel(&next));
    next = baseline.clone();
    next.aligner.version.push('x');
    assert!(!baseline.same_panel(&next));
    next = baseline.clone();
    next.match_rules.breakpoint_tolerance = 2;
    assert!(!baseline.same_panel(&next));
    next = baseline.clone();
    next.match_rules.signal_min_indel = 20;
    assert!(
        baseline.same_panel(&next),
        "diagnostic minima do not change primary matching"
    );
    next = baseline.clone();
    next.results.push(next.results[0].clone());
    assert!(
        !baseline.same_panel(&next),
        "duplicate IDs cannot hide a missing case"
    );
}

#[test]
#[cfg(all(feature = "bwa", feature = "production"))]
fn comparison_cli_enforces_recall_and_writes_the_work_queue() {
    let dir = tempfile::tempdir().unwrap();
    let baseline = comparison_baseline(dir.path());
    let mut next = baseline.clone();
    next.results
        .iter_mut()
        .find(|c| !c.case.is_null())
        .unwrap()
        .status = CaseStatus::CallerFailed {
        message: "boom".into(),
    };
    let base_path = dir.path().join("base.json");
    let next_path = dir.path().join("next.json");
    let json_path = dir.path().join("comparison.json");
    serde_json::to_writer(std::fs::File::create(&base_path).unwrap(), &baseline).unwrap();
    let check = |next: &sv_harness::PanelReport, target: &str| {
        serde_json::to_writer(std::fs::File::create(&next_path).unwrap(), next).unwrap();
        std::process::Command::new(env!("CARGO_BIN_EXE_sv-harness"))
            .arg("compare")
            .arg(&base_path)
            .arg(&next_path)
            .args(["--require-baseline-recall", target, "--show", "0", "--json"])
            .arg(&json_path)
            .output()
            .unwrap()
    };
    assert_eq!(check(&next, "0.99").status.code(), Some(1));
    let queue: sv_harness::Comparison =
        serde_json::from_reader(std::fs::File::open(&json_path).unwrap()).unwrap();
    assert_eq!(queue.lost.len(), 1);
    assert_eq!(queue.missed_outcomes.get("caller_failed"), Some(&1));
    assert!(check(&baseline, "0.99").status.success());
    assert_eq!(check(&baseline, "NaN").status.code(), Some(2));
    assert_eq!(check(&baseline, "1.1").status.code(), Some(2));
    next.profile.depth += 1.0;
    assert_eq!(check(&next, "0.99").status.code(), Some(2));
}

#[test]
fn specificity_and_precision_keep_window_and_call_denominators_distinct() {
    let mut summary = sv_harness::PanelSummary {
        nulls: 10,
        nulls_with_calls: 1,
        extra_in_nulls: 3,
        extra_in_events: 2,
        ..sv_harness::PanelSummary::default()
    };
    summary.outcomes.insert("matched".to_owned(), 5);
    assert_eq!(summary.null_false_positive_rate(), Some(0.1));
    assert_eq!(summary.null_specificity(), Some(0.9));
    assert_eq!(summary.scored_precision(), Some(0.5));
    let empty = sv_harness::PanelSummary::default();
    assert_eq!(empty.null_false_positive_rate(), None);
    assert_eq!(empty.scored_precision(), None);
}

#[test]
fn legacy_reports_default_to_original_matching_rules() {
    let dir = tempfile::tempdir().unwrap();
    let report = comparison_baseline(dir.path());
    let mut legacy = serde_json::to_value(&report).unwrap();
    legacy.as_object_mut().unwrap().remove("match_rules");
    let loaded: sv_harness::PanelReport = serde_json::from_value(legacy).unwrap();
    assert!(loaded.same_panel(&report));
    assert_eq!(loaded.match_rules.breakpoint_tolerance, 10);
}

#[test]
#[cfg(all(feature = "bwa", feature = "production"))]
fn small_variant_cli_rejects_a_zero_minimum_before_loading_inputs() {
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_sv-harness"))
        .args([
            "run",
            "--reference",
            "unused.fa",
            "--generate",
            "DEL",
            "--min-sv-len",
            "0",
        ])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&output.stderr).contains("invalid value"));
}

#[test]
fn caller_parameters_persist_in_reports_and_saved_cases_without_changing_match_rules() {
    struct ConfiguredCaller;
    impl Caller for ConfiguredCaller {
        fn name(&self) -> &str {
            "settings-fixture"
        }
        fn parameters(&self) -> std::collections::BTreeMap<String, String> {
            std::collections::BTreeMap::from([("repeat_threshold".to_owned(), "-1.25".to_owned())])
        }
        fn call(&self, _input: &CallerInput<'_>) -> std::result::Result<CallerOutput, CallerError> {
            Ok(CallerOutput::default())
        }
    }
    let dir = tempfile::tempdir().unwrap();
    let s = scope(dir.path());
    let h = Harness::new(&s, &UnmappingAligner, profile(), 7).unwrap();
    let case = Case::inline(Allele::deletion("c", 20000, 500));
    let artifacts = dir.path().join("artifacts");
    let report = h
        .run_panel(
            &[case],
            &ConfiguredCaller,
            &RunOptions {
                include_nulls: false,
                artifacts: sv_harness::ArtifactPolicy::All,
                out_dir: Some(artifacts.clone()),
                ..RunOptions::default()
            },
        )
        .unwrap();
    assert_eq!(report.caller_parameters, ConfiguredCaller.parameters());
    assert_eq!(report.match_rules, *h.rules());
    let case_dir = std::fs::read_dir(&artifacts)
        .unwrap()
        .next()
        .unwrap()
        .unwrap()
        .path();
    let saved = sv_harness::SavedCase::load(case_dir).unwrap();
    assert_eq!(saved.manifest.caller_name, "settings-fixture");
    assert_eq!(
        saved.manifest.caller_parameters,
        ConfiguredCaller.parameters()
    );
    let mut legacy = serde_json::to_value(&report).unwrap();
    legacy.as_object_mut().unwrap().remove("caller_parameters");
    let loaded: sv_harness::PanelReport = serde_json::from_value(legacy).unwrap();
    assert!(loaded.caller_parameters.is_empty());
    assert!(loaded.same_panel(&report));
}

#[test]
fn repeat_span_scores_are_optional_and_do_not_change_harness_pass_status() {
    let mut call: Call = serde_json::from_value(serde_json::json!({
        "contig": "c", "start": 1000, "end": 1060, "kind": "DEL",
        "inserted_len": null, "support": 3, "filters": []
    }))
    .unwrap();
    assert_eq!(call.repeat_span_log_likelihood, None);
    call.repeat_span_log_likelihood = Some(-2.5);
    let loaded: Call = serde_json::from_value(serde_json::to_value(&call).unwrap()).unwrap();
    assert_eq!(loaded.repeat_span_log_likelihood, Some(-2.5));
    assert!(loaded.is_pass());
    call.filters.push("LowRepeatSpanEvidence".to_owned());
    assert!(!call.is_pass());
}
