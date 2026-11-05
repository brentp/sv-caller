//! End-to-end checks through the real aligner, on a small synthetic reference.
//!
//! These need the `bwa-mem3` CLI to build an index: set `BWA_MEM3_BIN`, or have it
//! at `.sv-harness/tools/bin/bwa-mem3`. Set `SV_HARNESS_SKIP_ALIGNER=1` to skip
//! them explicitly; a missing CLI is otherwise a failure, not a silent pass.
#![cfg(feature = "bwa")]

use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::OnceLock;

use sv_harness::bam::FLAG_READ1;
use sv_harness::rng::Stream;
use sv_harness::{
    AlignedSample, Allele, ArtifactPolicy, BwaMem3Aligner, BwaOptions, Case, CaseStatus,
    GeneratorConfig, Harness, InsertMode, MateTags, NaiveCigarCaller, NullCaller, Outcome,
    Reference, RunOptions, SavedCase, ScopeSpec, ScopedReference, SimProfile, SvKind,
    generate_cases,
};

const CONTIG_LEN: usize = 400_000;

struct Fixture {
    _dir: tempfile::TempDir,
    scope: ScopedReference,
}

fn bwa_bin() -> Option<PathBuf> {
    if let Some(p) = std::env::var_os("BWA_MEM3_BIN") {
        return Some(PathBuf::from(p));
    }
    let root =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../.sv-harness/tools/bin/bwa-mem3");
    root.exists().then_some(root)
}

fn skip() -> bool {
    std::env::var_os("SV_HARNESS_SKIP_ALIGNER").is_some()
}

fn fixture() -> &'static Fixture {
    static F: OnceLock<Fixture> = OnceLock::new();
    F.get_or_init(|| {
        let bin = bwa_bin().expect(
            "bwa-mem3 CLI not found: set BWA_MEM3_BIN, or SV_HARNESS_SKIP_ALIGNER=1 to skip",
        );
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("synthetic.fa");
        let mut text = String::new();
        let mut fai = String::new();
        let mut offset = 0u64;
        for name in ["c1", "c2"] {
            let mut s = Stream::new(name, 0, "contig");
            let seq: Vec<u8> = (0..CONTIG_LEN).map(|_| s.base()).collect();
            let head = format!(">{name}\n");
            offset += head.len() as u64;
            fai += &format!("{name}\t{CONTIG_LEN}\t{offset}\t60\t61\n");
            text += &head;
            for line in seq.chunks(60) {
                text += std::str::from_utf8(line).unwrap();
                text.push('\n');
                offset += line.len() as u64 + 1;
            }
        }
        std::fs::write(&fasta, text).unwrap();
        std::fs::write(dir.path().join("synthetic.fa.fai"), fai).unwrap();
        let source = Reference::open(&fasta).unwrap();
        let scope =
            ScopedReference::prepare(&source, ScopeSpec::All, dir.path().join("work")).unwrap();
        scope.build_index(&bin).unwrap();
        Fixture { _dir: dir, scope }
    })
}

fn profile() -> SimProfile {
    SimProfile {
        flank: 3_000,
        ..SimProfile::default()
    }
}

fn panel(scope: &ScopedReference, count: usize) -> Vec<Case> {
    let config = GeneratorConfig {
        kinds: vec![SvKind::Del, SvKind::Ins],
        min_size: 60,
        max_size: 2_000,
        count,
        seed: 11,
        insert_mode: InsertMode::Random,
    };
    generate_cases(&config, scope.reference(), &profile()).unwrap()
}

#[test]
fn oracle_matches_everything_and_nulls_are_clean() {
    if skip() {
        return;
    }
    let f = fixture();
    let aligner = BwaMem3Aligner::open(&f.scope, &profile(), BwaOptions::default()).unwrap();
    let harness = Harness::new(&f.scope, &aligner, profile(), 7).unwrap();
    let report = harness
        .run_oracle_panel(&panel(&f.scope, 20), &RunOptions::default())
        .unwrap();
    let s = report.summary();
    assert_eq!(s.events, 20);
    assert_eq!(s.nulls, 20);
    assert_eq!(s.outcomes.get("matched"), Some(&20), "{:?}", s.outcomes);
    assert_eq!(s.extra_in_nulls, 0);
    assert_eq!(s.extra_in_events, 0);
    assert!(!report.has_failures());
}

#[test]
fn null_caller_scores_zero_and_blames_the_right_stage() {
    if skip() {
        return;
    }
    let f = fixture();
    let aligner = BwaMem3Aligner::open(&f.scope, &profile(), BwaOptions::default()).unwrap();
    let harness = Harness::new(&f.scope, &aligner, profile(), 7).unwrap();
    let report = harness
        .run_panel(&panel(&f.scope, 10), &NullCaller, &RunOptions::default())
        .unwrap();
    let s = report.summary();
    assert_eq!(s.outcomes.get("matched"), None);
    assert_eq!(s.extra_in_events + s.extra_in_nulls, 0);
    // Events in unique sequence have aligner signal, but nothing was extracted.
    assert_eq!(
        s.outcomes.get("not_observed"),
        Some(&10),
        "{:?}",
        s.outcomes
    );
    assert!(report.has_failures());
}

#[test]
fn clean_unique_sequence_gives_aligned_informative_fragments_with_signal() {
    if skip() {
        return;
    }
    let f = fixture();
    let p = profile();
    let aligner = BwaMem3Aligner::open(&f.scope, &p, BwaOptions::default()).unwrap();
    let harness = Harness::new(&f.scope, &aligner, p, 3).unwrap();
    let case = Case::inline(Allele::deletion("c1", 200_000, 800));
    let r = harness.run_case(&case, &NullCaller).unwrap();
    let CaseStatus::Evaluated(e) = &r.status else {
        panic!("{:?}", r.status);
    };
    assert_eq!(e.outcome, Some(Outcome::NotObserved));
    // 15x carrying haplotype, about 350 bp per fragment and 300 bases per pair:
    // about 17 fragments cross one breakpoint.
    assert!((8..=35).contains(&e.funnel.simulated), "{:?}", e.funnel);
    let aligned = f64::from(e.funnel.aligned_near_origin) / f64::from(e.funnel.simulated);
    assert!(aligned > 0.95, "{:?}", e.funnel);
    assert!(e.alignment.informative.discordant >= 4, "{:?}", e.alignment);
    assert!(e.alignment.informative.clip >= 3, "{:?}", e.alignment);
    // Nearly every background fragment in unique sequence aligns where it came from.
    let b = e.alignment.background;
    assert!(
        f64::from(b.mismapped) / f64::from(b.fragments) < 0.01,
        "{b:?}"
    );
}

#[test]
fn results_do_not_depend_on_worker_count_or_panel_contents() {
    if skip() {
        return;
    }
    let f = fixture();
    let aligner = BwaMem3Aligner::open(&f.scope, &profile(), BwaOptions::default()).unwrap();
    let harness = Harness::new(&f.scope, &aligner, profile(), 7).unwrap();
    let cases = panel(&f.scope, 8);

    let run = |threads: usize, cases: &[Case]| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| {
            let options = RunOptions {
                include_nulls: false,
                ..RunOptions::default()
            };
            harness
                .run_panel(cases, &NaiveCigarCaller::default(), &options)
                .unwrap()
                .results
        })
    };
    let strip = |mut r: sv_harness::CaseResult| {
        r.timing = sv_harness::Timing::default();
        r
    };
    let one: Vec<_> = run(1, &cases).into_iter().map(strip).collect();
    let four: Vec<_> = run(4, &cases).into_iter().map(strip).collect();
    assert_eq!(one, four, "worker count changed results");

    // A case's alignments must not change when it runs in a different panel.
    let alone: Vec<_> = run(2, &cases[3..4]).into_iter().map(strip).collect();
    assert_eq!(alone[0], one[3], "panel contents changed a case");

    // Identical alignments, byte for byte, across two runs.
    let bytes = |c: &Case| {
        harness
            .materialize(c)
            .unwrap()
            .unwrap()
            .alignments
            .to_bam_bytes()
    };
    assert_eq!(bytes(&cases[0]), bytes(&cases[0]));
}

#[test]
fn saved_failures_replay_without_an_aligner_and_the_bam_is_valid() {
    if skip() {
        return;
    }
    let f = fixture();
    let aligner = BwaMem3Aligner::open(&f.scope, &profile(), BwaOptions::default()).unwrap();
    let harness = Harness::new(&f.scope, &aligner, profile(), 7).unwrap();
    let out = tempfile::tempdir().unwrap();
    // A large insertion cannot appear as a CIGAR operation, so this caller misses it.
    let case = sv_harness::inline_case(
        sv_harness::InlineEvent::RandomInsertion {
            contig: "c1".into(),
            pos: 100_000,
            len: 1_000,
        },
        1,
    );
    let options = RunOptions {
        include_nulls: false,
        artifacts: ArtifactPolicy::Failures,
        out_dir: Some(out.path().to_owned()),
        command: Some("test".into()),
        ..RunOptions::default()
    };
    let caller = NaiveCigarCaller::default();
    let report = harness
        .run_panel(std::slice::from_ref(&case), &caller, &options)
        .unwrap();
    assert!(report.has_failures());
    let original = &report.results[0];

    let dir = out.path().join(&case.id);
    for file in [
        "case.json",
        "origins.json",
        "result.json",
        "reads.bam",
        "calls.vcf",
    ] {
        assert!(dir.join(file).is_file(), "missing {file}");
    }

    // Replay uses the saved BAM only.
    let saved = SavedCase::load(&dir).unwrap();
    let replayed = saved.replay(&caller, f.scope.reference()).unwrap();
    assert_eq!(replayed.status, original.status);
    assert_eq!(replayed.calls, original.calls);

    // Decoding the file gives the same records as the in-memory path.
    let again = harness.materialize(&case).unwrap().unwrap();
    assert_eq!(
        AlignedSample::read_bam_file(dir.join("reads.bam")).unwrap(),
        again.alignments
    );

    // A different reference is refused rather than silently evaluated.
    let other_dir = tempfile::tempdir().unwrap();
    let other = other_dir.path().join("o.fa");
    std::fs::write(&other, ">x\nACGT\n").unwrap();
    std::fs::write(other_dir.path().join("o.fa.fai"), "x\t4\t3\t4\t5\n").unwrap();
    assert!(
        saved
            .replay(&caller, &Reference::open(&other).unwrap())
            .is_err()
    );

    // Another tool accepts the BAM, when available.
    if let Ok(o) = std::process::Command::new("samtools")
        .arg("quickcheck")
        .arg(dir.join("reads.bam"))
        .output()
    {
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    }
}

#[test]
fn reported_tags_are_what_the_design_assumes() {
    if skip() {
        return;
    }
    let f = fixture();
    let mut p = profile();
    let aligner = BwaMem3Aligner::open(&f.scope, &p, BwaOptions::default()).unwrap();
    let case = Case::inline(Allele::deletion("c1", 200_000, 800));
    p.mate_tags = MateTags::Absent;
    let absent = Harness::new(&f.scope, &aligner, p.clone(), 3)
        .unwrap()
        .materialize(&case)
        .unwrap()
        .unwrap();
    assert!(
        absent
            .alignments
            .records()
            .all(|r| r.tag_str(b"RG") == Some("sim"))
    );
    assert!(
        absent.alignments.records().any(|r| r.has_tag(b"SA")),
        "splits carry SA"
    );
    assert!(absent.alignments.records().all(|r| !r.has_tag(b"MQ")));
    // Coordinates are sorted, with unplaced records last.
    let keys: Vec<_> = absent
        .alignments
        .records()
        .map(|r| (r.ref_id() < 0, r.ref_id(), r.pos()))
        .collect();
    assert!(keys.windows(2).all(|w| w[0] <= w[1]));
    // Qualities reach the record as Phred 27, not ASCII.
    let r = absent.alignments.records().next().unwrap();
    assert_eq!(r.qual()[0], 27);

    // The default keeps the tags, and they must describe the mate's actual record.
    p.mate_tags = SimProfile::default().mate_tags;
    assert_eq!(p.mate_tags, MateTags::Filled);
    let filled = Harness::new(&f.scope, &aligner, p, 3)
        .unwrap()
        .materialize(&case)
        .unwrap()
        .unwrap();
    let primaries: HashMap<(Vec<u8>, bool), (u8, String)> = filled
        .alignments
        .records()
        .filter(|r| r.is_primary() && r.is_mapped())
        .map(|r| {
            (
                (r.qname().to_vec(), r.has_flag(FLAG_READ1)),
                (r.mapq(), r.cigar_string()),
            )
        })
        .collect();
    let mut checked = 0;
    for r in filled.alignments.records().filter(|r| r.is_primary()) {
        let mate = (r.qname().to_vec(), !r.has_flag(FLAG_READ1));
        if let Some((mapq, cigar)) = primaries.get(&mate) {
            assert_eq!(r.mate_mapq(), Some(*mapq), "MQ is wrong");
            assert_eq!(r.mate_cigar(), Some(cigar.as_str()), "MC is wrong");
            checked += 1;
        }
    }
    assert!(checked > 500, "{checked}");
}
