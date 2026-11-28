//! Command line for the harness. All behavior lives in the library.

use std::collections::BTreeSet;
use std::path::PathBuf;
use std::process::ExitCode;
use std::sync::Mutex;
use std::time::Instant;

use clap::{Args, Parser, Subcommand, ValueEnum};
use rayon::prelude::*;
use sv_harness::external::{alignment_digest, name_tag_of};
use sv_harness::{
    Allocation, ArtifactPolicy, BATCH_MANIFEST, BatchEntry, BwaMem3Aligner, BwaOptions, Caller,
    Case, CatalogFilter, FragmentModel, GeneratorConfig, Harness, InsertMode, MateTags,
    NaiveCigarCaller, NullCaller, PanelReport, Reference, Region, Regions, RunOptions, SavedCase,
    ScopeSpec, ScopedReference, Selection, SimProfile, SiteCatalog, SvKind, VcfCaller,
    assign_batches, generate_cases, inline_case, parse_inline, write_manifest,
};

#[derive(Parser)]
#[command(
    name = "sv-harness",
    about = "Rapidly generate and test SVs and non-SVs"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Create a scope's FASTA and build its index with the bwa-mem3 CLI.
    Setup(SetupArgs),
    /// Simulate, align, call and evaluate.
    Run(Box<RunArgs>),
    /// Rerun a caller on a saved case, with no aligner or index.
    Replay(ReplayArgs),
    /// Compare two saved reports of the same panel.
    Compare(CompareArgs),
}

#[derive(Args)]
struct ScopeArgs {
    /// Indexed FASTA.
    #[arg(long)]
    reference: PathBuf,
    /// `chr19`, `chr19,chr22`, `each` (one index at a time) or `all`.
    #[arg(long, default_value = "chr19")]
    contigs: String,
    /// Where scope FASTAs and indexes live.
    #[arg(long, default_value = ".sv-harness")]
    work_dir: PathBuf,
}

#[derive(Args)]
struct SetupArgs {
    #[command(flatten)]
    scope: ScopeArgs,
    /// The bwa-mem3 CLI.
    #[arg(long, env = "BWA_MEM3_BIN", default_value = "bwa-mem3")]
    bwa_mem3: PathBuf,
}

#[derive(Clone, Copy, ValueEnum)]
enum CallerName {
    Null,
    Oracle,
    NaiveCigar,
    /// Another tool's calls on exported batches: see `--vcf-dir`.
    Vcf,
}

#[derive(Clone, Copy, ValueEnum)]
enum ArtifactArg {
    None,
    Failures,
    All,
}

#[derive(Clone, Copy, ValueEnum)]
enum InsertArg {
    Random,
    Copy,
}

#[derive(Clone, Copy, ValueEnum)]
enum AllocationArg {
    Auto,
    Balanced,
    Proportional,
}

#[derive(Clone, Copy, ValueEnum)]
enum MateTagArg {
    Absent,
    Filled,
}

#[derive(Args)]
struct RunArgs {
    #[command(flatten)]
    scope: ScopeArgs,
    #[arg(long, default_value_t = 7)]
    seed: u64,
    /// Which caller to run.
    #[arg(long, value_enum, default_value = "vcf")]
    caller: CallerName,
    /// Minimum net SV size; diagnostics use the same indel minimum.
    #[arg(long, default_value_t = 50, value_parser = clap::value_parser!(u32).range(1..))]
    min_sv_len: u32,

    /// Absolute breakpoint tolerance for evaluation; use 2 for the 20-49bp lane.
    #[arg(long, default_value_t = 10)]
    breakpoint_tolerance: u64,

    /// Known sites from a VCF.
    #[arg(long, conflicts_with_all = ["event", "generate"])]
    sites: Option<PathBuf>,
    /// One known site by its ID.
    #[arg(long, requires = "sites")]
    site_id: Option<String>,
    /// Keep sites inside these regions, such as benchmark regions.
    #[arg(long, requires = "sites")]
    regions: Option<PathBuf>,
    /// Inline events: `DEL:chr19:1000000:500`, `INS:chr19:1000000:300` (random bases)
    /// or `INS:chr19:1000000:ACGT`.
    #[arg(long, value_delimiter = ',', conflicts_with = "generate")]
    event: Vec<String>,
    /// Generate events of these types: `DEL`, `INS`.
    #[arg(long, value_delimiter = ',')]
    generate: Vec<String>,
    /// How generated insertions get their bases.
    #[arg(long, value_enum, default_value = "random")]
    insert: InsertArg,
    /// Size range, such as `50-5000`.
    #[arg(long)]
    sizes: Option<String>,
    /// How many cases to generate or select.
    #[arg(long)]
    cases: Option<usize>,
    /// Only these types from `--sites`. A duplication counts as `INS`.
    #[arg(long, value_delimiter = ',')]
    kinds: Vec<String>,
    /// Only these symbolic classes from a gnomAD-style `--sites` VCF, such as
    /// `DEL,DUP,INS,INS:ME:ALU,INS:ME:SVA,INS:ME:LINE1`.
    #[arg(long, value_delimiter = ',')]
    classes: Vec<String>,
    /// How `--cases` is shared among types and sizes. `auto` is proportional to the
    /// catalog (every stratum keeping at least two) for symbolic catalogs and
    /// balanced otherwise.
    #[arg(long, value_enum, default_value = "auto")]
    allocation: AllocationArg,

    #[arg(long, default_value_t = 30.0)]
    depth: f64,
    #[arg(long, default_value_t = 150)]
    read_length: u32,
    #[arg(long, default_value_t = 350)]
    insert_median: u32,
    #[arg(long, default_value_t = 50.0)]
    insert_sigma: f64,
    /// Per-base substitution rate.
    #[arg(long, default_value_t = 0.002)]
    base_error: f64,
    /// Probability per reference base of a phased heterozygous background SNP.
    #[arg(long, default_value_t = 0.0)]
    background_snp_rate: f64,
    /// Per-reference-base rate of phased heterozygous 1–5 bp background indels.
    #[arg(long, default_value_t = 0.0)]
    background_indel_rate: f64,
    #[arg(long, default_value_t = 5000)]
    flank: u32,
    #[arg(long, value_enum, default_value = "filled")]
    mate_tags: MateTagArg,
    /// Soft-clip supplementary alignments (`bwa mem -Y`).
    #[arg(long)]
    soft_clip_supplementary: bool,

    /// Skip each event's matching null.
    #[arg(long)]
    no_nulls: bool,
    /// Directory for saved cases and the JSON report.
    #[arg(long)]
    out: Option<PathBuf>,
    #[arg(long, value_enum, default_value = "failures")]
    artifacts: ArtifactArg,
    /// Exit nonzero if any case fails.
    #[arg(long)]
    assert: bool,
    #[arg(long)]
    threads: Option<usize>,

    /// Instead of calling, write each case's BAM and a batch manifest here, for a
    /// tool that must run on many cases at once. See `scripts/run-manta.sh`.
    #[arg(long, conflicts_with = "vcf_dir")]
    export_batches: Option<PathBuf>,
    /// With `--caller vcf`: the export directory, holding each batch's VCF.
    #[arg(long)]
    vcf_dir: Option<PathBuf>,
    /// With `--caller vcf`: the VCF's path inside each batch directory.
    #[arg(long, default_value = "manta/results/variants/diploidSV.vcf.gz")]
    vcf_name: String,
    /// With `--caller vcf`: the name to report.
    #[arg(long, default_value = "manta")]
    vcf_caller: String,
}

#[derive(Args)]
struct CompareArgs {
    /// Baseline report JSON.
    base: PathBuf,
    /// New report JSON.
    new: PathBuf,
    /// Case IDs to list per category.
    #[arg(long, default_value_t = 20)]
    show: usize,
    /// Write comparison counts and the full gained/lost case lists as JSON.
    #[arg(long)]
    json: Option<PathBuf>,
    /// Fail if less than this fraction (0..=1) of baseline matches is retained.
    /// Requires identical panels, including aligner settings and per-case seeds.
    #[arg(long)]
    require_baseline_recall: Option<f64>,
}

#[derive(Args)]
struct ReplayArgs {
    /// A saved case directory.
    case_dir: PathBuf,
    /// The scope's FASTA, if it has moved since the case was saved.
    #[arg(long)]
    reference: Option<PathBuf>,
    #[arg(long, value_enum, default_value = "naive-cigar")]
    caller: CallerName,
    /// Override the saved caller's minimum size; otherwise reuse it.
    #[arg(long, value_parser = clap::value_parser!(u32).range(1..))]
    min_sv_len: Option<u32>,
}

type BoxResult<T> = Result<T, Box<dyn std::error::Error>>;

fn main() -> ExitCode {
    match run(Cli::parse()) {
        Ok(code) => code,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::from(2)
        }
    }
}

fn run(cli: Cli) -> BoxResult<ExitCode> {
    match cli.command {
        Command::Setup(args) => setup(&args).map(|()| ExitCode::SUCCESS),
        Command::Run(args) => run_cases(&args),
        Command::Replay(args) => replay(&args),
        Command::Compare(args) => compare(&args),
    }
}

fn say(start: Instant, message: impl AsRef<str>) {
    eprintln!(
        "[{:>7.1}s] {}",
        start.elapsed().as_secs_f64(),
        message.as_ref()
    );
}

/// Contigs worth a per-contig index when `each` has no sites to go by.
fn primary_contigs(reference: &Reference) -> Vec<String> {
    reference
        .contigs()
        .filter(|c| c.len >= 40_000_000)
        .map(|c| c.name.clone())
        .collect()
}

fn scopes_of(
    args: &ScopeArgs,
    reference: &Reference,
    wanted: Option<Vec<String>>,
) -> BoxResult<Vec<ScopeSpec>> {
    if args.contigs == "each" {
        let contigs = wanted.unwrap_or_else(|| primary_contigs(reference));
        return Ok(contigs
            .into_iter()
            .map(|c| ScopeSpec::Contigs(vec![c]))
            .collect());
    }
    Ok(vec![ScopeSpec::parse(&args.contigs)?])
}

fn setup(args: &SetupArgs) -> BoxResult<()> {
    let start = Instant::now();
    let source = Reference::open(&args.scope.reference)?;
    let specs = scopes_of(&args.scope, &source, None)?;
    let n = specs.len();
    for (i, spec) in specs.into_iter().enumerate() {
        say(start, format!("scope {}/{n}: {}", i + 1, spec.label()));
        let scope = ScopedReference::prepare(&source, spec, &args.scope.work_dir)?;
        if scope.missing_index_files().is_empty() {
            say(start, format!("  index already exists: {}", scope.id()));
            continue;
        }
        say(
            start,
            format!("  building: {}", scope.index_command(&args.bwa_mem3)),
        );
        scope.build_index(&args.bwa_mem3)?;
        say(start, format!("  built {}", scope.id()));
    }
    Ok(())
}

fn parse_kinds(names: &[String]) -> BoxResult<Vec<SvKind>> {
    names
        .iter()
        .map(|k| match k.as_str() {
            "DEL" => Ok(SvKind::Del),
            "INS" => Ok(SvKind::Ins),
            other => Err(format!("unsupported type {other}: expected DEL or INS").into()),
        })
        .collect()
}

fn parse_sizes(sizes: Option<&str>) -> BoxResult<Option<(u64, u64)>> {
    let Some(text) = sizes else {
        return Ok(None);
    };
    let (a, b) = text
        .split_once('-')
        .ok_or_else(|| format!("--sizes {text}: expected MIN-MAX"))?;
    Ok(Some((a.parse()?, b.parse()?)))
}

/// What to run, before the scope is known.
#[allow(clippy::large_enum_variant)]
enum Request {
    Sites {
        catalog: SiteCatalog,
        selection: Selection,
        site_id: Option<String>,
    },
    Events(Vec<Case>),
    Generate(GeneratorConfig),
}

fn parse_request(args: &RunArgs, start: Instant) -> BoxResult<Request> {
    let sizes = parse_sizes(args.sizes.as_deref())?;
    if let Some(path) = &args.sites {
        say(start, format!("loading {}", path.display()));
        let contigs = match args.scope.contigs.as_str() {
            "all" | "each" => None,
            list => Some(list.split(',').map(str::to_owned).collect()),
        };
        let filter = CatalogFilter {
            contigs,
            min_size: sizes.map_or(u64::from(args.min_sv_len), |s| s.0),
            symbolic: true,
            ..CatalogFilter::default()
        };
        let catalog = SiteCatalog::load(path, &filter)?;
        say(
            start,
            format!(
                "  {} usable sites, {} skipped",
                catalog.sites.len(),
                catalog.skips.len()
            ),
        );
        for (what, n) in &catalog.tally {
            say(start, format!("    {what}: {n}"));
        }
        let regions = args.regions.as_ref().map(Regions::load_bed).transpose()?;
        let selection = Selection {
            kinds: (!args.kinds.is_empty())
                .then(|| parse_kinds(&args.kinds))
                .transpose()?,
            min_size: sizes.map(|s| s.0),
            max_size: sizes.map(|s| s.1),
            regions,
            limit: args.cases,
            classes: (!args.classes.is_empty()).then(|| args.classes.clone()),
            allocation: match args.allocation {
                AllocationArg::Auto => Allocation::Auto,
                AllocationArg::Balanced => Allocation::Balanced,
                AllocationArg::Proportional => Allocation::Proportional { floor: 2 },
            },
            seed: args.seed,
        };
        return Ok(Request::Sites {
            catalog,
            selection,
            site_id: args.site_id.clone(),
        });
    }
    if !args.event.is_empty() {
        let cases = args
            .event
            .iter()
            .map(|e| Ok(inline_case(parse_inline(e)?, args.seed)))
            .collect::<BoxResult<Vec<_>>>()?;
        return Ok(Request::Events(cases));
    }
    if !args.generate.is_empty() {
        let (min_size, max_size) = sizes.unwrap_or((50, 5_000));
        return Ok(Request::Generate(GeneratorConfig {
            kinds: parse_kinds(&args.generate)?,
            min_size,
            max_size,
            count: args.cases.unwrap_or(100),
            seed: args.seed,
            insert_mode: match args.insert {
                InsertArg::Random => InsertMode::Random,
                InsertArg::Copy => InsertMode::ReferenceCopy,
            },
        }));
    }
    Err("give one of --sites, --event or --generate".into())
}

fn run_cases(args: &RunArgs) -> BoxResult<ExitCode> {
    let start = Instant::now();
    if let Some(n) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()?;
    }
    let profile = SimProfile {
        depth: args.depth,
        read_len: args.read_length,
        fragment: FragmentModel {
            median: args.insert_median,
            sigma: args.insert_sigma,
        },
        base_error: args.base_error,
        background_snp_rate: args.background_snp_rate,
        background_indel_rate: args.background_indel_rate,
        flank: args.flank,
        mate_tags: match args.mate_tags {
            MateTagArg::Absent => MateTags::Absent,
            MateTagArg::Filled => MateTags::Filled,
        },
        ..SimProfile::default()
    };
    profile.validate()?;

    let source = Reference::open(&args.scope.reference)?;
    let request = parse_request(args, start)?;

    // `each` loads one index at a time, for just the contigs that have work.
    let wanted = match &request {
        Request::Sites { catalog, .. } => {
            let mut c: Vec<String> = catalog
                .sites
                .iter()
                .map(|s| s.allele.contig.clone())
                .collect();
            c.sort();
            c.dedup();
            Some(c)
        }
        Request::Events(cases) => {
            let mut c: Vec<String> = cases.iter().map(|x| x.contig().to_owned()).collect();
            c.sort();
            c.dedup();
            Some(c)
        }
        Request::Generate(_) => None,
    };
    let specs = scopes_of(&args.scope, &source, wanted)?;

    let mut failed = false;
    for spec in specs {
        let report = run_scope(args, &source, spec, &request, &profile, start)?;
        let Some(report) = report else { continue };
        println!("{}", report.render());
        failed |= report.has_failures();
        if let Some(out) = &args.out {
            std::fs::create_dir_all(out)?;
            let path = out.join(format!("{}.report.json", report.scope));
            serde_json::to_writer_pretty(std::fs::File::create(&path)?, &report)?;
            say(start, format!("wrote {}", path.display()));
        }
    }
    Ok(if args.assert && failed {
        ExitCode::FAILURE
    } else {
        ExitCode::SUCCESS
    })
}

fn run_scope(
    args: &RunArgs,
    source: &Reference,
    spec: ScopeSpec,
    request: &Request,
    profile: &SimProfile,
    start: Instant,
) -> BoxResult<Option<PanelReport>> {
    let label = spec.label();
    let scope = ScopedReference::prepare(source, spec, &args.scope.work_dir)?;

    let mut skipped = Vec::new();
    let cases: Vec<Case> = match request {
        Request::Sites {
            catalog,
            selection,
            site_id,
        } => {
            let in_scope = |c: &str| scope.reference().contig_len(c).is_some();
            let selected = selection.apply(catalog);
            let sites: Vec<_> = match site_id {
                Some(id) => {
                    let site = catalog
                        .sites
                        .iter()
                        .find(|s| &s.id == id)
                        .ok_or_else(|| format!("no site {id} in {}", catalog.name))?;
                    vec![site]
                }
                None => selected
                    .sites
                    .into_iter()
                    .filter(|s| args.scope.contigs != "each" || in_scope(&s.allele.contig))
                    .collect(),
            };
            let resolved = catalog.to_cases(&sites, scope.reference(), args.seed)?;
            skipped.extend(catalog.skips.iter().map(|(id, r)| (id.clone(), r.clone())));
            skipped.extend(selected.outside);
            skipped.extend(resolved.skips);
            resolved.cases
        }
        Request::Events(cases) => cases
            .iter()
            .filter(|c| {
                args.scope.contigs != "each" || scope.reference().contig_len(c.contig()).is_some()
            })
            .cloned()
            .collect(),
        Request::Generate(config) => generate_cases(config, scope.reference(), profile)?,
    };
    if cases.is_empty() {
        say(start, format!("scope {label}: nothing to run"));
        if !skipped.is_empty() {
            say(start, format!("  {} sites were skipped", skipped.len()));
        }
        return Ok(None);
    }

    say(
        start,
        format!("scope {label}: loading index {}", scope.id()),
    );
    let options = BwaOptions {
        soft_clip_supplementary: args.soft_clip_supplementary,
    };
    let aligner = BwaMem3Aligner::open(&scope, profile, options)?;
    say(
        start,
        format!(
            "  index loaded in {:.2}s, insert model estimated in {:.2}s",
            aligner.load_time().as_secs_f64(),
            aligner.pilot_time().as_secs_f64()
        ),
    );
    let harness = Harness::new(&scope, &aligner, profile.clone(), args.seed)?.with_rules(
        sv_harness::MatchRules {
            signal_min_indel: args.min_sv_len,
            breakpoint_tolerance: args.breakpoint_tolerance,
            ..Default::default()
        },
    );

    if let Some(dir) = &args.export_batches {
        export_batches(&harness, &cases, !args.no_nulls, dir, start)?;
        return Ok(None);
    }

    let last = Mutex::new(Instant::now());
    let progress = |p: sv_harness::Progress<'_>| {
        let mut last = last.lock().expect("progress lock");
        if last.elapsed().as_secs_f64() >= 2.0 || p.done == p.total {
            *last = Instant::now();
            say(
                start,
                format!(
                    "  {}/{} cases (last: {} in {:.2}s)",
                    p.done, p.total, p.case_id, p.seconds
                ),
            );
        }
    };
    let options = RunOptions {
        include_nulls: !args.no_nulls,
        artifacts: if args.out.is_some() {
            match args.artifacts {
                ArtifactArg::None => ArtifactPolicy::None,
                ArtifactArg::Failures => ArtifactPolicy::Failures,
                ArtifactArg::All => ArtifactPolicy::All,
            }
        } else {
            ArtifactPolicy::None
        },
        out_dir: args.out.clone(),
        command: Some(std::env::args().collect::<Vec<_>>().join(" ")),
        on_progress: Some(&progress),
    };

    let mut report = match args.caller {
        CallerName::Oracle => harness.run_oracle_panel(&cases, &options)?,
        CallerName::Null => harness.run_panel(&cases, &NullCaller, &options)?,
        CallerName::NaiveCigar => {
            harness.run_panel(&cases, &NaiveCigarCaller::default(), &options)?
        }
        CallerName::Vcf => {
            let dir = args
                .vcf_dir
                .as_ref()
                .ok_or("--caller vcf needs --vcf-dir")?;
            let caller = VcfCaller::load(dir, &args.vcf_caller, &args.vcf_name)?;
            harness.run_panel(&cases, &caller, &options)?
        }
    };
    // Sites skipped before simulation still belong in the report.
    report.skipped_sites = skipped;
    Ok(Some(report))
}

/// Write each case's reads to its own BAM, and assign the cases to batches.
fn export_batches(
    harness: &Harness<'_>,
    cases: &[Case],
    include_nulls: bool,
    dir: &std::path::Path,
    start: Instant,
) -> BoxResult<()> {
    /// Contexts in a batch stay this far apart, so fragments cannot bridge them.
    const BATCH_GAP: u64 = 2_000;

    std::fs::create_dir_all(dir.join("cases"))?;
    let expanded: Vec<Case> = cases
        .iter()
        .flat_map(|c| {
            let null = include_nulls.then(|| c.matching_null()).flatten();
            std::iter::once(c.clone()).chain(null)
        })
        .collect();
    let done = std::sync::atomic::AtomicUsize::new(0);
    let exported: Vec<Option<(BatchEntry, Region)>> = expanded
        .par_iter()
        .map(|case| -> Result<_, String> {
            let m = harness.materialize(case).map_err(|e| e.to_string())?;
            let n = done.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
            if n.is_multiple_of(200) {
                say(start, format!("  exported {n}/{}", expanded.len()));
            }
            let Ok(m) = m else { return Ok(None) };
            let Some(first) = m.alignments.records().next() else {
                return Ok(None);
            };
            let tag = name_tag_of(first.qname())
                .map(|t| String::from_utf8_lossy(t).into_owned())
                .ok_or("a read name has no case tag")?;
            let bam = format!("cases/{tag}.bam");
            m.alignments
                .write_bam_file(dir.join(&bam))
                .map_err(|e| e.to_string())?;
            let entry = BatchEntry {
                batch: 0,
                tag,
                case_id: case.id.clone(),
                bam,
                sha256: alignment_digest(&m.alignments),
            };
            Ok(Some((entry, m.context().clone())))
        })
        .collect::<Result<_, String>>()?;
    let (mut entries, regions): (Vec<BatchEntry>, Vec<Region>) =
        exported.into_iter().flatten().unzip();
    for (entry, batch) in entries.iter_mut().zip(assign_batches(&regions, BATCH_GAP)) {
        entry.batch = batch;
    }
    write_manifest(dir.join(BATCH_MANIFEST), &entries)?;
    let batches = entries.iter().map(|e| e.batch).max().map_or(0, |b| b + 1);
    say(
        start,
        format!("exported {} cases in {batches} batches", entries.len()),
    );
    Ok(())
}

fn compare(args: &CompareArgs) -> BoxResult<ExitCode> {
    let load = |p: &PathBuf| -> BoxResult<PanelReport> {
        Ok(serde_json::from_reader(std::io::BufReader::new(
            std::fs::File::open(p)?,
        ))?)
    };
    let (base, new) = (load(&args.base)?, load(&args.new)?);
    if let Some(target) = args.require_baseline_recall {
        if !target.is_finite() || !(0.0..=1.0).contains(&target) {
            return Err("--require-baseline-recall must be a fraction between 0 and 1".into());
        }
        if !base.same_panel(&new) {
            return Err(
                "baseline recall requires identical panels, seeds, profiles, aligner settings and scoring rules"
                    .into(),
            );
        }
    } else if !base.same_panel(&new) {
        eprintln!("WARNING: panel inputs differ; this is not a like-for-like comparison");
    }
    if base.match_rules.signal_min_indel != new.match_rules.signal_min_indel {
        eprintln!(
            "NOTE: diagnostic indel minima differ; primary matching is unchanged, but funnel stages are not directly comparable"
        );
    }
    if base.caller_parameters != new.caller_parameters {
        let keys: BTreeSet<_> = base
            .caller_parameters
            .keys()
            .chain(new.caller_parameters.keys())
            .collect();
        let changes: Vec<_> = keys
            .into_iter()
            .filter(|key| base.caller_parameters.get(*key) != new.caller_parameters.get(*key))
            .map(|key| {
                format!(
                    "{key}: {} -> {}",
                    base.caller_parameters
                        .get(key)
                        .map(String::as_str)
                        .unwrap_or("unrecorded"),
                    new.caller_parameters
                        .get(key)
                        .map(String::as_str)
                        .unwrap_or("unrecorded")
                )
            })
            .collect();
        eprintln!("Caller settings changed: {}", changes.join(", "));
    }
    let comparison = base.compare(&new);
    print!(
        "{}",
        comparison.render(&base.summary(), &new.summary(), args.show)
    );
    if let Some(path) = &args.json {
        serde_json::to_writer_pretty(std::fs::File::create(path)?, &comparison)?;
    }
    if let Some(target) = args.require_baseline_recall {
        if comparison.baseline_matches == 0 {
            return Err("baseline has no matches; recall is undefined".into());
        }
        if f64::from(comparison.retained_matches) / f64::from(comparison.baseline_matches) < target
        {
            return Ok(ExitCode::FAILURE);
        }
    }
    Ok(ExitCode::SUCCESS)
}

fn replay(args: &ReplayArgs) -> BoxResult<ExitCode> {
    let mut saved = SavedCase::load(&args.case_dir)?;
    if let Some(min) = args.min_sv_len {
        saved.manifest.rules.signal_min_indel = min;
    }
    let path = args
        .reference
        .clone()
        .unwrap_or_else(|| saved.manifest.scope_fasta.clone());
    let reference = Reference::open(&path)?;
    let caller: Box<dyn Caller> = match args.caller {
        CallerName::Null => Box::new(NullCaller),
        CallerName::NaiveCigar => Box::new(NaiveCigarCaller::default()),
        CallerName::Oracle => {
            return Err("replay runs a real caller; the oracle only calibrates a panel".into());
        }
        CallerName::Vcf => return Err("replay does not support --caller vcf".into()),
    };
    let result = saved.replay(caller.as_ref(), &reference)?;
    println!("{}", serde_json::to_string_pretty(&result)?);
    Ok(if result.is_failure() {
        ExitCode::FAILURE
    } else {
        ExitCode::SUCCESS
    })
}
