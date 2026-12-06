# sv-caller

Short-read SV callers developed by hill-climbing. `crates/svx` is the current caller.
`crates/sv-harness` is the synthetic test harness. Start with `docs/index.md`;
`docs/testing-harness.md` covers the harness.

## Goal

Raise recall, then win back precision, until svx beats its current recall at Manta's
precision. Misses cluster in repeats: look for patterns, and read other callers for
ideas. Run independent ideas in parallel with sub-agents.

Prefer structural changes. Do not make repeated parameter tweaks worth under 2% in
precision or recall, except when first adding a parameter. A sensible change with a
small gain may stay if it is worth its complexity and run time. Profile with `perf`
and fix easy slowdowns.

## Hill-climbing rules

The goal is a caller that works on genomes it has never seen; panel scores are only
evidence of that. **Never write anything specific to a test SV or region**, in code,
config, defaults, filters or thresholds:

- Do not branch on, list or exclude coordinates, contigs, site IDs or read names.
- Do not pick a threshold because it flips particular cases. Inspect failures to find
  a *class* of problem; the fix must address the class.
- Do not hard-code parameters tied to a particular library prep, insert-size
  distribution, read length, or sequencing depth. Express such thresholds relative to
  empirical sample statistics (e.g., multiples of median/sigma/p95 insert size, read
  length, or median depth) so the caller generalizes across depths and libraries.
- Production code must not read truth, side tables or case IDs. Do not work around the
  `Caller` trait.
- Do not drop or relabel hard cases, or loosen match rules, to raise a score, unless
  there is a score-independent reason recorded in the experiment log.

Allowed: general genomic properties applied to all sites alike, such as tandem-repeat
or RepeatMasker tracks given as general inputs, or properties of the FASTA sequence
(repeats, homopolymers, low complexity, microhomology).

## Evaluation tiers

Every chromosome and dataset is in one tier, and the tier decides what you may look at.

| Tier | Germline (HG002, GRCh38) | Somatic |
|---|---|---|
| Development | chr19, chr20 | COLO829 T/N panel (68 truth events total, 62 ≥50 bp); COLO829T tumor-only on 19+20; `somatic100x`; HG002 null splits of chr19, chr20 |
| Blind | chr18, chr21, chr22 | HG002 null splits of these; whole-genome COLO829 T/N PASS calls on 18, 21, 22 |
| Held out | chr1–chr17 | HG002 null splits of these; whole-genome COLO829 T/N PASS calls on 1–17 |

chrX and chrY are in no tier (HG002 is male; germline calling assumes diploidy).

- **Development:** inspect anything (misses, FPs, the funnel, [jigv]
  screenshots). Fixes must still target a class.
- **Blind:** score every change you intend to keep, but read only aggregates: TP/FP/FN,
  precision, recall, F1 (overall, by type, by size), funnel counts, Manta-only counts,
  somatic FPs per Mb. Never list, grep, view or debug individual records or loci, or
  write their coordinates anywhere. A gain on development but not blind is overfitting
  until shown otherwise. Some blind loci were inspected before 2026-11-28 (see
  `docs/hg002-bwamem2-cram-eval.md`); do not add to that.
- **Held out:** run only when the user asks or at an agreed milestone, never to choose
  or reject a change. Report aggregates next to the previous held-out run and Manta,
  including regressions. Respond to a regression with a hypothesis tested on
  development data. Never inspect a held-out locus.
- **Contamination:** if a blind or held-out locus is inspected, or a change is chosen
  from a held-out score, tell the user, log it, and move that chromosome to development.
  The user picks any replacement.

[jigv]: https://github.com/brentp/jigv

## Data, truth sets and baselines

`$E` is `/media/brentp/external4tb`.

**HG002 germline (GRCh38).**
- Reads: `$E/genomic-data/hg002-60x-cram/HG002_Illumina_30x_BWA-MEM2.cram` (30×,
  2×159 bp, BWA-MEM2).
- Reference: `$E/workspace/hg002-bwamem2-eval/GRCh38_no_alt.fa`.
- Truth: GIAB v5.0q stvar (`data/giab/HG002_GRCh38_v5.0q_stvar.vcf.gz`; `*.ge50.vcf.gz`
  is the ≥50 bp subset; read `NIST_HG002_v5.0q_variant-benchmarksets_README.md`). Score
  only inside `data/giab/HG002_GRCh38_v5.0q_stvar.benchmark.bed`. Per-chromosome copies
  are `$E/workspace/hg002-bwamem2-eval/chrN.confident.bed`.
- Baseline: Manta 1.6.0 on the same CRAM,
  `$E/workspace/hg002-bwamem2-eval/manta_chrN/results/variants/diploidSV.vcf.gz`, scored
  in `eval_manta_chrN/`. chr18–22 exist; run Manta once for any new chromosome and
  keep the result.

**COLO829 somatic (GRCh37, contigs named `19`, not `chr19`).** All files are in
`$E/workspace/colo829/`.
- Reads: tumor `COLO829T_dedup.realigned.bam` (~100×) and normal
  `COLO829R_dedup.realigned.bam`. Panel subsets of both are `COLO829T.panel.cram` and
  `COLO829R.panel.cram`, covering `colo829_panel.bed` (5.70 Mb around the truth
  events).
- Reference: `ref/human_g1k_v37.fasta`.
- Truth: `truth/truthset_somaticSVs_COLO829.vcf`, 68 multi-platform-validated somatic
  SVs total, 62 ≥50 bp (Valle-Inclan et al. 2022; Zenodo 4716169). A GRCh38 liftover
  sits beside it.
- Long-read truth for tumor-only scoring: `truth/longread_grch37/` (pbsv and Sniffles,
  tumor and normal). Section 7 of `docs/somatic-benchmark.md` defines the 2-technology
  consensus used for recall and the union used for precision.
- Baselines: `truth/updatedTools/update_tools/COLO829_somatic_gridss-2.10.2.vcf`
  (short-read). The pbsv and Sniffles somatic calls are beside it.

**`somatic100x` (synthetic, GRCh38 chr20:30–35 Mb).** All files are in
`.sv-harness/somatic100x/`.
- Reads: `tumor_100x.bam` with `normal_100x.bam` or `normal_30x.bam`. They are built by
  `build_bench.py` on `$E/workspace/human_g1k_v38_decoy_phix.fasta`.
- Truth: `somatic_truth.vcf.gz` (90 SVs at 5/10/20% VAF), scored in `bench.bed`.
  `germline_truth.vcf.gz` holds the germline background.

**HG002 null splits.** Each is a disjoint read-pair split, about 67% tumor and 33%
normal, so every PASS call is a false positive.
- chr19 and chr20: `.sv-harness/somatic_null_chr19/` and `somatic_null_chr20/`
  (`chrN_t67.bam` and `chrN_n33.bam`).
- Blind and held-out chromosomes: build the same split from the HG002 CRAM.

## Running evaluations

Use one binary for everything, and record its SHA256.

**Germline.** Run `svx call --region chrN` with default parameters, one chromosome at a
time. Score each with
`SKIP_REFINE=1 scripts/benchmark-real-svs.sh REF TRUTH chrN.confident.bed CALLS OUT`
(Truvari, GIAB settings; `SKIP_REFINE=1` avoids `truvari refine` multiprocessing stalls;
add the `uv` `truvari` bin to `PATH` if needed). Then run
`scripts/sv-funnel.py --bench OUT/bench --truth OUT/truth.no-star.vcf.gz --bed OUT/confident.bed --calls CALLS`
for the location-aware score and the miss funnel. Earlier runs, under the same naming,
are in `$E/workspace/hg002-bwamem2-eval/`. `scripts/real-panel.py` (the fast core-window
loop) expects `/media/brentp/external4tb`. Set `SVX_PANEL_REFERENCE`
and fix its `DATA` path before using it.

**Somatic.** Run in `--somatic` mode; `--normal-bam` implies it.
- COLO829 panel: score with `scripts/eval-colo829.py --truth … --calls … --bed
  colo829_panel.bed --min-len 50` (62 truth events ≥50 bp). Score the GRIDSS VCF the same
  way. This measures recall on known, already-examined cases only.
- `somatic100x`: run tumor/normal at 100× and at 30× normal, and tumor-only. Score with
  `benchmark-real-svs.sh` against `somatic_truth.vcf.gz` and `bench.bed`. It is a
  regression check, not evidence of real-world precision.
- Null splits: report PASS count and FPs per Mb.
- Whole-genome COLO829 T/N: PASS calls outside `colo829_panel.bed` are FPs. Report them
  per tier.

There is no held-out somatic recall set. Do not claim somatic recall beyond COLO829
and `somatic100x`.

## Iterating

1. Save a development baseline with the binary's SHA256 and a v## e.g. v33.
2. Find the largest classes of misses or FPs on development data, and state
   hypotheses for each.
3. Make one general change for each.
4. Score development in **both** modes, since they share filters:
   - Germline: HG002 chr19+20, strict and location-aware, with Manta.
   - Somatic: COLO829 panel with GRIDSS, `somatic100x`, and the chr19 null split.

   Read what was lost as well as what was gained. If a mode does not move, say it was
   measured.
5. Score the blind sets (aggregates only).
6. Log every experiment, including failures, in `docs/hg002-bwamem2-cram-eval.md`
   (germline) or `docs/somatic-benchmark.md` (somatic).

Simulated data never establishes real-world precision: it has no background variation,
and a contig-limited index hides most mapping difficulty.

## Reporting

- **Strict:** Truvari with GIAB settings; size, sequence and position must match.
- **Location-aware:** a truth insertion is found if any PASS insertion, including one of
  unknown length, lies within its tandem repeat plus 10 bp (or within 10 bp outside
  repeats). Deletions stay strict.
- Report svx and Manta side by side, plus the count of events Manta finds that svx
  misses.
- **Funnel:** for each miss, record where it was lost: filtered (and by which filter),
  wrong length, wrong type, or never called. The `OneEnd` and `NoAllele` buckets need
  `<BRK>` records, which svx no longer writes, so they stay empty.

## Synthetic harness (`sv-harness`)

Generate variants, both null and real, at sites from
`data/gnomad/gnomad.v4.1.sv.sites.chr{19,20}.vcf.gz` (and the full sites). HG002 truth
in `data/giab` also works. A harness evaluation should take under 10 minutes of wall
time. If one runs longer, let it finish, then shrink later runs, for example with a
random subset of variants.

## Commits

Commit each verified improvement once the committed code reproduces the logged
numbers. The message gives the recall and precision change, the Manta comparison and
the Manta-only count. Otherwise commit only when asked. Never push without asking.
Keep the untracked `notes.md` out of commits.

After every commit that changes `crates/svx`, add it to the version history chart.

## Version history chart

The chart tracks every svx commit against Manta. It contains:

- Strict and location-aware recall and precision for v1 onward, on four slices: chr20,
  dev (chr19+20), and blind (chr21+22 and chr18+21+22).
- Precision–recall paths.
- Somatic bars.
- A panel for the BWA-MEM2 CRAM library.

The tools are in `scripts/history-chart/`. Results are written under `.sv-harness/`
and `$E/workspace/hg002-bwamem2-eval/`. To add a commit:

1. Run `scripts/history-chart/run-commit.sh SHA` (about 25 minutes; sequential to fit in
   RAM). It builds `SHA` in its own worktree and target directory, prints the binary's
   SHA256, and runs and scores:
   - germline chr18–22 on the 30× NovaSeq BAM (hs38DH) into `.sv-harness/early/{chr}_{TAG}.*`;
     the line charts use these runs;
   - germline chr18–22 on the BWA-MEM2 CRAM into `svx.{chr}.{TAG}.*`;
   - the somatic100x checks (T+100×N, T+30×N and 100× germline) and the COLO829 T+N
     panel into `.sv-harness/generalize/{TAG}_*`.
2. Append a line to `scripts/history-chart/versions.tsv`: the chart label (short SHA),
   the tag, the CRAM tag (the same tag) and a one-line note on what the commit changed.
3. Run `uv run --no-project scripts/history-chart/make_chart.py`. It writes
   `.sv-harness/early/plots/svx_pr_chart.html`. Show the chart, and report the
   TP and FP change against the previous version on dev and blind separately.

The chart plots location-aware scores at `sv-funnel.py --window 100`, so they stay
comparable with v1–v25, which were scored before the window became 10 bp.
`run-commit.sh` also writes the 10 bp scores (`*.funnel10.json` and
`*.10bp.funnel.json`). The chart shows blind slices as aggregates only, as the blind
tier allows.

## Building

Each checkout needs its own Cargo target directory (`CARGO_TARGET_DIR=$PWD/target`),
because a shared one can silently return another worktree's binary. Always build
`--release` for benchmarks, record `sha256sum target/release/svx`, and never pipe a build
through a command that hides failure.

There is no `g++` on this machine:

```text
export CXX=clang++-18 CC=clang-18
export CARGO_TARGET_DIR=$PWD/target
cargo build --release -p svx
SV_HARNESS_SKIP_ALIGNER=1 cargo test --workspace
```

`crates/sv-harness` links `bwa-mem3-rs` for alignment, but its integration test
`tests/aligned.rs` still calls a `bwa-mem3` CLI to build indexes (set `BWA_MEM3_BIN` if
available, otherwise `SV_HARNESS_SKIP_ALIGNER=1`). The caller crates may depend on the
harness or the aligner only as a dev-dependency.
