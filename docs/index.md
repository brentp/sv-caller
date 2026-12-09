# Documentation Index

`svx` (`crates/svx`, CLI `svx call`) is the current caller: a tiled, multi-*k* local
assembly pipeline (`crates/svx/src/early.rs`) with rearrangement, mobile-element and
read-level verification channels. `crates/sv-harness` is the synthetic test harness.

Start here:

1. [README](../README.md): scope, input requirements, options, VCF output, current
   accuracy, and **How `svx` Works**, which is the up-to-date description of the
   pipeline.
2. [AGENTS.md](../AGENTS.md): the goal, hill-climbing rules, evaluation tiers
   (development, blind, held out), data paths, and how to run and report each
   evaluation.
3. The two running logs below, which record every change since the tiled pipeline.

Most other files here describe earlier designs and are kept as a record of what was
tried. Use the sections below to tell which caller a document is about.

## Input requirements

`svx` needs a coordinate-sorted, indexed BAM or CRAM and the matching indexed FASTA.
BAM reads must carry `NM`; `svx` exits with an error if mapped reads have none (for
CRAM it computes `NM` from `--reference`). `MQ` and `MC` are **not** required: mates
are paired by name within each tile, and discordant mates are verified without `MQ`.
See [README: Scope & Requirements](../README.md#scope--requirements).

Documents in the [original `sv-caller`](#original-sv-caller-removed) section describe
an `MQ`/`MC` requirement. That applied only to the removed `sv-caller call`.

## Current `svx`

| Document | Purpose |
|---|---|
| [hg002-bwamem2-cram-eval.md](hg002-bwamem2-cram-eval.md) | **Germline log.** HG002 30× BWA-MEM2 CRAM against Manta 1.6.0: setup, performance, accuracy by chromosome, and every change since (numbered experiments and tagged commits) |
| [somatic-benchmark.md](somatic-benchmark.md) | **Somatic log.** COLO829 tumor/normal panel and truth set, tumor-only scoring, `somatic100x`, null splits, and each somatic change with GRIDSS comparisons |
| [experiment-early-assembly.md](experiment-early-assembly.md) | How the tiled early-assembly pipeline was built and replaced the evidence-first `svx` (its v1–v20 log) |
| [testing-harness.md](testing-harness.md) | `sv-harness`: simulated events and reference-only nulls at given, gnomAD or GIAB sites, fixed-seed panels and failure replay. Written for `sv-caller`; the harness CLI runs other callers' VCFs with `--caller vcf` |
| [version-precision-recall.png](version-precision-recall.png) | Snapshot of the version history chart (precision and recall by commit against Manta); regenerate with `scripts/history-chart/` as described in `AGENTS.md` |

## Evidence-first `svx` (v1–v38, replaced)

From 2026-11-07 to about 2026-11-21, `svx` was an evidence-first caller: one BAM pass,
direct CIGAR, split and pair candidates, and local assembly in `asm.rs` only where reads
disagreed. The tiled pipeline replaced it; `asm.rs` no longer exists.

| Document | Purpose |
|---|---|
| [svx-design.md](svx-design.md) | Principles and pipeline of the evidence-first `svx` |
| [svx-experiments.md](svx-experiments.md) | Its iteration log on the real NovaSeq chr19/chr20 panel (`scripts/real-panel.py`) |
| [experiment-ablate.md](experiment-ablate.md) | Matched-background counterfactual scoring |
| [experiment-chainrepair.md](experiment-chainrepair.md) | Read-overlap substitution consensus for near-miss chains (not adopted) |
| [experiment-copybridge.md](experiment-copybridge.md) | Junction-linked repeat-copy markers (rejected: no effect) |
| [experiment-graphstab.md](experiment-graphstab.md) | Graph evidence stability (rejected) |
| [experiment-holdout.md](experiment-holdout.md) | Independent-fragment replication of assembled alleles (rejected) |
| [experiment-localnull.md](experiment-localnull.md) | Local breakpoint-noise control (rejected: no effect) |
| [experiment-mergedseed.md](experiment-mergedseed.md) | Rescue of windows lost to transitive merging (adopted as a correctness fix) |
| [experiment-multik.md](experiment-multik.md) | Multi-*k* candidate pooling and exact allele recurrence |
| [experiment-repeatwindow.md](experiment-repeatwindow.md) | Reference-anchor supplements for repeat windows (not adopted) |
| [experiment-thread.md](experiment-thread.md) | Read-threaded repeat entry and exit traversal |

### Precision and recall screens on cached v36–v38 calls

Read-only diagnostics, mostly on the cached `mergedseed-v1`, `unx2-rec` and `uins-v1`
chr19/chr20 callsets. None changed the default caller unless the document says so.

| Document | Question |
|---|---|
| [precision-investigation-2026-11.md](precision-investigation-2026-11.md) | Summary of the chr19/chr20 precision investigation |
| [precision-screen-2026-11.md](precision-screen-2026-11.md) | Competing nearby calls and other screens |
| [evidence-precision-screen.md](evidence-precision-screen.md) | Do unresolved insertion payloads separate true from false calls? |
| [experiment-alignment-background-rescue-stop.md](experiment-alignment-background-rescue-stop.md) | Any further read-placement or background-variant rescue? (none found) |
| [experiment-alignment-product-cap-audit.md](experiment-alignment-product-cap-audit.md) | Does the alignment-product guard suppress events? |
| [experiment-allele-confidence-mini.md](experiment-allele-confidence-mini.md) | Allele-confidence filter (an `sv-caller` diagnostic, not an `svx` benchmark) |
| [experiment-alternate-locus.md](experiment-alternate-locus.md) | Whole-genome alternative alignments at false calls (rejected) |
| [experiment-breakpoint-strand-screen.md](experiment-breakpoint-strand-screen.md) | Read orientation coherence across breakpoints |
| [experiment-cigar-allele-size-compatibility.md](experiment-cigar-allele-size-compatibility.md) | Do primary CIGARs spell the called allele size? |
| [experiment-complex-path-junction-support.md](experiment-complex-path-junction-support.md) | Support at each event of a multi-event haplotype |
| [experiment-ensemble-consensus.md](experiment-ensemble-consensus.md) | Exact agreement with Manta as a filter |
| [experiment-equivalent-breakpoint-audit.md](experiment-equivalent-breakpoint-audit.md) | Exact-equivalent placements inside repeats |
| [experiment-exact-repeat-copy-artifacts.md](experiment-exact-repeat-copy-artifacts.md) | Are whole-repeat-unit sizes enriched for false calls? |
| [experiment-extended-motif-irr.md](experiment-extended-motif-irr.md) | ExpansionHunter Denovo-style in-repeat reads |
| [experiment-fixed-graph-fragment-resampling.md](experiment-fixed-graph-fragment-resampling.md) | Allele stability under fragment resampling |
| [experiment-flank-mappability.md](experiment-flank-mappability.md) | Breakpoint flank 31-mer uniqueness |
| [experiment-fp-depth-screen.md](experiment-fp-depth-screen.md) | Internal depth at large false deletions |
| [experiment-fp-likelihood-debug.md](experiment-fp-likelihood-debug.md) | Local haplotype likelihoods at false positives |
| [experiment-fp-representation.md](experiment-fp-representation.md) | Repeat placement of strict false calls |
| [experiment-fragment-start-diversity.md](experiment-fragment-start-diversity.md) | Fragment start diversity (retracted) |
| [experiment-fullref-allele-offtarget.md](experiment-fullref-allele-offtarget.md) | Off-target placement of called alleles in the full reference |
| [experiment-gapped-aligner-literature.md](experiment-gapped-aligner-literature.md) | Gapped-alignment caller literature and an edge-mismatch screen |
| [experiment-genotype-balance-screen.md](experiment-genotype-balance-screen.md) | Genotype-aware allele balance |
| [experiment-haplotype-length-ambiguity.md](experiment-haplotype-length-ambiguity.md) | Competing haplotypes with different SV lengths |
| [experiment-haplotype-path-complexity.md](experiment-haplotype-path-complexity.md) | Complexity of the selected haplotype path |
| [experiment-joint-repeat-haplotype.md](experiment-joint-repeat-haplotype.md) | Composing same-haplotype repeat events |
| [experiment-large-indel-literature.md](experiment-large-indel-literature.md) | Large-indel caller literature screens |
| [experiment-manta-filtered-candidates.md](experiment-manta-filtered-candidates.md) | Keeping calls supported by filtered Manta candidates |
| [experiment-manta-only-clip-windows.md](experiment-manta-only-clip-windows.md) | Overlap-layout candidates in clip windows |
| [experiment-matched-allele-decoys.md](experiment-matched-allele-decoys.md) | Matched-size relocated allele decoys |
| [experiment-mate-allele-conflict.md](experiment-mate-allele-conflict.md) | Mates preferring opposite haplotypes |
| [experiment-multisnp-repeat-phase.md](experiment-multisnp-repeat-phase.md) | Multi-SNP fragment phase at repeat candidates |
| [experiment-nearby-small-variants.md](experiment-nearby-small-variants.md) | Nearby small variants as a precision feature |
| [experiment-new-precision-mechanism-audit.md](experiment-new-precision-mechanism-audit.md) | Audit for a new precision mechanism |
| [experiment-primary-algorithm-features.md](experiment-primary-algorithm-features.md) | Repeat sizing and clip-error ideas from primary papers |
| [experiment-reference-read-null.md](experiment-reference-read-null.md) | Reference-compatible reads as a local ALT null |
| [experiment-repeat-composition-guard.md](experiment-repeat-composition-guard.md) | Guarded repeat event composition (opt-in) |
| [experiment-repeat-size-rescue.md](experiment-repeat-size-rescue.md) | Fragment spans to correct repeat-size errors |
| [experiment-scalpel-allele-kmer.md](experiment-scalpel-allele-kmer.md) | Scalpel-style allele k-mer coverage |
| [experiment-scanindel-unmapped-pool.md](experiment-scanindel-unmapped-pool.md) | ScanIndel-style pooled unmapped reads |
| [experiment-smallvar-genotype-conflict.md](experiment-smallvar-genotype-conflict.md) | Small-variant genotype conflicts inside deletions |
| [experiment-structural-precision-screen.md](experiment-structural-precision-screen.md) | Deletion depth and assembly consistency |
| [experiment-unexplained-evidence.md](experiment-unexplained-evidence.md) | Unexplained read evidence (`UNEXP`) as a filter |

## Original `sv-caller` (removed)

The first caller, `crates/sv-caller`, assembled every region with any read disagreement.
It reached 28% precision on real data at about 17 minutes per Mb and has been removed
from the workspace. Paths such as `crates/sv-caller/src/...` and commands such as
`sv-caller call` in these documents no longer exist.

### Design

| Document | Purpose |
|---|---|
| [caller-design.md](caller-design.md) | Scope, evidence model, bounded state and data-pass budget |
| [implementation-plan.md](implementation-plan.md) | Milestones and acceptance criteria |
| [implementation-notes.md](implementation-notes.md) | Initial code organization and dependency choices |
| [signals.md](signals.md) | Survey of short-read SV signals and literature |
| [signal-extraction.md](signal-extraction.md) | One-scan extraction, calibration and targeted follow-up |
| [extraction-rules.md](extraction-rules.md) | Extraction defaults, CIGAR indels, SA and mate handling |
| [clustering.md](clustering.md) | Junction and breakend clustering |
| [classification.md](classification.md) | Typing, refinement and VCF representation |
| [genotyping.md](genotyping.md) | Support, filters, genotyping and validation |
| [binary-format.md](binary-format.md) | SVSIG v1 evidence storage draft (never implemented) |

### Experiments

| Document | Purpose |
|---|---|
| [experiments.md](experiments.md) | Harness experiment log for `sv-caller` |
| [assembly-iteration.md](assembly-iteration.md) | Local assembly experiments |
| [multi-context-assembly.md](multi-context-assembly.md) | Longest-supported-context assembly |
| [looped-contigs.md](looped-contigs.md) | Rejecting looped assembly walks |
| [long-deletion-backgrounds.md](long-deletion-backgrounds.md) | Bounded reduction of long deletion alleles |
| [discovery-filtering.md](discovery-filtering.md) | Repeat discovery, span evidence and final filters |
| [alternative-recruitment.md](alternative-recruitment.md) | XA and MAPQ 0 reads in local assembly |
| [long-allele-recruitment.md](long-allele-recruitment.md) | Read recruitment for long insertions |
| [allele-fit-evidence.md](allele-fit-evidence.md) | Advisory allele-fit evidence (`AFIT_*`) |
| [read-balance.md](read-balance.md) | Whether local reads explain a proposed allele |
| [symbolic-insertion-encoding.md](symbolic-insertion-encoding.md) | END coordinates of symbolic insertions |
| [precision-recall-round8.md](precision-recall-round8.md) | Tandem junction recovery and error, SNP and indel guards |
| [recall-research.md](recall-research.md) | Repeat-associated recall gaps and hypotheses |
| [specificity.md](specificity.md) | False positives on simulated reference-only windows |
| [small-variants.md](small-variants.md) | Exploratory 20–49 bp indel lane |
| [generalization-study.md](generalization-study.md) | Whether clean-simulation gains survive errors and background variation |
| [robustness-iterations.md](robustness-iterations.md) | Robustness iterations under errors, SNPs and indels |
| [robustness-checkpoint/](robustness-checkpoint/README.md) | Patches from those iterations against `f504069` |
| [manta-comparison.md](manta-comparison.md) | Running Manta on harness simulations |
| [manta-misses-generalization.md](manta-misses-generalization.md) | Chr19 events Manta found and anchored paths missed |
| [dysgu-comparison.md](dysgu-comparison.md) | Matched simulation comparison with Dysgu |

### Real data

| Document | Purpose |
|---|---|
| [hg002-real-data.md](hg002-real-data.md) | HG002 30× acquisition, library calibration and GIAB/Truvari method |
| [hg002-baseline-continuation.md](hg002-baseline-continuation.md) | Verifying the public 30× BAM and freezing the baseline |
| [real-data-experiments.md](real-data-experiments.md) | Diagnosis of the real-data gap and planned experiments |
| [novaseq-next-evaluation.md](novaseq-next-evaluation.md) | NovaSeq chr19/chr20 pilot screens |
| [novaseq-profiling.md](novaseq-profiling.md) | Profiling and correction speed-ups |

## Supporting data

The `experiment-*/` directories hold the inputs, checksums, scripts and result tables
behind the matching reports. `*.json` files at this level are archived results from
`sv-caller` evaluations.
