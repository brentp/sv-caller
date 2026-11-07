# Precision and recall: resumed experiments

Baseline: 5e6ce22, with read correction and structural-edit reduction. The fixed
stress120, gnomad200 and clean reports are `main7.*` in the local evaluation archive.
Chr19 is development; only chr20 aggregates are inspected. All comparisons retain
paired nulls and existing match rules. No parameter grid is being run.

## Tandem duplication recovery with independent evidence

Recovered the earlier duplication prototype and applied its caller-only diff to
5e6ce22 (the old dependency-path edit is excluded). It represents a long tandem
copy by its end-to-start junction in allele fitting and genotyping, preserves the
copied reference interval for VCF output, and collects outward-facing pairs and
read-start depth. Long duplication calls need outward pair support or a consistent
copy-depth gain; a measured flat interval depth vetoes the call. Defaults were
frozen before this remeasurement: two pairs, 1.22 depth support, 1.1 flat-depth veto.
The previous worker's parameter-development history is incomplete, so held-out
remeasurement and guard panels matter.

Caller tests: 190 unit tests and four integration tests pass after applying to the
current baseline. Frozen release executable SHA256:
`8d2b04c39793d6d15578b43755f6a5af679606b209aab4abf0db56ec01ece943`.

Chr19 gnomad200: 180→193 matches (90.00%→96.50% recall), 14→7 event extras,
zero null calls, precision 92.78%→96.50%. All 180 baseline matches and all known-length
matches are retained. Manta on exactly the same events: 143 matches (71.50%),
11 extras, no nulls, 92.86% precision. Manta-only events fall 16→4. Wall 452 s.
The initial post-processing command failed to write uv's cache; benchmark generation
completed correctly and scoring was rerun separately against the saved report.
Chr20 gnomad200: 173→183 matches (86.50%→91.50%), 11→8 extras, zero
null calls, precision 94.02%→95.81%. All baseline matches are retained.
Manta: 132/200 (66.00%), 19 extras, 87.42% precision. Manta-only falls 13→3.
Wall 379 s. Combined gnomAD recall 88.25%→94.00%, precision 93.39%→96.16%,
Manta-only 29→7 (Manta recall 68.75%, precision 90.16%).

Stress120 chr19 is unchanged at 77/120, 20 extras, zero null calls: recall
64.17%, precision 79.38%; Manta 29.17% recall, 81.40% precision, Manta-only zero.
Wall 456 s. Chr20 stress also stays unchanged: 91/120, 13 event extras, one
null call, 75.83% recall, 86.67% precision, Manta-only zero, wall 384 s.
Manta chr20: 30.00% recall, 90.00% precision. Neither stress panel loses a
baseline match. This change meets the recall/precision goal on generated gnomAD
alleles, but the GIAB stress precision gap remains open.

Clean200 guard panels reuse exactly matching case records from main7's full clean
reports (case dictionaries and profiles verified equal before subsetting): chr19
138→137 matches, extras unchanged at 31, recall 69.00%→68.50%, precision
81.66%→81.55%; chr20 153→153, extras 19→18, recall 76.50%, precision
88.95%→89.47%, no null calls on either panel. Manta clean200 chr19/chr20: 62/200 and 70/200,
precision 86.11% and 92.11%, with one Manta-only event per contig both before
and after. The development loss is a
length-unknown long insertion becoming imprecise in a repeat; junction equivalence
and competing duplication hypotheses remain a limitation. The gnomAD gain is
substantial on both contigs despite this one guard-panel loss.

Remaining development Manta-only cases are three deletions and one wrong-copy-count
duplication. The duplication is called at three times its true copied length; this
suggests comparing repeat-family dosage and candidate sizes, rather than accepting
all copy counts on junction support. Do not tune a rule to that case. Missing depth
or partially covered flanks must not be treated as conclusive copy-depth evidence.
A static review also identified a mapping limitation: read-start depth counts only
accepted alignments, so an unmappable interior can appear to have no copy gain,
even with real outward pairs. The flat-depth veto is not mappability-normalized.
An explicit callable-depth mask or reference-mappability-aware depth model is a
follow-up; current simulated precision does not establish repeat-region sensitivity
in whole genomes.

## Other paths retained

- Investigate no-SV background overreach and coherent diploid background haplotypes.
  Current per-fragment maxima can select different background paths for each read.
- Investigate unknown-insertion anchor/mate provenance and independent evidence
  filtering; most remaining stress extras arise around long insertions.
- Complete the matched dysgu comparison and extract method ideas from its paper.
  Its defaults and classifier need to be documented; do not fit to held-out cases.

The earlier prototypes remain in `docs/robustness-checkpoint/`. They are useful
paths with measured tradeoffs, including the precision gains that cost some recall.

## Reproduction and interpretation

The frozen tandem binary was built with `CXX=clang++-18 CC=clang-18
CARGO_BUILD_JOBS=2 cargo build --release -p sv-harness`, in the root checkout's
private `target/`. The current baseline binary was separately built from 5e6ce22.
Run `sv-harness run` with seed 7, three threads, the chr19 or chr20 scoped reference,
`--sites data/gnomad/gnomad.v4.1.sv.sites.chr19.vcf.gz` (or chr20),
`--sizes 50-50000 --cases 200 --base-error 0.005 --background-snp-rate 0.001
--background-indel-rate 0.0002`. Stress uses the GIAB VCF and benchmark BED, 120
cases and the same error profile; clean200 uses the GIAB sources, 200 cases and
default base error 0.002 with no background variation. Each includes paired nulls.
All harness matching rules are unchanged. Precision is matches divided by matches
plus event extras plus null calls; outside/edge calls are retained in the report
but are outside this metric. The scope limits and symbolic generated alleles mean
these are controlled simulations, not evidence of whole-genome clinical accuracy.

The junction model does not require a read or contig spanning the duplicated
interval: evidence comes from its two ends, whole-read approximate haplotype fit,
outward fragment geometry and interval depth. Exact equality is used only to
recognize an already reconstructed insertion as a reference copy; imperfect
reconstructions can still use the ordinary insertion path. The supplied stress
panels are the empirical check for background SNP/indel tolerance, rather than an
assumption that reference-copy recognition will always work.
