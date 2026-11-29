# Strict svx–Manta call agreement as a precision filter

## Question and frozen rule

Could exact call agreement with Manta remove svx false positives? I used only cached
whole-chromosome PASS callsets. The chr19 rule was frozen first: retain a PASS svx call
when it appears as `tp-comp` in a direct Truvari comparison with Manta as base and svx as
comparison. Matching used the same settings as the raw GIAB lanes: Truvari 5.5.0,
confident BED, `--pick ac --passonly -r 2000 -C 5000 --dup-to-ins -B -1 --sizemin 50
--sizefilt 30`. This requires size, sequence and position agreement under those settings.
The retained svx VCF was then bench-scored against truth. Chr20 was evaluated only in
aggregate after the rule was frozen; no individual chr20 call was inspected.

The input groups were the cached `mergedseed-v1` and Manta whole-chromosome evaluations
under `.sv-harness/realpanel/whole/eval-{mergedseed-v1,manta}-chr{19,20}`. No code or
caller was changed or run.

## Call-level concordance

| Contig | svx truth TP / FP before | Manta truth TP / FP before | Strictly matched svx calls by truth label | Strictly matched Manta calls by truth label | Unmatched svx TP / FP | Unmatched Manta TP / FP |
|---|---:|---:|---:|---:|---:|---:|
| chr19 | 189 / 20 | 130 / 16 | 105 TP, 1 FP | 104 TP, 1 FP | 84 / 19 | 26 / 15 |
| chr20 | 170 / 22 | 123 / 9 | 96 TP, 0 FP | 96 TP, 0 FP | 74 / 22 | 27 / 9 |

On chr19, one Manta TP call matched two svx TP representations, so the direct Truvari
comparison has 106 matched svx records but 105 matched Manta records. The other shared
false call is an FP in both callers. No svx FP matched a Manta TP on either contig. On
chr20 all 96 matches are one-to-one and TP for both callers.

Most svx FPs are discordant with Manta: 19/20 on chr19 and 22/22 on chr20. Agreement
also excludes many true calls: 84/189 svx TP-comp calls on chr19 and 74/170 on chr20.

## Truth-scored agreement subset

| Contig / calls | Truvari strict TP-base / eligible truth | Strict TP-comp / FP | Strict precision / recall | Location found / truth | Location FP | Location precision / recall |
|---|---:|---:|---:|---:|---:|---:|
| chr19 svx baseline | 205 / 982 | 189 / 20 | 90.43% / 20.88% | 216 / 986 | 18 | 91.39% / 21.91% |
| chr19 Manta baseline | 138 / 982 | 130 / 16 | 89.04% / 14.05% | 191 / 986 | 9 | 94.48% / 19.37% |
| chr19 strict agreement subset | 111 / 982 | 105 / 1 | 99.06% / 11.30% | 114 / 986 | 1 | 99.06% / 11.56% |
| chr20 svx baseline | 180 / 802 | 170 / 22 | 88.54% / 22.44% | 188 / 804 | 14 | 92.71% / 23.38% |
| chr20 Manta baseline | 136 / 802 | 123 / 9 | 93.18% / 16.96% | 170 / 804 | 3 | 97.95% / 21.14% |
| chr20 strict agreement subset | 105 / 802 | 96 / 0 | 100.00% / 13.06% | 105 / 804 | 0 | 100.00% / 13.06% |

Agreement raises precision by 8.63 percentage points on chr19 and 11.46 points on chr20,
but strict truth recall drops by 94 and 75 events, respectively. Location-aware truth found
drops by 102 on chr19 and 83 on chr20. The strict consensus output has 106 calls on chr19
and 96 on chr20.

Manta finds 28 strict and 69 location-aware events absent from baseline svx on chr19; the
agreement subset still misses 28 and 77. On chr20, Manta-only counts are 31 strict and 61
location-aware against baseline svx, and 31 and 65 against the agreement subset.

## Interpretation

This is a useful upper bound for a conservative two-caller intersection, not a general
svx precision improvement. A strict agreement filter reaches 99–100% precision here by
discarding roughly 42–49% of baseline strict truth detections. Its output is dependent on
Manta's callset and shares one chr19 false positive with Manta. An oracle that knew which
discordant svx calls were false could remove 19 chr19 FPs while preserving all 189
TP-comp calls (189/(189+1) = 99.47% strict precision), and all 22 chr20 FPs while
preserving 170 TP-comp calls (100%). Agreement alone cannot identify those unagreed true
calls, so this no-recall-loss bound is not defensible as a rule.

The comparison does not show Manta adding calls to svx: it only retains calls both
callers already made. It also cannot validate Manta-shared errors, and agreement criteria
will vary with caller versions, filters and reference representation. I do not recommend
it as an svx default; it is suitable only for an application that explicitly chooses the
precision–recall tradeoff and accepts Manta dependence.

## Reproduction

Direct call matching and consensus-subset benchmarks are retained under
`.sv-harness/realpanel/whole/ensemble-concordance/`. For each contig, the direct comparison
command was:

```sh
truvari bench -b eval-manta-chr19/calls.pass.vcf.gz \
  -c eval-mergedseed-v1-chr19/calls.pass.vcf.gz -o chr19-strict \
  -f hs38DH.fa --includebed eval-mergedseed-v1-chr19/confident.bed \
  --pick ac --passonly -r 2000 -C 5000 --dup-to-ins -B -1 \
  --sizemin 50 --sizefilt 30
```

The chr20 output reports aggregate counts only. Truth scoring used
`scripts/benchmark-real-svs.sh` with `SKIP_REFINE=1`, followed by
`scripts/sv-funnel.py`; strict denominators are Truvari's eligible truth counts (982 on
chr19, 802 on chr20), while the funnel denominators include location-aware truth events
(986 and 804).
