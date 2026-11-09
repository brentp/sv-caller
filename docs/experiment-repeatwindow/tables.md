### Strict raw GIAB Truvari

| Scope | Caller | TP-base / truth | Recall | TP-comp | FP | Precision |
|---|---|---:|---:|---:|---:|---:|
| chr19.sets4 | svx-v38 | 120/566 | 21.20% | 108 | 5 | 95.58% |
| chr19.sets4 | repeatwindow-v1 | 127/566 | 22.44% | 114 | 9 | 92.68% |
| chr19.sets4 | manta | 77/566 | 13.60% | 72 | 8 | 90.00% |
| chr20.wide | svx-v38 | 46/160 | 28.75% | 42 | 1 | 97.67% |
| chr20.wide | repeatwindow-v1 | 48/160 | 30.00% | 44 | 1 | 97.78% |
| chr20.wide | manta | 35/160 | 21.88% | 30 | 1 | 96.77% |
| whole.chr19 | svx-v38 | 204/982 | 20.77% | 189 | 20 | 90.43% |
| whole.chr19 | repeatwindow-v1 | 216/982 | 22.00% | 200 | 29 | 87.34% |
| whole.chr19 | manta | 138/982 | 14.05% | 130 | 16 | 89.04% |
| whole.chr20 | svx-v38 | 179/802 | 22.32% | 169 | 22 | 88.48% |
| whole.chr20 | repeatwindow-v1 | 189/802 | 23.57% | 179 | 26 | 87.32% |
| whole.chr20 | manta | 136/802 | 16.96% | 123 | 9 | 93.18% |

### Unchanged location-aware score

| Scope | Caller | Truth found / truth | Recall | TP-comp | FP | Precision |
|---|---|---:|---:|---:|---:|---:|
| chr19.sets4 | svx-v38 | 129/570 | 22.63% | 109 | 4 | 96.46% |
| chr19.sets4 | repeatwindow-v1 | 136/570 | 23.86% | 115 | 8 | 93.50% |
| chr19.sets4 | manta | 104/570 | 18.25% | 90 | 3 | 96.77% |
| chr20.wide | svx-v38 | 46/161 | 28.57% | 42 | 1 | 97.67% |
| chr20.wide | repeatwindow-v1 | 48/161 | 29.81% | 44 | 1 | 97.78% |
| chr20.wide | manta | 43/161 | 26.71% | 37 | 0 | 100.00% |
| whole.chr19 | svx-v38 | 215/986 | 21.81% | 191 | 18 | 91.39% |
| whole.chr19 | repeatwindow-v1 | 227/986 | 23.02% | 203 | 26 | 88.65% |
| whole.chr19 | manta | 191/986 | 19.37% | 154 | 9 | 94.48% |
| whole.chr20 | svx-v38 | 187/804 | 23.26% | 177 | 14 | 92.67% |
| whole.chr20 | repeatwindow-v1 | 197/804 | 24.50% | 188 | 17 | 91.71% |
| whole.chr20 | manta | 170/804 | 21.14% | 143 | 3 | 97.95% |

### Paired exact-allele comparisons

| Scope | Strict truth gained/lost | Location truth gained/lost | Manta strict missed, v38 → candidate | Manta location missed, v38 → candidate | Exact scored caller alleles gained/lost | All PASS alleles gained/lost |
|---|---:|---:|---:|---:|---:|---:|
| chr19.sets4 | 7/0 | 7/0 | 13 → 13 | 32 → 32 | 17/7 | 20/8 |
| chr20.wide | 2/0 | 2/0 | 8 → 7 | 16 → 15 | 2/0 | 8/0 |
| whole.chr19 | 12/0 | 12/0 | 28 → 23 | 69 → 64 | 30/10 | 34/11 |
| whole.chr20 | 10/0 | 10/0 | 31 → 29 | 61 → 59 | 16/2 | 27/2 |

Truth joins use complete `(chrom, POS, REF, ALT)` keys. Caller allele changes include representation replacements; all-PASS includes unscored sizes/regions. These are not truth-event losses. Full keys are represented by allele SHA256 plus coordinates in `paired-truth-alleles.tsv`; `manta-missed.tsv` lists every Manta-found/candidate-missed truth allele under both definitions.

### Unchanged funnel, v38 → candidate

| Category | chr19 sets4 | chr20 wide | whole chr19 | whole chr20 |
|---|---:|---:|---:|---:|
| filtered:LowAlleleFraction | 1 → 1 | 0 → 0 | 1 → 1 | 1 → 1 |
| filtered:LowSupport | 163 → 157 | 34 → 34 | 275 → 264 | 224 → 206 |
| filtered:Small | 5 → 5 | 3 → 3 | 9 → 9 | 24 → 24 |
| filtered:Unbridged | 9 → 8 | 6 → 6 | 11 → 11 | 20 → 20 |
| ins-location | 9 → 9 | 0 → 0 | 11 → 11 | 8 → 8 |
| no-allele | 29 → 29 | 11 → 11 | 51 → 51 | 53 → 53 |
| none | 176 → 176 | 34 → 33 | 317 → 313 | 218 → 221 |
| one-end | 47 → 45 | 17 → 17 | 65 → 63 | 46 → 36 |
| strict | 120 → 127 | 46 → 48 | 204 → 216 | 179 → 189 |
| wrong-length | 4 → 4 | 2 → 2 | 15 → 16 | 11 → 24 |
| wrong-type | 7 → 9 | 8 → 7 | 27 → 31 | 20 → 22 |

The complete per-filter funnel, including Manta, is in `funnel-counts.tsv`. OneEnd and NoAllele are the `one-end` and `no-allele` rows. `wrong-length` is the unchanged funnel size category.

### Reference-window containment remeasurement

| Scope | Breakpoints ±100 bp contained, v38 → candidate | Truth repeat ±100 contained | v38 strict misses without breakpoint containment | Of strict gains, newly breakpoint-contained | Partial TR shortfall median bp, v38 → candidate |
|---|---:|---:|---:|---:|---:|
| chr19.sets4 | 457 → 495 / 570 | 236 → 273 | 92 → 63 | 4 | 113 → 72 |
| chr20.wide | 139 → 146 / 161 | 70 → 73 | 17 → 10 | 2 | 127 → 97 |
| whole.chr19 | 780 → 854 / 986 | 387 → 459 | 174 → 113 | 5 | 104.5 → 68 |
| whole.chr20 | 664 → 715 / 804 | 317 → 370 | 116 → 73 | 10 | 125 → 97.5 |

Partial shortfall is the minimum sum of missing left/right flank bases among overlapping viable windows, conditioned on incomplete containment; the populations change. This is a v38 remeasurement, not a direct reproduction of afun’s v37 selected 749-event cohort. Whole chr19 has 174 v38 strict misses without breakpoint containment, reduced to 113; only 5 of its 12 new strict calls newly gain that containment. Window containment is neither necessary nor sufficient for a strict match.

### Window and recruitment cost

| Scope | Baseline windows / skipped | Actual extra windows | Expanded / truncated / over-cap seeds | Split / budget-skipped proposals | Extra windows ≥2800 bp / max bp | Extra selected reads / recruited mates |
|---|---:|---:|---:|---:|---:|---:|
| chr19.sets4 | 14012 / 5 | 6141 | 8624 / 67 / 0 | 10 / 27 | 4 / 2993 | 989748 / 4742 |
| chr20.wide | 4883 / 3 | 1373 | 2064 / 205 / 0 | 6 / 13 | 7 / 2995 | 254194 / 1590 |
| whole.chr19 | 22024 / 9 | 9557 | 13528 / 149 / 0 | 18 / 60 | 6 / 2993 | 1517822 / 7938 |
| whole.chr20 | 15384 / 18 | 4092 | 6536 / 740 / 1 | 36 / 302 | 19 / 2995 | 820264 / 11139 |

Read/mate counts are observations across windows, not distinct fragments. The executable’s `added`, `split` and `near_max` proposal counters precede cross-component coordinate deduplication; actual executed windows above come from the audit stream. Near-max means ≥2800 bp. Every executed window remains ≤3000 bp. `window-read-effects.tsv.gz` preserves per-window read effects.

| Scope | v38 cached caller seconds | Same-binary off seconds | Candidate seconds | Candidate max RSS KiB | Off max RSS KiB |
|---|---:|---:|---:|---:|---:|
| chr19.sets4 | 80.98 | 82.94 | 109.80 | 100580 | 78416 |
| chr20.wide | 34.25 | 32.28 | 50.95 | 73656 | 73648 |
| whole.chr19 | not directly comparable | not run | 211.64 | 570068 | not measured |
| whole.chr20 | not directly comparable | not run | 188.43 | 691192 | not measured |

Panel seconds sum independent slice wall times, max two workers; observed panel driver wall times are in the run logs. Whole chromosomes ran sequentially in 211.64 s and 188.43 s, each below 10 minutes. Cached whole baseline had optional novel accounting (24.7 s chr19, 191.3 s chr20) and lacks `/usr/bin/time -v`, so its total wall/RSS is not a controlled comparison. Its assembly times were 108.5/99.7 s versus candidate 186.3/169.4 s. Same-binary panel off runs provide the cleaner cost comparison.
