# Selected haplotype path complexity screen

## Question and frozen feature

This is a diagnostic screen for whether false calls in complex repeats are carried by
haplotype paths that combine more than one structural edit. It follows prior work on
repeat-path ambiguity and multi-event repeat phasing (`experiment-fp-likelihood-debug.md`,
`experiment-multisnp-repeat-phase.md`, and `experiment-joint-repeat-haplotype.md`). Those
experiments did not establish a general call-level discriminator.

The frozen feature is: find the best-scoring diploid haplotype pair in the existing debug
output; within that pair, find a haplotype containing an event of the same type as the
target call, whose start is within 150 bp and whose absolute size is at least 75% of the
target size. On each selected event-matching haplotype, count **all** path edits whose
absolute net length is at least 50 bp. Mark the call complex if any matching haplotype
contains at least two such edits. Only target-event assignment uses the 150 bp and 75%
criteria. Extra path edits have no distance restriction. Missing target-matching selected
haplotypes are an abstention and are retained by the simulated filter. This rule was fixed
on chr19 before the chr20 aggregate run; chr20 was not used to change it.

## Method

I used the cached mergedseed baseline executable with SHA256
`31f7f9a0824f284b711ef16387a3ad1698a8e06166b465b64c0764f116937153`. I extracted
indexed BAM windows spanning 5 kb on either side of each target, then ran one local call
at a time with `SVX_DEBUG` set to the target position. No production source was changed.
The chr19 diagnostic pass covered all 20 strict false-positive records and all 189
`tp-comp` records in the current cached VCF (the earlier exploratory note said 188; direct
iteration of this VCF yields 189). The separate whole-callset pass classified every PASS
call before filtering and rebenching. Chr20 used the same whole-callset method across all
194 PASS calls; no individual chr20 records were inspected.

Temporary row tables, concise per-window debug output, rebench VCFs, and logs are under
`/tmp/hap-complexity-expanded`, `/tmp/hap-complexity-chr19-calls`,
`/tmp/hap-complexity-chr20`, and `/tmp/hap-complexity-rebench`. The 209-target chr19
diagnostic sweep took 14.56 seconds, peak RSS 58,244 KiB. The chr19 whole-callset sweep
took 15.38 seconds, peak RSS 37,904 KiB. The 194-target chr20 sweep took 12.17 seconds,
peak RSS 49,284 KiB. All target-window caller processes exited successfully.

For the simulated filter, I removed only PASS calls marked complex and rebuilt Truvari
with the same cached chr19/chr20 truth, confident BED, reference, and GIAB settings as the
baseline. Location-aware scores use `scripts/sv-funnel.py`. Strict recall below uses the
Truvari truth denominator (`base cnt`, 982 for chr19 and 802 for chr20); the location-aware
funnel has 986 and 804 truth events, respectively.

## Chr19 feature coverage

| Class | Targets | Window with assembled locus | Selected pair has matching event hap | Complex feature |
|---|---:|---:|---:|---:|
| Strict FP | 20 | 19 | 12 | 6 (30.0%) |
| `tp-comp` | 189 | 168 | 107 | 9 (4.8%) |

Among only targets with a selected matching event hap, the feature occurred in 6/12 FP
calls and 9/107 `tp-comp` calls. Thus it is enriched among FPs, but most target calls have
no selected matching carrier path to assess. The local-window VCF reproduced a matching
type/position/size call for all 209 targets; this is a local-window parity check, not a
replacement for whole-chromosome calling.

## Rebench results

| Slice / caller | Strict TP / truth | Strict FP | Strict precision | Strict recall | Location found / truth | Location FP | Location precision | Location recall |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chr19 baseline svx | 205 / 982 | 20 | 90.43% | 20.88% | 216 / 986 | 18 | 91.39% | 21.91% |
| chr19 simulated filter | 196 / 982 | 14 | 92.78% | 19.96% | 206 / 986 | 12 | 93.81% | 20.89% |
| chr19 Manta | 138 / 982 | 16 | 89.04% | 14.05% | 191 / 986 | 9 | 94.48% | 19.37% |
| chr20 baseline svx | 180 / 802 | 22 | 88.54% | 22.44% | 188 / 804 | 14 | 92.71% | 23.38% |
| chr20 simulated filter | 174 / 802 | 19 | 89.62% | 21.70% | 182 / 804 | 11 | 93.99% | 22.64% |
| chr20 Manta | 136 / 802 | 9 | 93.18% | 16.96% | 170 / 804 | 3 | 97.95% | 21.14% |

Strict precision uses Truvari `TP-comp / (TP-comp + FP)`; strict TP/truth and recall use
`TP-base / base cnt`. Location-aware precision and recall come from the funnel's
insertion-location rule.

The filter removed 15/209 chr19 calls (6 strict FPs, 9 strict TPs) and 9/194 chr20 calls
(3 strict FPs, 6 strict TPs). Paired strict truth-key comparisons found 9 lost and 0 gained
keys on chr19, and 6 lost and 0 gained on chr20. The chr19 location funnel lost 10 truth
events overall: 7 strict-to-none, 1 strict-to-wrong-type, and 2 insertion-location-to-none;
one strict event moved to insertion-location and remained found. The chr20 location funnel
lost 6 strict events, all strict-to-none.

Manta-only strict truth keys increased from 28 to 31 on chr19 and from 31 to 32 on chr20
after the filter. Manta-only location-aware truth events increased from 69 to 72 on chr19
and from 61 to 62 on chr20. The filter therefore raises precision by 1.1–2.4 percentage
points, but loses true events on both chromosomes. It does not meet the requested recall
improvement target; chr20 precision remains below Manta in both scoring modes, and chr19
location-aware precision remains below Manta.

## Chr19 flagged-path review and salvage prospects

All six flagged strict FPs are deletions. Their selected carrier paths are not one uniform
error class:

| FP call | Other structural edits on the selected target path | Nearby GIAB context | Reading |
|---|---|---|---|
| 351,468 DEL60 | Seven additional DEL edits, 52–142 bp, spread about 1.2 kb | Nearby DEL96 and DEL249 plus other indels | Dense path segmentation; this screen does not support one compound replacement. |
| 410,763 DEL296 | Another DEL74 about 394 bp downstream; an alternate selected hap has DEL37 there | Nearby GIAB records are INS123 and INS74 | Competing repeat-length paths, not a clear deletion composition. |
| 4,511,363 DEL396 | Repeated DEL396 about 548 bp downstream | Nearby DEL99 and INS99/INS198 | Repeat-copy alternatives; no matching large GIAB deletion. |
| 30,462,795 DEL157 and 30,462,987 DEL80 | Both calls share a selected hap with both edits; net deletion is 237 bp | GIAB DEL237 at 30,462,830 | Previously documented compound-allele example in `experiment-fp-representation.md`; not rerun here. |
| 56,744,844 DEL183 | Two more DEL183 edits about 306 and 785 bp downstream | Nearby GIAB INS672 and shorter events | Repeated path length, with no supported DEL549 truth allele. |

The nine feature-positive chr19 `tp-comp` controls include six deletions and three
insertions. One matching selected path has two structural edits in five calls; two more
calls each have two matching selected paths with two edits each. One call has a path with
three edits, and one has a path with eight. Multi-edit paths therefore also occur on true
alleles, with both event types represented. A veto discards true calls. The only reviewed
path that suggests a
specific strict-truth rescue is the 30.46 Mb compound deletion already analyzed in the
earlier representation study. The other five FP patterns do not share a clear corrected
allele; this screen supplies no general, evidence-backed reconstruction rule.

This case review is limited to the six chr19 false calls marked by the frozen feature and
the aggregate feature-positive chr19 true controls. It did not inspect chr20 cases.

## Interpretation and limits

The selected-path feature enriches for FPs in the chr19 development slice and transfers in
direction on chr20. It is not a suitable veto: some true alleles also use multi-edit
selected paths, while most calls lack a matching event in the selected pair. A generic
multi-event path can also reflect two nearby real variants, one complex allele, or repeat
graph segmentation; this screen does not distinguish those explanations. The local
window procedure and haplotype assignment are diagnostics, not production call
reconstruction. No source change or adoption is recommended.
