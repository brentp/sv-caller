# Same-haplotype repeat-event composition

## Hypothesis and evidence

Local assembly can place multiple same-sign structural edits on one read-supported
haplotype inside a tandem repeat. Emitting each gap separately can turn one compound
repeat allele into several records. A coordinate-only merge would also combine
independent nearby variants, so the experiment composes events only when their
assembled-path order and reference repeat extents agree.

At chr19:30462795 and chr19:30462987, the baseline calls are PASS deletions of 157 bp
and 80 bp, respectively, with support 9 each. The first deletion ends at 30462952,
leaving 35 reference bases before the second. The assembled haplotype contains both
edits: its 687 bp reference window becomes a 450 bp haplotype, a 237 bp net deletion.
SVX's selected diploid model favors this haplotype over reference/reference by 135.4
log-likelihood units, and 17 reads uniquely favor the haplotype. The caller's existing
event segmentation emitted the two gaps separately; the edit path itself was already
joint.

The reference repeat detector finds period 79 at both event starts. Its extents are
chr19:30462656-30462912 and chr19:30462910-30463143, overlapping by 2 bp. Period-79
base identity is 91.0% and 91.6% within those extents, and 78.4% over their union.
These are a shared, divergent repeat family with different local phase, not identical
motif copies. This supports the target as a repeat allele while showing why interval
overlap alone is only a heuristic.

## Frozen implementation

`crates/svx/src/asm.rs` composes consecutive same-sign events after the existing
opposite-sign event join. The rule requires:

- the same selected assembled haplotype;
- a reference gap of at most 100 bp between the event spans;
- a repeat extent of at least 2 bp for each event start, using the existing
  `repeat_extent` detector with maximum period 100;
- repeat extents that overlap or are separated by at most 10 bp; and
- both outer event boundaries inside the union of those extents.

The composed `Ev` preserves the unchanged reference sequence between component events,
so its allele is the same sequence as the assembled haplotype. The optional CLI switch
`--no-repeat-event-compose` disables this behavior. Unit checks cover composition of
two same-haplotype events in a synthetic repeat, exact preservation of the intervening
sequence, opt-out behavior, and a negative case in random non-repeat sequence.

This is not a motif-identity check. Two different nearby repeat motifs can have similar
periods and touching extents; the rule can also represent a deletion whose outer span
crosses a repeat boundary if both boundaries fall inside the union. A shared-period
guard alone would not fix the first risk. I checked a bounded synthetic negative with
two independently random 79 bp motifs, each repeated three times back-to-back. The
ported repeat-extent logic returns touching 79 bp extents, and the current geometry rule
would compose same-sign 20 bp events at offsets 130 and 250, spanning the motif
boundary at 237. The union still has 86.1% period-79 equality because each side is a
clean tandem array, despite the unrelated motifs. Their best circularly shifted motif
identity is 38.0%; for the chr19 target's two extent-start motifs it is 89.9%.

This suggests comparing phase-adjusted motif sequence identity could reject this
negative while retaining the target, but these two examples do not establish a safe
threshold. The target's union-wide period identity is only 78.4%, so requiring high
identity across the whole union would be too strict. No compatibility guard was
implemented or evaluated on caller data.

## Evaluation method

The rule was frozen before whole-chromosome evaluation. Both calls used the same
release build and parameters, one chromosome at a time. The raw strict lane is GIAB
Truvari (`scripts/benchmark-real-svs.sh`, with `SKIP_REFINE=1`); location-aware values
and the missed-event funnel come from `scripts/sv-funnel.py`. Manta scores use the
cached Manta callset on the same truth and confident BED. No chr20 record-level errors
were inspected or used to change the rule.

### chr19

Strict recall is TP-base / 982 confident events. Location-aware recall uses 986
truth events. The whole-call runtime was 5:10.40 with 569,996 KiB maximum RSS.

| Caller | Strict TP-base / TP-comp / FP | Strict recall | Strict precision | Location found / FP | Location recall | Location precision |
|---|---:|---:|---:|---:|---:|---:|
| svx baseline | 205 / 189 / 20 | 20.88% | 90.43% | 216 / 18 | 21.91% | 91.39% |
| svx composition | 205 / 188 / 18 | 20.88% | 91.26% | 217 / 15 | 22.01% | 92.72% |
| Manta | 138 / 130 / 16 | 14.05% | 89.04% | 191 / 9 | 19.37% | 94.48% |

The strict TP-base total hides event turnover: four truth events become matched and
four cease matching. The gains are DELs at 15677267 (197 bp), 30462830 (237 bp),
47027550 (153 bp), and 58258467 (105 bp). The losses are DELs at 4672105 (52 bp),
7153186 (68 bp), and INSs at 49700955 (93 bp) and 57319459 (170 bp). The target
237 bp truth deletion is one of the four gains. Location-aware matching gains four
truth events and loses three: DELs at 15677267, 30462830, 47027550, and 58258467
are gained; DEL 4672105 and INSs 49700955 and 57319459 are lost.

Against Manta, svx composition has 28 Manta-only strict truth events and 63 Manta-only
location-aware truth events. svx also finds 95 additional strict and 89 additional
location-aware truth events. Precision improves over the svx baseline by 0.83
percentage points strict and 1.33 points location-aware, with unchanged strict recall
and a net gain of one location-aware event. Strict precision remains 2.22 points above
Manta; location-aware precision remains 1.76 points below Manta.

The strict funnel for the composed calls is: 205 strict, 12 insertion-location,
14 wrong-length, 26 wrong-type, 293 filtered (272 LowSupport, 12 Unbridged, 8 Small,
1 LowAlleleFraction), 65 one-end, 51 no-allele, and 320 none.

### chr20 aggregate (rule frozen)

No individual chr20 calls were examined. The call runtime was 4:19.17 with 705,720 KiB
maximum RSS.

| Caller | Strict TP-base / TP-comp / FP | Strict recall | Strict precision | Location found / FP | Location recall | Location precision |
|---|---:|---:|---:|---:|---:|---:|
| svx baseline | 180 / 170 / 22 | 22.44% | 88.54% | 188 / 14 | 23.38% | 92.71% |
| svx composition | 180 / 170 / 20 | 22.44% | 89.47% | 186 / 14 | 23.13% | 92.63% |
| Manta | 136 / 123 / 9 | 16.96% | 93.18% | 170 / 3 | 21.14% | 97.95% |

Strict truth-key matching has one gain and one loss versus baseline, so the TP-base
total is unchanged. Location-aware matching has one gain and three losses, for a net
loss of two events. Compared with composition, Manta has 31 strict-only and 61
location-only truth events; composition has 75 additional strict and 77 additional
location-aware events. Strict precision improves over baseline by 0.93 percentage
points, while location precision decreases by 0.08 points. Composition remains below
Manta by 3.71 points strict and 5.32 points location-aware.

## Result and limitation

The experiment lowers false-call counts on both chromosomes, but the chr19 matched
truth set turns over materially, and chr20 loses two location-aware events without
improving location precision. This is not evidence that the current repeat-extent
criterion is safe enough for adoption. Keep the implementation isolated for review;
the next experiment should add a sequence-compatibility guard and explicit negative
fixtures for two distinct adjacent repeats and an event crossing a repeat boundary,
then rerun chr19 before any frozen chr20 evaluation.
