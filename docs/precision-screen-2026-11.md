# Precision screens on cached chr19 and chr20 calls

These exploratory screens used existing outputs, not a new caller build. The
checkout already contained uncommitted changes. No production filter is adopted.
The current whole-chromosome comparison and complete funnels are in
[experiment-mergedseed.md](experiment-mergedseed.md).

## Competing nearby calls

A screen of `eval-thread-v1-chr19` had 182 Truvari TP-comp and 26 FP calls.
Two pairs of false deletion calls were within 250 bp of one another. No FP was
within 250 bp of a TP; at 500 bp one additional FP was near a TP. Most FPs were isolated from other calls by more than 500 bp. Some extras
have high quality and support. A proximity-only arbitration can remove at most
one call from each of the two close FP pairs, and can remove real neighboring
variants; it cannot explain most false calls. The older cached thread baseline
is not the current merged-seed baseline.

The aggregate check on cached chr20 had 161 TP-comp and 24 FP, with an
overlapping TP–FP pair and two FP–FP pairs within 500 bp. A proximity veto
therefore risks a true call. The investigator inspected chr20 individual
neighborhoods despite the intended aggregate-only holdout; it is no longer
untouched for this hypothesis. A future test should use another sample or
contig. Read-level shared-fragment arbitration could be more discriminating,
but VCFs do not retain the necessary provenance and the small upper bound makes
it a lower priority.

## Symbolic insertion payloads

[Evidence screen](evidence-precision-screen.md) examines retained payload-bearing
symbolic calls in an older experimental callset. Entropy did not separate the
near-truth and distant calls across both chromosomes. The sample was too small
for a support threshold. A follow-up BAM screen found clip quality and agreement overlap, while a
both-sided clip rule lost 5 of 19 near-truth calls in the selected subset. These results are not a new
strict or location-aware caller benchmark.

## Flank mappability

[Flank mappability screen](experiment-flank-mappability.md) found a weak
precision–recall tradeoff on chr19 and no false-positive reduction at the frozen
cutoff on chr20. Its reference index contains only chr19 and chr20, so it is a
proxy for genome-wide uniqueness, not an assessment of actual supporting reads.
