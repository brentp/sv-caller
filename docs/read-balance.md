# Checking whether local reads explain a proposed allele

A complete candidate allele can fit its supporting reads while failing to explain
other reads at the same locus. This is common when an assembled insertion recovers
one junction but collapses or replaces repeat copies in the middle. The new check
compares bounded local, confidently mapped reads with the complete ALT haplotype,
reference, and already supported nearby ALT hypotheses.

## Policy

- Require the usual fragment minimum to prefer ALT over reference by the existing
  alignment-score margin. This supplements the existing whole-read junction test.
- A read scoring above 32 on every available haplotype is unexplained. A score of 32
  permits, for example, a ten-base gap plus one mismatch. Require at least two
  unexplained fragments and at least 10% of all examined fragments before using
  this as contradictory evidence. These are exploratory thresholds, not calibrated
  genotype probabilities.
- An unexplained deletion receives `UnexplainedReads`. A supported insertion whose
  complete sequence is contradicted keeps its positional observation but withholds
  sequence and size. Unknown-length insertions receive no new mate-tag requirement.
- Another precise ALT with the usual independent fragment support can explain a
  read on a second non-reference haplotype. The code does not assume every diploid
  locus has a reference allele. It does not impose a two-call-per-window limit.

Evidence is orthogonal per fragment: an ALT-fitting mate does not explain another
mate's missing payload, and a tied flanking mate does not erase ALT evidence. The
examined-fragment denominator is a union, so a molecule counts once even when its
reads show different evidence. Tied reference/ALT reads contribute to the denominator
without becoming positive or negative allele support.

Use only retained high-MAPQ signal and ordinary context reads for this check. XA,
MAPQ 0 and mate-rescued sequence continue to help assembly but do not become new
confident anchors. Reads must fit entirely inside a breakpoint's bounded reference
flank, or bridge both flanks of a long deletion. The latter is important: their BAM
reference span is much longer than their actual sequence.

## Implementation and tests

Reuse WFA scoring, with free reference ends but full read alignment. Build alternate
haplotypes lazily only when a read fits neither the selected ALT nor reference.
Index both breakpoints of supported hypotheses, preserving an alternate whose far
endpoint lies near the current junction. Reference-fetch errors propagate rather than silently exporting an untested allele.

The score contig for a deletion now preserves any nonempty replacement sequence,
as the default ungapped fit and VCF writer already do. Both new FILTER names are
declared in VCF metadata. Tests cover mixed mates, tied reads, second non-reference
haplotypes, a 1 kb reference gap, replacement sequence, error propagation, nearby
independent events and unresolved insertions.

Set `Config::unexplained_score` to zero to disable the extra test. Existing primary
match rules, case selection and informative-fragment definitions are unchanged.

## Validation limits

This recovered implementation deliberately omits the failed prototype's blanket
allele count, missing-mate filter and automatic merge reselection. The prototype's
80.6% development precision is not a result for this version. The accepted version
requires fresh measurements.

These simulations have one event and no background variants. Supported alternate
hypotheses protect some compound genotypes; an undiscovered second variant or a
misplaced high-MAPQ read can still look unexplained. A real-read benchmark remains
necessary before treating this evidence as calibrated genotyping or clinical accuracy.

## Measured result against dbb9c00

| Metric | chr19 baseline → read check | chr20 baseline → read check |
|---|---:|---:|
| Primary matches | 574 → 580 | 471 → 481 |
| Resolved matches | 519 → 518 | 444 → 444 |
| Exact matches | 502 → 501 | 430 → 430 |
| Event-window extras | 218 → 204 | 192 → 181 |
| Excluded edge/outside calls | 199 → 196 | 60 → 58 |
| Scored precision | 72.47% → 73.98% | 71.04% → 72.66% |
| Null-window calls | 0 / 988 → 0 / 988 | 0 / 802 → 0 / 802 |

All 1,045 baseline primary matches survive. The 16 new primary matches come from
withholding questionable insertion sizes, not discovering new resolved alleles.
One formerly exact chr19 insertion now has unknown size; no chr20 resolved match
is lost. Combined scored precision rises 71.82% → 73.37%, with 25 fewer scored
extras and five fewer excluded calls. Manta remains at 85.13% combined scored
precision; the gap is still substantial. The caller retains 504/538 Manta primary
matches and 469/484 Manta resolved matches under the same primary scoring.

A fresh strict 20–49 bp comparison against dbb9c00 is unchanged: 419/480 resolved
matches (412 exact, seven equivalent), 46 extras and no calls in 480 null windows.
This is distinct from the older small-pilot baseline before XA/hidden-split changes.

The checksummed two-worker cached-BAM chr19 benchmark measured 311.82 → 343.92
child CPU seconds for 1,976 BAMs, an observed 10.3% increase. Other experiments ran
concurrently and CPU-frequency/scheduling effects limit speed-ratio precision;
this is not a clean microbenchmark or a runtime optimization. Original report
hashes, exact class counts, input identity and binary hashes are in
[recovered-precision-results.json](recovered-precision-results.json).
