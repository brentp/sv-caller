# Reference-compatible reads as a local ALT-support null

## Hypothesis

Some repeat-rich false deletions may receive ALT-haplotype likelihood from reads
that align continuously to sequence inside the deleted reference interval. A
useful call should have a higher ALT-favoring fragment fraction among reads
outside that interval than among reads that map through it. The second group is
a locus-specific negative control for alternate-allele support.

This is distinct from the earlier aggregate FP likelihood, fragment resampling,
and allele-balance experiments: it partitions reads by whether their reference
alignment overlaps the sequence removed by the candidate deletion, then compares
fragment-level allele preference between those groups. The proposed statistic
is the difference between ALT-favoring fractions in the two groups. It is a
diagnostic, not a calibrated probability or a filter.

## Code and cached-data mapping

`crates/svx/src/asm.rs` compares reads against candidate haplotypes with
quality-aware likelihoods. `crates/svx/src/scan.rs` retains local read spans and
gaps, but the current VCF does not expose per-read haplotype scores or a
reference-only negative-control class. A production version would need to keep
fragment identities through likelihood scoring and mark reads whose mapped
sequence lies inside the deleted reference interval.

The feasibility screen replayed existing 10 kb chr19 BAM/debug windows under
`/tmp/startdiv-screen/`; it did not rerun the caller. The cached benchmark labels
were from `.sv-harness/realpanel/whole/eval-unx2-rec-chr19/bench`. There were
debug traces for only 13 FP and 15 TP-base loci, not all whole-chr19 calls. Logs
with at least 400 rows were excluded because the debug output may be truncated.
The TP sample is small and post-selected; it does not estimate panel-wide
performance.

## Frozen fragment-level screen

For each retained debug read sequence, I required one unique local BAM
read/mate match. For a deletion, a read was classified as reference-compatible
when its gap-free alignment overlapped at least `min(30 bp, half the deletion
size)` of the deleted reference interval. A fragment with any such mate entered
the REF group; all other mapped fragments entered the NONREF group. The REF
fragment score was the mean ALT-minus-noncarrier margin over its reference-like
mates; the NONREF score was the maximum margin over its other matched mates. A
fragment favored ALT when its margin was strictly positive. The comparison
abstained unless each group had at least five distinct QNAMEs. These rules were
fixed before reviewing the grouped result; no score threshold was swept.

| Class | Usable loci | Loci with ≥5 fragments in both groups | Median locus enrichment | Loci with positive enrichment |
|---|---:|---:|---:|---:|
| FP | 11 | 11 | -0.182 | 5/11 |
| TP-base controls | 13 | 8 | -0.003 | 4/8 |

Enrichment is the NONREF ALT-favoring fraction minus the REF ALT-favoring
fraction. The expected pattern is positive enrichment. The median is negative
for FPs, but near zero for eligible TP controls, and positive enrichment occurs
in 5 FPs and 4 TPs. This does not yield a useful separator. The abstention rule
also leaves only eight TP controls for comparison.

## Limits and decision

The REF label is approximate: a read can align within a tandem repeat from an
alternate copy or another locus, and a read whose alignment lacks a CIGAR gap
is not proof that the sample carries the reference allele there. The debug
likelihoods are rounded, and sequence-to-BAM matching discards ambiguous reads.
This screen cannot establish an error rate for the likelihood model. An earlier
pooled per-read view appeared to show better separation, but it counted mates
separately and included loci without enough reference-like fragments; that
apparent signal is not validated by this fragment-level, coverage-qualified
comparison.

**Negative feasibility result; do not add this as a filter.** The small sample
does not justify spending effort on a production calibration model. No chr20
records were inspected, no chr20 evaluation was run, no precision/recall or
Manta comparison is claimed, and no caller source changed. The replay used
bounded 10 kb BAM slices and existing logs; no whole-chromosome scan or new
assembly was run. It took 3.45 seconds with 32,060 KiB peak RSS.
