# Exact CIGAR allele-size compatibility at chr19 debug loci

## Question

Do primary read alignments independently spell the exact size of an assembled
candidate event near its breakpoint? This checks a sequence-derived observation
separate from the caller's haplotype likelihood and from generic breakpoint
proximity. It does not add a filter or use thresholds chosen against the labels.

Prior analyses already tested nearby clips/gaps as generic support
([alternate-locus screen](experiment-alternate-locus.md)), gapped read placement,
read-backed SNP phasing, unique junction k-mers, whole-allele bridge coverage,
and copy-specific junction-linked markers. Those did not provide a useful
precision rule. This screen asks only whether an aligned CIGAR gap matches the
candidate's *full SV size*.

## Frozen measurement

I used the cached 10 kb BAM slices in `/tmp/startdiv-screen/` and target alleles
from the chr19 whole-chromosome `fp.vcf.gz` and `tp-base.vcf.gz` benchmark files.
The slice filename identifies the target coordinate; the nearest benchmark
allele within 1 kb supplies type, position, and `SVLEN`. For each target, I
examined primary, nonduplicate alignments in that slice. A CIGAR `D` for a
deletion or `I` for an insertion was considered breakpoint-near if its reference
coordinate was within 50 bp of the target start. The diagnostic feature is the
number of distinct QNAMEs with an exactly equal gap length. The fixed 50 bp
allowance accommodates equivalent left/right placement in repeats; no size
tolerance or thresholds were swept. All alignments were included regardless
of MAPQ.

## Chr19 results

| Benchmark group | Events with cached window | Events with exact-size nearby CIGAR gap | Median distinct exact-size fragments |
|---|---:|---:|---:|
| FP | 20 | 0 | 0 |
| TP-base controls | 19 | 2 | 0 |

The two TP events with any exact-size support had one fragment each (68 bp and
60 bp deletions). No FP had an exact-size CIGAR gap. However, the criterion
would remove no FP while lacking direct exact-gap evidence for 17/19 TPs, so it
does not support a precision filter. Most of these assembled events are not
represented as an exact CIGAR gap in the reference-aligned BAM. Among events
with any *other-sized* gap within the same 50 bp window, this occurred for 8/20
FPs and 7/19 TP controls. Their median nearest absolute gap-size error was
113.5 bp and 186 bp, respectively; the sparse, overlapping observations do not
suggest a stable alternative rule.

This result is compatible with the caller's existing architecture: a real
variant may be supported by reads that align continuously or with another
equivalent repeat placement against the reference, so an exact reference-BAM
CIGAR gap is sparse evidence. It is also consistent with the prior gapped
placement experiment, where the alignment likelihood did not change calls.
This diagnostic cannot tell whether sequence is absent from reads or merely
represented differently by the reference aligner.

## Decision and resources

Reject exact-size CIGAR support as a hard precision feature. It is too sparse
among the true calls in this cached sample. No chr20 screen, threshold tuning,
or production code change was made, and no precision/recall or Manta change is
claimed.

The screen ran sequentially over the existing small BAM slices in 0.31 seconds
with 30,836 KiB peak RSS. It did not build an index or start a new assembly.
