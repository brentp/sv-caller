# Breakpoint flank 31-mer uniqueness on whole-chromosome calls

## Question and method

Tested whether reference 31-mer uniqueness beside each called breakpoint can
separate strict Truvari true-positive calls from false-positive calls. Used the
latest cached `mergedseed-v1` whole-chromosome raw GIAB bench lanes, with TP-comp
and FP VCFs from the same evaluation. The caller baseline and matched Manta
summaries are in `.sv-harness/realpanel/whole/eval-{mergedseed-v1,manta}-chr{19,20}/bench/summary.json`.

Built a canonical exact 31-mer frequency index over the available
`.sv-harness/realpanel/chr19-chr20-reference.fa` (119,707,834 valid windows).
For each TP-comp or FP call, scored the 100 reference bases on each side of the
breakpoint(s): POS and END for DEL; POS flanks for INS. The call score is the
fraction of valid 31-mers across those two 100 bp flanks that occur exactly once
in this indexed reference, counting reverse-complement matches as the same
k-mer. A threshold retains a call when its score is at least the threshold.

The chr19 threshold was frozen at 0.10 for the aggregate chr20 check. This is a
call-level retrospective diagnostic, not a caller change.

## Results

| Contig | Caller / cutoff | TP-comp retained | FP retained | Precision | Effect |
|---|---|---:|---:|---:|---|
| chr19 | mergedseed-v1 baseline | 189 | 20 | 90.43% | — |
| chr19 | flank uniqueness >=0.10 | 186 | 19 | 90.73% | loses 3 TP-comp, removes 1 FP |
| chr19 | Manta baseline | 130 | 16 | 89.04% | — |
| chr20 | mergedseed-v1 baseline | 170 | 22 | 88.54% | — |
| chr20 | flank uniqueness >=0.10 | 169 | 22 | 88.48% | loses 1 TP-comp, removes no FP |
| chr20 | Manta baseline | 123 | 9 | 93.18% | — |

Discrimination is weak: the ROC AUC of the score is 0.592 on chr19 (TP median
0.786, FP median 0.671) and 0.622 on chr20 (TP median 0.943, FP median 0.771).
The chr19 cutoff removes only one of 20 false calls at the cost of three of 189
true calls; it transfers no FP reduction to chr20. This does not support adding
a hard uniqueness filter. Chr20 caller precision remains below Manta's, and this
feature does not close that gap.

## Reproduction

For each contig, extract the scored records:

```sh
E=.sv-harness/realpanel/whole/eval-mergedseed-v1-chr19/bench
bcftools query -f '%CHROM\t%POS\t%END\t%SVTYPE\t%ID\n' "$E/tp-comp.vcf.gz"
bcftools query -f '%CHROM\t%POS\t%END\t%SVTYPE\t%ID\n' "$E/fp.vcf.gz"
```

Repeat for chr20. The analysis used a standalone C++ scan: load the two-contig
FASTA, encode each canonical 31-mer as a 62-bit integer, sort the full list,
then count a flank k-mer as unique only when its binary-search frequency is one.
For each event, combine counts from the two 100 bp flanks and report
`unique_count / valid_kmer_count`. Threshold summaries and ROC AUC compare only
the scored TP-comp calls and FPs; no truth variants or call attributes entered
the uniqueness computation.

## Limits

- The reference index contains only chr19 and chr20. Whole-genome uniqueness
  would be lower for some sequences, so these are optimistic uniqueness scores.
- The score uses reference sequence, not actual supporting-read anchors, MAPQ,
  base quality, read-tail position, or orthogonal depth/pair evidence. Those may
  carry more useful information than static flank uniqueness.
- This measures strict Truvari raw TP-comp and FP calls only. It does not measure
  location-aware insertions, calls outside the confident bed, or missed events.
- The tested baseline is the cached `mergedseed-v1` whole-chromosome evaluation;
  it is not a replay of every uncommitted change in the current working tree.
- The sample sizes are 20 chr19 and 22 chr20 FPs. The weak AUCs and threshold
  result are diagnostic evidence, not a calibrated classifier evaluation.
