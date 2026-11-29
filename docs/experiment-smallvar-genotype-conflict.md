# Small-variant genotype conflicts inside deletion calls (chr19)

## Motivation and frozen diagnostic

Nearby small-variant density was already tested in
[`experiment-nearby-small-variants.md`](experiment-nearby-small-variants.md),
and the matched-background ablation report explicitly notes that atomic
replacement events do not preserve independent variation embedded inside the
replacement interval. This diagnostic asks a narrower, logically motivated
question: does the called genotype of a deletion contradict the called genotype
of a small variant inside its deleted reference span?

For each ALT deletion from the cached chr19 whole-call Truvari `fp.vcf.gz` and
`tp-comp.vcf.gz`, I counted ALT copies in the SV GT and each in-span small
variant GT. A small variant conflicts when its ALT-copy count exceeds the
number of diploid reference copies remaining after the deletion:

```text
small_variant_alt_copies > 2 - deletion_alt_copies
```

The deleted reference span was treated as `(POS, END]`. This is a diagnostic
only: neither small-variant truth nor chr20 was used to define or tune the rule.
The small-variant records come from the existing local chr19 `bcftools mpileup`
screen (`-q 20 -Q 20`, then `bcftools call -mv`) documented in the nearby
variant experiment. It contains 376 records total. Small variant GTs are
interpreted as diploid; missing genotypes are skipped.

## Chr19 result

| Call group | ALT deletion calls | Calls with in-span small-variant ALT | Calls with genotype conflict |
|---|---:|---:|---:|
| FP | 17 | 13 | 5 |
| TP-comp | 129 | 55 | 30 |

The conflicts contain 13 small-variant records among FP deletions (all SNPs,
zero indels), and 72 among TP-comp deletions (69 SNPs, 3 indels). Thus the rule
is more common in matched true deletions, including among calls with any
in-span small-variant ALT: 5/13 FP versus 30/55 TP-comp. It does not identify a
useful FP-specific contradiction and should not be used as a deletion veto.

Example FP conflicts include homozygous small-variant GTs inside heterozygous
deletions, but the same pattern is more frequent in TP-comp calls. This is
consistent with a local pileup genotype being confounded by repeats or
paralogous alignments rather than being an independent, trustworthy haplotype
constraint. This screen does not establish whether individual small variants
are biologically real.

## Reproduction and limits

The analysis used only the cached whole chr19 bench records at
`.sv-harness/realpanel/whole/eval-unx2-rec-chr19/bench/{fp,tp-comp}.vcf.gz` and
`/tmp/cameron-screen-chr19.smallvars.vcf.gz`. It loaded the 376-record small
VCF, then sequentially scanned each small-variant record against each deletion
call; no BAM fetch, whole-genome index, chr20 data, threshold tuning, or source
change was involved. The result only covers deletion calls with usable diploid
GTs in the cached strict bench and small variants emitted by the local-window
screen. The feature may miss low-support/uncalled small variants, and its
pileup GTs are not independently validated. Given the observed direction of
the association, no broader evaluation or implementation is justified.
