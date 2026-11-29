# Nearby small variants as an SV precision feature

## Motivation and frozen screen

Cameron et al. reported that SV calls with two or more SNVs or indels within
50 bp of a breakpoint had higher false discovery rates across short-read
callers ([2019 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6642177/),
Results, “Impact of sequence context and event size on precision”). I tested
whether a similar signal appears in svx whole-chromosome HG002 calls.

Before scoring chr19, I froze this read-derived definition: call small variants
from the sample BAM with `bcftools mpileup` MAPQ and base-quality minimums of
20, then `bcftools call -mv`; count distinct called variant positions less than
50 bp in length within 50 bp of either SV breakpoint; flag a call at a count of
2 or more. Insertions have one breakpoint, while calls with `END` have two.
Small variant calls are obtained from the BAM at the candidate-flank windows;
the rule does not consult GIAB small-variant truth or event labels in production.
This is a diagnostic screen, not a production implementation.

Chr20 was evaluated only after fixing the definition and inspecting chr19
aggregate counts. The truth labels below are used only to test the feature.

## Results

The source callsets are cached `unx2-rec` whole-chromosome strict Truvari
benchmarks. Cells are flagged calls / all calls; FP fraction is among flagged
or unflagged calls. Baseline precision is TP-comp/(TP-comp+FP).

| Contig | Calls with >=2 nearby small variants | TP-comp flagged | FP flagged | FP fraction flagged vs unflagged | Precision if flagged calls removed |
|---|---:|---:|---:|---:|---:|
| chr19 | 89/209 (42.6%) | 78/189 | 11/20 | 12.4% vs 7.5% | 92.5% (baseline 90.4%) |
| chr20 | 65/191 (34.0%) | 54/169 | 11/22 | 16.9% vs 8.7% | 91.3% (baseline 88.5%) |

The association is directionally consistent: the flagged group has about 1.7x
the FP fraction on chr19 and 1.9x on chr20. But removing flagged calls also
removes 41.3% of chr19 TP-comp calls and 32.0% on chr20. The remaining-call
precision gain is only 2.0 and 2.8 percentage points. Manta strict precision
on the same whole-chromosome slices is 89.0% on chr19 and 93.2% on chr20;
this screen would remain below Manta on chr20 while sacrificing about a third
of matched svx events. A hard filter is not justified.

## Implementation implications and limitations

This feature can be estimated without truth, but it requires local variant
calling or an equivalent pileup model for candidate flanks. It may represent
real nearby background variants, difficult sequence, or alignment errors; this
screen does not separate those causes. The high flag rate among TP-comp calls
shows that the Cameron association does not transfer directly into a useful
binary veto for this caller and sample. A future model could use the density as
one calibration feature alongside sequence-context and allele-evidence
features, but this result alone does not support changing PASS status.

The BAM query was restricted to merged 50 bp breakpoint windows around the
whole-chromosome benchmark calls. The 218 chr19 and 190 chr20 merged windows
covered 41,426 reference bases in total. Runs were sequential; chr19 took 3.82
s at 105,884 KiB maximum RSS and chr20 took 3.65 s at 110,924 KiB maximum RSS.
Each mpileup used `-d 250`; output had 376 chr19 and 295 chr20 total records,
of which 367 and 284 distinct positions, respectively, passed the <50 bp small
variant definition.
An earlier unrestricted whole-contig attempt was interrupted and produced a
truncated temporary file; it was discarded and is not part of these results.

Strict Truvari candidate-level TP-comp/FP counts are reported here. The screen
does not rerun location-aware matching, alter calls, or reassess Manta-only
truth events. Reproduction uses `/tmp/cameron-screen-chr{19,20}.bed` generated
from the corresponding cached `tp-comp.vcf.gz` and `fp.vcf.gz` `POS`/`END`
positions, then:

```sh
bcftools mpileup -Ou -f hs38DH.fa -R windows.bed -q 20 -Q 20 sample.bam \
  | bcftools call -mv -Oz -o local-smallvars.vcf.gz
```
