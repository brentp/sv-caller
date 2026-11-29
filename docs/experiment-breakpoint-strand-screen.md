# Breakpoint read-orientation screen

## Hypothesis

False assembled calls may have less coherent read evidence across both breakpoints
than strict true calls. I screened two read-level proxies on the cached whole-chromosome
`mergedseed-v1` calls: strand balance among event-sized CIGAR indels, and whether terminal
soft-clipped fragments occur at both breakpoints. This is independent of the assembly
graph and does not change caller code.

The source call groups are the cached GIAB raw bench `fp.vcf.gz` and `tp-comp.vcf.gz`
under `.sv-harness/realpanel/whole/eval-mergedseed-v1-chr{19,20}/bench`. BAM reads were
fetched only from short indexed windows around each call. Secondary, supplementary,
duplicate, QC-fail and unmapped alignments were excluded, and each query name counted once.

## Frozen screens and results

The first screen counted a DEL/INS CIGAR operation when its size was within 25% of the
call size and its breakpoint was within `max(20 bp, 15% of call size)`. For calls with at
least three matching fragments, I measured whether all came from one read strand.

| Contig | Group | Calls | Calls with ≥3 matching CIGAR-gap fragments | One-strand among eligible |
|---|---|---:|---:|---:|
| chr19 | FP | 20 | 0 | 0 |
| chr19 | TP-comp | 189 | 2 | 1 |
| chr20 | FP | 22 | 0 | 0 |
| chr20 | TP-comp | 170 | 7 | 1 |

This exact-gap screen does not cover chr19 false calls, so it cannot support a filter.

The second screen counted distinct primary fragments with a terminal soft clip of at
least 10 bp within `max(20 bp, 15% of call size)` of either breakpoint. Requiring at
least one clipped fragment at *both* breakpoints would retain:

| Contig | FP retained | TP-comp retained | FP retention | TP-comp retention |
|---|---:|---:|---:|---:|
| chr19 | 9 / 20 | 77 / 189 | 45.0% | 40.7% |
| chr20 | 16 / 22 | 76 / 170 | 72.7% | 44.7% |

On chr19 this would retain fewer false calls proportionally than true calls (retained
TP-comp/FP precision 77/86 = 89.5%, below the cached 90.4%). It would discard 112 of
189 TP-comp calls. The aggregate chr20 result is adverse: the rule retains a larger share
of FPs than TP-comp calls. Neither read-orientation proxy supports a production rule.

The first CIGAR screen ran a fixed rule on both contigs and printed only aggregate chr20
results. During the second screen, the diagnostic command accidentally printed the
individual chr20 FP coordinates. I did not use those coordinates to change the method;
the chr20 table is descriptive and must not be treated as an untouched holdout.

## Scoring context and limits

No calls were changed and no full rebench was run. Cached baseline Manta has 28 strict
and 69 location-aware truth events that svx misses on whole chr19; this screen does not
change those counts. The exact-size CIGAR proxy has very low coverage because many
assembly-supported calls do not retain a same-size gap in the aligned reads. Soft clips
within a broad breakpoint window do not establish that their sequence supports the
candidate allele, so the two-end result is only a coarse structural diagnostic.

The analysis used `pysam` 0.23.3 on `.sv-harness/realpanel/whole/chr19.bam` and
`chr20.bam`, sequential indexed fetches, and cached benchmark VCFs. Both screens completed
in under a second in the exploratory Python process; peak RSS was not separately
measured. No svx source was edited and no caller was launched.
