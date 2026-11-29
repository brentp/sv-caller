# Local haplotype likelihoods at chr19 false positives

## Question

Do svx false positives arise because an alternative assembled haplotype fits
better than the called allele, or because the ref/alt evidence is weak or
inconsistent across paired reads? This is a diagnostic screen of cached local
assembly logs; it does not tune a threshold or change calls.

## Method

I used the previously cached 10 kb BAM slices and `SVX_DEBUG` logs under
`/tmp/startdiv-screen/`. Targets came from the chr19 whole-chromosome benchmark
`fp.vcf.gz` and `tp-base.vcf.gz`, selected by the coordinate in each `FP-*` or
`TP-*` filename. This matters because a local debug VCF may contain only a
`<BRK>` record. A matching debug haplotype had an event within 150 bp of the
benchmark event, the same insertion/deletion type, and size ratio at least
0.75. This only defines the diagnostic subset.

The `read` scores are ordered by haplotype index starting at the first score
after the word `read`; the last field is the read sequence. I compared each
read's best event-haplotype likelihood to its best noncarrier likelihood. I
also recalculated diploid pair scores with the source formula: per-read
`logmeanexp(ll[a], ll[b])` plus the existing 10-nat prior per nonreference
haplotype. Finally, for each qname found by exact sequence substring in the
bounded BAM, I summed the two mates' per-haplotype log likelihoods before
applying the diploid mixture once per fragment. The source debug pair ranking
is retained as a check. No new threshold was selected.

## Chr19 results

| Benchmark group | Matching events | Debug windows | Event hap in best logged pair | Median per-read pair margin | Range |
|---|---:|---:|---:|---:|---:|
| FP | 13 | 12 | 12/13 | +135.3 | -21.4 to +645.3 |
| TP-base controls | 15 | 15 | 15/15 | +213.4 | +49.1 to +715.5 |

When mate likelihoods were summed per fragment before applying the diploid
mixture, the median margin was +142.7 for FPs (range -8.8 to +676.0) and
+326.2 for TP controls (range +69.0 to +1,271.8). Both per-read and
fragment-level score ranges overlap substantially. One FP target had a
negative margin under either calculation; all TP controls were positive. The
debug logs print at most 400 read rows; one FP window reached that cap, so its
recomputed margins are based on a truncated trace. The source's logged best
pair still uses all reads.

At chr19:410,763, the false 296 bp deletion appears in four assembled paths;
the top two logged pairs are tied and carry that deletion with different
neighboring repeat deletions. Fragment aggregation selects a pair carrying
the event as well. This is a concrete ambiguous path representation, but the
called deletion still has strong aggregate likelihood support. Fragment
aggregation increases the median separation for TP controls, but does not
separate the groups: most FPs still favor an event-bearing pair, and the score
ranges overlap. Thus mate-level incoherence is not a general explanation for
these FPs. Conversely, strong likelihood does not make a repeat allele
correct: several distinct paths can explain the same local reads, while the
assembly may choose an incorrect repeat copy count or neighboring event.

## Decision

Do not add a per-fragment likelihood filter or a penalty for alternative
haplotypes based on this screen. The event-vs-no-event margins are positive
for nearly all FPs and overlap the TP controls; a cutoff would need another
independent signal and held-out calibration. The evidence points toward
repeat/path representation ambiguity as a case-specific mechanism, not a
general low-quality fragment likelihood problem. No chr20 threshold was
evaluated, no production code changed, and no precision/recall or Manta
comparison is claimed.

## Reproduction and resources

The run parsed existing logs and local BAMs sequentially. Each BAM is a 10 kb
slice; no whole-chromosome index or new assembly run was needed. The sequential
fragment aggregation completed in 1.89 seconds with 31,460 KiB peak RSS. The
earlier start-diversity table was invalid because it shifted haplotype scores
and is explicitly retracted in
[experiment-fragment-start-diversity.md](experiment-fragment-start-diversity.md).
