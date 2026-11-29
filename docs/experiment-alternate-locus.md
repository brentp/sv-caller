# Whole-genome alternative-alignment signal at false calls (screen; rejected)

## Question and data

Do supported reads at false assembled SV calls have close-scoring alternative
alignments elsewhere in the genome? This is a read-only screen of cached
`mergedseed-v1` whole-chromosome raw Truvari `tp-comp` and `fp` calls. The
matching whole-genome BAMs were aligned against hs38DH and retain BWA `AS`,
`XS` and `MAPQ` tags. `AS-XS` is the score gap to BWA's reported suboptimal
alignment; low gaps or low MAPQ are proxies for non-unique placement, not proof
that the second-best locus explains an SV. No whole-genome sequence index was
built and no production code was edited.

## Frozen read-support proxy

For each benchmark call, fetch reads from its local BAM interval expanded by
200 bp. Exclude unmapped, secondary, supplementary and duplicate records. A
read is locally supporting when it has a CIGAR insertion/deletion of at least
30 bp with a boundary within `max(25 bp, 15% of SV size)` of a call breakpoint,
or a terminal soft clip of at least 10 bp ending within 25 bp of a breakpoint.
Count a fragment once by QNAME. For eligible local-support fragments, record
MAPQ and `AS-XS`. This heuristic includes some nearby signals that are not the
actual assembled allele and can miss assembly support from ordinary reads.

The only rule screened for possible filtering was: veto a call if at least half
of its eligible supporting fragments have MAPQ <20. MAPQ 20 is the standard
high-confidence boundary already used in several mapping workflows; the
majority requirement prevents one ambiguous read from vetoing an allele. The
rule was frozen from chr19 before the aggregate-only chr20 screen.

## Results

| Contig | Group | Calls with local gap/clip support | Median support fragments | Median call MAPQ | Median call AS-XS | Vetoed by majority MAPQ <20 |
|---|---|---:|---:|---:|---:|---:|
| chr19 | TP-comp | 134 | 7 | 60 | 17 | 39 |
| chr19 | FP | 14 | 5 | 44.5 | 8 | 4 |
| chr20 | TP-comp | 135 | 7 | 60 | 26 | 44 |
| chr20 | FP | 17 | 12 | 60 | 17 | 4 |

For calls with at least two supporting fragments, the veto removes 30/109
chr19 TP-comp calls and 4/12 FPs; chr20 aggregate removes 35/115 TP-comp and
4/17 FPs. The chr19 false calls have lower median MAPQ and AS-XS, but the
separation is weak and does not transfer to chr20: median MAPQ is 60 for both
chr20 groups, and the fixed rule removes many more true calls than false calls
on each contig. Do not adopt this as a hard filter.

The signal supports only a narrow hypothesis: BWA's alternate-alignment score
may help identify some repeat-driven artifacts, but this noisy local-read proxy
is not specific enough. A stronger follow-up would need allele-specific
junction sequences or the actual read set used to build each assembled allele,
then compare those reads against reference loci while keeping truth out of the
scoring procedure.

## Compute and limits

The screen reused tags from the existing whole-genome-aligned BAMs; it did not
run a new whole-genome mapper or build an in-memory genome index. Chr19 and
chr20 were processed sequentially. `/usr/bin/time -v` reported 0.74 s and
33,384 KiB maximum RSS for chr19, and 0.67 s and 33,664 KiB for chr20. No
large analysis process remains running.

This is retrospective diagnostic screening on one sample and cached calls. The
raw Truvari groups are benchmark labels, and the proxy thresholds should not be
read as independent validation or calibrated error rates. The caller's BAM
support fields do not identify the exact fragment set that generated every
assembled allele, so this is not an allele-level test of source-locus origin.
