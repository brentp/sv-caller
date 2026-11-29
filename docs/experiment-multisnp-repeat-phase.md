# Multi-SNP fragment phase at chr19 assembled repeat candidates

## Question

Can multiple nearby SNP alleles carried on the same sequenced fragment identify
whether support for a heterozygous assembled event comes from one local
chromosomal haplotype or is mixed across repeat-copy paths? Prior `ph1` counted
single-SNP contradictions independently and rejected its filter; prior
`copybridge` used candidate-path-specific 17-mers, but its real-data activity
was too sparse. This diagnostic instead groups co-observed SNPs into fragment
haplotype patterns and checks whether the same pattern appears among both
event-favored and reference-favored fragments.

## Method

I used existing chr19 10 kb BAM windows and `SVX_DEBUG` logs in
`/tmp/startdiv-screen/`. Targets came from the cached whole-chromosome benchmark
FP and TP-base VCFs, selected by each window's filename. Only heterozygous
benchmark alleles were considered for the phase interpretation.

The SV-associated fragment class was assigned by summing each qname's unique
debug-read likelihood vectors and comparing its best event-carrying haplotype
with its best noncarrier haplotype. The SNP evidence itself was read directly
from primary BAM alignments: MAPQ at least 20 and base quality at least 20.
Candidate markers were biallelic sites with depth at least 8 and allele balance
between 0.25 and 0.75, following the previously tested `ph1` marker definition.
Markers were 20–500 bp outside either event breakpoint. For each qname, I
compared allele strings only across the same observed set of at least two
markers; missing SNP calls were not imputed. A shared multi-SNP pattern means
the identical allele tuple was seen among both event-favored and
reference-favored fragments. No filtering cutoff was tested.

## Chr19 screen

| Group | Heterozygous loci with matching debug haplotype | Loci where both fragment classes cover a common multi-SNP marker set | Loci with an identical pattern in both classes |
|---|---:|---:|---:|
| FP | 10 | 5 | 2 |
| TP-base controls | 7 | 4 | 0 |

One of the two FP overlaps was only one event-favored and one reference-favored
fragment. The other was chr19:4,511,363, a 396 bp heterozygous deletion. Its
local assembly contains the focal deletion combined with another 396 bp
deletion on one path, competing with a 792 bp deletion path. Among qnames
carrying a six-marker pattern on the right flank, event-favored fragments
carried both patterns: `A-T-G-A-T-A` in 2 fragments and `G-C-A-G-C-G` in 4.
Reference-favored fragments carried the first pattern in 2 fragments. Thus a
multi-SNP background seen on both sides of the event/reference assignment is
also present in event-favored fragments alongside a second background. This
is consistent with mixed repeat-copy evidence at this candidate, but one locus
does not establish the cause.

The four TP loci with multi-marker patterns had no identical pattern shared
between event-favored and reference-favored fragments. However, the counts per
locus were small, and many candidate loci had no usable multi-SNP fragment
pattern at all. These observations are exploratory only; there is no robust
cohort-level separation to justify a filter.

## Independent fragment assignment check

The preceding comparison uses SVX read likelihoods to label event-favored and
reference-favored fragments. To test whether the apparent contradiction is
measurable without those likelihoods, I repeated the phase-pattern comparison
with read geometry only. ALT-proxy fragments had a CIGAR insertion/deletion of
at least 30 bp within `max(25 bp, 15% of event size)` of a breakpoint, or a
terminal clip of at least 10 bp within 25 bp. This is the pre-existing
`alternate-locus` screen's support definition. REF-proxy fragments had a
gap-free alignment with at least 20 bp on both sides of either breakpoint,
following the existing `ph1` definition. Fragments in both sets were excluded.
SNP marker criteria and the exact shared-pattern statistic stayed unchanged.

Among heterozygous benchmark events, a common multi-SNP marker set was covered
by both geometry classes at 3/10 FPs and 3/7 TP controls. An identical allele
pattern appeared in both classes at 2/10 FPs and 1/7 TP controls. Each shared
pattern had only one fragment in at least one of its two classes. Crucially,
the stronger likelihood-group overlap at chr19:4,511,363 was absent: its
geometry-ALT fragments and REF fragments did not share an exact multi-SNP
pattern. The apparent phase conflict therefore depends on SVX-likelihood
fragment assignment and is not an independently established repeat-copy
contradiction.

## Interpretation and limits

The likelihood-group screen identifies a candidate case for review, but the
independent geometry check does not reproduce its phase conflict. Sparse
coverage also creates unstable small groups. In long repeats, reference
alignments can switch between similar copies, and nearby SNPs may belong to
different copies even when their coordinate order suggests one haplotype. A
usable repeat-copy test would need multiple independent fragments that link
the candidate junction to phased copy markers, with support on both sides;
when repeat length exceeds fragment span, short-read data cannot establish
that linkage. This screen often has SNPs on only one flank and does not meet
that requirement. It therefore does not justify another evaluation or a
caller filter.

No chr20 loci were inspected, no thresholds were swept, and no caller source
was changed. The likelihood-group scan completed sequentially in 13.9 seconds
with 153,120 KiB peak RSS; the independent geometry recheck took 12.34 seconds
and 152,044 KiB peak RSS. Both used only cached small BAM windows and no
whole-chromosome index.
