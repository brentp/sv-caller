# Bounded reduction of long deletion alleles

Previously an assembled allele with a net length difference over 1,024 bases
bypassed reduction entirely. Its small background variants consequently had no
matching no-event competitor. Long net deletions now use shared unique 31-mers
to split alignment into bounded blocks. Exact one-sided gaps need no wavefront
allocation; unalignable or ambiguous paths retain the previous fallback.

Anchors are unique in both sequences, nonoverlapping, and chained monotonically.
Block alignments retain the existing score budget. Long gains retain their old
behavior: the initial broad experiment lost a tandem duplication by choosing
two inserted copies rather than one. This change introduces no new threshold
to tune from the benchmark.

Validation includes reconstruction of both sequences from alignment operations,
repeated-anchor rejection and a 1.8 kb deletion with background SNPs whose
reduced allele, carrier and background-only haplotype are all checked.

On the 40-event chr19 gnomAD 1–5 kb stress panel with SNP background 0.001 and
NovaSeq library width, matches remain 37/40, event extras remain 2 and null
extras drop from 1 to 0: scored harness precision rises 92.50% to 94.87%.
The held-out chr20 panel retains 35/40 matches, one extra, and all 40 nulls clean.
Neither panel used individual chr20 failures for tuning. The original real-data
500 kb chr19 screen shows no TP/FP change for this component alone. This repairs
an allele-comparison inconsistency; it is not a standalone real-data sensitivity
gain. Artifacts are under `.sv-harness/novaseq/sim-{baseline,del}-eval` and
`score-{baseline,fast}-report`.
