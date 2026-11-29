# Evidence-based precision screen: unresolved insertion payloads

## Question

Can the payload sequence carried by a PASS symbolic insertion distinguish the
location-aware true insertions from false calls on the fixed chr19 panel? This
was a read-only screen of the retained `uins-v1` whole-contig evaluations. It
does not describe current default output, and the payload calls are a small,
selected subset of the full insertion callset.

## Data and labeling

For each chromosome, I read `calls.pass.vcf.gz` and
`truth.no-star.vcf.gz` under `.sv-harness/realpanel/whole/eval-uins1-chr19`
and `eval-uins1-chr20`. Only PASS `<INS>` calls carrying both
`LEFT_SVINSSEQ` and `RIGHT_SVINSSEQ` were included. A call was labeled near
truth if its position was within 100 bp of a truth insertion with `SVLEN >= 50`.
This is a location-only screen; the truth VCF contains many short insertions,
which were excluded.

For the BAM check, I fetched reads overlapping each of these loci from the
retained `.sv-harness/realpanel/whole/chr19.bam` and `chr20.bam`, retained
MAPQ >= 20 alignments, and counted terminal soft clips of at least 10 bases
whose aligned end was within 5 bp of the call. I measured mean Phred quality
over the clipped bases and the largest count sharing the same 12 bases at the
clip junction, by side. This is a diagnostic screen of these selected sites,
not an independently sampled callset.

Chr19 had 7 near-truth calls and 1 distant call (8,351 bp from the nearest
truth insertion). Chr20 had 12 near-truth calls and 1 distant call (792 bp
away). The chr20 details were examined only after freezing the chr19 observations.

## Features considered

| Feature | chr19 near truth | chr19 distant | chr20 near truth | chr20 distant |
|---|---:|---:|---:|---:|
| Median SUPPORT | 22 | 11 | 23 | 11 |
| Median REFR | 5 | 10 | 0 | 6 |
| Median combined payload Shannon entropy (bits/base) | 1.72 | 1.52 | 1.52 | 1.90 |
| Both payloads present | 7/7 | 1/1 | 12/12 | 1/1 |

Payload entropy does not separate true from false calls and reverses direction
on chr20. Support is higher for near-truth calls in both panels, but is weak
evidence at this sample size: chr20's distant call has SUPPORT 11 while one
near-truth call has SUPPORT 8. REFR overlaps and is not a useful standalone
veto.

Both distant calls had clips on only one side in the BAM. Requiring clips on
both sides would remove both false calls, but also loses 1/7 chr19 and 4/12
chr20 near-truth calls among this selected payload subset. Their mean clip
qualities were 23.8 and 28.7; a quality cutoff high enough to remove both
would also lose at least one near-truth event (one true call had mean 22.4).
The nonreference 12-mer agreement is also not a discriminator: the chr20 false
call had a 7/7 dominant 12-mer, and true calls include weakly agreeing sides.
These two false loci therefore do not support a robust clip-side, quality, or
sequence-agreement rule by themselves.

## Decision

Do not add a threshold from this sample. These are 21 payload-bearing calls,
with 19 near truth and 2 distant; a both-side rule would raise observed
precision from 90.5% to 100% while reducing location-aware recall on the
subset by 5/19. That is not a compelling tradeoff and is too small a sample
for tuning. The broader next test should compare per-fragment payload support
and clip quality across the current caller's full chr19 callset, then freeze
the hypothesis before checking chr20 aggregate counts.
