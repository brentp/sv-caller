# Can independent fragment spans correct repeat-size false calls?

## Question and data

The whole-chromosome `unx2-rec` strict Truvari audit has false calls that lie
near a same-type truth event but have a different length. This screen asks
whether those calls can be resized using read-pair fragment spans, rather than
discarded, and whether the local repeat sequence suggests a graph-path error.
It uses the cached chr19 / chr20 BAMs and `tp-comp`, `fp`, and truth VCFs. Truth
coordinates and sizes are used only for this diagnosis, never as a caller
feature.

Development was chr19. Before looking at chr20, I fixed the read-span summary:
for each nearby false call, collect distinct mapped read pairs with MAPQ >= 20
and either alignment start within 150 bp of the candidate start; compare the
median absolute TLEN with pairs starting 500–1100 bp to either side. A deletion
should increase the local genomic TLEN; an insertion should decrease it. This
is a diagnostic summary, not a calibrated size estimator. Call support fields
and reference sequence are reported for context.

## Chr19 development findings

Eleven of 20 false calls lie within 50 bp of a same-type truth event. All 11
are marked tandem-repeat calls. Ten of the 11 have `TR`; nine have `PE=0`, one
has `PE=1`, and the long-deletion call has `PE=9` but is imprecise. Thus most candidate sizes
come from local gap/assembly evidence rather than independently spanning
pairs.

The strongest repeat-path example is the false 296 bp deletion at 410,763,
near a 37 bp truth deletion at 410,772. The nearby reference sequence contains
an exact 37 bp periodic tract spanning 222 bp. The called length is eight
37 bp units, while the truth event is one unit. The local BAM has no unique
read-pair span signal for a 296 bp deletion: median TLEN is 376 bp at the call
versus 390 bp in flanks, rather than the expected positive shift. The pairs
cannot independently validate the called copy count.

Across the 11 chr19 calls, the local TLEN median shifts in the expected
direction for only 4: 2/9 deletions and both insertions. Even those shifts do
not provide a reliable size correction. For example, the 1,366 bp insertion
near a 2,436 bp truth insertion has a local shift of only -47 bp; fragment
lengths cannot resolve a multi-kilobase inserted payload. The one imprecise
753 bp deletion near a 1,127 bp truth deletion has a -32 bp shift, opposite to
the expected deletion direction. The small number of PE-supported cases
therefore does not provide evidence for a general size-repair rule.

## Chr20 aggregate validation

Applying the frozen summary to false calls within 100 bp of same-type truth
finds 13 events: 8 insertions and 5 deletions. All 13 have `PE=0`. The median
TLEN shift has the expected sign for all 8 insertions but its median magnitude
is 135 bp versus a median called insertion size of 178 bp; it cannot recover
the larger truth sizes. For deletions, only 2/5 shifts have the expected sign,
and the median shift is -4.5 bp versus a median called size of 95 bp. Pair-span
shifts therefore do not generalize as a size-correction signal.

## Graph evidence and decision

The repeat example is consistent with an ambiguous graph path jumping between
repeat copies. Exact motif periodicity can explain why multiple path lengths
are plausible, but the cached caller VCF retains only aggregate `SUPPORT`,
`GAPR`, `SR`, and `PE` counts; it has no assembled haplotype sequence, graph
path, or per-fragment linkage with which to determine whether a unique path
supports one repeat copy or eight. The local pair-length summaries do not
recover that missing copy-number information. For insertions larger than the
library fragment length, no fragment can span the whole inserted sequence, so
fragment size cannot determine the payload length.

No filter or size-correction change is justified from these data. A future
graph-based correction would need to retain the competing assembled paths and
their distinct supporting fragments, then require unique sequence on both
sides of the repeat or independent copy-number evidence. Without that evidence,
changing a repeat-sized allele to the nearby truth size would be case-specific.

## Reproduction and resource use

Each BAM read was restricted to a 3.2 kb window around a candidate; candidate
queries were processed sequentially with `samtools view`. The chr19 screen
covered the 11 near-truth cases and a matched-insertion calibration subset; the
chr20 pass summarized only the 13 near-truth false calls. No whole-chromosome
BAM scan or caller rerun was needed. The intervals contain only hundreds of
alignments each; memory was bounded to one window at a time. Standalone query
loops took 1.55 s / 27,904 KiB maximum RSS on chr19 and 1.56 s / 26,188 KiB on
chr20. This is a strict
metric diagnostic, not a rerun of location-aware scoring and not a report of
Manta-only truth events.
