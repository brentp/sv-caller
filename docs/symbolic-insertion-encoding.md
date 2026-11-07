# Symbolic insertion coordinates

The VCF writer used the span between competing insertion placements as END,
even after insertion sequence/length was withheld. A symbolic `<INS>` with a
one-base REF therefore appeared to consume reference bases and could acquire a
false inferred size in downstream tools.

The [VCF specification](https://github.com/samtools/hts-specs/blob/master/VCFv4.4.tex)
defines symbolic insertion END from POS and the REF length. The writer now uses
that anchor and preserves the former position range in CIPOS, marking it
IMPRECISE. It retains existing SVLEN when known and never invents inserted bases
or length. Resolved replacement alleles keep their full REF/ALT and original END.

For example, POS=4, REF=T, ALT=<INS>, END=10 becomes END=4, CIPOS=0,6 and
IMPRECISE. The unknown insertion is still present in the output and inventory.
Tests cover unknown/known inserted length and an event at the contig start.

A terminal encoding replay was compared with fresh calls from the fixed binary:
all 80 chr19 stress-panel VCFs were byte-identical. The separate final-filter
correction also passed this 80-VCF equivalence check. The fixed real-data screens
use these recorded replays instead of repeating assembly. Baseline and Manta VCFs
were normalized with the same rule before comparison; Manta records did not change.

On the experimental workflow's chr19 core, two formerly scored FPs become
explicitly unknown-length insertions, changing primary-lane precision from
33.33% to 100% without changing its one matched truth event. This is a formatting
correction, not evidence that those insertions are true. Including the held-out
chr20 core, the experimental workflow still has one scored FP (50% precision),
against zero for Manta (100%). Its unresolved insertion count is 73 versus 65 at
baseline and zero for Manta. These counts prevent primary-lane precision from
being mistaken for precision of every reported breakpoint.
