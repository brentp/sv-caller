# Constituent-junction support on selected chr19 complex paths

## Question and prior work

Can support at each constituent event of a selected multi-event haplotype
separate true compound alleles from false repeat paths? The experiment log
already rejects generic reference-depth and pair filters, per-breakend
evidence for direct deletions, allele bridge and repeat-size scores, and
single-event counterfactuals. The existing event-support rule requires reads
to prefer an event-bearing haplotype and cross one of that event's junctions;
it does not require support at both ends of every event in a complex path.
This diagnostic counts the two junctions separately for each path event.

## Method

I instrumented the existing `SVX_DEBUG` path temporarily, built an isolated
release binary, and reran the cached chr19 10 kb FP and TP-base BAM windows
sequentially. For each event on a selected diploid haplotype, the diagnostic
counted distinct fragment IDs whose read preferred an event-carrying haplotype
over noncarriers by more than 1 nat and whose ungapped placement crossed the
left junction, right junction, either junction, or both. Crossing uses the
existing 10 bp anchor on each side. The normal support and filter logic was not
changed. I then matched the benchmark event to a selected-haplotype event with
the same fixed diagnostic rule used in the cached screens: same type, within
150 bp, and size ratio at least 0.75.

The 400-read debug output cap was retained. Two FP windows exceeded that cap;
their junction-support counts are truncated. No other chromosome was
evaluated. The temporary source instrumentation was reverted after the runs;
`crates/svx/src/asm.rs` is clean.

## Results

| Benchmark group | Matched target on selected path | Target with nonzero fragment support at each junction | Target paths with extra constituent events | Composite paths with an extra event having zero support at both junctions |
|---|---:|---:|---:|---:|
| FP | 13 | 12 | 12 | 4 |
| TP-base controls | 16 | 16 | 3 | 0 |

The focal event itself is not distinguished by two-ended support: nearly every
matched FP target has nonzero fragment support at each junction, as do all TP
controls. The left and right counts may come from different fragments; this is
not a requirement for one molecule to span both endpoints. The
complex paths do differ descriptively. Four FP loci have a selected target path
with at least one extra event that has zero supporting fragments at one or both
junctions (zero at both in these four loci), compared with none of three TP
composite paths. Examples include
the unsupported 74 bp neighboring deletion at chr19:410,763, one 99 bp
neighboring deletion at chr19:4,511,363, and unsupported small events in the
chr19:351,468 and chr19:56,744,844 paths. These extra events are already
written as filtered records by the ordinary caller.

Several counterexamples prevent treating this as a precision rule. At
chr19:410,763 and 4,511,363, the false focal deletion itself has substantial
support at both junctions; the unsupported neighbor does not explain the
incorrect focal repeat size. At chr19:30,462,795/30,462,987, two separately
reported FP deletions each have support at both ends, while their same-path
composition reconstructs the known 237 bp truth allele. Thus junction support
can identify weak *components* of a path, but it cannot determine whether the
well-supported components are independent variants or pieces of a compound
repeat allele.

## Decision and limits

Constituent-junction completeness is a useful path diagnostic, but this screen
does not support a general precision filter. The focal candidate calls remain
two-ended even in several false repeat paths, and the composite-path sample is
small (12 FP versus 3 TP paths). A rule that rejects any selected haplotype
containing an unsupported component could change genotype selection, but
would need an explicit path-level model and a larger chr19 evaluation. This
screen did not re-score pairs or test such a rule. The already measured
depth/pair signals were not repeated because they did not separate the chr19
classes in prior experiments.

The diagnostic reused cached local BAM slices and completed all 39 calls
sequentially in about 1.4 seconds after the isolated release build. No
whole-chromosome index, threshold sweep, production source change, or chr20
analysis was made. No precision/recall or Manta change is claimed.
