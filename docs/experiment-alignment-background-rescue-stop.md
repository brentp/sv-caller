# Chr19 alignment and background-variant rescue: no new defensible path

## Question

Can an additional read-placement or small-variant-background path preserve true SV alleles
while correcting false repeat alleles, beyond the tested graph stability, repeat-size,
fragment, and matched-background methods?

## Evidence review

I reviewed the cached chr19 failure analyses and their underlying questions before proposing
another caller change:

- The local haplotype-likelihood audit found a selected event-bearing haplotype in the best
  logged pair for 12/13 false calls and 15/15 matched TP-base controls. Median event-vs-
  noncarrier per-read-pair margin was +135.3 nats for FPs and +213.4 for TPs, with broad
  overlap. Most false alleles are therefore not missing because the existing read scorer
  cannot place reads on an event path; the selected repeat copy or path representation can
  be wrong even when reads strongly support it. See
  [`experiment-fp-likelihood-debug.md`](experiment-fp-likelihood-debug.md).
- An independent primary-alignment CIGAR screen found exact-size deletion gaps in 0/20 FPs
  and 2/19 matched TP controls. Reference-alignment indel size is too sparse to rescue the
  truth allele systematically. See
  [`experiment-cigar-allele-size-compatibility.md`](experiment-cigar-allele-size-compatibility.md).
- The same-contig alternate-placement pilot found one apparent off-target sequence hit,
  but all six fragments supporting that FP aligned better to the intended chr19 locus.
  This does not support alternate-locus read recruitment as a general repair. See
  [`experiment-fullref-allele-offtarget.md`](experiment-fullref-allele-offtarget.md).
- In the complex-path audit, 4 FP loci contained at least one unsupported neighboring
  component, but the focal false event itself had support at both junctions in nearly
  every matched case. The known compound composition at chr19:30,462,795/30,462,987 is a
  one-locus repair already evaluated in the repeat-path experiments. See
  [`experiment-complex-path-junction-support.md`](experiment-complex-path-junction-support.md)
  and [`experiment-fp-representation.md`](experiment-fp-representation.md).
- Same-size placement decoys from the latest bounded analysis also did not distinguish the
  classes: only 5/20 sampled FPs and 2/20 TPs had usable distinct decoys, and all measured
  target-minus-decoy likelihood margins favored the reported path. See
  [`experiment-matched-allele-decoys.md`](experiment-matched-allele-decoys.md).
- Nearby small-variant density and a local genotype-copy contradiction were not FP-specific.
  The small-variant screen found no small-indel contradiction among FP deletions, while
  such conflicts occurred in three TP-comp deletions. This gives no causal basis for
  augmenting or vetoing paths using local small variants alone.

## Decision

No new read-placement/background-variant implementation is justified from these chr19
observations. The failure pattern is predominantly structural ambiguity within repeated
sequence: assembled paths can be strongly supported but represent the wrong copy count,
while exact reference-alignment gaps and candidate-placement decoys do not reveal a common
correction. Broader local realignment, adding unphased small variants, or moving calls by
repeat periods would risk changing already-supported TP alleles without an independent
signal. The existing evidence supports only case-specific path repair where fragments
phase the composed sequence, not a general rule with demonstrated precision and recall
gain.

No new caller code, threshold, whole-chromosome run, or chr20 analysis was performed. This
is a research stop based on the existing bounded chr19 results, not a claim that read
placement or small-variant context can never help in other samples or regions.

## Evidence needed to revisit

A follow-up would first need orthogonal, phased truth at the candidate loci, such as a
long-read assembly or independent haplotype-resolved callset. This can tell whether a
local small indel lies on the SV-bearing chromosome and whether repeat placements are
sequence-equivalent. Without it, a stronger likelihood for one locally assembled path
still cannot establish the copy count.

Any new model should be defined without looking at benchmark outcome labels: enumerate
candidate event placements and nearby sample variants from the reads, preserve fragment
IDs and base qualities, and compare complete haplotypes with one fixed likelihood. Choose
its rules on predeclared chr19 development blocks only, then evaluate once on disjoint
chr19 blocks or an independent sample with orthogonal truth. Because chr20 has already
been exposed to multiple analyses, it should not be presented as a fresh blind holdout.
Report strict and insertion-location-aware metrics, all newly lost truth keys, and the
Manta-only event inventory. A direction should proceed only if independent loci show that
the read-derived feature predicts a sequence-corrected allele and preserves TP calls; a
precision correlation or a stronger local likelihood alone is insufficient.
