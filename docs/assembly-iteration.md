# Local assembly experiments

The caller already assembles bounded active regions, including signal reads,
rescued mates and ordinary local context. It aligns contigs to the local reference
with two-piece affine WFA, turns gaps and terminal tails into allele hypotheses,
and recounts independent read fragments at those alleles. Contigs are not additional
molecules. Optional WFA read scoring remains off by default.

A reread of the design, implementation plan, extraction, classification and
support-counting notes suggested three places to test: recruitment at window
boundaries, graph traversal through repeat branches, and read validation after
contig refinement. These experiments keep the BAM pass budget, fragment definition,
match rules, read/contig limits and 50 bp default unchanged. They start independently
from `7e37822`; chr19 is development and chr20 is aggregate-only holdout.

## Experiments

1. **Observed graph transitions required.** Count read-spanned `(k+1)`-mers and
   permit only supported edges instead of inferring every transition from overlapping
   k-mer vertices. This can prevent chimeric repeat transitions, but can also break
   a low-coverage path. Rejected on development.
2. **Recruit context by interval overlap.** Include already-retained ordinary reads
   whose start lies outside the assembly padding but whose end overlaps it. Seek by
   sorted start using a per-contig maximum span, then check actual half-open overlap;
   read ends need not be sorted. Development improved slightly, but holdout worsened;
   rejected rather than accepting the development-only gain.
3. **Rescue displaced read placements at assembled junctions.** For assembly
   hypotheses below the fragment minimum, search two read-length ALT junction bands
   for whole-read ungapped fits. Require an ALT advantage over both local reference
   flank windows. This preserves strong existing fits. Rejected: no new development
   matches and eight additional extras.
4. **Prefer observed graph transitions.** Rank existing node-supported extensions by
   read-spanned edge abundance, then node abundance. Retain node-supported fallback
   when edges are absent or thin. This separates the graph hypothesis from the
   low-coverage cost of a hard edge requirement. Rejected: two fewer net
   development matches and six more extras.
5. **Reference veto without placement rescue.** Keep original BAM-diagonal ALT fits;
   for assembled hypotheses, exclude read support when any ungapped placement in
   either local reference flank fits within the configured mismatch advantage.
   Search windows remain bounded independently of event length. Rejected: primary
   matches, resolved matches, extras and excluded edge calls were unchanged.

Regression fixtures cover unobserved graph transitions, repeat branch abundance,
low-coverage fallback, variable-span context overlap and half-open boundaries,
displaced BAM diagonals, true ALT support and reference-compatible duplicate reads.
Each candidate's caller library tests passed before its panel run.

## Results and decision

| Independent candidate | chr19 matched / resolved | chr19 extras | chr20 matched / resolved | chr20 extras |
|---|---:|---:|---:|---:|
| Baseline | 543 / 484 | 190 | 450 / 422 | 174 |
| Require observed graph edges | 537 / 479 | 197 | — | — |
| Recruit overlapping context | 544 / 485 | 188 | 448 / 420 | 175 |
| Rescue displaced read placements | 543 / 484 | 198 | — | — |
| Prefer observed graph edges | 541 / 482 | 196 | — | — |
| Reference veto on assembled fits | 543 / 484 | 190 | — | — |

Every measured run had zero calls in its reference-only windows. Development
candidates that failed were not run on the holdout. Recruitment improved development
by +1 match / −2 extras, but changed holdout by −2 matches / +1 extra, and lost
three held-out resolved matches while gaining one. That is not a validated gain.
All five production patches were removed. The unchanged combined baseline remains
993/1,790 matches, 906 resolved matches and 364 event extras, versus Manta's
538 matches, 484 resolved matches and 94 extras. Scored precision remains 73.18%
versus Manta's 85.13%, with zero calls in 1,790 null windows for both.

The rejected candidates' excluded edge/outside counts on development were
225, 225, 222, 225 and 225 respectively, versus baseline 225. Recruitment's holdout
count was 79, unchanged. The neutral reference veto also retained all 543 primary
and 484 resolved development matches, but added reference searches for no measured
calling benefit.

The detailed counts, full-panel wall times and source-report SHA256 values are in
[assembly-iteration-results.json](assembly-iteration-results.json). Unit tests passed
for every candidate: 65 for strict graph edges and context recruitment, 66 for the
two read-validation experiments and soft graph ranking. This does not turn any of
the rejected production changes into an improvement.

The next evidence gap is branch coverage rather than simply more graph output:
seed/branch selection must preserve alternate paths while ordinary reference context
extends anchors. A useful next experiment would prioritize signal-derived seeds
within the existing contig budget and retain provenance through branch selection.
Increasing the number of contigs and both transition-count heuristics have already
failed; they should not be repeated as if untested.

## Interpretation limits

Extras are passing calls not matched to the single simulated event in scored
windows. Edge/outside calls remain separately counted. Null-window FPR and scored
precision measure different things: zero null-window calls does not imply zero
false discoveries in event windows. These simulations lack background variation
and use contig-limited alignment, so they do not establish real-world precision.

Reports are saved under `.sv-harness/reports/assembly-ideas/{chr19,chr20}/`.
Full panel wall times include simulation, alignment and scheduling; direct caller
CPU comparisons use `scripts/benchmark-cached.py` on the checksummed exported BAMs.
