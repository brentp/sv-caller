# Structural robustness iterations

Fixed panels and methods are in `generalization-study.md`. Target: recover at least
74% recall and 87% precision under errors, SNPs and small indels. Small development
subsets are for discovery and paired comparisons, not proof of that whole-panel target.

## Background-preserving no-SV comparison

A broad replacement can encode a spurious SV plus real background differences.
The original no-SV hypothesis can lose because it lacks those small differences.
Globally align complex replacement alternate sequence against its replaced reference
interval; restore reference deletions and remove alternate insertions for each gap
at least `min_sv_len`, retaining substitutions and shorter gaps. Offer that sequence
as another no-SV haplotype. Existing alignment-score limits bound alignment work;
up to eight counterfactuals are tested per locus. This deliberately conservative
comparison can suppress true calls if a structural allele decomposes into short gaps.

Initial chr19 stress40 result: matches 20→19, event extras 16→9, null extras 1→0,
precision 54.05%→67.86%. The lost match is a deletion now filtered NoAltSupport.
Held-out aggregate confirmation is pending. No site-specific code or parameters.

## Gapped whole-fragment placement

Replace equal-length Hamming-only placements with an ungapped-first model: retain
original placements when any fit; otherwise enumerate bounded start/span changes
and apply banded Levenshtein distance using the same mismatch/edit budget (at most
eight edits as a computational bound). Three spaced 31bp seeds remain, avoiding a
requirement for a long exact read match. Read reference spans now enter pair distances.

The first variable-span cache prototype passed one fixture but was unsafe: starts
are sorted, placement ends are not; local windows can omit gap-spanning placements;
and the 512-placement cap changes the candidate universe between local and full
scoring. The evaluated correctness version therefore recomputes each whole edited
haplotype. Gap rescue runs only on otherwise unplaced reads to avoid multiplying
terminal-gap alternatives around already valid ungapped placements. Full scoring
may be costly; measure before adoption. This model still misses gaps beyond its
edit budget and can prefer a spurious ungapped placement in repetitive sequence.

## Remaining unresolved insertion evidence

Nine baseline stress40 event extras arise at three imprecise insertion cases.
Seven are sequence-unknown calls across roughly 7 kb around one 14.9 kb insertion.
They cannot be assessed as complete alleles by the whole-haplotype model. Investigate
whether their clip fragments share recruitment/mapping provenance, and whether
reference-compatible placements plus paired fragment distances can distinguish
repeat-mapping noise from independent insertions. Do not simply merge nearby calls
or discard repeat calls: that would hide real nearby events and lower recall.

## Anchored read-fit rescue

Even with gapped whole-haplotype scoring, `read_fit` uses an ungapped final support
check. Prototype: preserve accepted ungapped fits; otherwise permit one 1–8 bp
background gap at a left- or right-anchored placement, retaining the original
substitution budget. The end of a right-anchored read stays fixed as reference span
changes. Prefix/suffix mismatch counts bound work to O(read length × gap bound).
Skipped reference bases cannot supply SV-junction overhang. Gap bases plus one
opening penalty enter placement ranking. This deliberately separates one background
indel event from substitutions; it is not a calibrated empirical likelihood and
must be checked for extra/null calls. Tests cover an indel plus a substitution,
right-edge anchoring, a wrong SV placement, and insufficient junction overhang.

## Research leads from Manta

[Manta's methods](https://github.com/Illumina/manta/blob/master/docs/methods/primary/methods.tex)
describe local flank-uniqueness checks for complex-region indel alignments and
unresolved large insertion detection from paired, partially aligned contigs.
They also estimate sample-level anomalous-read/assembly noise rates for candidate
significance tests. These suggest investigating alignment ambiguity and coherent
left/right contig evidence for our scattered unknown insertion calls, rather than
raising a raw support-count threshold. This is a research lead, not implemented
logic or evidence that any Manta threshold transfers to this simulator.

### Gapped placement results (standalone)

- chr19 stress40: 20 matches retained, event extras 16→14, nulls 1→1;
  precision 54.05%→57.14%, wall 351 s.
- chr20 stress40: unchanged 24 matches, 14 event extras, 1 null; precision
  61.54%, wall 472 s. Only held-out aggregates examined.

This standalone change provides no recall gain and a modest development-only
specificity gain. Preserve it for follow-up and defer default promotion until broader or combined
validation justifies it; full allele recomputation costs more. The prefix-DP implementation
was optimized to calculate all allowed spans in one banded pass, with independent
unbounded edit-distance checks. The initially uncapped counterfactual + gapped
trials exited 137 under concurrent memory pressure, without reports. Counterfactual
alignment is now capped at score 1024; impossible length differences skip it. This
is an optional-comparison resource bound, not a fitted variant threshold. Failing
that extra alignment falls back to baseline behavior. Revalidation is required.

## Reference-compatible clips versus unplaced clips

`clips::place` returns `None` both for absent reference hits and for a nearby hit
which does not show an SV. `calling::call_evidence` treats both as unplaced novel
sequence in two-sided insertion discovery. A tri-state result can exclude clips
already explained by nearby reference without changing their use in assembly.
This may remove false unknown insertions generated by background small variants,
but can also lose genuine tandem insertions whose payload matches nearby reference.
Tests must exercise actual caller routing, not duplicate its branch logic.

### Combined background comparison + gapped placements + anchored gap rescue

Retained as a combination research path, without promotion to the default: chr19 stress40 has 18 matches (baseline 20),
9 event extras and no nulls, 66.67% precision, 291 s release panel wall. It gains
no matches and loses two (one filtered, one candidate-not-called). Thus relaxing
read fits does not by itself recover caller recall and can reorder competing
alleles unfavorably. Keep the isolated experiments separate; do not commit this
combination merely for its specificity gain.


## Checkpoint policy

These are research paths with different tradeoffs, not binary accept/reject decisions.
All five implementations are versioned as independently applicable patches under
`docs/robustness-checkpoint/`, based on f504069. The default caller remains unchanged
at this checkpoint. In particular the counterfactual specificity gain is valuable
even though it loses one development match; future work should retain that gain and
understand or recover the recall loss. The indel simulator remains committed and
available as the shared validation foundation. The 74% recall / 87% precision target
is still open.

### Anchored-fit and clip-classification measurements

Anchored short-indel fit alone, seed-7 chr19 stress20: unchanged 8 matches,
1 event extra, 1 null extra, 80.00% precision (same 20 IDs in the baseline).
Manta on those IDs: 6 matches, 1 event extra, no nulls, 85.71%; Manta-only 0.
Keep this mechanism available for datasets with more junction-adjacent indels;
it has not demonstrated a recall gain here.

Tri-state clip classification alone, chr19 stress40: unchanged 20 matches,
16 event extras, 1 null extra, 54.05% precision; Manta-only 0. Thus the observed
scattered unknown insertion calls are not fixed simply by separating nearby
reference hits from absent hits. Further work should examine mapped-anchor and
mate provenance and flank ambiguity, rather than infer this mechanism from the
shape of the calls alone.

Matched Manta chr20 stress40: 11 matches, 1 event extra, no nulls, 91.67% precision.
Manta-only versus baseline: 1. Only aggregate held-out results were inspected.
Summaries, binary hashes and event-universe checksums are in
`robustness-checkpoint/results.json`; full local reports are under
`.sv-harness/reports/robustness-checkpoint/`.


### Counterfactual budget follow-up

Capped chr19 stress40: 18 matches, 9 event extras, no nulls, 66.67% precision,
302 s. The original budget retains 19 matches and 67.86% precision. Both variants
are preserved (01 and 01a). Changing the budget can change which of the first eight
successful counterfactuals are included, not merely cost. Investigate candidate
ordering and whether a purported no-SV haplotype retains a cluster of individually
short gaps whose combined change is structural. Normalize/compose background
variants without inadvertently preserving part of a true repeat contraction.


### Held-out counterfactual checkpoint validation

Capped chr20 stress40: 23/40 matches (baseline 24), 12 event extras (baseline 14),
zero nulls (baseline one), precision 65.71% (baseline 61.54%), 298 s. Manta-only
matches remain one; Manta has 11/40 matches, one event extra, no nulls, 91.67% precision.
Only aggregates inspected. The specificity gain transfers, with a recall cost.

Pooled chr19+chr20 stress subsets (80 events): baseline 44 matches, 30 event extras,
2 null extras, recall 55.00%, precision 57.89%; capped background competitor 41
matches, 21 event extras, no nulls, recall 51.25%, precision 66.13%. Manta has 21
matches, 4 event extras, no nulls, recall 26.25%, precision 84.00%; one Manta-only
event versus this prototype. This is a valuable specificity direction, not the
74% / 87% target. Retain both budget versions and recover recall through the
background-haplotype representation, allele ordering, and assembly-only correction.
