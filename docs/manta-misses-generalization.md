# Chr19 events found by Manta but missed by anchored paths

Compared the chr19 anchored-path report (717/988 matched) with Manta's report.
There are six Manta-only event matches. This is a small sample, so these are
failure modes to test rather than evidence for a case-specific change. I did not
inspect individual chr20 cases.

Five misses are deletions. In every one, this caller has already observed an
allele and put it in the candidate set, but does not emit a match. Their available
aligner evidence is sparse: three have 3–6 informative fragments, one has 9, and
one has 2 observed from 3 aligner signals. The evidence is mostly soft clips
and/or discordant pairs; none has a CIGAR deletion or split-read signal. The
caller therefore loses these after proposal, not because its path search demands
long exact k-mers. This points to how weak, mixed evidence is scored and filtered
at call time. A general improvement should combine weak evidence across sources
without letting a lone clip or a background discordant pair create calls; null
windows and extra calls must remain part of the evaluation.

The remaining miss is a 759 bp insertion with only one informative clip among
59 fragments. Twenty-six fragments are flagged as mismapped by the harness, and
only 33 align near the origin. It is the sole Manta-only event whose caller funnel
stops before observing/candidate selection. This looks like an alignment/recruitment
problem for a long insertion with little junction evidence, not a failure of
anchored path likelihood to choose among assembled alleles.

## Implication for sequencing errors and background variation

The production path search uses exact read k-mers to propose graph steps, which
can be fragile when sequencing errors or nearby heterozygous variants break the
seed. The haplotype comparison is more tolerant: it uses a bounded edit-distance
fit with a 2% mismatch allowance, and ranks paths by whole-fragment likelihood.
The placement implementation itself uses three exact 31-base seeds followed by
Hamming distance on equal-length placements; it does not allow indels within a read.
Thus both proposal and allele-placement steps can be fragile when sequencing errors
or short indels disrupt those seeds or shift the read. The six Manta-only cases do not establish that exact matching
caused these misses: five already reached candidates, and the sixth has only one
usable clip.

Test proposal robustness directly by injecting the same seeded error and phased
background-variant realization into event and null cases, then measuring both
candidate formation and final calls. Sweep realistic sequencing error and SNP
rates, and add small indels to the harness as an independent generalization axis.
Any proposal-side rescue should use approximate or multiple-seed support while
requiring independent fragment evidence across the allele; measure null calls
and precision alongside recall. Do not tune against these six case identities.

## Next checks

1. Run a same-panel comparison with base errors and nonzero background SNPs,
   recording how many cases reach the candidate stage. Existing SNP stress data
   show a recall/specificity tradeoff for the older caller, but do not validate
   the anchored-path implementation.
2. Add a general phased small-indel background model to the simulator, preserving
   the same background haplotypes for each event and its null. Test the path
   proposal and haplotype fit on that panel.
3. Investigate call-time evidence combination for weak clip/pair deletion support
   using a seeded chr19 subset; monitor nulls and extras. Separately investigate
   read recruitment for long insertions with sparse junction reads.

## Rejected placement fallback prototype

A prototype added bounded Levenshtein placements (up to two indels) around
three exact seeds, but it did not preserve the invariant that cached reference
placements equal placements recomputed on a haplotype. Restricting the fallback
to cases with no ungapped placements made the discrepancy smaller but still
failed the equivalence test; the local segment and full-window searches expose
different alternative starts. The unvalidated implementation was removed and
saved at `/tmp/gapped-proposal.patch`. A correct version needs a consistent
candidate-placement model and pair-span treatment before it can be evaluated.
