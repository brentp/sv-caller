# Recall and specificity research

This is a record of hypotheses, not a claim that they improve the caller. The
caller must discover signals without truth or case-specific coordinates. Tune
using chr19 only, validate on chr20 aggregate results, and report length-resolved
matches, extra calls, null windows and lost baseline matches. A simulated panel
with isolated events and an incomplete reference index cannot establish real-genome
precision. See [experiments.md](experiments.md) for completed experiments.

## Current position

See the table in [experiments.md](experiments.md). Chr19 / chr20 recall and precision: clean 73.89% / 76.68%, 88.92% / 89.00%;
stress 64.17% / 75.83%, 79.38% / 86.67%; gnomAD locations 90.00% / 86.50%, 92.78% / 94.02%. Manta: clean 29.45% / 30.80%, 83.38% /
87.28%; stress 29.17% / 30.00%, 81.40% / 90.00%; gnomAD 71.50% / 66.00%, 92.86% / 87.42%. Precision is near or past Manta's, except for
2-3 points on stress, and recall is well above it. Manta-only events are 0 / 0 on stress, 5 / 2 on clean, and 16 / 13 on gnomAD, mostly large
tandem duplications.

**Remaining extra calls are mostly at long insertions.** Of the extras on chr19 stress, nearly all were at insertions of 1 kb or more.

**Most extra calls are wrong alleles at real events, not calls in empty regions.** On the panel before
the read pool, 137 of 206 chr19 extra calls sat at events with no match, so each counted as both a miss
and a false call. Precision here is mainly a matter of allele accuracy. This also means the panel can't
yet measure calls in truly empty sequence, since nulls have stayed at 0.

**The reads usually contain the allele, so the limit is proposing it.** For 323 remaining chr19 misses,
counting fragments with a k-mer found in the true haplotype and not in the reference within 2 kb: at k=141,
88% have at least 3 such fragments, against 5% of matching null cases; k=101 87%, k=61 79%, k=31 66%. By
outcome at k=141: `no_aligner_signal` 80%, `candidate_not_called` 81%, `imprecise` 100%, `filtered` 65%. Only
37 misses are below 3 fragments at every k, mostly deletions in long near-perfect repeats, and these may need
dosage or be undeterminable. This is an oracle count using truth, for analysis only, and having the k-mers does
not show the allele can be assembled. It does mean `no_aligner_signal` describes the aligner, not the reads.

**Depth can show what a junction hides.** An 831 bp tandem-repeat deletion at chr19:55093394 has an obvious
halving of depth across its span, while its junction reads show only small `3I` and `1I` differences,
because the copies at both edges are nearly identical.

## Avenues being tested

- **Call-level filtering:** hard filters and a compact model over per-call features, as in Manta, dysgu and SurVIndel2.
- **Large tandem duplications.** On gnomAD locations with stress, we find 1 and 2 of 15 duplications at 5-50 kb, where Manta finds 12 of 15.

## Avenues not yet tested

- **Clean losses from allele reduction:** 14 and 8 matches lost, undiagnosed; possibly a no-SV competitor built from a path that jumped between repeat copies.
- **Compound alleles.** Truth holds none, so reduction's costs on them are unmeasured. A panel with compound alleles would need multi-allele truth.
- **Broader proposals, now that the genotyper rejects wrong ones.** Of 91 chr19 cases left imprecise or wrong-type,
  67 never had the true size proposed. Before the genotyper, wider proposals cost precision; re-test them.
- **An existence test independent of the reads that built an allele.** Removing `NoAltSupport` gains 22 known lengths
  on chr19 but adds 89 extra calls and 5 null calls. The model selects among alleles well and decides whether an
  allele exists poorly, possibly because assembled alleles are scored by the reads that built them.
- **Long insertions.** Extra calls at insertions of 1 kb or more barely changed, 55 to 53.
- **A whole-contig sample.** Simulating one sample with all events at once would test pool contamination and give
  a precision estimate less flattered by isolated cases.
- **Real reads.** Nothing has run on a real BAM. The read pool's index does not scale to a whole genome as written.
- **Assembly support per base**, as in [GRIDSS2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8274009/), requiring
  fragments to extend beyond breakpoint homology.
- **Merging `exp/repeat-expansion`:** with a locus check it gained 8 / 5 matches for 3 / 5 extra calls against an
  older baseline, and has not been re-measured.

**Tools.** [jigv](https://github.com/brentp/jigv) renders a case's reads for inspection.

## Evidence from the development panel

Earlier chr19 analysis found 80% of misses in annotated tandem repeats, compared
with 71% of all events. Repeat-rich events can align across the change with a few
mismatches rather than an explicit split. Most wrong-sized extra calls also occur
in repeat contexts, so lowering a discovery threshold alone can amplify ambiguous
copy-count hypotheses. These figures describe the recorded prior baseline, not a
new truth set. See the repeat and hidden-split sections of experiments.md.

In the current chr19 large-event report, among 86 insertions of 1–5 kb, 33 have a
primary match but 32 of those have unknown length; of 29 insertions at least 5 kb,
seven primary matches all have unknown length. This is an allele-resolution gap,
not evidence that those unknown-length calls have been resolved. Existing global
XA/MAPQ 0 and rescue pools hold many candidate interior sequences, but recruitment
must avoid duplicated fragment support, bound memory and handle ambiguous paths;
see [long-allele-recruitment.md](long-allele-recruitment.md).

## Methods worth investigating

- [SvABA](https://genome.cshlp.org/content/28/4/581) combines local assembly
  of anomalous reads with read-to-contig versus reference alignment, and keeps
  ambiguous candidate alignments in an unfiltered output. It uses coverage and
  repeat-aware checks when assessing candidate indels. Possible experiments here
  include extra bounded signal-seeded graph walks and reporting independent
  read-to-contig support; existing graph and read-balance tests must still apply.
- [SurVIndel2](https://www.nature.com/articles/s41467-024-53087-7) investigates
  hidden split reads in repeat-associated CNVs. This caller already implements a
  related two-diagonal diagnostic; previous broadening added many wrong-sized
  repeat alleles, so the question is how to localize and distinguish competing
  copy counts, not merely how to emit more proposals.
- [ExpansionHunter Denovo](https://pmc.ncbi.nlm.nih.gov/articles/PMC7187524/)
  uses in-repeat reads and their anchored mates to locate repeat expansions. Its
  evidence suggests a bounded mate/sequence recruitment experiment for long
  repeats, but in-repeat counts need localization, locus ambiguity and coverage
  modeling; they do not by themselves establish an exact SV allele.

Potential safeguards include counting independent fragments instead of repeated
k-mer occurrences, retaining alternative candidates as explicitly filtered
hypotheses, requiring ALT-versus-reference evidence at junctions, and testing
against background variants. None is assumed to work without a complete panel
comparison and an evaluation of the calls it removes.

## Background-indel stress test audit

An older, unmerged delegate experiment reported many null-window calls with
background small indels. Its throwaway simulator is **not a reliable origin-aware
benchmark**: it inserts/deletes sequence and then pads or truncates while retaining
the old identity/single-event coordinate mapping and footprints; event and null
haplotype B can receive different background draws because the event interval is
skipped; the two haplotypes receive independent edits rather than a single phased
heterozygous set. Therefore its reported funnels, matched and resolved counts,
and paired comparisons cannot be interpreted as caller performance. Its raw
null-call rate is specific to that distorted synthetic model, not a real-world
FPR. Do not use it to choose a filter or threshold.

A usable background-indel model needs a coordinate-preserving piecewise mapping
from each mutated haplotype back to the reference, a shared phased edit set for
each event/null pair, explicit handling of edits overlapping the target allele,
and tests of fragment origins on both sides of each insertion/deletion. Until
then, the committed SNP-only background simulation is the supported stress model.
A background-indel benchmark also needs truth-aware scoring: if a background
indel is itself at least the caller's minimum size, an otherwise correct call for
it would be labeled an extra by today's target-only evaluator. An initial model
can cap background indels below that minimum while testing the caller's minimum-
size handling; a general model needs multiple truth alleles and explicit compound-
allele matching. A 2 bp background insertion upstream of the target, for example,
shifts downstream haplotype coordinates even when the overall sequence is later
padded back to its original length. Random edits, placements and coordinate maps
must be shared across paired event/null cases and checked before interpreting
informative fragments or precision.
