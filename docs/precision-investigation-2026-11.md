# SVX precision investigation on HG002 chr19 and chr20

The baseline is the clean `svx` build `31f7f9a0824f284b711ef16387a3ad1698a8e06166b465b64c0764f116937153`, which matches the cached `mergedseed-v1` binary. It is separate from `sv-caller`; the latter's [small diagnostic](experiment-allele-confidence-mini.md) is not an svx benchmark. Whole-chromosome truth, BED, and Manta comparisons are those in [merged-seed evaluation](experiment-mergedseed.md).

## Same-haplotype repeat composition

The exploratory v1 joined nearby same-sign events from the same assembled haplotype whose inferred repeat intervals touched or nearly touched. One development case is supported by a single assembled haplotype but split into two false calls. The rule was broadened after inspecting that case; the subsequent chr19 and chr20 evaluations are therefore not a completely independent design test. Whole-chromosome raw Truvari and location-aware results:

| Scope | Method | Strict TP-base / truth; TP-comp / FP; precision | Location found / truth; FP; precision |
|---|---|---|---|
| chr19 | svx baseline | 205/982; 189/20; 90.43% | 216/986; 18; 91.39% |
| chr19 | composition v1 | 205/982; 188/18; 91.26% | 217/986; 15; 92.72% |
| chr19 | Manta | 138/982; 130/16; 89.04% | 191/986; 9; 94.48% |
| chr20 | svx baseline | 180/802; 170/22; 88.54% | 188/804; 14; 92.71% |
| chr20 | composition v1 | 180/802; 170/20; 89.47% | 186/804; 14; 92.63% |
| chr20 | Manta | 136/802; 123/9; 93.18% | 170/804; 3; 97.95% |

Unchanged strict totals conceal four truth gains and four losses on chr19, and one gain and one loss on chr20. On chr20, location-aware truth has one gain and three losses. Manta-found events missed by v1 are 28 strict / 63 location on chr19 and 31 / 61 on chr20. The candidate can incorrectly combine adjacent repeats with distinct motifs, and is **not adopted**. Chr19 and chr20 calls ran sequentially in 5:10 and 4:19, with maximum RSS 570 MB and 706 MB respectively. See [full report](experiment-joint-repeat-haplotype.md) for funnels and exact paired changes.

A stricter motif-and-boundary guard, saved as an experimental patch, prevents the demonstrated incorrect merge but also rejects the motivating allele. Its whole chr19 strict and location-aware results are exactly the baseline, with only one changed filtered call. The run took 125.43 s and peaked at 567,264 KiB. It was not adopted or tested on chr20. See [guarded experiment](experiment-repeat-composition-guard.md).

## Other investigations

- [Allele likelihoods](experiment-fp-likelihood-debug.md) and [fixed-graph fragment resampling](experiment-fixed-graph-fragment-resampling.md) found several false alleles strongly and stably supported; the small samples do not justify a likelihood or stability veto.
- [Alternate alignment tags](experiment-alternate-locus.md), [breakpoint read orientation](experiment-breakpoint-strand-screen.md), [nearby small variants](experiment-nearby-small-variants.md), [allele balance](experiment-genotype-balance-screen.md), and [depth and pair support](experiment-fp-depth-screen.md) did not provide a suitable precision–recall tradeoff. Chr20 coordinates were inadvertently exposed during one read-orientation screen; that chromosome is not an untouched holdout for that analysis.
- An initial fragment-start-diversity analysis had a haplotype-index parsing error; its numerical findings are retracted in [the note](experiment-fragment-start-diversity.md).

No production precision improvement has been established that meets the Manta target while preserving recall. Cached results and small diagnostic subsets are not a substitute for fresh same-slice benchmarking of a future change.
- [Manta agreement](experiment-ensemble-consensus.md) increases precision above Manta on both chromosomes, but discards enough true calls that recall drops below Manta as well. It depends on running Manta and is not adopted as the default caller.
- A [same-chromosome alternative-placement pilot](experiment-fullref-allele-offtarget.md) identified one false allele with a better candidate placement elsewhere on chr19. This is an incomplete search, not a whole-genome mappability assessment.
- A frozen [selected-haplotype complexity](experiment-haplotype-path-complexity.md) feature transferred in direction: strict precision reached 92.78% on chr19 and 89.62% on chr20, but nine and six strict truth events respectively were lost. Location-aware precision was 93.81% and 93.99%, still below Manta. The six flagged chr19 FPs have different structures; a common correction was not established.
- [Independent multi-SNP phasing](experiment-multisnp-repeat-phase.md) and [mate-allele conflict](experiment-mate-allele-conflict.md) were too sparse for a useful veto. The only same-contig alternative placement found did not explain its actual supporting reads.
- [Filtered Manta candidate evidence](experiment-manta-filtered-candidates.md) raised strict precision to 99.16% and 99.02% on chr19/chr20, but strict recall fell to 12.83% and 13.72%; location-aware recall fell to 13.29% and 13.81%. It requires Manta and fails the recall objective. [Per-junction support](experiment-complex-path-junction-support.md) did not distinguish focal false alleles from true controls.
- [Same-size shifted allele decoys](experiment-matched-allele-decoys.md) covered 5/20 sampled false calls and 2/20 matched controls after preserving each haplotype's background and excluding sequence-equivalent shifts. All scored calls preferred the reported placement, with overlapping margins; no threshold was justified.

## Workspace note

During the prototype, a workspace-wide formatter reflowed two already-modified `sv-caller` files (`assemble.rs` and `calling.rs`). The semantic user edits remain, and the portion whose original formatting was captured was restored, but no complete pre-format snapshot was available to restore the remainder exactly. Originally clean `svx` source files were restored after experimentation.
- [Competing same-breakpoint graph lengths](experiment-haplotype-length-ambiguity.md), [same-size shifted decoys](experiment-matched-allele-decoys.md), and a [reference-read negative control](experiment-reference-read-null.md) did not yield a dependable discriminator. The latter two tests had limited usable coverage.
