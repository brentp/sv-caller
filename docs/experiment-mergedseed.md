# Bounded rescue of original windows lost to transitive merging

Base: v38 (`cdbc6a3`, research-log HEAD `2224682`). Adopted as a small
window-construction correctness fix; the broader repeat-window extension remains
unadopted. Near-miss substitution repair was neutral and is not combined with it.

## Rule and rationale

The original caller first expands signal seeds, transitively merges overlapping
spans, then skips every merged window over 3000 bp. Several valid original seeds
can therefore disappear solely because their connected component is too large.
The broad repeat-window experiment demonstrated one such development rescue but
also added thousands of other windows and false calls. This refinement isolates
the merge-induced skip; it does not scan for new anchors or expand any seed.

Keep original merged windows and their order. Only for a merged component longer
than the existing cap, take original seeds wholly inside it that are individually
positive-length and at most 3000 bp. Rank by descending length, then coordinates;
deduplicate and omit seeds contained in an already chosen seed. Append at most
two per skipped component. This fixed cost cap is not tuned to particular events.
All graph, k, recruitment, support, genotype, filters and final merge rules remain
unchanged. There is no truth or annotated-repeat input. CLI
`--no-merged-window-rescue` executes the v38 calling path.

This was specified after reviewing the chr19 development diagnostics of the broad
experiment and before evaluating the narrow implementation. No parameter tuning
or algorithm change followed either narrow panel or whole-chromosome score.
The broad experiment's chr20 aggregate was already known, so this is not a wholly
untouched statistical holdout; individual chr20 alleles were not used for design.
Exact chr20 truth identities are mechanically exported after the rule was frozen.

## Accuracy

Same NovaSeq recovered-MQ BAMs, GIAB raw Truvari (`SKIP_REFINE=1`) and unchanged
location-aware funnel. Strict precision uses TP-comp/(TP-comp+FP); recall uses
TP-base/truth. Location permits PASS insertions of any length near the truth
repeat and keeps deletions strict. Its truth denominator is slightly larger.

Cells give found/truth; TP-comp/FP; precision. Baseline is `svx-v38` on panels and
the equivalent cached `unx2-rec` on whole chromosomes, compared on identical
truth-key populations and BED bytes. Manta uses the same scopes.

| Scope / caller | Strict | Location-aware |
|---|---|---|
| chr19 sets4 v38 | 120/566; 108/5; 95.58% | 129/570; 109/4; 96.46% |
| chr19 sets4 rescue | 121/566; 108/5; 95.58% | 130/570; 109/4; 96.46% |
| chr19 sets4 Manta | 77/566; 72/8; 90.00% | 104/570; 90/3; 96.77% |
| chr20 wide v38 / rescue | 46/160; 42/1; 97.67% | 46/161; 42/1; 97.67% |
| chr20 wide Manta | 35/160; 30/1; 96.77% | 43/161; 37/0; 100.00% |
| whole chr19 v38 | 204/982; 189/20; 90.43% | 215/986; 191/18; 91.39% |
| whole chr19 rescue | 205/982; 189/20; 90.43% | 216/986; 191/18; 91.39% |
| whole chr19 Manta | 138/982; 130/16; 89.04% | 191/986; 154/9; 94.48% |
| whole chr20 v38 | 179/802; 169/22; 88.48% | 187/804; 177/14; 92.67% |
| whole chr20 rescue | 180/802; 170/22; 88.54% | 188/804; 178/14; 92.71% |
| whole chr20 Manta | 136/802; 123/9; 93.18% | 170/804; 143/3; 97.95% |

Paired strict and location truth changes are +1/-0 on chr19 panel and whole,
+0/-0 on chr20 panel, +1/-0 on whole chr20. No FP allele is added or removed
in any scope. Manta-found truth events still missed are unchanged: panel chr19
13 strict/32 location, chr20 8/16; whole chr19 28/69, chr20 31/61.
The new events were not Manta-only misses. Whole strict recall rises from
20.77% to 20.88% and 22.32% to 22.44%; location rises 21.81% to 21.91% and
23.26% to 23.38%. This is a small logical improvement, not a >2% recall leap.

## Causal findings and funnels

Chr19's 173 bp tandem-repeat deletion at 3,175,613 changes from wrong-length to
strict. A 3606 bp merged component was previously skipped; original seed windows
restore its junction without any new reference-derived sequence. Two PASS
pair-only long-deletion representations are replaced by assembled exact alleles;
TP-base rises while TP-comp stays unchanged under Truvari's allele-count-aware
matching. The frozen whole chr20 gain changes LowSupport to strict. Complete
truth and caller allele keys are in `experiment-mergedseed/paired-truth-alleles.tsv`
and `changed-pass-calls.tsv`; diagnostic coordinates never enter production.

| Whole funnel | chr19 v38 / rescue | chr20 v38 / rescue |
|---|---:|---:|
| strict | 204 / 205 | 179 / 180 |
| ins-location | 11 / 11 | 8 / 8 |
| LowSupport | 275 / 275 | 224 / 212 |
| Unbridged | 11 / 11 | 20 / 20 |
| Small | 9 / 9 | 24 / 24 |
| LowAlleleFraction | 1 / 1 | 1 / 1 |
| OneEnd | 65 / 65 | 46 / 46 |
| NoAllele | 51 / 51 | 53 / 53 |
| wrong-length | 15 / 14 | 11 / 21 |
| wrong-type | 27 / 27 | 20 / 23 |
| none | 317 / 317 | 218 / 216 |

Other first-loss categories and filters are in `funnel-counts.tsv`; changes to
filtered raw alleles need not change a nearby truth category. The audit retains
OneEnd, NoAllele, wrong type, none, all filters and all Manta categories.

## Tests, bounds and costs

18 tests pass: the original 15 plus oversized transitive components, exact cap
boundaries, intrinsically oversized seeds, containment, duplicates and separate
component selection. Release build passes. Disabled output matches all 51 v38
slice VCFs byte for byte, headers included. Enabled and disabled panel labels
are `mergedseed-v1` and `mergedseed-off19` / `mergedseed-off20`.

Panel rescue adds 10 and 6 original windows across 33/18 slices; whole adds only
18 and 36, versus broad expansion's 9557 and 4092. No new graph exceeds 3000 bp.
Whole wall times were 133.36 and 130.11 s; peak RSS 568216 and 706128 KiB.
Runs were concurrent on a shared machine; these are not controlled overhead
measurements. Panel sums were 74.33 and 33.81 s, with max RSS 78424/73524 KiB.
Every full evaluation finished well under ten minutes. The added work is bounded
but longest original seeds can still be expensive or ambiguous.

Adoption rationale: recover one truth event on each whole chromosome, no paired
truth loss or new false allele under either metric, with a small implementation
and a strict ceiling on added windows. This meets the allowance for a logical
small improvement despite being below the usual >2% threshold. It does not close
the overall Manta precision gap or repair all repeat extents. It can miss useful
seeds beyond the two-window cap; no broader rescue or new support filter is implied.

## Reproduction and artifacts

Evaluated binary `.sv-harness/realpanel/bin/mergedseed-v1`, SHA256
`31f7f9a0824f284b711ef16387a3ad1698a8e06166b465b64c0764f116937153`.
v38 SHA256 `50b395e71352896e10109d0433c1cc4e0d498cb92ad384b23108ae521ec529d7`.
Root checkout private `target`, `CXX=clang++-18 CC=clang-18`; no Cargo manifest
or lock change. Reference `/media/brentp/transcend/workspace/hg002-30x/hs38DH.fa`.

Run the parent `scripts/real-panel.py call LABEL BINARY --sets 4 --workers 2`,
then `funnel LABEL --sets 4`; repeat with `--contigs chr20 --wide`. Disabled call
adds `-- --no-merged-window-rescue`. Use fresh labels for actual reruns.
Whole calls use recovered-MQ `whole/chr19.bam` and `chr20.bam` with insert median
380, sigma 164.5686, read length151, sample HG002. Whole scoring commands are in
`experiment-mergedseed/score-whole.sh`; existing evaluation directories must not
be overwritten. `UV_CACHE_DIR=/tmp/svx-panel-uv uv run --no-project
docs/experiment-mergedseed/report.py` regenerates the exact-allele audit from
preserved caches. `results.json` and `report.txt` contain all counts and timings.
