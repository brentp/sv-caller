# repeatwindow: bounded reference-anchor supplements (candidate, not adopted)

Archived source: `t3/adaptive-repeat-windows`, implementation `07273ca`, final
tests/audit `3b58aa9`. Parent retains this report and audit artifacts only; the
broad window-extension implementation is not merged.

Recommendation: retain v38 as the default. The frozen candidate improves recall
on both whole chromosomes without paired truth losses, but lowers precision and
adds substantial assembly work. This branch is a research implementation for
parent review, not an adoption decision.

Base: svx v38, HEAD bdfe6cf, implementation cdbc6a3. This experiment addresses
window extent only. The afun analysis was on v37: 154 breakpoint-containment
misses and a roughly 70 bp median reference-repeat shortfall are hypotheses,
not a count of alleles this implementation can rescue. Smaller-k fallback is
unchanged and unused. The previous unexplained-kmer retry changed the assembly
selection rule and added a whole-chromosome FP; it does not establish that
reference-only window extension helps.

## Frozen design, before development evaluation

Keep every original window and its original order, including the original
merge-all and 3000 bp skip behavior. For each unmerged seed span, inspect the
reference interval containing every <=3000 bp window that could contain it:
`[max(0, seed.end-3000), seed.start+3000)`. This is at most 6000 bp.
Count canonical 25-mers (minimum existing assembly k) in that interval. Every
base covered by a repeated word or unknown word is ambiguous. Starting at the
old span's flanks, seek outward to the nearest full 100 bp interval with no
ambiguous base on each side. The 100 bp is the existing assembly flank, not
an added flank parameter. This closes over repeat interruptions shorter than
an anchor and adjacent ambiguous arrays without changing global repeat_extent.

Only add an anchored span when it reaches beyond the usable original merged
window. Never trim a too-long repeat to manufacture a unique flank: retain the
unmerged seed as a fallback only when its original merged component was skipped.
For skipped components, bounded unmerged windows can therefore survive chained
merging. Supplements are not merged. Deduplicate coordinates; choose at most
two supplements per original merged component, longest first, skipping contained
proposals. This is a fixed cost ceiling, not a data-driven tuning parameter.
Each extra graph retains the existing 3000 bp and graph-search limits. No graph,
support, scoring, repeat-filter, recruitment, or production filter setting changes.

The anchor scan has linear time and memory in <=6000 reference bases per seed.
There are at most two additional assemblies per original component (also for a
component originally too long). No unconditional doubled window/graph budget.
Original assemblies remain available. Exact coordinate+allele duplicates choose
a PASS observation, then higher likelihood, without summing overlapping evidence.
The existing final direct/assembly merge remains in place.

`--no-repeat-windows` restores the v38 path, including headers. Environment
`SVX_REPEATWINDOW_AUDIT=1` writes final baseline/supplement windows, selected read
counts, recruited counts, and emitted pre-filter event coordinates to stderr;
it never selects regions or changes production decisions. Summary counters
report seeds, expanded proposals, anchor-search/size truncation, over-cap seeds,
split supplements, budget omissions, added windows, windows within 200 bp of the
cap, supplemental reads and supplemental recruited reads. 'Truncated' means a
proposal was rejected, not an assembled window clipped to a boundary.

Model limits: reference-local uniqueness is not genome-wide mappability; diverged
arrays can have unique 25-mers and appear anchorable too early. An interruption
>=100 bp can stop closure. Extents >3000 bp remain unassemblable. Longest-first,
two-supplement selection can miss another seed. Preserving a baseline window does
not guarantee preserving every final call after duplicate resolution/competition.
No truth, TRF, coordinates, case IDs, or chromosome-specific decisions enter code.

## Validation and results

Ran parent absolute real-panel.py on chr19 sets4 development, then the frozen
chr20 wide aggregate with the same binary and at most two workers. Both panels
gained truth events with zero paired losses, which justified whole chr19 and
chr20 validation with that binary. No chr20 individual event was used to choose
any rule or parameter. Both raw strict GIAB Truvari and the unchanged
location-aware funnel were retained.

The implementation and frozen design are commit `07273ca`. No structural choices
changed after this freeze. After all evaluations, one additional synthetic cap-edge
test was added (exactly 3000, 2900 and 3001 bp overlapping seeds).
`postfreeze-test-only.diff` shows the only post-freeze source change, and
`final-source.sha256` records the final test-inclusive sources. That tests-only
source addition changes Rust's artifact hash: the 23-test build is preserved as
`target-repeatwindow/release/svx-tests23` (SHA256 `99b49ea76afae522822770817d4c4d2c975e82b4d24c7eb02c741643ff740e51`).
Rebuilding the original frozen source reproduces the evaluated hash exactly;
that binary is preserved as `svx-frozen` and at the original `svx` path. See
`final-build-test.log`, `frozen-rebuild.log` and `final-binaries.sha256`.
No production algorithm changed, and every reported evaluation used the
original frozen binary. The two build warnings are pre-existing unused fields.
Build: private nonsymlink `target-repeatwindow`, CC=clang-18, CXX=clang++-18;
`cargo test -p svx` passed 22 tests at freeze and 23 in final validation; `cargo build --release -p svx` succeeds.
The temporary absolute wfa2lib-rs dependency and Cargo.lock changes were restored.
`experiment-repeatwindow/build-isolated.sh` reproduces this build and restores
those files on exit. No parent source files were changed.

The disabled candidate reproduces all 51 v38 panel VCFs byte for byte, including
headers (`parity.json`). All on/off runs use binary SHA256
`ade5f79ea827a8ef01030c0bfe1de7bca03c68ab0e7d90da9566c96cffcb87c7`.
Reference, truth, BED and scoring-script hashes are in `inputs.sha256`. The actual
parent reference was used; no alternative-reference inference was needed.

Panel cache labels: `repeatwindow-v1`, `repeatwindow-off`, `svx-v38`, `manta`.
Whole baseline: `whole/eval-unx2-rec-chr19` and `-chr20`, equivalent to v38 with
optional novel INFO. These fields are excluded only from raw record-change
comparison, not from any benchmark. Whole candidate label: `repeatwindow-v1`.
Scoring uses SKIP_REFINE=1 with unchanged GIAB Truvari settings, confident BED,
truth scope and production filters. Scripts assert identical BEDs and exact truth
allele populations across candidate, baseline and Manta.


Strict recall uses TP-base/(TP-base+FN); precision always uses
TP-comp/(TP-comp+FP). The unchanged insertion-location funnel includes every
truth insertion of at least 50 bp, including several outside Truvari's strict
size gate: denominators are therefore 570/161/986/804 versus strict
566/160/982/802. It accepts PASS insertions of any length, including unknown,
in truth repeat+100 bp, and keeps deletion matching strict. The funnel JSON's
`strict.recall` uses its larger truth denominator; the strict table below uses
the actual raw benchmark denominator. Found is never substituted for TP-comp.

### Strict raw GIAB Truvari

| Scope | Caller | TP-base / truth | Recall | TP-comp | FP | Precision |
|---|---|---:|---:|---:|---:|---:|
| chr19.sets4 | svx-v38 | 120/566 | 21.20% | 108 | 5 | 95.58% |
| chr19.sets4 | repeatwindow-v1 | 127/566 | 22.44% | 114 | 9 | 92.68% |
| chr19.sets4 | manta | 77/566 | 13.60% | 72 | 8 | 90.00% |
| chr20.wide | svx-v38 | 46/160 | 28.75% | 42 | 1 | 97.67% |
| chr20.wide | repeatwindow-v1 | 48/160 | 30.00% | 44 | 1 | 97.78% |
| chr20.wide | manta | 35/160 | 21.88% | 30 | 1 | 96.77% |
| whole.chr19 | svx-v38 | 204/982 | 20.77% | 189 | 20 | 90.43% |
| whole.chr19 | repeatwindow-v1 | 216/982 | 22.00% | 200 | 29 | 87.34% |
| whole.chr19 | manta | 138/982 | 14.05% | 130 | 16 | 89.04% |
| whole.chr20 | svx-v38 | 179/802 | 22.32% | 169 | 22 | 88.48% |
| whole.chr20 | repeatwindow-v1 | 189/802 | 23.57% | 179 | 26 | 87.32% |
| whole.chr20 | manta | 136/802 | 16.96% | 123 | 9 | 93.18% |

### Unchanged location-aware score

| Scope | Caller | Truth found / truth | Recall | TP-comp | FP | Precision |
|---|---|---:|---:|---:|---:|---:|
| chr19.sets4 | svx-v38 | 129/570 | 22.63% | 109 | 4 | 96.46% |
| chr19.sets4 | repeatwindow-v1 | 136/570 | 23.86% | 115 | 8 | 93.50% |
| chr19.sets4 | manta | 104/570 | 18.25% | 90 | 3 | 96.77% |
| chr20.wide | svx-v38 | 46/161 | 28.57% | 42 | 1 | 97.67% |
| chr20.wide | repeatwindow-v1 | 48/161 | 29.81% | 44 | 1 | 97.78% |
| chr20.wide | manta | 43/161 | 26.71% | 37 | 0 | 100.00% |
| whole.chr19 | svx-v38 | 215/986 | 21.81% | 191 | 18 | 91.39% |
| whole.chr19 | repeatwindow-v1 | 227/986 | 23.02% | 203 | 26 | 88.65% |
| whole.chr19 | manta | 191/986 | 19.37% | 154 | 9 | 94.48% |
| whole.chr20 | svx-v38 | 187/804 | 23.26% | 177 | 14 | 92.67% |
| whole.chr20 | repeatwindow-v1 | 197/804 | 24.50% | 188 | 17 | 91.71% |
| whole.chr20 | manta | 170/804 | 21.14% | 143 | 3 | 97.95% |

### Paired exact-allele comparisons

| Scope | Strict truth gained/lost | Location truth gained/lost | Manta strict missed, v38 → candidate | Manta location missed, v38 → candidate | Exact scored caller alleles gained/lost | All PASS alleles gained/lost |
|---|---:|---:|---:|---:|---:|---:|
| chr19.sets4 | 7/0 | 7/0 | 13 → 13 | 32 → 32 | 17/7 | 20/8 |
| chr20.wide | 2/0 | 2/0 | 8 → 7 | 16 → 15 | 2/0 | 8/0 |
| whole.chr19 | 12/0 | 12/0 | 28 → 23 | 69 → 64 | 30/10 | 34/11 |
| whole.chr20 | 10/0 | 10/0 | 31 → 29 | 61 → 59 | 16/2 | 27/2 |

Missing TSV cells are written as `.`. Truth joins use complete `(chrom, POS, REF, ALT)` keys. Caller allele changes include representation replacements; all-PASS includes unscored sizes/regions. These are not truth-event losses. Full keys are represented by allele SHA256 plus coordinates in `paired-truth-alleles.tsv`; `manta-missed.tsv` lists every Manta-found/candidate-missed truth allele under both definitions.

### Unchanged funnel, v38 → candidate

| Category | chr19 sets4 | chr20 wide | whole chr19 | whole chr20 |
|---|---:|---:|---:|---:|
| filtered:LowAlleleFraction | 1 → 1 | 0 → 0 | 1 → 1 | 1 → 1 |
| filtered:LowSupport | 163 → 157 | 34 → 34 | 275 → 264 | 224 → 206 |
| filtered:Small | 5 → 5 | 3 → 3 | 9 → 9 | 24 → 24 |
| filtered:Unbridged | 9 → 8 | 6 → 6 | 11 → 11 | 20 → 20 |
| ins-location | 9 → 9 | 0 → 0 | 11 → 11 | 8 → 8 |
| no-allele | 29 → 29 | 11 → 11 | 51 → 51 | 53 → 53 |
| none | 176 → 176 | 34 → 33 | 317 → 313 | 218 → 221 |
| one-end | 47 → 45 | 17 → 17 | 65 → 63 | 46 → 36 |
| strict | 120 → 127 | 46 → 48 | 204 → 216 | 179 → 189 |
| wrong-length | 4 → 4 | 2 → 2 | 15 → 16 | 11 → 24 |
| wrong-type | 7 → 9 | 8 → 7 | 27 → 31 | 20 → 22 |

The complete per-filter funnel, including Manta, is in `funnel-counts.tsv`. OneEnd and NoAllele are the `one-end` and `no-allele` rows. `wrong-length` is the unchanged funnel size category.

### Reference-window containment remeasurement

| Scope | Breakpoints ±100 bp contained, v38 → candidate | Truth repeat ±100 contained | v38 strict misses without breakpoint containment | Of strict gains, newly breakpoint-contained | Partial TR shortfall median bp, v38 → candidate |
|---|---:|---:|---:|---:|---:|
| chr19.sets4 | 457 → 495 / 570 | 236 → 273 | 92 → 63 | 4 | 113 → 72 |
| chr20.wide | 139 → 146 / 161 | 70 → 73 | 17 → 10 | 2 | 127 → 97 |
| whole.chr19 | 780 → 854 / 986 | 387 → 459 | 174 → 113 | 5 | 104.5 → 68 |
| whole.chr20 | 664 → 715 / 804 | 317 → 370 | 116 → 73 | 10 | 125 → 97.5 |

Partial shortfall is the minimum sum of missing left/right flank bases among overlapping viable windows, conditioned on incomplete containment; the populations change. This is a v38 remeasurement, not a direct reproduction of afun’s v37 selected 749-event cohort. Whole chr19 has 174 v38 strict misses without breakpoint containment, reduced to 113; only 5 of its 12 new strict calls newly gain that containment. Window containment is neither necessary nor sufficient for a strict match.

### Window and recruitment cost

| Scope | Baseline windows / skipped | Actual extra windows | Expanded / truncated / over-cap seeds | Split / budget-skipped proposals | Extra windows ≥2800 bp / max bp | Extra selected reads / recruited mates |
|---|---:|---:|---:|---:|---:|---:|
| chr19.sets4 | 14012 / 5 | 6141 | 8624 / 67 / 0 | 10 / 27 | 4 / 2993 | 989748 / 4742 |
| chr20.wide | 4883 / 3 | 1373 | 2064 / 205 / 0 | 6 / 13 | 7 / 2995 | 254194 / 1590 |
| whole.chr19 | 22024 / 9 | 9557 | 13528 / 149 / 0 | 18 / 60 | 6 / 2993 | 1517822 / 7938 |
| whole.chr20 | 15384 / 18 | 4092 | 6536 / 740 / 1 | 36 / 302 | 19 / 2995 | 820264 / 11139 |

Read/mate counts are observations across windows, not distinct fragments. The executable’s `added`, `split` and `near_max` proposal counters precede cross-component coordinate deduplication; actual executed windows above come from the audit stream. Near-max means ≥2800 bp. Every executed window remains ≤3000 bp. `window-read-effects.tsv.gz` preserves per-window read effects.

| Scope | v38 cached caller seconds | Same-binary off seconds | Candidate seconds | Candidate max RSS KiB | Off max RSS KiB |
|---|---:|---:|---:|---:|---:|
| chr19.sets4 | 80.98 | 82.94 | 109.80 | 100580 | 78416 |
| chr20.wide | 34.25 | 32.28 | 50.95 | 73656 | 73648 |
| whole.chr19 | not directly comparable | not run | 211.64 | 570068 | not measured |
| whole.chr20 | not directly comparable | not run | 188.43 | 691192 | not measured |

Panel seconds sum independent slice wall times, max two workers; observed panel driver wall times are in the run logs. Whole chromosomes ran sequentially in 211.64 s and 188.43 s, each below 10 minutes. Cached whole baseline had optional novel accounting (24.7 s chr19, 191.3 s chr20) and lacks `/usr/bin/time -v`, so its total wall/RSS is not a controlled comparison. Its assembly times were 108.5/99.7 s versus candidate 186.3/169.4 s. Same-binary panel off runs provide the cleaner cost comparison.


## Development causal audit

Of the seven new strict chr19 panel truth alleles, four newly obtain breakpoint
containment. The other three were already breakpoint-contained; they demonstrate
a context/read-selection effect, not proof that the original window clipped the
truth allele. Only one of the seven newly gains full annotated-repeat containment.

| Chr19 diagnostic truth position | Previous window problem | Supplemental result |
|---:|---|---|
| 3,175,613 DEL 173 | Merged 3606 bp component was skipped | Separate 2912 bp window, 177 reads, emits exact deletion |
| 3,711,053 DEL 295 | 245 bp window began near the deletion's far end | 681 bp window holds both ends, reads 73 → 142 |
| 4,561,859 INS 135 | Old 213 bp window missed the truth breakpoint; periodic annotation has period 135, beyond old extent's 100 limit | 1488/1561 bp windows, reads 104 → 381/400, insertion matches at a repeat-shifted representation |
| 4,885,421 DEL 561 | Breakpoints and annotated repeat already contained | 1020 → 2076 bp context, reads 172 → 379; no containment-based causal proof |
| 6,693,918 DEL 214 | Old right boundary cut the deletion | Supplement holds it and both 100 bp flanks; reads 220 → 207, so rescue is not simply more reads |
| 20,905,518 INS 152 | Breakpoint already contained; neither window spans the full ~10 kb annotated repeat | 507 → 965 bp context, reads 172 → 278; local uniqueness does not mean whole-repeat coverage |
| 49,172,846 INS 64 | Breakpoint already contained; left repeat context incomplete | 893 → 1146 bp context, reads 262 → 316; old Unbridged becomes PASS |

All positions above are post hoc diagnostic joins only. Detailed exact-allele
keys, categories and source windows are in `development-boundary-transitions.tsv`,
`development-call-sources.tsv` and `development-window-coverage.tsv`.
The full-contig v38 remeasurement is 174, not afun's 154: it uses v38 and a
different truth population. On whole chr19, only 5 of 12 new strict events newly
gain breakpoint containment. Frozen whole chr20's aggregate is 10 of 10; no
individual chr20 event was inspected for tuning.

The four added chr19 panel FP are all tandem-repeat deletions. One is a DEL 84
near an INS 252 truth (wrong type); two are DEL 621 versus truth DEL 342 and DEL
144 versus truth DEL 72 (wrong size); one DEL 73 has no truth SV >=50 bp within
500 bp. These have 5–13 supporting fragments and bridge counts 6–11. Three had
already had breakpoint-contained baseline windows: better context can create a
well-supported wrong allele, so unique reference anchors are not a specificity
criterion. None is an unknown-length insertion scoring exception.

Whole chr19 adds nine FP (eight deletions and one insertion): three have a nearby
truth insertion, three are wrong-size deletions, two have no nearby truth SV,
and one is a second same-size insertion near an already represented truth event.
The last is a possible repeat-shift/duplicate representation: exact coordinate+
allele deduplication does not solve all equivalent repeat representations, and
the inherited final merge is unchanged. The branch retains this limitation
rather than introducing a post-held-out merge/filter change. See
`development-fp-classes.tsv` for support, bridge, span and Truvari similarities.
No false-call class caused a production threshold change.

## Outcome and artifacts

Whole chr19 gains 12 TP-base and 11 TP-comp for 9 additional FP; whole chr20 gains
10 TP-base and 10 TP-comp for 4 additional FP. Strict precision falls from
90.43% to 87.34% on chr19 and 88.48% to 87.32% on chr20. Location precision also
falls, and remains below Manta on both chromosomes. The structural hypothesis
has evidence: some previous boundary failures produce real alleles once both
flanks become usable, including the chained-merge skip. It does not establish
that this implementation is a good default: supplementary graphs also spell
wrong repeat copy counts/types and cost more CPU.

Recommended parent decision: do not adopt this default. Keep the implementation
and evidence for review; a future independent experiment could isolate bounded
unmerged-window rescue or require agreement across contexts, but neither was
selected or tested here. No threshold sweeps, smaller-k fallback, production
truth access or benchmark-filter changes were used.

Reproduce: `experiment-repeatwindow/build-isolated.sh`, then `run-panel.sh`
phases `development`, `frozen`, `parity`, `parity20`, and `run-whole.sh` with a
fresh label if regenerating (existing caches must not be deleted). The scripts
use the original fixed labels for this recorded run. Analysis is read-only with
respect to shared caches: run `report.py`, `boundary-audit.py`,
`development-fp-audit.py`, then `make-tables.py`, all with
`UV_CACHE_DIR=/tmp/repeatwindow-uv uv run --no-project`.

`results.json` and `report.txt` contain counts, runtime, commands and binary
hashes. `funnel-counts.tsv` includes every caller and per-filter category;
`paired-truth-alleles.tsv`, `truth-transitions.tsv`, `class-deltas.tsv`,
`changed-pass-calls.tsv`, `fp-changes.tsv`, `false-call-classes.tsv` and
`manta-missed.tsv` preserve the paired evaluations. `boundary-summary.json` and
`window-read-effects.tsv.gz` preserve coverage and recruitment observations.
Parent caches remain under `.sv-harness/realpanel/{calls,scores,whole}` with
`repeatwindow-*` labels. No PR was created; parent source/dirty old sv-caller
files were untouched.
