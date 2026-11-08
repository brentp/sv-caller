# Graph evidence stability experiment

**Status: rejected after panel evaluation.** Baseline v37 is `6d08cc82c0cfea76d29f08d56796a269ee3d4600`. The initial run failed because the original external reference was unavailable; a subsequent parent evaluation used a verified cached chr19/chr20 reference, as recorded below. Implementation is retained on `t3/graph-evidence-stability` at `f9a7bab`; only this report and its synthetic test script are copied to the parent. No parameter iteration or holdout tuning occurred.

## Subsequent real-data evaluation

The original external drive was unmounted. A FASTA assembled from the cached
`human_g1k_v38_decoy_phix.chr19.1898700184ed.fa` and
`human_g1k_v38_decoy_phix.chr20.7bb0a7e55211.fa` under `.sv-harness/scopes/`
was indexed as `.sv-harness/realpanel/chr19-chr20-reference.fa`, SHA256
`1e3093b60e106820f496cc5fded691be750886598af59252ef8c21e57e34804f`.
With `SVX_PANEL_REFERENCE` pointing to it, the original v37 binary reproduced
all **51/51** cached full slice VCFs byte-for-byte. The graphstab binary with
`--no-graphstab` also reproduced all 51. This validates use of these two
contigs for these slices; it does not establish whole-reference identity.
The panel override is implemented in parent commit `e1e38e0`.

Same NovaSeq slices and GIAB settings, strict raw Truvari and location-aware
funnel. Each cell is truth found / truth total; TP-comp / FP; precision. Recall
uses TP-base and the indicated denominator, while precision uses TP-comp.

| Scope / caller | Strict | Location-aware |
|---|---|---|
| chr19 v37 | 117/566; 105/7; 93.75% | 125/570; 106/6; 94.64% |
| chr19 graph stability | 115/566; 104/7; 93.69% | 123/570; 105/6; 94.59% |
| chr19 graph pool | 119/566; 108/9; 92.31% | 126/570; 109/8; 93.16% |
| chr19 Manta | 77/566; 72/8; 90.00% | 104/570; 90/3; 96.77% |
| chr20 v37 | 40/160; 38/2; 95.00% | 42/161; 39/1; 97.50% |
| chr20 graph stability | 40/160; 37/2; 94.87% | 42/161; 38/1; 97.44% |
| chr20 graph pool | 40/160; 38/2; 95.00% | 42/161; 39/1; 97.50% |
| chr20 Manta | 35/160; 30/1; 96.77% | 43/161; 37/0; 100.00% |

Manta-found truth events missed, strict/location: chr19 v37 13/33, stability
15/35, pool 12/32; chr20 all three 13/21. Relative to v37, chr19 stability
loses two strict truth events; pool gains two strict and one location truth
event but adds two strict and two location false calls. Chr20 has no net
truth gain under either lane. Strict and location recall percentages can be
calculated from the stated truth totals; they differ slightly in scope.

Miss funnel (first applicable category):

| Category | chr19 v37 / stable / pool | chr20 v37 / stable / pool |
|---|---:|---:|
| strict | 117 / 115 / 119 | 40 / 40 / 40 |
| insertion at location | 8 / 8 / 7 | 2 / 2 / 2 |
| LowSupport | 160 / 160 / 156 | 31 / 28 / 31 |
| Unbridged | 10 / 10 / 10 | 10 / 10 / 10 |
| Small | 5 / 5 / 7 | 3 / 3 / 3 |
| LowAlleleFraction | 1 / 1 / 1 | 0 / 0 / 0 |
| OneEnd | 48 / 48 / 50 | 18 / 18 / 15 |
| NoAllele | 26 / 26 / 26 | 17 / 18 / 14 |
| wrong length | 4 / 4 / 6 | 2 / 2 / 2 |
| wrong type | 7 / 7 / 10 | 8 / 8 / 8 |
| none | 184 / 186 / 178 | 30 / 32 / 36 |

No whole-chromosome run was justified: the conservative rule removes true
events without reducing false calls, and pooling trades precision for small
chr19 recall gains with no chr20 score improvement. The union of selected
events also need not represent a consistent diploid pair. Chr19 panel driver
wall times were 57.7 s stable and 57.5 s pooled, each with two workers and
both processes running concurrently; disabled was 34.5 s under different
load, so these are not controlled overhead measurements. The previous 18
release tests and synthetic cases remain valid. Reproduction uses unique
`graphstab-parent-{stable,pool,off19,off20}` labels in the parent cache and
the reference override above. No SV caller code is adopted.

## Hypothesis and design

Occurrence counts can overweight repeated traversals and duplicated fragments in a repeat graph. At the same selected k and full read depth, compare three fixed representations: baseline occurrence counts, one count per fragment per k-mer, and occurrence counts capped at the existing minimum count. Keep graph threading, search budgets, prior, read likelihood, and all downstream evidence rules unchanged within each independent graph. Each independently selects a diploid pair. Compare isolated selected events by the exact sequence obtained by applying them to the same reference window, which recognizes repeat shifts without conflating sequence-distinct alleles. No truth or coordinates enter production.

Default conservative mode emits baseline selected events only when selected by either alternate representation; a baseline clip-join event retains its separate construction. `--graphstab-pool-only` emits the union of independently selected events, taking the first representation's evidence for equivalent events. This is **not** pooled haplotype competition: it is a selected-pair union, can emit calls from incompatible pairs, and cannot recalculate evidence in a common candidate set. Neither mode filters already emitted direct or MEI calls. `--no-graphstab` directly executes the original v37 path. The log reports attempted contexts, contexts with differing selected-event sets, baseline selected events, stable events, and newly pooled events; it does not count differing unselected graph paths. A conservative rejection currently removes an assembly event before VCF creation rather than providing a named filter: its funnel category may therefore change to NoAllele, OneEnd, or none. This limits diagnosis and is unsuitable for adoption without a filter-preserving implementation.

Each graph is searched and genotyped separately using the same reads, so agreement is correlated and is not independent validation. Fragment uniqueness can prune low-support genuine edges, and capping can promote sequencing errors or alternate repeat-copy paths. Both can favor or suppress a real weak allele; absent paths and exact pair ties are not evidence that an event is false. Reference paths and clip joins also affect the selected pairs. Repeat chimeras, weak real alleles and negative controls must be evaluated together, not only the stable survivors.

## Evidence and diagnosis

All 18 release unit tests pass. The added synthetic tests cover a repeat-copy chimera negative, a low-fraction deletion, exact shifted-deletion equivalence versus a distinct event, and deterministic equal-evidence graph ties. Existing read-thread tests verify a chimera is pruned while real spanning repeat insertion and deletion paths remain. A synthetic BAM with 30 reference reads and 15 deletion reads produced one PASS assembled deletion in comparator and disabled mode, and the two complete VCFs were byte identical (SHA256 `74cac817171ca69a6c9b090cad60874f9b5f942372ae56c37db9d27727c3b0bf`). Both enabled modes selected that deletion: one attempted context, zero different selected-event sets, one baseline event and one stable event; pooled added zero. This is a sanity check, not evidence of precision improvement or a complete byte-parity proof. Synthetic elapsed time rounded to 0.00 s; peak RSS was 6,236 KiB stable, 6,108 KiB pool, 5,980 KiB disabled. These tiny runs do not quantify real workload overhead. Raw reproducible input generator and commands are in [synthetic-parity.sh](experiment-graphstab/synthetic-parity.sh); local logs and binaries are under `.graphstab/`.

At the initial agent handoff, the only class-level observation was that this deliberately clean weak-deletion example remained selected and the repeat-only negative was rejected. The subsequent real-panel results above supersede the initial unvalidated status. No whole-chromosome measurement was made.

The supplied v37 and Manta baseline values (not newly remeasured here) are: chr19 strict TP-base/truth 117/566 and 77/566, TP-comp/FP 105/7 and 72/8; location 125/570 and 104/570, TP-comp/FP 106/6 and 90/3. Chr20 strict 40/160 and 35/160, TP-comp/FP 38/2 and 30/1; location 42/161 and 43/161, TP-comp/FP 39/1 and 37/0. Precision is TP-comp/(TP-comp+FP). Manta-found missed by v37: chr19 strict 13, location 33; chr20 strict 13, location 21. No graphstab values or missing-funnel categories are inferred from these baselines.

## Reproduction

Reference: original hs38DH FASTA or the verified cached two-contig FASTA above; BAMs: parent `.sv-harness/realpanel/slices/`, GIAB v5.0q truth and benchmark BED: parent `data/giab/`. The existing `real-panel.py` determines windows and unchanged strict GIAB Truvari and location-aware funnel; real Manta label `manta`, comparator binary `bin/thread-v1`. When using the cached FASTA, export `SVX_PANEL_REFERENCE` to its absolute path. Run sequentially and with no more than two workers; do not reuse a failed label without clearing its uniquely named incomplete artifacts or choosing a fresh label.

```bash
export CXX=clang++-18 CC=clang-18 CARGO_TARGET_DIR="$PWD/.graphstab/target" UV_CACHE_DIR=/tmp/graphstab-uv
cp crates/sv-caller/Cargo.toml /tmp/graphstab-Cargo.toml
cp Cargo.lock /tmp/graphstab-Cargo.lock
sed -i 's|../../../wfa2lib-rs|/home/brentp/src/wfa2lib-rs|' crates/sv-caller/Cargo.toml
cargo test --release -p svx
cargo build --release -p svx
cp /tmp/graphstab-Cargo.toml crates/sv-caller/Cargo.toml
cp /tmp/graphstab-Cargo.lock Cargo.lock
bash docs/experiment-graphstab/synthetic-parity.sh
P=/home/brentp/src/sv-caller
B="$CARGO_TARGET_DIR/release/svx"
uv run --no-project "$P/scripts/real-panel.py" call graphstab-stable-v2 "$B" --sets 4 --workers 2
uv run --no-project "$P/scripts/real-panel.py" call graphstab-pool-v2 "$B" --sets 4 --workers 2 -- --graphstab-pool-only
uv run --no-project "$P/scripts/real-panel.py" call graphstab-off-v2 "$B" --sets 4 --workers 2 -- --no-graphstab
for label in thread-v1 manta graphstab-stable-v2 graphstab-pool-v2 graphstab-off-v2; do
  uv run --no-project "$P/scripts/real-panel.py" score "$label" --sets 4
  uv run --no-project "$P/scripts/real-panel.py" funnel "$label" --sets 4
done
# Freeze decision here, then repeat calls, score and funnel with --contigs chr20 --wide.
```

Build binary SHA256 `3436b5e2948f4c4143f48678889052b18b81109bad28b4b44d13fc21d86ae66a`; thread-v1 `002663a58fc9184943d770332b3c433f838e5e98f48e9e9c2a1f41b7cf6b82cf`. Source includes only later additions to test code, which do not affect the release binary. Restore the original manifest and lockfile after build, including on failure. The attempted run failed in 4.4 s; no long harness run was started.
