# copybridge: two-flank junction-linked copy markers (rejected: no effect)

Base `6d08cc8`, v37 (`thread-v1`). Research prototype; **do not adopt**. There is no real-panel result: the reference drive is absent. The implementation also does not yet provide a calibrated best-competing-path likelihood, and the artificial chimera test does not establish performance on genuine repeat copies. This is an incomplete evaluation, not a negative panel score.

## Hypothesis and frozen rule

A repeat graph can join flanks from incompatible copies. A fragment carrying the actual chosen deletion junction and a copy-specific marker can link a junction to a copy state. Compare this linkage on both flanks with competing locally assembled paths, requiring identifiable markers and independent fragments. This differs from v37's ordered single-read graph pruning, generic heterozygous SNP phasing, repeat-signature dosage alone, and repeat-unit size-neighbor tests. It can join the two ends of one sequenced fragment; it does **not** yet combine multiple fragments via transitive overlap.

The prototype evaluates selected assembled pure deletions. It searches for exact 17-mers uniquely located in one locally padded path and absent from the other, including a junction-crossing word. Each side needs marker words specific to each path within 150 bases of its junction. Words must have base qualities at least 20. Read ends are unioned only by fragment ID, and fragments with both marker states for a side do not vote for either. Two or more junction-linked fragments on **each** side must favor the competing markers over focal markers for a `CopyBridge` filter. Among identifiable comparisons all must indicate conflict; same-reference-edited deletion representations are excluded from competitors, even if shifted by more than v37's carrier radius. All lack of marker or linked-fragment evidence abstains. Direct calls can still rescue a filtered assembled call through the unchanged merge. `--no-copybridge` bypasses the computation and header addition.

This is a conservative proof of concept, not the requested full best-path model: it does not weight competitors by their fragment likelihood, skip-free reference paths have no distinctive flanking marker when the reference matches the chosen allele's flanks, and unidentified competing paths are ignored. Local uniqueness does not establish genome-wide uniqueness, read trimming removes some useful mates, sequence errors, small variants and paralogs can invalidate exact markers, and a shared read name is not proof of a correctly paired molecule. A single exact junction word is not necessarily unique across the genome. These are reasons not to adopt. Synthetic tests use artificially distinct flank sequences; the alleged copy-state conflict is a controlled constructed observation, not proof that such evidence occurs in the real panels.

## Results, checks, and class diagnosis

`cargo test --release -p svx` passed all 17 tests. A synthetic fragment-linkage unit test checks compatible and incompatible two-flank markers, no linkage, and no identifiable markers. Another checks abstention on identical repeat-shifted alternate sequences in both mixed and alternate-only read sets; it does not verify a full synthetic heterozygous or homozygous caller result. Existing tests cover assembled heterozygous nonrepeat deletion and the v37 repeat graph guard. Thus the requested full end-to-end repeat-shift tests and realistic copy-specific chimera simulation remain incomplete.

A generated 10 kb random-reference BAM with 40 reads, including 14 gapped reads, produced one PASS event in both builds. `--no-copybridge` reproduced the comparator's entire VCF byte-for-byte (SHA256 `267f56008c58d125bdeab2c063a847b53efcab59883c44a16ba1dc216c651551`). This is one synthetic fixture, not panel-wide parity. Enabled: one deletion checked, zero identifiable, zero conflicts; record bodies identical. `/usr/bin/time -v`: enabled <0.01 s, 5,980 KiB RSS; disabled <0.01 s, 6,112 KiB. These tiny-fixture measurements cannot predict panel runtime or memory. Binary SHA256 `59aa87a15074f9b2e762aeac76fd565e21a258297eda12035a9225e5b7dfeab8`.

The class-level limitation is structural: exact flank words of a pure deletion are also present in its ordinary reference background. A reference comparison therefore often has no exclusive markers to rank. Competing assembled deletion paths may differ in retained markers, but no evidence of adequate real marker coverage was obtained. This experiment cannot claim to address 50–99 or 300–999 bp false deletions or long-repeat wrong-type misses. The existing dosage report similarly found copy-specific signatures rare; it did not test junction correlations.

## Real panel: blocked, no scores

Requested chr19 sets 4 call was attempted using `copybridge-v1`, workers 2. All jobs immediately failed because `/media/brentp/transcend/workspace/hg002-30x/hs38DH.fa` is missing; the directory `/media/brentp` contains no mounted drive. Cached BAM slices exist, but no equivalent FASTA was found under `/home/brentp` or `/tmp`. The parent script hardcodes that reference. See [failure log](experiment-copybridge/panel-failure.log); the failed unique-label output is in the parent cache. No completed calls exist. Chr20 was not attempted against the same missing input; no chr20 cases were inspected or used to tune the frozen rule. Call/score/funnel, changed calls, Manta-found misses and real runtime/RSS are **not measured**. Whole chromosomes were not run. Do not infer parity or unchanged scores from the synthetic result.

For context only, previously measured baseline values from [thread report](experiment-thread.md) are: chr19 v37 strict TP-base 117/566, TP-comp 105, FP 7 (recall 20.67%, precision 93.75%); location 125/570, TP-comp 106, FP 6 (21.93%, 94.64%). Manta strict 77/566, TP-comp 72, FP 8 (13.60%, 90.00%); location 104/570, TP-comp 90, FP 3 (18.25%, 96.77%). Chr20 v37 strict 40/160, TP-comp 38, FP 2 (25.00%, 95.00%); location 42/161, TP-comp 39, FP 1 (26.09%, 97.50%). Manta strict 35/160, TP-comp 30, FP 1 (21.88%, 96.77%); location 43/161, TP-comp 37, FP 0 (26.71%, 100%). Manta-found/v37-missed strict/location counts are 13/33 and 13/21, respectively. These are historical comparator numbers, not copybridge measurements. The thread report contains its baseline filters, OneEnd, NoAllele, wrong-length/type and none funnel counts.

## Reproduction once reference is restored

Source inputs: parent cached `.sv-harness/realpanel/slices/` recovered-MQ HG002 BAMs, GIAB `data/giab/HG002_GRCh38_v5.0q_stvar.vcf.gz` and benchmark BED, parent script, local `hs38DH.fa` and FAI at its hardcoded absolute location. Comparator `bin/thread-v1`, Manta label `manta`. Strict raw GIAB Truvari and location funnel remain unmodified. Avoid reusing the failed label; use a new unique label after confirming the reference identity. Build with private `CARGO_TARGET_DIR`, `CXX=clang++-18 CC=clang-18`; temporarily replace the missing `../../../wfa2lib-rs` workspace dependency with `/home/brentp/src/wfa2lib-rs`, then restore Cargo.toml and Cargo.lock. Commands:

```bash
export CARGO_TARGET_DIR="$PWD/.copybridge/target" CXX=clang++-18 CC=clang-18 UV_CACHE_DIR=/tmp/copybridge-uv
cargo test --release -p svx
cargo build --release -p svx
P=/home/brentp/src/sv-caller
B="$CARGO_TARGET_DIR/release/svx"
uv run --no-project "$P/scripts/real-panel.py" call copybridge-v2 "$B" --sets 4 --workers 2
uv run --no-project "$P/scripts/real-panel.py" score copybridge-v2 --sets 4
uv run --no-project "$P/scripts/real-panel.py" funnel copybridge-v2 --sets 4
uv run --no-project "$P/scripts/real-panel.py" call copybridge-v2 "$B" --contigs chr20 --wide --workers 2
uv run --no-project "$P/scripts/real-panel.py" score copybridge-v2 --contigs chr20 --wide
uv run --no-project "$P/scripts/real-panel.py" funnel copybridge-v2 --contigs chr20 --wide
# Repeat calls using unique copybridge-off label and -- --no-copybridge; compare complete VCF bytes to thread-v1.
# Score/funnel thread-v1 and manta on the same scopes, and mechanically report
# Manta-only truth IDs, class deltas and changed records using the thread report machinery.
```

Run whole chromosomes only if both panels support the frozen filter. No panel-driven threshold adjustment was attempted. The previous branch reports were reviewed, including ablate, dosage, posterior, cycle, slippage, tri, erasure and influence; reports absent in the parent tree were read from their isolated checkouts.

## Panel evaluation (added after the reference was restored)

The parent evaluation used the verified cached chr19/chr20 reference
(`SVX_PANEL_REFERENCE=.sv-harness/realpanel/chr19-chr20-reference.fa`, SHA256
`1e3093b6…`; v37 reproduces all 51 cached slice VCFs with it, see
`docs/experiment-graphstab.md`), the same NovaSeq slices, strict raw GIAB
Truvari and the location-aware funnel, `--workers 1`.

| Scope / caller | Strict found / TP-comp / FP / precision | Location found / FP / precision |
|---|---|---|
| chr19 sets 4, v37 and this build | 117/566 / 105 / 7 / 93.75% | 125/570 / 6 / 94.64% |
| chr19 sets 4, Manta | 77/566 / 72 / 8 / 90.00% | 104/570 / 3 / 96.77% |
| chr20 wide, v37 and this build | 40/160 / 38 / 2 / 95.00% | 42/161 / 1 / 97.50% |
| chr20 wide, Manta | 35/160 / 30 / 1 / 96.77% | 43/161 / 0 / 100.00% |

Enabled and disabled builds both produced record bodies identical to v37 on all
51 slices (33 chr19, 18 chr20), so the funnel and the Manta-found misses (13
strict / 33 location on chr19, 13 / 21 on chr20) are v37's. Whole chromosomes
were not run.

Rule activity, summed over slice logs: chr19 408 deletions checked, 34 with identifiable markers, 0 conflicts; chr20 148 checked, 7 identifiable, 0 conflicts. The two-flank conflict rule never fired: identifiable copy markers are rare (8% and 5% of checked deletions), and where present they never favored a competing path on both sides. **Rejected: no effect on real data.**
