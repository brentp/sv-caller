# Local breakpoint-noise control (localnull; rejected: no effect)

Base v37 `6d08cc82c0cfea76d29f08d56796a269ee3d4600`. This is an experimental precision veto, **not recommended for adoption without the missing evaluations**. No chr20 observations were used for tuning. This checkout does not contain the machine's reference at `/media/brentp/transcend/workspace/hg002-30x/hs38DH.fa`; four enabled/disabled panel calls failed at startup with `Os { code: 2, kind: NotFound }`. The slice BAM and BAI exist, and the same error occurred outside the sandbox. A search under `/home/brentp`, `/mnt`, `/data`, and `/tmp` found no matching reference. No production reference substitution or benchmark modification was made.

## Fixed hypothesis and implementation

An assembled allele supported by few fragments may be indistinguishable from a local alignment artifact if other nearby reference positions show comparable breakpoint-signal piles. Test existing assembled PASS calls only, before the existing direct-call fallback. Within 5 kb at a fixed 200 bp grid, exclude the event and 500 bp around it. Retain positions with a valid 200 bp sequence, the same coarse repeat-extent class (0–20, 21–100, 101–300, >300 bp), and MAPQ>=20 local depth between half and twice the event's. Count distinct fragment names with a gap or qualified clip within 20 bp at each control. At least ten controls are required. Veto as `LocalNull` if the add-one upper-tail rank of the event's assembly-specific fragment support against those counts is greater than 0.2. Ties count against the event. All other filters remain; a passing direct call may replace the vetoed assembly call. `--no-localnull` bypasses the entire control and its header.

This is a **heuristic**, not a valid permutation p-value or calibrated false discovery rate. The event statistic counts sequence-discriminating allele fragments, while controls count any breakpoint signals; the statistics do not have the same distribution. The matching uses depth as a crude mappability proxy and fixed positional windows as a geometry proxy, not actual read-length or orientation matching. Repeat classes are coarse, adjacent controls can be correlated, and a real neighboring SV can contaminate the null. Multiple tests, data-dependent candidate discovery, and shared mapping artifacts further prevent a significance interpretation. Strong depth variation and a contig edge can leave fewer than ten controls; the control then abstains. Conversely a repeat pileup could veto a real sparse allele. No LowSupport rescue is attempted; this idea cannot address the large `none` class or recover filtered calls. It differs from prior matched-background haplotype competition, posterior support and split-half assembly, but it has not established independent information beyond existing filters.

## Available baseline results (not new measurements)

The supplied v37/Manta panel baselines, previously measured on the same slices, are below. Strict is GIAB Truvari TP-base / truth and TP-comp/(TP-comp+FP); location uses the unchanged insertion-aware funnel and strict deletion matching. The implementation's values, matched-null availability, changed calls, independent information, Manta-only misses, full funnel and runtime/RSS are **unknown**. There is no evidence of improvement or failure on the panels, and no whole-chromosome run was justified.

| Scope | Caller | Strict TP-base/truth | TP-comp / FP | Precision | Location found/truth | TP-comp / FP | Precision | Manta-found missed strict / location |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| chr19 sets 4 | v37 | 117/566 | 105/7 | 93.75% | 125/570 | 106/6 | 94.64% | 13 / 33 |
| chr19 sets 4 | Manta | 77/566 | 72/8 | 90.00% | 104/570 | 90/3 | 96.77% | — |
| chr20 wide | v37 | 40/160 | 38/2 | 95.00% | 42/161 | 39/1 | 97.50% | 13 / 21 |
| chr20 wide | Manta | 35/160 | 30/1 | 96.77% | 43/161 | 37/0 | 100.00% | — |

Baseline location funnel, from the v37 branch report, for class diagnosis (strict / insertion location / filtered LowSupport, Small, Unbridged, LowAlleleFraction / OneEnd / NoAllele / wrong length / wrong type / none): chr19 **117 / 8 / 160, 5, 10, 1 / 48 / 26 / 4 / 7 / 184**; chr20 **40 / 2 / 31, 3, 10, 0 / 18 / 17 / 2 / 8 / 30**. Previously measured Manta funnel: chr19 strict 77, location 27, filtered SampleFT 14, MaxMQ0Frac 1, MaxDepth 3, OneEnd 0, NoAllele 0, wrong length 2, wrong type 4, none 442; chr20 strict 35, location 8, filtered SampleFT 6, MaxDepth 1, MinQUAL 1, OneEnd 0, NoAllele 0, wrong length 0, wrong type 3, none 107. These are historical, not an evaluation of this branch.

## Tests and audit

`cargo test --release -p svx`: 18 passed. New unit checks exercise duplicate read observations from one fragment, a repeat-like pileup, sparse support beating quiet controls, depth-biased control exclusion, inadequate control count, ambiguous sequence and edge windows. They test the isolated statistic and matching rules, not a complete synthetic assembly with a genuine sparse SV. A deterministic 80-read reference-only fixture generated by [synthetic.py](experiment-localnull/synthetic.py) produced byte-identical enabled-disabled comparator VCFs for `thread-v1` versus `--no-localnull` (SHA256 `626f699d3bffe9da1578ca734b56782eddf57d0747c3ea483d7a8da3d5a46b1b`). This fixture generated **zero calls**, so parity on real calls, filters, and breakends remains unverified. Enabled run: zero eligible events. The final binary SHA256 is `d89d86675e2c646f1691b171fea7b223f126ae233ac6ba8b820201d29c50be03`; comparator `thread-v1` is `002663a58fc9184943d770332b3c433f838e5e98f48e9e9c2a1f41b7cf6b82cf`. Failed startup logged 0.00 seconds and 3456 KiB on the first chr19 enabled slice; this is not a performance measurement. No sv-harness evaluation ran.

Audit artifacts remain in this checkout's `.localnull/`: final build/test logs, deterministic synthetic inputs and VCFs, panel-driver failure logs and private target. Parent cache contains only new `calls/localnull-v1` and `calls/localnull-off-v1` failed run artifacts with command manifests and per-slice logs; no score results were generated. The first attempted chr19 run used an earlier binary before an equivalent coverage-helper refactor; all calls failed before reading reference, and the final binary must use a fresh label.

## Reproduction once reference is restored

Reference: hs38DH FASTA and `.fai` at the path above; sample HG002 NovaSeq recovered-MQ cached slices under parent `.sv-harness/realpanel/slices`; truth `data/giab/HG002_GRCh38_v5.0q_stvar.vcf.gz`, benchmark BED `data/giab/HG002_GRCh38_v5.0q_stvar.benchmark.bed`, all in `/home/brentp/src/sv-caller`. Baseline is parent cache `thread-v1`, Manta is `manta`. The parent `scripts/real-panel.py` invokes its unchanged GIAB Truvari and location-aware funnel. No truth enters caller logic.

```bash
export CARGO_TARGET_DIR="$PWD/.localnull/target" CXX=clang++-18 CC=clang-18 UV_CACHE_DIR=/tmp/localnull-uv
cp crates/sv-caller/Cargo.toml /tmp/localnull-Cargo.toml
cp Cargo.lock /tmp/localnull-Cargo.lock
sed -i 's|../../../wfa2lib-rs|/home/brentp/src/wfa2lib-rs|' crates/sv-caller/Cargo.toml
cargo test --release -p svx
cargo build --release -p svx
cp /tmp/localnull-Cargo.toml crates/sv-caller/Cargo.toml
cp /tmp/localnull-Cargo.lock Cargo.lock
uv run --no-project docs/experiment-localnull/synthetic.py .localnull/fixture
samtools faidx .localnull/fixture/synthetic.fa
samtools view -b -o .localnull/fixture/synthetic.bam .localnull/fixture/synthetic.sam
samtools index .localnull/fixture/synthetic.bam
P=/home/brentp/src/sv-caller
B="$CARGO_TARGET_DIR/release/svx"
for mode in baseline off; do
  if [ "$mode" = baseline ]; then exe="$P/.sv-harness/realpanel/bin/thread-v1"; flag=; else exe="$B"; flag=--no-localnull; fi
  "$exe" call --bam .localnull/fixture/synthetic.bam --reference .localnull/fixture/synthetic.fa --out ".localnull/fixture/$mode.vcf" --insert-median 380 --insert-sigma 164.5686 --read-length 151 $flag
done
cmp .localnull/fixture/baseline.vcf .localnull/fixture/off.vcf
uv run --no-project "$P/scripts/real-panel.py" call localnull-v2 "$B" --contigs chr19 --sets 4 --workers 2
uv run --no-project "$P/scripts/real-panel.py" score localnull-v2 --contigs chr19 --sets 4
uv run --no-project "$P/scripts/real-panel.py" funnel localnull-v2 --contigs chr19 --sets 4
uv run --no-project "$P/scripts/real-panel.py" call localnull-v2 "$B" --contigs chr20 --wide --workers 2
uv run --no-project "$P/scripts/real-panel.py" score localnull-v2 --contigs chr20 --wide
uv run --no-project "$P/scripts/real-panel.py" funnel localnull-v2 --contigs chr20 --wide
# Repeat calls with fresh label localnull-off-v2 and -- --no-localnull;
# compare every slice VCF byte for byte with calls/thread-v1.
```

Use the existing thread audit machinery to calculate changed-call, truth-class and Manta-only comparisons and sum `localnull: eligible, available, vetoed` from slice logs. Evaluate chr19 before held-out chr20; do not use held-out individual events for tuning. If the fixed idea is promising, run whole chr19/chr20 against both comparators. Keep any sv-harness evaluation below ten minutes, reducing future scope rather than killing a longer run.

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

Rule activity, summed over slice logs: chr19 107 eligible assembled PASS calls, 37 with at least ten matched controls, 0 vetoed; chr20 44 eligible, 14 available, 0 vetoed. When enough matched controls exist, the event's allele-specific support always ranks above the local breakpoint-noise piles, so the veto never fires. **Rejected: no effect on real data.**
