# holdout: independent-fragment replication of assembled alleles

Base: v36, commit `9b82975`. This is one structural experiment, with a frozen rule
specified before running either panel. Rejected code remains on this branch.

Archived implementation and audit script: branch `t3/holdout-fragment-validation`,
commit `f4d78e18cb1a6fa2c2bc7ad9105408918c1d711b`. This report is copied into the
parent branch for the research record; its rejected caller changes are not merged.

## Hypothesis and frozen design

Assembly and allele selection use the same reads as the current likelihood. Repeat
or error paths may therefore validate their own construction. Keep full-data v36
calls as a screening stage, then reassemble only windows with baseline-eligible
assembled calls, twice: training fold 0 tested on fold 1, and the reverse. Hash the
fragment ID with a fixed SplitMix64 finalizer; mates share BAM QNAME and fold.
Never split by read, position, mate flags, sequence, or truth. Graph and clip-join
construction, backgrounds, candidate ranking, and the chosen pair see training
reads only. The existing assembly parameters and priors remain unchanged; no
half-depth copy of the baseline PASS support/bridge thresholds is imposed.

The training-selected event must spell exactly the full-data event's sequence when
applied alone to the reference window (repeat shifts are equivalent). A nearby or
length-similar allele is insufficient. Test that training haplotype against itself
with this event removed and the reference interval restored, retaining its other
background variants. On excluded junction-crossing reads use the existing
quality/MAPQ placement likelihood, sum read log likelihoods per fragment before
mixing haplotypes, and compute `ln[L(AF=0.5)/L(AF=0)]`. The AF is fixed without
looking at validation reads. Count alternate/reference supporting fragments when
their unmixed log likelihood difference exceeds one nat. The frozen rule is at
least **two excluded alternate fragments and log likelihood ratio >= ln(200)** in
at least one direction. The 200:1 cutoff is a 100:1 evidence target with a factor of
two for the two opportunities; it is **not a calibrated significance guarantee**.
This is a new sequence test, not feature calibration or SNP phasing.

`HOLDDISC`, `HOLDLL`, `HOLDAS`, `HOLDRS`, `HOLDN` contain the two training-fold
results; absent discovery gives missing LL. `HOLDREP` counts passing directions.
An eligible assembled allele failing both directions receives `Unreplicated` before
the existing direct/assembled merge, so a baseline passing direct call may replace
it. Baseline-ineligible assembled and direct/MEI calls are not tested. The command
flag `--no-holdout` bypasses all replication and additional VCF headers, restoring
v36 output; this includes calls, IDs, annotations, filtering, and ordering.

## Independence and limitations

Excluded fragment sequences never construct their training split's candidate,
background, or counterfactual and never select its pair or genotype. However,
full-data signal windows, eligibility, and final output allele identity use both
folds. Reciprocal directions also reuse each other's training data. This is an
independent sequence replication diagnostic conditional on a leaked screen, **not**
a statistically independent confirmatory discovery experiment or an FDR procedure.
The mapper/reference and sequencing artifacts are shared. No rule here removes
systematic errors that reproduce across independent fragments. Exact sequence
replication may penalize true alleles whose spelling depends on depth; half-depth
graph disconnection and small-variant backgrounds are expected failure modes.

## Literature and what is proposed here

[Wasserman and Roeder, *High-dimensional variable selection*, 2009](https://arxiv.org/abs/0704.1139)
separate screening and cleaning with sample splitting.
[Meinshausen, Meier and Bühlmann, *P-values for high-dimensional regression*, 2009](https://arxiv.org/abs/0811.2177)
explain single-split instability and aggregation across splits. Their regression
error-control results do not apply to this caller. Fragment-level reciprocal
assembly, exact event replication, and the fixed counterfactual likelihood rule
are **our proposed extension**; these references do not implement an SV caller or
establish that this test will improve one.

## Validation and results

**Reject for adoption.** Frozen holdout-r1 improves development precision at a
substantial recall cost and loses recall without any FP benefit on the held-out
panel. No baseline parameters, existing filters, truth scope, or benchmark match
rules were changed.
Both panels suffice under the requested negative-panel stopping rule; whole chr19
and chr20 were not run. No simulation or sv-harness run was used.

All 18 `cargo test -p svx` tests passed. New tests cover deterministic balanced
fragment partitioning, unchanged training candidates under different excluded
sequences, independent sequence support versus contradiction, counting many reads
of one fragment once, exact repeat-shift equivalence, and both evidence requirements.
The disabled binary is byte-identical to v36 on **33/33 chr19 and 18/18 chr20 slice
VCFs**, including headers, filtered calls, IDs and annotations. A repeated enabled
run on the first chr19 slice is also byte-identical. No further agents were used.

### Strict raw Truvari lane

Precision below uses **TP-comp / (TP-comp + FP)**; TP-base is truth recall and can
exceed TP-comp when one call matches several truth records.

| Slice | Caller | TP-base / truth | Recall | TP-comp | FP | Precision |
|---|---|---:|---:|---:|---:|---:|
| chr19.sets4 | svx-v36 | 106 / 566 | 18.73% | 93 | 10 | 90.29% |
| chr19.sets4 | holdout-r1 | 96 / 566 | 16.96% | 86 | 5 | 94.51% |
| chr19.sets4 | manta | 77 / 566 | 13.60% | 72 | 8 | 90.00% |
| chr20.wide | svx-v36 | 33 / 160 | 20.62% | 31 | 3 | 91.18% |
| chr20.wide | holdout-r1 | 29 / 160 | 18.12% | 28 | 3 | 90.32% |
| chr20.wide | manta | 35 / 160 | 21.88% | 30 | 1 | 96.77% |

### Location lane (unchanged scripts/sv-funnel.py)

The funnel counts 570 chr19 and 161 chr20 truth records, whereas the raw Truvari
lane has 566 and 160: the funnel retains four chr19 events over the raw 50 kb
maximum and an additional chr20 event spanning a BED gap. Both denominators are
reported as produced by the existing tools. Location TP-comp adds rescued INS FP
and unknown-length INS support to strict TP-comp, exactly as the funnel does.
Manta has 13/6 unknown-length true insertion calls on chr19/chr20 in this lane.

| Slice | Caller | Found / truth | Recall | Location TP-comp | FP | Precision |
|---|---|---:|---:|---:|---:|---:|
| chr19.sets4 | svx-v36 | 117 / 570 | 20.53% | 96 | 7 | 93.20% |
| chr19.sets4 | holdout-r1 | 105 / 570 | 18.42% | 89 | 2 | 97.80% |
| chr19.sets4 | manta | 104 / 570 | 18.25% | 90 | 3 | 96.77% |
| chr20.wide | svx-v36 | 34 / 161 | 21.12% | 31 | 3 | 91.18% |
| chr20.wide | holdout-r1 | 30 / 161 | 18.63% | 28 | 3 | 90.32% |
| chr20.wide | manta | 43 / 161 | 26.71% | 37 | 0 | 100.00% |

Comparator caches are `svx-v36` and **`manta`**, using the identical panel cores and
BEDs. Names `manta-v36a`/`manta-v36b` in this parent cache are older svx experiment
labels, not the Manta slice comparator; using them would give the wrong comparison.

### Funnel and changed-call diagnostics

Counts are mutually exclusive first applicable categories from the existing funnel;
`filters` sums all `filtered:*` categories. INS at location is separated from strict
matches. A nearby earlier filtered record can mask `Unreplicated` as the funnel's
first category, so use the changed-call TSV for the actual removed call's reason.

| Slice / caller | strict | INS location | filters | OneEnd | NoAllele | wrong length | wrong type | none |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chr19.sets4 / svx-v36 | 106 | 11 | 192 | 44 | 25 | 5 | 8 | 179 |
| chr19.sets4 / holdout-r1 | 96 | 9 | 207 | 44 | 25 | 2 | 2 | 185 |
| chr19.sets4 / manta | 77 | 27 | 18 | 0 | 0 | 2 | 4 | 442 |
| chr20.wide / svx-v36 | 33 | 1 | 55 | 10 | 9 | 0 | 6 | 47 |
| chr20.wide / holdout-r1 | 29 | 1 | 60 | 10 | 9 | 0 | 5 | 47 |
| chr20.wide / manta | 35 | 8 | 8 | 0 | 0 | 0 | 3 | 107 |

On chr19, 14 core PASS alleles are filtered, with none added: 7 strict TP-comp,
5 strict FP and 2 outside the strict benchmark. The 7 removed comparison TPs
account for 10 strict truth losses. Six TP-comp and three FP fail exact split
selection; one TP-comp and two FP have a split-selected allele but fail the
excluded-fragment criterion. The remaining two filtered calls were outside the
strict benchmark and lack exact split selection.

Of 89 final core alleles with metrics, 61 pass both directions, 14 pass one, and
14 pass neither. Eleven have no exact training-selected allele in either fold.
The sole removed chr19 TP with exact split discovery has one excluded supporting
fragment and LL 13.122: the likelihood is positive but evidence comes from only
one fragment, so it fails the predeclared minimum. Two removed FPs with split
discovery have LL (-4.533, -4.844), support (0,0), and LL (missing, 0.993), support
(0,1). These are a useful independent-evidence signal, but most losses result
from unstable half-depth selection rather than an excluded-sequence contradiction.
We did not loosen exact identity or the two-fragment rule after seeing this.

On held-out chr20, aggregate only: core PASS changes are five removed and one
added by the existing direct-call fallback. Three removed strict TP-comp all lack
exact split selection; they account for four truth losses. No strict FP is
removed. Final core metrics cover 31 alleles: 19 replicate in both directions,
8 in one, 4 in neither; three lack exact split discovery in both directions.
The direct fallback introduces no new matched truth event. Per-call exports are
provided for the requested audit; they were not used to adjust the frozen rule.

### Class-specific gains and losses

All gains are zero. Only classes with a change are shown; TSV/JSON exports contain
all classes, including unchanged ones. Class denominators use the funnel truth
universe. Held-out rows are aggregate counts.

| Slice | Lane | Class | Truth n | v36 found | holdout found | Gained | Lost |
|---|---|---|---:|---:|---:|---:|---:|
| chr19.sets4 | strict | INS 50-99 TR | 69 | 5 | 4 | 0 | 1 |
| chr19.sets4 | strict | DEL 50-99 TR | 77 | 27 | 18 | 0 | 9 |
| chr19.sets4 | location | INS 300-999 TR | 61 | 5 | 3 | 0 | 2 |
| chr19.sets4 | location | INS 50-99 TR | 69 | 6 | 5 | 0 | 1 |
| chr19.sets4 | location | DEL 50-99 TR | 77 | 27 | 18 | 0 | 9 |
| chr20.wide | strict | INS 50-99 TR | 25 | 4 | 3 | 0 | 1 |
| chr20.wide | strict | INS 100-299 nonTR | 7 | 4 | 2 | 0 | 2 |
| chr20.wide | strict | INS 50-99 nonTR | 4 | 2 | 1 | 0 | 1 |
| chr20.wide | location | INS 50-99 TR | 25 | 4 | 3 | 0 | 1 |
| chr20.wide | location | INS 100-299 nonTR | 7 | 4 | 2 | 0 | 2 |
| chr20.wide | location | INS 50-99 nonTR | 4 | 2 | 1 | 0 | 1 |

### Manta-found truth identifiers still missed

The supplied GIAB records have VCF ID `.`. To give unambiguous reproducible truth
identifiers, the audit uses `CHROM:POS:TYPE:SIZE:HASH12`, with HASH12 the first 12
hex characters of SHA256 of the literal `CHROM:POS:REF:ALT`. No such identifiers,
coordinates or truth data enter production code. The TSVs include class, v36 and
holdout funnel categories, and whether this is a new loss versus v36. A trailing
`*` below marks a new Manta-found loss versus v36; all other misses were already
missed by v36 in that same lane.

| Slice | Lane | Missed by v36 | Missed by holdout | Change |
|---|---|---:|---:|---:|
| chr19.sets4 | strict | 16 | 18 | +2 |
| chr19.sets4 | location | 35 | 37 | +2 |
| chr20.wide | strict | 15 | 17 | +2 |
| chr20.wide | location | 23 | 25 | +2 |

**chr19.sets4, strict**

`chr19:1612551:DEL:356:da6aa32f4678`, `chr19:3444079:DEL:142:4781103784a0`, `chr19:4672105:DEL:52:3e4c6ea22d87`*, `chr19:6987452:DEL:329:9f36585f04fa`, `chr19:6991970:INS:96:49831355cd2a`, `chr19:22895243:DEL:51:ae93d9e0898e`, `chr19:32596479:INS:485:e9f342ea23e8`, `chr19:37789442:INS:1092:3b02c649e992`, `chr19:39898333:DEL:544:1bca3ce1c61a`, `chr19:43679333:INS:601:db898f48e755`, `chr19:43798137:INS:100:ef989f4f5e3f`, `chr19:43798184:INS:75:a695c4af2ef7`, `chr19:48334432:DEL:52:8bcda3dcff63`*, `chr19:48342289:DEL:53:4b537c299f52`, `chr19:50184647:INS:74:3983d28300c2`, `chr19:52732364:DEL:208:7bea6c4fbc50`, `chr19:55998708:INS:76:1f3d7ab3d6e9`, `chr19:56098636:DEL:77:b43ad9c9e6d7`.

**chr19.sets4, location**

`chr19:1612551:DEL:356:da6aa32f4678`, `chr19:3444079:DEL:142:4781103784a0`, `chr19:4511479:INS:99:d6bfbb1bd6f6`, `chr19:4511725:INS:198:15e034dcdb4d`, `chr19:4672105:DEL:52:3e4c6ea22d87`*, `chr19:4965573:INS:166:bf8d11cf4c82`, `chr19:5131563:INS:328:90108b206111`, `chr19:5131575:INS:331:15b94aced5a5`, `chr19:6987452:DEL:329:9f36585f04fa`, `chr19:7061735:INS:187:9cb6dacf5ec6`, `chr19:7061804:INS:801:e4bae429b93a`, `chr19:7061870:INS:561:95d9cf1bd031`, `chr19:8621707:INS:7373:6d864172b1a6`, `chr19:8621707:INS:7373:29f055b67cc5`, `chr19:10715007:INS:136:339a5fbcf8f3`, `chr19:22895243:DEL:51:ae93d9e0898e`, `chr19:23753136:INS:464:adf71eea8c6a`, `chr19:23973284:INS:2061:cb652cb38e1f`, `chr19:23973284:INS:2058:3b6d887c22b2`, `chr19:32596479:INS:485:e9f342ea23e8`, `chr19:33458800:INS:939:66012de82e88`, `chr19:33458800:INS:941:4e2893fd2067`, `chr19:37789442:INS:1092:3b02c649e992`, `chr19:39898333:DEL:544:1bca3ce1c61a`, `chr19:41510088:INS:455:ab4fbe5d72d0`, `chr19:41803755:INS:165:90a523d619d6`, `chr19:43679333:INS:601:db898f48e755`, `chr19:43798137:INS:100:ef989f4f5e3f`, `chr19:43798184:INS:75:a695c4af2ef7`, `chr19:48334432:DEL:52:8bcda3dcff63`*, `chr19:48342289:DEL:53:4b537c299f52`, `chr19:48824223:INS:203:b3c0ee8158da`, `chr19:50184647:INS:74:3983d28300c2`, `chr19:52732364:DEL:208:7bea6c4fbc50`, `chr19:55931716:INS:135:ea48a8eefee2`, `chr19:55998708:INS:76:1f3d7ab3d6e9`, `chr19:56098636:DEL:77:b43ad9c9e6d7`.

**chr20.wide, strict**

`chr20:4811224:INS:62:d66284eacf3c`, `chr20:18675822:INS:370:c28bafc8f9bc`, `chr20:18675842:INS:330:3144e24a9285`, `chr20:19154873:DEL:53:2001c264739d`, `chr20:32739555:DEL:672:e01cabfe00b8`, `chr20:43696486:INS:505:b44662f6768b`, `chr20:50666190:INS:78:7156800ff3a2`*, `chr20:50666190:INS:103:7bb0dac12fcb`*, `chr20:53913277:INS:72:e3d083aaaadc`, `chr20:57190356:DEL:72:7d67b79a4e40`, `chr20:57781073:INS:60:01c7e51b1d45`, `chr20:57886254:INS:73:e5fb4b0a5ac8`, `chr20:60764341:INS:184:5af2aecdd069`, `chr20:60764341:INS:180:a21230097b19`, `chr20:61337298:INS:298:41ceb86c7ea7`, `chr20:61337300:INS:313:afbee00e3309`, `chr20:61383629:INS:304:760f7aadd0d6`.

**chr20.wide, location**

`chr20:4811224:INS:62:d66284eacf3c`, `chr20:18675822:INS:370:c28bafc8f9bc`, `chr20:18675842:INS:330:3144e24a9285`, `chr20:18695427:INS:199:52a9bc3daea6`, `chr20:19154873:DEL:53:2001c264739d`, `chr20:22882762:INS:163:e97ace9f2f74`, `chr20:22882762:INS:167:455f81e283a2`, `chr20:25601603:INS:876:41a03275aa78`, `chr20:32739555:DEL:672:e01cabfe00b8`, `chr20:43696486:INS:505:b44662f6768b`, `chr20:50258483:INS:204:276624b5c029`, `chr20:50258483:INS:188:5ca7a24ce424`, `chr20:50666190:INS:78:7156800ff3a2`*, `chr20:50666190:INS:103:7bb0dac12fcb`*, `chr20:53913277:INS:72:e3d083aaaadc`, `chr20:57190356:DEL:72:7d67b79a4e40`, `chr20:57781073:INS:60:01c7e51b1d45`, `chr20:57886254:INS:73:e5fb4b0a5ac8`, `chr20:57974891:INS:1150:71c0593bcced`, `chr20:57974891:INS:1135:3bd2e92743f3`, `chr20:60764341:INS:184:5af2aecdd069`, `chr20:60764341:INS:180:a21230097b19`, `chr20:61337298:INS:298:41ceb86c7ea7`, `chr20:61337300:INS:313:afbee00e3309`, `chr20:61383629:INS:304:760f7aadd0d6`.

### Runtime, memory, binaries and artifacts

No call run approached the ten-minute limit. Two workers maximum, shared machine
with other experiments running. Caller wall seconds below sum per-slice `/usr/bin/time
-v` measurements; elapsed panel time is separate. Historical v36 timing is not
paired in time and cannot establish a speed difference. Enabled/off panel totals
also show contention (held-out enabled is faster), so do not interpret their ratio
as a speedup. The additional holdout stage itself is logged separately.

| Slice | Mode | Slices | Sum caller wall s | User CPU s | Peak per-process RSS KiB | Holdout stage s |
|---|---|---:|---:|---:|---:|---:|
| chr19.sets4 | svx-v36 | 33 | 70.89 | 69.16 | 75644 | 0.000 |
| chr19.sets4 | holdout-off-r1 | 33 | 99.79 | 97.28 | 75652 | 0.000 |
| chr19.sets4 | holdout-r1 | 33 | 107.91 | 104.20 | 75652 | 2.578 |
| chr20.wide | svx-v36 | 18 | 31.04 | 30.28 | 70584 | 0.000 |
| chr20.wide | holdout-off-r1 | 18 | 38.83 | 36.70 | 70440 | 0.000 |
| chr20.wide | holdout-r1 | 18 | 29.42 | 28.67 | 70408 | 0.297 |

Elapsed calling panels: enabled 54.1 s chr19 / 15.4 s chr20; disabled 50.1 s chr19
/ 19.7 s chr20. Additional fixed first-slice (`chr19_01M`) sequential timing:
v36 3.21 s / 25,744 KiB; disabled 2.71 s / 26,104 KiB; enabled 2.81 s /
26,264 KiB; enabled repeat 2.92 s / 26,072 KiB. Both enabled runs spend 0.028 s
in holdout (six eligible windows, five replicated alleles). The overhead is modest;
recall, not runtime, rejects this design.

Release SHA256 (`target/holdout/release/svx`):
`f56a92a0d46ca22e7ac6e07d8206cce7417bcc4178b78354207149a1ee2d1f88`.
Baseline SHA256 (`.sv-harness/realpanel/bin/svx-v36` in parent):
`08431acd16334fed06feee267156fc9e868c63dbf23289eb2c359ea0d34ac481`.

Checkout artifacts: `target/holdout-results/` contains `build.log`, `test.log`,
`binaries.sha256`, `run-panels.sh`, call/score/funnel console logs, `report.json`,
`*.manta-missed.tsv`, `*.truth-changes.tsv`, `*.changed-calls.tsv`, and first-slice
`timing-{baseline,off,on,repeat}.{vcf,log}`. Absolute checkout:
`/home/brentp/.t3/worktrees/sv-caller/t3-923556df`.
Parent caches: `/home/brentp/src/sv-caller/.sv-harness/realpanel/`,
`calls/holdout-{r1,off-r1}/`, `scores/holdout-{r1,off-r1}.{chr19.sets4,chr20.wide}/`
and corresponding dot-prefixed score input directories. Per-window logs retain
full commands, user/system/wall times and max RSS. No parent code or baseline
cache was edited.

### Reproduction

There was no AGENTS.md in the checkout or ancestors; read CLAUDE.md and the existing
experiment log. The checkout initially had no uncommitted edits. The workspace's
sibling wfa dependency was resolved with a temporary absolute manifest path, then
both the manifest and Cargo.lock restored before committing. No machine-specific
dependency change is included. Target is private to this checkout.

```bash
cd /home/brentp/.t3/worktrees/sv-caller/t3-923556df
export UV_CACHE_DIR=/tmp/holdout-uv-cache
export CARGO_TARGET_DIR="$PWD/target/holdout"
export CXX=clang++-18 CC=clang-18
# Only when ../../../wfa2lib-rs is absent from crates/sv-caller:
cp crates/sv-caller/Cargo.toml /tmp/holdout-Cargo.toml
cp Cargo.lock /tmp/holdout-Cargo.lock
sed -i 's|../../../wfa2lib-rs|/home/brentp/src/wfa2lib-rs|' crates/sv-caller/Cargo.toml
cargo test -p svx
cargo build --release -p svx
cp /tmp/holdout-Cargo.toml crates/sv-caller/Cargo.toml
cp /tmp/holdout-Cargo.lock Cargo.lock
sha256sum target/holdout/release/svx

ROOT=/home/brentp/src/sv-caller
BIN="$PWD/target/holdout/release/svx"
# Caller arguments from real-panel.py: insert-median 380, insert-sigma 164.5686,
# read-length 151, sample HG002; same reference and recovered-MQ BAM slices.
uv run --no-project "$ROOT/scripts/real-panel.py" call holdout-r1 "$BIN" --contigs chr19 --sets 4 --workers 2
uv run --no-project "$ROOT/scripts/real-panel.py" score holdout-r1 --contigs chr19 --sets 4
uv run --no-project "$ROOT/scripts/real-panel.py" funnel holdout-r1 --contigs chr19 --sets 4
uv run --no-project "$ROOT/scripts/real-panel.py" call holdout-r1 "$BIN" --contigs chr20 --wide --workers 2
uv run --no-project "$ROOT/scripts/real-panel.py" score holdout-r1 --contigs chr20 --wide
uv run --no-project "$ROOT/scripts/real-panel.py" funnel holdout-r1 --contigs chr20 --wide
# Repeat each panel under holdout-off-r1, adding -- --no-holdout to call only.
# Score/funnel caches use unchanged SKIP_REFINE=1 raw GIAB Truvari settings.
uv run --no-project scripts/holdout-report.py --root "$ROOT" --out target/holdout-results
```

A fresh run should use new unique `holdout-*` labels (and pass them to the audit
with `--label` and `--off-label`) because real-panel caches existing VCFs. The
checked-in read-only audit regenerates all comparison and miss-ID exports from
those caches.

### Adoption recommendation

Keep v36. Reciprocal sequence replication is feasible and cheap when constrained
to eligible assembled windows, and the metrics expose genuinely weak excluded
sequence in some false calls. In this version, however, the strongest effective
filter is half-depth assembly/selection instability, which also rejects true
small tandem-repeat events and loses held-out insertions. This experiment does
not establish that baseline self-support is the dominant error source. Retain
the implementation only on this experiment branch for review/cherry-pick; do not
adopt its default filter or infer calibrated confidence from HOLDLL.
