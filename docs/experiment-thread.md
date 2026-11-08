# thread: read-threaded repeat entry/exit traversal

Base: committed svx v36, `9b82975`. Isolated branch experiment; no shared log edits.

## Frozen design (before real-panel scores)

Sequence-only graph search can enter one copy of a repeat and exit another even
though no read makes that ordered transition. This experiment retains each read's
k-mer offsets. At a graph fork, it examines preceding repeat merges within one read
length of path history. A merge is a k-mer repeated in the reference window or
within an individual read, with more than one possible predecessor in the graph.
The tested context includes the base before that merge, every intervening base,
and the chosen fork extension. If any read contains that entire history and a
following base, only extensions observed after that history remain traversable.
If no read spans the context plus an extension, no constraint is imposed. Multiple
informative merge contexts must all permit the extension. There is no reference
coordinate-distance constraint and no maximum SV jump introduced by threading.

This is one structural rule, without threshold sweeps. It links repeat entrance
and exit over up to a read length, rather than independently counting junction
k-mers, SNP phasing, read pairs or minimum bridge coverage. The reference haplotype
is still offered explicitly. Clip joins, candidate/background combination,
genotyping, final filters and all benchmark rules remain unchanged. The existing
search expansion and per-k-mer visit budgets remain unchanged. `--no-read-threads`
bypasses index construction and all new traversal decisions, restoring v36.

Synthetic tests cover: reference-only reads whose sequence-only graph permits a
130 bp repeat-copy deletion (threading removes it); the same deletion carried by
spanning reads (retained); a spanning repeat insertion (retained); and a repeat
longer than a read (absence of linkage preserves ambiguity). The existing deletion,
insertion, SNP-background and clipped-half tests also pass.

## Literature and distinction

- Cameron et al. 2017, [GRIDSS](https://genome.cshlp.org/content/27/12/2050),
  doi:10.1101/gr.222109.117. Its positional graph represents k-mer sequence and
  expected genomic position/interval, constraining graph edges by position; its
  assembly also checks constituent-read k-mer chaining to prevent unsupported
  traversals. The paper identifies repeat-copy misassembly in windowed graphs.
- Wala et al. 2018, [SvABA](https://genome.cshlp.org/content/28/4/581),
  doi:10.1101/gr.221028.117. Its local assembly uses error-corrected reads and SGA
  string-graph assembly, retaining read overlap structure before contig alignment.

The extension here is a bounded merge-to-fork read-order guard inside svx's
existing best-first graph search. It is neither GRIDSS's positional DAG nor an SGA
replacement, and it does not implement either paper's full assembly algorithm.
Primary sources were browsed via publisher search results and PMC articles
PMC5741059/PMC5880247 (direct pages intermittently returned 403/captcha).

## Results and recommendation

**Recommend parent review/cherry-pick as a candidate v37**, with the runtime cost
and true-call losses below. This is a structural gain on all four frozen comparisons,
not a parameter adjustment. It does **not** achieve Manta's whole-chromosome precision.
Whole runs were triggered by the promising panels and used exactly the same frozen
binary/rule; no chr20 individual failure was used to change code or thresholds.

Strict is raw Truvari 5.5/GIAB (`SKIP_REFINE=1`), exactly as cached v36/Manta.
Location uses the unchanged `scripts/sv-funnel.py` function and truth windows.
**Denominators differ:** raw Truvari admits 566/160/982/802 truth events; the canonical
funnel enumerates 570/161/986/804 events of at least 50 bp from its input truth VCF.
The latter includes a few records excluded by Truvari's scope/size handling. We
report both actual denominators, without changing either rule. Precision always
uses comparison calls: TP-comp / (TP-comp + FP), never TP-base.

| Scope | Caller | Strict TP-base / truth (recall) | Strict TP-comp / FP (precision) | Location found / truth (recall) | Location TP-comp / FP (precision) |
|---|---|---:|---:|---:|---:|
| chr19 sets 4 | svx-v36 | 106/566 (18.73%) | 93 / 10 (90.29%) | 117/570 (20.53%) | 96 / 7 (93.20%) |
| chr19 sets 4 | thread-v1 | 117/566 (20.67%) | 105 / 7 (93.75%) | 125/570 (21.93%) | 106 / 6 (94.64%) |
| chr19 sets 4 | manta | 77/566 (13.60%) | 72 / 8 (90.00%) | 104/570 (18.25%) | 90 / 3 (96.77%) |
| chr20 wide, held out | svx-v36 | 33/160 (20.62%) | 31 / 3 (91.18%) | 34/161 (21.12%) | 31 / 3 (91.18%) |
| chr20 wide, held out | thread-v1 | 40/160 (25.00%) | 38 / 2 (95.00%) | 42/161 (26.09%) | 39 / 1 (97.50%) |
| chr20 wide, held out | manta | 35/160 (21.88%) | 30 / 1 (96.77%) | 43/161 (26.71%) | 37 / 0 (100.00%) |
| whole chr19 | svx-v36 | 177/982 (18.02%) | 164 / 26 (86.32%) | 195/986 (19.78%) | 169 / 21 (88.95%) |
| whole chr19 | thread-v1 | 197/982 (20.06%) | 182 / 26 (87.50%) | 212/986 (21.50%) | 186 / 22 (89.42%) |
| whole chr19 | manta | 138/982 (14.05%) | 130 / 16 (89.04%) | 191/986 (19.37%) | 154 / 9 (94.48%) |
| whole chr20, held out | svx-v36 | 149/802 (18.58%) | 143 / 23 (86.14%) | 158/804 (19.65%) | 150 / 16 (90.36%) |
| whole chr20, held out | thread-v1 | 168/802 (20.95%) | 161 / 24 (87.03%) | 177/804 (22.01%) | 168 / 17 (90.81%) |
| whole chr20, held out | manta | 136/802 (16.96%) | 123 / 9 (93.18%) | 170/804 (21.14%) | 143 / 3 (97.95%) |

Counts below are paired truth alleles, so gains/losses can exceed the net change.
Full event identities and categories are in [truth-transitions.tsv](experiment-thread/truth-transitions.tsv).

| Scope | Strict gained / lost | Location gained / lost | Strict Manta-found missed, v36 → thread | Location Manta-found missed, v36 → thread |
|---|---:|---:|---:|---:|
| chr19 sets 4 | 13 / 2 | 14 / 6 | 16 → 13 | 35 → 33 |
| chr20 wide, held out | 8 / 1 | 10 / 2 | 15 → 13 | 23 → 21 |
| whole chr19 | 24 / 4 | 26 / 9 | 37 → 29 | 75 → 67 |
| whole chr20, held out | 21 / 2 | 24 / 5 | 44 → 37 | 75 → 70 |

Full **Manta-found truth IDs missed by thread**, separately for strict and location,
with v36 and thread funnel categories, are in
[manta-missed.tsv](experiment-thread/manta-missed.tsv). This GIAB VCF's native ID is
`.`; the report therefore supplies stable diagnostic IDs of the form
`chrom:pos:type:size:SHA256(REF>ALT)[:16]`. The allele hash distinguishes different
truth alleles at the same position. These IDs are diagnostics only. No such identity
or truth information is available to production code. Chr20 rows were exported
mechanically for the required audit, without manual inspection or rule changes.
No new strict Manta-found miss occurs in any scope. Whole chr20 has two new
location-aware Manta-found misses, while seven previous ones are recovered.

## Class gains, failures and changed-call diagnostics

[Class deltas](experiment-thread/class-deltas.tsv) provide every type/size/TR class
for both lanes and all scopes. Chr19 strict classes with any change:

| Truth class | Sets 4 gained / lost | Whole chr19 gained / lost |
|---|---:|---:|
| DEL 50-99 TR | 0 / 2 | 0 / 2 |
| DEL 100-299 TR | 2 / 0 | 3 / 0 |
| DEL 300-999 TR | 2 / 0 | 2 / 1 |
| INS 50-99 TR | 6 / 0 | 10 / 0 |
| INS 50-99 nonTR | 1 / 0 | 7 / 0 |
| INS 100-299 TR | 1 / 0 | 1 / 1 |
| INS 100-299 nonTR | 1 / 0 | 1 / 0 |

There is no strict gain for insertions of at least 1 kb. Linking a repeat's entry
and exit does not measure the copy number of an array longer than a read.

Development diagnostics (representative examples, never encoded as rules) are saved
in [diagnostics.txt](experiment-thread/diagnostics.txt); full debug logs and VCFs are
in this checkout's `.sv-harness/thread/debug/`:

- At the 93 bp tandem-repeat insertion around chr19:1,768,905, v36 offers 6
  haplotypes, including doubled insertion paths. No read is uniquely best on either
  correct-size haplotype, and the merged 84 bp representation has SUPPORT=0,
  LowSupport. Threading offers 3 haplotypes, retaining the correct-size alternatives
  but removing doubled/short background competitors. Those alternatives now have 14
  and 5 uniquely best reads; the merged representation has SUPPORT=15 and passes.
  This is a candidate-competition change; no support threshold changed.
- At a 96 bp repeat insertion around chr19:6,991,970, the graph previously offers
  78 bp insertion paths. Threading instead reaches the 96 bp candidate, supported
  uniquely by 8 reads, and the call changes from location-only to strict. The path
  budget remains the same; pruning unsupported shortcuts can admit coherent paths
  before it is exhausted.
- **Loss:** the 56/60 bp truth deletions around chr19:3,310,039/3,310,081 are strict
  in v36. Its 1,663 bp locus has 7 haplotypes; threading finds no nonreference
  complete path. Both truth records become LowSupport from direct evidence alone.
  The failure stage is candidate generation; the current diagnostics cannot separate
  a hard thread rejection from interaction with the existing global visit budget.
- **Loss under location scoring:** the v36 81 bp and 56 bp insertions near real
  873–1,917 bp and 819 bp expansions are removed. They are strict false positives
  but valid location detections under the mandated metric. Thus removing chimeric or
  truncated repeat alleles can improve strict precision while losing location recall.

On chr19 sets 4, seven old false-call allele keys disappear and four new ones appear
(net FP -3); one is a length/position replacement at the same locus. Removed FP
classes: three DEL 100–299, two DEL 50–99, two INS 50–99; added: two DEL 300–999 and
two DEL 50–99. Full [FP changes](experiment-thread/fp-changes.tsv) and
[FP classes](experiment-thread/false-call-classes.tsv) include all scopes and Manta.
The rule is not a complete chimera cure: whole chr19 FP stays at 26, and whole chr20
FP rises by one, even though precision rises because additional true calls pass.

[Changed PASS calls](experiment-thread/changed-pass-calls.tsv) include exact allele
hash, old/new FILTER, INFO/support, QUAL and sample genotype. Record-ID renumbering is ignored. Counts are
unique allele keys; added/removed BRK and filtered records are included in the
all-record change count, and PASS-key changes include QUAL/genotype changes:

| Scope | All changed allele keys | Added / removed keys | Changed keys involving PASS |
|---|---:|---:|---:|
| chr19 sets 4 | 315 | 94 / 119 | 32 |
| chr20 wide, held out | 123 | 49 / 47 | 17 |
| whole chr19 | 559 | 159 / 221 | 65 |
| whole chr20, held out | 529 | 173 / 215 | 66 |

## Miss funnels

Canonical categories, v36 → thread. Insertion location detections are shown separately
from strict; a `filtered:*` category records the first filter, as the existing script
does. Full counts for **Manta as well** are in
[funnel-counts.tsv](experiment-thread/funnel-counts.tsv).

| Category | chr19 sets 4 | chr20 wide | Whole chr19 | Whole chr20 |
|---|---:|---:|---:|---:|
| strict | 106 → 117 | 33 → 40 | 177 → 197 | 149 → 168 |
| ins-location | 11 → 8 | 1 → 2 | 18 → 15 | 9 → 9 |
| filtered:LowSupport | 177 → 160 | 40 → 31 | 306 → 269 | 249 → 222 |
| filtered:Unbridged | 10 → 10 | 12 → 10 | 11 → 12 | 25 → 22 |
| filtered:Small | 5 → 5 | 3 → 3 | 8 → 9 | 20 → 25 |
| filtered:LowAlleleFraction | 0 → 1 | 0 → 0 | 0 → 1 | 0 → 1 |
| one-end | 44 → 48 | 10 → 18 | 63 → 66 | 32 → 50 |
| no-allele | 25 → 26 | 9 → 17 | 42 → 49 | 39 → 59 |
| wrong-length | 5 → 4 | 0 → 2 | 19 → 14 | 11 → 12 |
| wrong-type | 8 → 7 | 6 → 8 | 26 → 23 | 25 → 22 |
| none | 179 → 184 | 47 → 30 | 316 → 331 | 245 → 214 |

## Runtime, binary and reproducibility

Evaluated binary SHA256:
`002663a58fc9184943d770332b3c433f838e5e98f48e9e9c2a1f41b7cf6b82cf`.
Preserved binary: `/home/brentp/src/sv-caller/.sv-harness/realpanel/bin/thread-v1`.
Original private binary: this checkout's `target/release/svx`.
v36 comparator SHA256:
`08431acd16334fed06feee267156fc9e868c63dbf23289eb2c359ea0d34ac481`.

| Run | Caller wall seconds | Peak RSS (KiB) | Informative merge-context checks | Extensions pruned |
|---|---:|---:|---:|---:|
| chr19 sets 4 | 114.50 | 75660 | 51482 | 17118 |
| chr20 wide, held out | 56.23 | 71428 | 19196 | 6321 |
| whole chr19 | 149.57 | 556848 | 82037 | 28305 |
| whole chr20, held out | 115.94 | 576136 | 62795 | 20792 |

Panel wall seconds above are summed per caller process (`/usr/bin/time -v`), not
parallel elapsed time. Actual panel driver elapsed: 58.4 s on chr19 and 28.5 s on
chr20, two workers. Disable-flag runs used one worker alongside whole-chromosome
validation, so their timing is not a controlled speed comparison: summed caller
seconds were 80.21 and 32.76, peak RSS 74728 and 70456 KiB. Cached v36 sums are 70.89 and
31.04 s. Earlier documented whole-chr19 v36 was about 95 s and 544 MB; thread is
149.57 s and 556,848 KiB here. Shared-machine contention and unequal worker counts
preclude a precise overhead claim; there is a material CPU cost and similar memory.
Both whole calls finish in under 3 minutes. No long run was killed.

Build and validation (run from this checkout; sibling symlink is local/uncommitted):

```bash
# Only if the local sibling dependency is missing:
ln -s /home/brentp/src/wfa2lib-rs ../wfa2lib-rs
export CARGO_TARGET_DIR="$PWD/target" CXX=clang++-18 CC=clang-18
cargo test -p svx
cargo build --release -p svx
sha256sum target/release/svx
P=/home/brentp/src/sv-caller
B="$PWD/target/release/svx"
uv run --no-project "$P/scripts/real-panel.py" call thread-v1 "$B" --sets 4 --workers 2
uv run --no-project "$P/scripts/real-panel.py" score thread-v1 --sets 4
uv run --no-project "$P/scripts/real-panel.py" funnel thread-v1 --sets 4
uv run --no-project "$P/scripts/real-panel.py" call thread-v1 "$B" --contigs chr20 --wide --workers 2
uv run --no-project "$P/scripts/real-panel.py" score thread-v1 --contigs chr20 --wide
uv run --no-project "$P/scripts/real-panel.py" funnel thread-v1 --contigs chr20 --wide
# Same slices, restore baseline. Actual verification used --workers 1:
uv run --no-project "$P/scripts/real-panel.py" call thread-off "$B" --sets 4 --workers 1 -- --no-read-threads
uv run --no-project "$P/scripts/real-panel.py" call thread-off "$B" --contigs chr20 --wide --workers 1 -- --no-read-threads
# Use a fresh label for another whole run; benchmark script rejects existing output.
bash docs/experiment-thread/run-whole.sh thread-v1
UV_CACHE_DIR=/tmp/thread-uv-cache uv run --no-project docs/experiment-thread/report.py
```

All 15 `svx` tests pass. The disabled build reproduces v36 **byte for byte on all
33 chr19 and 18 chr20 panel VCFs**, including filtered records and breakpoint records.
The workspace sibling dependency was resolved by a symlink, never by a committed
machine-specific Cargo change. Cargo removed an unrelated stale lock dependency
when resolving; the original lockfile was restored and is not part of this change.
The parent's unrelated old-caller work was not edited.

Artifacts under `/home/brentp/src/sv-caller/.sv-harness/realpanel/`:

- `calls/thread-v1/` and `calls/thread-off/`: per-window VCFs, timed logs and binary
  checksum/flags in `command.json`.
- `scores/thread-v1.chr19.sets4/`, `scores/thread-v1.chr20.wide/`: raw Truvari,
  canonical funnels, source input hashes and tool versions. Core-merged full VCFs
  are in the corresponding hidden `scores/.thread-v1.*` directories.
- `whole/thread-v1.chr{19,20}.vcf.gz`, `.log`, `.funnel.{json,tsv,txt}` and
  `whole/eval-thread-v1-chr{19,20}/`: whole-chromosome calls and strict evaluations.
- Baselines: `scores/svx-v36.*`, `scores/manta.*`, `whole/eval-svx36-chr{19,20}`,
  and `whole/eval-manta-chr{19,20}`. The report asserts identical truth-key sets and
  benchmark BED bytes across all callers for each scope.

Machine-readable complete results are committed in
[results.json](experiment-thread/results.json). No PR was created.

## Remaining limits

Exact ordered context is a hard constraint from any informative read. Sequencing
errors or incomplete allele coverage can therefore reject a true traversal, and
unchanged per-k-mer visit budgets may starve it. This is deliberately not a full
positional graph: ambiguity beyond a read remains, and a long repeat insertion's
size is still unidentified. Background-combination and clipped-join candidates are
not threaded by this experiment. These limits, the true-call losses, and Manta's
higher whole-chromosome precision should accompany any adoption decision. No further
thresholds or parameter adjustments were tried after seeing the real scores.
