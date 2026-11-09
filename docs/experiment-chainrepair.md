# chainrepair: bounded read-overlap substitution consensus

Research branch based on svx v38 (`bdfe6cf`, implementation `cdbc6a3`). Not adopted.
Implementation and audit source: `t3/repair-near-miss-chains`, commit `5dd0f56`.
Only the report and audit artifacts are archived in the parent branch; the
experimental caller changes remain on the research branch.
This experiment owns only this document, `experiment-chainrepair/`, svx code,
and uniquely prefixed `chainrepair-*` caches. No window-sizing change.

## Frozen structural rule (before real-data evaluation)

Assembly's original k, min-count, graph search budgets, haplotype scoring, original
read threads, mate recruitment, and production filters are unchanged. A parallel
candidate-word pass attempts to repair short holes between independently solid
original graph nodes. It never uses truth or reference coordinates.

1. Exclude recruited reads from repair votes and full-bridge support. Index
   original words seen in two distinct fragments. Repeated words with over 32
   occurrences cannot seed a repair. Skip batches exceeding 1024 reads, 128,000
   read bases, or 512 bases/read. Skip batches without low-quality bases.
2. A seed read must contain solid words on both sides of an internal weak run.
   Its length is at most two k-mer substitution footprints (2k weak words),
   and the entire bridge plus anchors must fit in that read. Gather overlaps
   sharing either exact solid anchor, using the current graph k only. Reject
   ambiguous offsets/repeated anchors. There is no smaller-k graph or pooling.
3. Require an ungapped overlap at least k bases, differing at no more than two
   positions (one substitution per read). A high-quality/high-quality difference
   or ambiguous shared-anchor offset vetoes the seed. Correct exactly one base
   in the run, only below Q20 and outside every original solid word, when one
   unique base and its two adjacent junctions have Q20+ votes from at least
   two *other distinct original fragments* (exact three-base context).
   Two supported bases do not yield a consensus. All proposals use original
   reads, without iterative correction or changed qualities.
4. Validate the complete corrected bridge against original/corrected copies:
   at least two distinct fragments must spell both anchors and every intervening
   base/junction in one read. Reject any different bridge of the same length
   between these anchors with two-fragment support. Admit only weak/absent words
   from accepted bridges, at the existing count of two, with at most 512 new words
   per window (overflow discards all new words). Original solid word weights stay
   unchanged. Original reads alone feed repeat threading, likelihoods, support,
   bridge coverage, novelty and filters.

This can reconstruct words absent from every original read when different
low-quality substitutions affect overlapping reads. It cannot reconstruct absent
sequence without independent base evidence or determine unknown repeat copy
number. Complete same-length conflicting bridges and ambiguous anchor offsets
veto repairs; length alternatives need the existing original-read threads and
likelihoods. High-quality errors, indels, holes without two read-spanned anchors,
and low-depth/multi-copy ambiguous overlaps remain deliberately unresolved.
The overlap model supports substitutions only; differently spaced original
anchors conflict as offsets rather than being aligned through an indel.

Synthetic development caught one eligibility error before real scores: requiring
at most k weak words and placing the correction in all weak words prevents
correction of the outer reads when three independent substitution positions are
adjacent. The frozen rule bounds that combined hole by two substitution footprints
and protects every original solid word instead. A subsequent correctness audit
required two original high-quality observations of each corrected three-base
context, not just per-base votes. A negative test shows why adjacent errors with
only one raw junction observation must fail. The initial `chainrepair-v1` draft
was called on chr19 but was not scored or inspected; final evaluations use
`chainrepair-v2`. No real-score tuning was used.

Default enables the research pass; `--no-chain-repair` bypasses it completely.
No VCF header/INFO changes. General tests cover an insertion path missing from
uncorrected graph, truly absent versus observed singleton words, reference/null,
error singleton, same-fragment pseudoreplication, recruited mates, unsupported N
stretch, high-quality conflicts, supported alternative bridge, ambiguous repeat
copy offsets and budget failures. Existing read-thread repeat-switch tests remain.

## Results

**Negative: do not adopt this implementation.** Both frozen panels have zero
exact-allele gains/losses, zero PASS allele/QUAL/genotype changes (ignoring record
ID renumbering), zero FP changes, and identical truth funnel categories to v38.
The initial conservative structural approach repairs synthetic chains, including
k=71 with 151-base reads, but does not improve real-data recall. No thresholds
were swept, and no chr20 individual event was inspected to choose a rule. No
whole-chromosome caller runs were triggered because the development result was
neutral. The supplied whole-chromosome comparator caches were verified read-only.

The final binary was rebuilt after adding k=71 and successfully repaired null
coverage tests. Only test code changed after v2's frozen scores. Fresh
`chainrepair-final` and `chainrepair-final-off` runs validate the exact final
release SHA, rather than assigning scores from a differently hashed binary.

Strict uses unchanged GIAB Truvari **raw** evaluation (`SKIP_REFINE=1`).
Location-aware uses the unchanged parent `sv-funnel.py`: any-length insertion,
including unknown length, in truth repeat +100 bp; deletions remain strict.
Raw truth denominators are 566 and 160; the canonical funnel enumerates 570 and
161. These are preserved, not reconciled by excluding records. Precision is
**TP-comp / (TP-comp + FP)**, never found / (found + FP).

| Scope | Caller | Strict TP-base / truth (recall) | Strict TP-comp / FP (precision) | Location found / truth (recall) | Location TP-comp / FP (precision) |
|---|---|---:|---:|---:|---:|
| chr19 sets4, development | v38 | 120/566 (21.20%) | 108 / 5 (95.58%) | 129/570 (22.63%) | 109 / 4 (96.46%) |
| chr19 sets4, development | chainrepair | 120/566 (21.20%) | 108 / 5 (95.58%) | 129/570 (22.63%) | 109 / 4 (96.46%) |
| chr19 sets4, development | Manta | 77/566 (13.60%) | 72 / 8 (90.00%) | 104/570 (18.25%) | 90 / 3 (96.77%) |
| chr20 wide, frozen | v38 | 46/160 (28.75%) | 42 / 1 (97.67%) | 46/161 (28.57%) | 42 / 1 (97.67%) |
| chr20 wide, frozen | chainrepair | 46/160 (28.75%) | 42 / 1 (97.67%) | 46/161 (28.57%) | 42 / 1 (97.67%) |
| chr20 wide, frozen | Manta | 35/160 (21.88%) | 30 / 1 (96.77%) | 43/161 (26.71%) | 37 / 0 (100.00%) |

Manta-found truth alleles missed by v38 **and** chainrepair: chr19 strict **13**,
location **32**; chr20 strict **8**, location **16**. Exact truth allele identities,
with REF/ALT-derived hashes to distinguish same-position alleles, are in
[manta-missed.tsv](experiment-chainrepair/manta-missed.tsv). Both lanes' paired
gains/losses are **0/0** on both chromosomes. All class counts and transition
ledgers are exported mechanically, including chr20; its individual rows were
not used for design.

## Unchanged miss funnels

Counts below apply equally to v38 and chainrepair. Every filter, including
Manta's, is enumerated separately in
[funnel-counts.tsv](experiment-chainrepair/funnel-counts.tsv).

| Category | chr19 sets4 | chr20 wide |
|---|---:|---:|
| strict | 120 | 46 |
| ins-location | 9 | 0 |
| filtered:LowSupport | 163 | 34 |
| filtered:Unbridged | 9 | 6 |
| filtered:Small | 5 | 3 |
| filtered:LowAlleleFraction | 1 | 0 |
| OneEnd | 47 | 17 |
| NoAllele | 29 | 11 |
| wrong-length | 4 | 2 |
| wrong-type | 7 | 8 |
| none | 176 | 34 |

## What changed, and why it did not help

The repair counters distinguish **absent words** (zero original observations)
from **observed singleton words**. They do not claim reconstruction of an absent
base: every repaired base and its adjacent transitions require independent
original read evidence. Candidate base corrections include those whose complete
bridge is later rejected; accepted bridges can contribute zero new graph words
when the corrected sequence was already solid. Counts sum windows across panel
slices and overlapping loci, so are not unique genomic counts.

| Counter | chr19 sets4 (33 slices) | chr20 wide (18 slices) |
|---|---:|---:|
| windows with candidate corrections | 12,084 | 4,025 |
| proposed corrected bases | 48,465 | 14,447 |
| accepted complete read bridges | 43,146 | 12,909 |
| admitted originally absent k-mers | 499 | 190 |
| admitted originally singleton k-mers | 14,439 | 4,109 |
| conflict vetoes | 29,454 | 9,724 |
| budget/unsupported-input skips | 6 | 16 |

Only 3.34% / 4.42% of admitted words were originally absent. Most activity repairs
erroneous read copies of sequence already observed elsewhere, rather than closing
a missing true-allele chain. These counters do not establish recovery of any of
afun's 38 near misses; that analysis was on v37 whole chr19, whereas these panels
use v38 and its mate recruitment. High-quality errors, missing independent
junction evidence, long unspanned alleles, and repetitive anchors remain outside
this model. This is a negative result for this bounded substitution mechanism,
not a demonstration that all near misses are irreparable.

[All changed calls](experiment-chainrepair/all-changed-calls.tsv) contain only
filtered records after ignoring ID renumbering: chr19 five allele keys (two
added, two removed, one changed), chr20 one removed key. No truth event's funnel
category changes. chr19 PASS FPs retain two DEL 50–99, two DEL 300–999, and one
INS >=1 kb; chr20 retains one DEL 50–99. No new or removed FP alleles.

Development-only causal debug summaries are in
[diagnostics.txt](experiment-chainrepair/diagnostics.txt), reproducible with
[debug.py](experiment-chainrepair/debug.py). Raw logs/VCFs are private under this
checkout's `.sv-harness/chainrepair-debug/`. These diagnostic positions are never
used by production code:

- Near chr19:12,210,772 (k25, 227 reads), v38 chooses a 554-base insertion
  haplotype with SUPPORT=0 and BRIDGE=0. Repair offers additional background
  candidates but loses that exact insertion from the bounded graph enumeration;
  the chosen pair becomes reference plus a background. The old LowSupport /
  Unbridged record disappears. This is candidate competition, not a true gain.
- Near chr19:16,967,884 (k41, 108 reads), candidates fall from four to three.
  The former best pair includes 28- and 30-base insertion backgrounds; the new
  best pair is homozygous for the 28-base insertion. The retained Small call's
  support falls 22 to 20 and GQ 63 to 58. The best absolute pair likelihood also
  worsens. Adding graph words can remove good candidates under the unchanged
  global visit/path limits, so the pass is not monotonically additive.
- Near chr19:31,548,021 (k41, 111 reads), a 20-base Small insertion changes
  representation to a different 20-base insertion 11 bases away. The previous
  20-base haplotype is no longer enumerated; the retained alternative's uniquely
  best reads rise 0 to 19. Neither allele passes the existing size filter.
- Near chr19:45,011,796 (k41, 101 reads), a 20-base deletion candidate was already
  present in v38 but unchosen. Repair changes background competition, removes
  the former best no-event pair and selects the existing deletion with two
  supporting fragments. It remains LowSupport / Small / Unbridged. This shows
  that a changed call is not necessarily a repaired missing allele.

## Boundedness, runtime, and reproducibility

No graph search/window budget is increased. Repair has hard input caps above;
its occurrence index holds at most 128,000 original occurrences, at most 32 per
word, and each seed inspects at most 64 anchor hits. Every ungapped overlap is
at most 512 bases. Corrected copies total at most 128,000 bases, and new graph
words are capped at 512 per window with all-or-nothing overflow. The pass is
single-round and cannot recursively amplify repaired evidence. These bounds
still allow extra work in many windows; they are not a claim of negligible cost.
All runs use at most two panel workers. Timings below are shared-machine
measurements, so the contemporaneous disable run is the stronger comparison;
peak RSS is the maximum per slice, not summed across workers.

| Scope | Enabled caller seconds / peak KiB | Disabled caller seconds / peak KiB |
|---|---:|---:|
| chr19.sets4 | 91.39 / 78,540 | 100.08 / 78,528 |
| chr20.wide | 37.53 / 71,464 | 32.49 / 73,592 |

The cached baseline was ~81.0 / 34.3 caller seconds on chr19/chr20. No run
approached ten minutes. The draft v2 used 89.2 / 37.4 seconds, with 78,336 /
71,244 KiB peak RSS. Timing noise prevents a precise overhead claim; with no
recall benefit, any added cost/complexity is unjustified.

Final evaluated binary SHA256:
`79a564b544607bff79c496c47148f8c5ff27987e689ae896d0c76e059d8daad5`.
Preserved executable:
`/home/brentp/src/sv-caller/.sv-harness/realpanel/bin/chainrepair-final`.
v38 comparator SHA256:
`50b395e71352896e10109d0433c1cc4e0d498cb92ad384b23108ae521ec529d7`.
Complete hashes: [binaries.sha256](experiment-chainrepair/binaries.sha256),
[inputs.sha256](experiment-chainrepair/inputs.sha256), and the per-slice
[byte-parity audit](experiment-chainrepair/byte-parity.tsv).

`--no-chain-repair` is byte-identical to cached **svx-v38 on all 51 slices**,
including headers. Enabled output is byte-identical on 44/51 slices; remaining
changes are the filtered changes described above plus ID renumbering. Exact
scoring BED bytes and truth allele sets agree between v38, chainrepair and Manta.
Final versus v2 enabled VCFs are also checked byte for byte, since final additions
were tests only. Production parameters and benchmark settings are unchanged.

`cargo test -p svx`: **23 passed**, including k25/k71 recovery, repaired null,
false/error/conflict/no-evidence cases and original read-thread tests.
`cargo build --release -p svx`: passed. Only pre-existing unused `gq`/`mapq` warnings.
Private nonsymlink target: this checkout's `target/`; `CXX=clang++-18`,
`CC=clang-18`. The temporary absolute wfa2lib-rs workspace path was restored along
with Cargo.lock before commit. No parent source/manifest or dirty files touched.

Commands (from this checkout, final binary retained; original final labels are
cached, use a fresh unique `chainrepair-*` label to repeat execution):

```bash
export UV_CACHE_DIR=/tmp/chainrepair-uv
parent=/home/brentp/src/sv-caller
uv run --no-project "$parent/scripts/real-panel.py" call chainrepair-final "$PWD/target/release/svx" --sets 4 --workers 2
uv run --no-project "$parent/scripts/real-panel.py" funnel chainrepair-final --sets 4 --workers 2
uv run --no-project "$parent/scripts/real-panel.py" call chainrepair-final "$PWD/target/release/svx" --contigs chr20 --wide --workers 2
uv run --no-project "$parent/scripts/real-panel.py" funnel chainrepair-final --contigs chr20 --wide --workers 2
# Same call commands with label chainrepair-final-off and trailing -- --no-chain-repair.
uv run --no-project docs/experiment-chainrepair/parity.py
uv run --no-project docs/experiment-chainrepair/report.py
uv run --no-project docs/experiment-chainrepair/baseline-whole.py
```

Whole comparator verification (no repair whole result is claimed):
[baseline-whole.json](experiment-chainrepair/baseline-whole.json) reproduces v38
`unx2-rec` strict chr19 204/982 TP-base, 189 TP-comp, 20 FP (90.43%); chr20
179/802, 169 TP-comp, 22 FP (88.48%). Location: chr19 215/986 found, 191 TP-comp,
18 FP (91.39%); chr20 187/804, 177 TP-comp, 14 FP (92.67%). The same BED/truth
scope is verified against cached Manta on each chromosome. As before, TP-base
and TP-comp differ and must not be interchanged.

Recommendation: retain this commit as negative research; **do not adopt/default
this pass in the parent**. Recovering complete longer or repetitive alleles likely
needs a different overlap model or candidate representation. This experiment
neither fixes window sizing nor substitutes the rejected smaller-k fallback.
