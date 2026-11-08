# Multi-k candidate pooling and exact allele recurrence (multik)

Experiment from committed v36, `9b82975`, on branch `t3/multik-allele-pooling`.
Archived implementation and audit script: `cd3700da33d5d3a5c2bed58e508ed34225dd1406`.
Only this report and the miss inventory are copied into the parent branch;
the rejected caller and audit script remain on the experiment branch.
Production changes are confined to `crates/svx`; the parent's unrelated old
`sv-caller` edits were not touched. No benchmark, truth-matching, discovery,
read eligibility, or existing filter threshold was changed.

## Hypothesis and frozen design

One graph can collapse repeats at short k or fragment at long k. Instead of
replacing v36's chosen k, retain its **complete candidate set**, including clip
joins and substitution-background combinations. Independently assemble at most
two additional graphs from the existing `ks`: the shortest and longest k with
unique, N-free reference end anchors and usable reads; use the middle informative
k when the baseline already occupies an extreme. This gives short/middle/long
scales, usually 25/51/71 with the 151 bp reads, without sweeping k. Short k allows
shorter overlaps; long k helps distinguish repeated sequence. The original
`unique_k` eligibility/failure behavior is preserved.

Each graph retains the unchanged 16-path/20,000-expansion/6-visit search budget.
Exact full haplotype sequences are deduplicated before pooling. Only after
retaining the entire v36 set (up to 32 candidates) are up to 16 candidates from
each extra graph appended: **64 haplotypes maximum** with the fixed defaults.
There is no global cap which silently evicts a v36 background candidate. Extra
graph paths carry their own small-variant backgrounds; synthetic background
combinations are retained for the baseline, not multiplied across the pool.

All pooled alleles compete in the same existing quality/MAPQ-aware ungapped
read-likelihood and diploid model. The baseline k still determines read-length
eligibility and bridge margins. Nothing counts graph recurrence as extra reads.

For graph recurrence, apply each isolated event to the same reference window.
Identical resulting sequences count as the same allele, including rotated
insertions and arbitrarily shifted deletions in a repeat. Equal size and nearby
position alone do not establish identity. Outside-event substitutions do not
prevent recurrence, while sequence differences inside the event do. `KGRAPH`
lists the distinct k values that actually assembled that allele; paths and
synthetic backgrounds cannot inflate this count.

Default: after pooled competition, add `KUnstable` if fewer than two informative
graphs independently assembled the event, when at least two graphs were attempted.
A pre-existing clip join keeps its independent join/bridge route. Direct and MEI
calls keep their existing rules. Filtering precedes the unchanged direct/assembly
merge, so a passing direct call may rescue an unstable assembled call.
`--multik-pool-only` is the pooling ablation. `--no-multik` disables pooling,
recurrence filtering, and allele-equivalence changes and reproduces v36 records.
The disabled VCF has two extra unused header declarations; record bodies match.

This differs from **d3**, which replaced the selected k with the smallest k and
never let multiple graphs compete, and from **size-identifiability**, which
constructed neighboring tandem copy numbers and tested their likelihood margins.
Here all extra candidates arise from independent graph assemblies of real reads;
there are no synthetic copy-number neighbors or repeat-specific size thresholds.

## Literature and extension

[Lancet, Narzisi et al., 2018](https://www.nature.com/articles/s42003-018-0023-9)
uses adaptive k in a colored tumor/normal de Bruijn assembly: k increases to avoid
repeat structures before anchored paths are enumerated. That motivates the
short-overlap versus repeat-resolution tradeoff. Our bounded simultaneous pool
and exact cross-k recurrence filter are an extension, not Lancet's algorithm.
[SvABA, Wala et al., 2018](https://genome.cshlp.org/content/28/4/581)
([primary full-text record](https://pmc.ncbi.nlm.nih.gov/articles/PMC5880247/))
supports local assembly of divergent reads and contig-based variant discovery.
SvABA does not supply the recurrence criterion implemented here. Graphs reuse the
same reads, so their agreement is correlated robustness evidence, not independent
statistical replication. Primary sources were browsed; the journal SvABA URL
returned HTTP 403, while the indexed primary full-text article was available.

## First build and one structural correction

The first build, labels `multik-pool-v1` and `multik-stable-v1`, used exact
reference-edited identity for recurrence but retained v36's carrier grouping:
90% size similarity within 50 bp. On chr19, a 318 bp deletion kept its allele and
bridge but lost support from 15 fragments to zero; a 52 bp insertion similarly
lost 29 to zero. The carrier rule was a plausible implementation inconsistency: additional graph
alignments can place an equivalent repeat event farther than 50 bp away, causing
it to compete as a non-carrier. This is a general correctness concern, not a
proven explanation of every support loss. The pool did not evict baseline
candidates. A subsequent `SVX_DEBUG=36162914` trace of v1 shows seven haplotypes:
the chosen 318 bp deletion ties in likelihood with a new 855 bp haplotype with no
SV-sized event (`hap 5`, both -527.58). Other paths carry shifted 319/321 bp
deletions. An SV-free competitor can therefore remove support even after exact
event grouping is fixed; recurrence alone does not solve this ambiguity.

The **one structural correction**, v2, uses the same exact reference-edited identity
for carrier grouping and deduplication of emitted events as for graph recurrence.
The disable path retains the original identity. This was motivated by chr19
changed-call diagnostics; no k, threshold, search budget, likelihood, or stability
criterion was tuned. V1 held-out output was examined only in aggregate. Both
ablations were frozen again before the v2 held-out run; no further correction or
parameter iteration was made. Exact identity can also separate similarly sized
but sequence-distinct alleles that v36 grouped, so it need not increase support.

## Reproduction and artifacts

All Python commands use `uv run --no-project`, with
`UV_CACHE_DIR=/tmp/multik-uv` because the default cache is read-only in this checkout.
Each checkout uses its own real, non-symlink target directory. Resolve the missing
workspace sibling dependency locally before building, then restore it and any
Cargo lockfile refresh before committing; no machine-specific dependency edit is
part of the commit. The build used a temporary replacement of the wfa2lib-rs path
in `crates/sv-caller/Cargo.toml` with `/home/brentp/src/wfa2lib-rs`.

```bash
mkdir -p .multik
export CARGO_TARGET_DIR="$PWD/.multik/target"
export CXX=clang++-18 CC=clang-18 UV_CACHE_DIR=/tmp/multik-uv
test ! -L "$CARGO_TARGET_DIR"
cp crates/sv-caller/Cargo.toml .multik/sv-caller.Cargo.toml.original
cp Cargo.lock .multik/Cargo.lock.original
sed -i 's|../../../wfa2lib-rs|/home/brentp/src/wfa2lib-rs|' crates/sv-caller/Cargo.toml
cargo build --release -p svx
cargo test -p svx
cp .multik/sv-caller.Cargo.toml.original crates/sv-caller/Cargo.toml
cp .multik/Cargo.lock.original Cargo.lock
cp "$CARGO_TARGET_DIR/release/svx" "$PWD/.multik/svx-multik-v2"
PARENT=/home/brentp/src/sv-caller
BIN="$PWD/.multik/svx-multik-v2"
# Reuse caches only for this exact build/flags; choose new labels for any new build.
uv run --no-project "$PARENT/scripts/real-panel.py" call multik-pool-v2 "$BIN" --sets 4 --workers 2 -- --multik-pool-only
uv run --no-project "$PARENT/scripts/real-panel.py" call multik-stable-v2 "$BIN" --sets 4 --workers 2
uv run --no-project "$PARENT/scripts/real-panel.py" call multik-off-v2 "$BIN" --sets 4 --workers 2 -- --no-multik
uv run --no-project "$PARENT/scripts/real-panel.py" call multik-pool-v2 "$BIN" --contigs chr20 --wide --workers 2 -- --multik-pool-only
uv run --no-project "$PARENT/scripts/real-panel.py" call multik-stable-v2 "$BIN" --contigs chr20 --wide --workers 2
# Run each command sequentially; at most two caller processes per agent.
for label in svx-v36 manta multik-pool-v2 multik-stable-v2; do
  uv run --no-project "$PARENT/scripts/real-panel.py" funnel "$label" --sets 4
  uv run --no-project "$PARENT/scripts/real-panel.py" funnel "$label" --contigs chr20 --wide
done
uv run --no-project "$PARENT/scripts/real-panel.py" funnel multik-off-v2 --sets 4
uv run --no-project scripts/experiment-multik.py --parent "$PARENT" --out .multik/results.json
# Add --version v1 to report the first build's cached results.
sha256sum "$BIN" "$PARENT/.sv-harness/realpanel/bin/svx-v36"
```

Absolute artifact root for this run:
`/home/brentp/.t3/worktrees/sv-caller/t3-155ae5f3/.multik/`.
The parent script is deliberately invoked by absolute path so ROOT and data/caches
remain the parent's. Slices, per-window timed caller logs, `command.json` manifests,
VCFs and evals are in the parent `.sv-harness/realpanel/{calls,scores}/` under the
unique labels. `command.json` includes the binary checksum and flags. `.multik/`
contains builds, binaries, tests, panel-driver logs, full JSON reports (including
changed-call records), and parity records. These large local artifacts are not
committed. The report script and Manta miss-ID table are committed with this log.

Binary SHA256:

- v36: `08431acd16334fed06feee267156fc9e868c63dbf23289eb2c359ea0d34ac481`
- multik v1: `0e62c2a9b84815dae125d006d23a4612331773b2813c30168825a2fb1fbdae8d`
- multik v2: `140cc90c28719b17fa9ab21f58185e54759d42a720f9ef9fbfe64285611d9a44`

## Results: unchanged scoring, both ablations

Chr19 is the development sets-4 panel (33 windows), chr20 is held-out wide (18 windows from the current script, including empty/gap slices). Strict recall uses the raw Truvari GIAB lane: 566 and 160 truth records. The location funnel uses 570 and 161 truth events; this existing denominator difference is preserved, not corrected to favor an experiment. Strict precision uses TP-comp/(TP-comp+FP), never TP-base. Location TP-comp is strict TP-comp plus the funnel’s moved insertion calls and unknown-length insertion matches. No truth-window or matching rule was changed.

| Panel | Build | Strict TPb/N | TPc | FP | Recall | Precision | Location found/N | TPc | FP | Recall | Precision |
|---|---|---|---|---|---|---|---|---|---|---|---|
| chr19 | svx-v36 | 106/566 | 93 | 10 | 18.73% | 90.29% | 117/570 | 96 | 7 | 20.53% | 93.20% |
| chr19 | manta | 77/566 | 72 | 8 | 13.60% | 90.00% | 104/570 | 90 | 3 | 18.25% | 96.77% |
| chr19 | multik-pool-v2 | 98/566 | 91 | 10 | 17.31% | 90.10% | 107/570 | 94 | 7 | 18.77% | 93.07% |
| chr19 | multik-stable-v2 | 96/566 | 89 | 4 | 16.96% | 95.70% | 102/570 | 90 | 3 | 17.89% | 96.77% |
| chr20 | svx-v36 | 33/160 | 31 | 3 | 20.62% | 91.18% | 34/161 | 31 | 3 | 21.12% | 91.18% |
| chr20 | manta | 35/160 | 30 | 1 | 21.88% | 96.77% | 43/161 | 37 | 0 | 26.71% | 100.00% |
| chr20 | multik-pool-v2 | 38/160 | 37 | 4 | 23.75% | 90.24% | 39/161 | 38 | 3 | 24.22% | 92.68% |
| chr20 | multik-stable-v2 | 28/160 | 28 | 1 | 17.50% | 96.55% | 28/161 | 28 | 1 | 17.39% | 96.55% |

The final disable build (`multik-off-v2`) is identical to v36 in all **5,123 VCF records across 33 windows**, including filtered and breakpoint records, not only PASS calls. Strict/location scores also match. `parity.json` records each per-window body hash; unused KGRAPH/KUnstable header definitions are the only VCF differences. All **16 svx unit tests passed**, including shifted deletion/insertion identity, sequence-distinct allele separation, deduplication/order preservation, disable-mode stability independence, and a stable three-graph heterozygous deletion.

First-build failures are retained, rather than selecting the best result:
| Panel | Build | Strict TPb/N | TPc | FP | Precision | Location found/N | FP | Precision |
|---|---|---|---|---|---|---|---|---|
| chr19 | multik-pool-v1 | 104/566 | 91 | 12 | 88.35% | 112/570 | 9 | 91.26% |
| chr19 | multik-stable-v1 | 102/566 | 89 | 5 | 94.68% | 107/570 | 4 | 95.74% |
| chr20 | multik-pool-v1 | 38/160 | 37 | 4 | 90.24% | 39/161 | 3 | 92.68% |
| chr20 | multik-stable-v1 | 28/160 | 28 | 1 | 96.55% | 28/161 | 1 | 96.55% |

V2 did not repair the zero-support examples: chr19 pooled strict recall fell another six truth events relative to v1 (104 to 98), with two fewer FP. Exact event identity is internally consistent but separates near-size alleles and backgrounds v36 intentionally allowed to share carriers. This makes its tradeoff visible; the first build and rejected correction both stay branch-only. No alternate equivalence threshold or third version was tried.

## Miss funnel

These are the unmodified `scripts/sv-funnel.py` categories. `filtered:NAME` is the first applicable nearby call/filter, and need not be the filter of a particular exact allele. Strict and insertion-location rows are the two found categories; the others account for every miss. Manta uses its own existing filters and does not emit svx breakend records.

### chr19

| Category | svx-v36 | multik-pool-v2 | multik-stable-v2 | manta |
|---|---|---|---|---|
| filtered:KUnstable | 0 | 0 | 67 | 0 |
| filtered:LowSupport | 177 | 196 | 146 | 0 |
| filtered:MaxDepth | 0 | 2 | 0 | 3 |
| filtered:MaxMQ0Frac | 0 | 0 | 0 | 1 |
| filtered:SampleFT | 0 | 0 | 0 | 14 |
| filtered:Small | 5 | 2 | 1 | 0 |
| filtered:Unbridged | 10 | 13 | 4 | 0 |
| ins-location | 11 | 9 | 6 | 27 |
| no-allele | 25 | 16 | 16 | 0 |
| none | 179 | 170 | 172 | 442 |
| one-end | 44 | 43 | 43 | 0 |
| strict | 106 | 98 | 96 | 77 |
| wrong-length | 5 | 4 | 4 | 2 |
| wrong-type | 8 | 17 | 15 | 4 |

### chr20

| Category | svx-v36 | multik-pool-v2 | multik-stable-v2 | manta |
|---|---|---|---|---|
| filtered:KUnstable | 0 | 0 | 41 | 0 |
| filtered:LowSupport | 40 | 50 | 27 | 0 |
| filtered:MaxDepth | 0 | 2 | 0 | 1 |
| filtered:MinQUAL | 0 | 0 | 0 | 1 |
| filtered:SampleFT | 0 | 0 | 0 | 6 |
| filtered:Small | 3 | 2 | 2 | 0 |
| filtered:Unbridged | 12 | 5 | 0 | 0 |
| ins-location | 1 | 1 | 0 | 8 |
| no-allele | 9 | 8 | 8 | 0 |
| none | 47 | 40 | 43 | 107 |
| one-end | 10 | 9 | 9 | 0 |
| strict | 33 | 38 | 28 | 35 |
| wrong-type | 6 | 6 | 3 | 3 |

Pooling reduces `NoAllele` from 25 to 16 on chr19 and 9 to 8 on chr20, but many of those events merely become filtered or wrong-type calls. A larger candidate set is not equivalent to increased passing recall. Stability shifts many already-filtered calls into `KUnstable` (67 chr19 truth events, 41 chr20); that shift alone is not a precision gain.

## Class-specific gains and losses

Entries are strict/location truth events found. All classes whose counts change in either ablation are shown; other classes are unchanged. Held-out classes are aggregate only.

### chr19

| Truth class | v36 | Pool | Stable |
|---|---|---|---|
| DEL   50-99    TR | 27/27 | 26/26 | 26/26 |
| DEL 100-299    TR | 7/7 | 7/7 | 6/6 |
| DEL 300-999 nonTR | 10/10 | 8/8 | 8/8 |
| INS     1k+    TR | 0/3 | 0/3 | 0/2 |
| INS   50-99    TR | 5/6 | 4/4 | 3/4 |
| INS   50-99 nonTR | 5/5 | 4/5 | 4/5 |
| INS 100-299    TR | 5/5 | 3/3 | 3/3 |
| INS 100-299 nonTR | 4/4 | 3/3 | 3/3 |
| INS 300-999    TR | 0/5 | 0/3 | 0/0 |

### chr20

| Truth class | v36 | Pool | Stable |
|---|---|---|---|
| DEL   50-99    TR | 7/7 | 7/7 | 6/6 |
| INS   50-99    TR | 4/4 | 6/6 | 3/3 |
| INS   50-99 nonTR | 2/2 | 3/3 | 1/1 |
| INS 100-299    TR | 0/1 | 0/0 | 0/0 |
| INS 100-299 nonTR | 4/4 | 4/4 | 2/2 |
| INS 300-999    TR | 1/1 | 3/4 | 1/1 |

Chr19 strict pooling gains five truth events and loses thirteen; stability gains four and loses fourteen relative to v36. The four stable gains are 50–99 bp tandem-repeat deletions. Pooling repairs one wrong-size insertion (truth 96 bp, baseline PASS 60 bp) at `chr19:6991970`; the new exact 96 bp allele is assembled only at k=71 and the stability rule rejects it. Thus recurrence can remove the very long-k rescue this design was intended to retain. There is no net demonstrated repair of wrong-type classes: chr19 wrong-type grows from 8 to 17 pooled (15 stable).

## Changed-call diagnostics

Core records are compared after removing call IDs and the new KGRAPH annotation; support, likelihood-derived qualities, filters, genotypes, alleles and all other INFO fields remain part of the comparison. The full per-event nearby records are in `.multik/results.json` (`changed_truth_diagnostics`); chr20 retains aggregate diagnostics only.

| Panel | Build | Records removed | Records added | PASS removed | PASS added |
|---|---|---|---|---|---|
| chr19 | multik-pool-v2 | 374 | 493 | 43 | 40 |
| chr19 | multik-stable-v2 | 455 | 574 | 47 | 36 |
| chr20 | multik-pool-v2 | 145 | 199 | 16 | 24 |
| chr20 | multik-stable-v2 | 185 | 239 | 18 | 13 |

The retained baseline candidates do not guarantee retained support: a new non-carrier can fit the same reads, eliminating the one-nat discriminating margin. Examples from the development panel:

| Truth event | v36 call | Pooled v2 behavior |
|---|---|---|
| chr19:3332268 DEL 64 | DEL 88; support 0, LowSupport/Unbridged | DEL 64; support 6, PASS; KGRAPH=25,51 |
| chr19:6991970 INS 96 | INS 60 PASS | INS 96 PASS, KGRAPH=71; stable rejects the rescue |
| chr19:29567636 INS 52 | support 29, PASS | support 0, LowSupport; same 52 bp, bridge 13 |
| chr19:36162914 DEL 318 | support 15, PASS | support 0, LowSupport; same 318 bp, bridge 14; SV-free competitor ties |
| chr19:38541454 INS 135 | support 7, PASS | support 0, LowSupport/LowAlleleFraction; same 135 bp, bridge 8 |
| chr19:47025008 DEL 467 | support 17 vs reference 28, PASS | support 9 vs reference 28, LowAlleleFraction; same 467 bp, bridge 11 |
| chr19:55361614 DEL 177 | support 6, PASS | pooled PASS; stable KUnstable, KGRAPH=31 |

The v1 318 bp deletion trace is saved as `.multik/debug-v1-318.log` and its VCF as `.multik/debug-v1-318.vcf`. These examples diagnose a general identifiability/support-competition failure; no coordinate or truth class enters production logic.

## Manta-found truth IDs missed by svx

Every strict and location Manta-only ID for v36 and both final variants, together with the change from v36 and funnel category, is in [experiment-multik-manta-misses.tsv](experiment-multik-manta-misses.tsv). GIAB’s VCF ID field is `.`; the report therefore supplies reproducible IDs `chrom:POS:type:absolute-size:SHA256(REF>ALT)[:8]`, which distinguish different same-position, same-size alleles. Rows marked `recovered` are no longer missed by the indicated build; `newly-missed` and `still-missed` are its complete Manta-only set.

| Panel | Build | Strict misses | New vs v36 | Recovered | Location misses | New vs v36 | Recovered |
|---|---|---|---|---|---|---|---|
| chr19 | svx-v36 | 16 | 0 | 0 | 35 | 0 | 0 |
| chr19 | multik-pool-v2 | 20 | 6 | 2 | 39 | 5 | 1 |
| chr19 | multik-stable-v2 | 21 | 6 | 1 | 39 | 5 | 1 |
| chr20 | svx-v36 | 15 | 0 | 0 | 23 | 0 | 0 |
| chr20 | multik-pool-v2 | 10 | 0 | 5 | 17 | 0 | 6 |
| chr20 | multik-stable-v2 | 17 | 2 | 0 | 25 | 2 | 0 |

## Runtime, memory, and candidate growth

Timed by the panel’s existing `/usr/bin/time -v` wrapper. Wall seconds below sum the per-window process times (up to two workers); driver elapsed is lower. RSS is the maximum single caller process in KiB, not the sum of workers. Runs were on a shared, variably loaded machine: do not interpret small timing differences as optimizations. The final back-to-back off run is the more useful chr19 comparison than old cached v36 timing.

| Panel | Build | Sum caller wall s | Peak RSS KiB | Max haplotypes/locus | Graphs |
|---|---|---|---|---|---|
| chr19 | svx-v36 | 70.89 | 75644 | not instrumented | not instrumented |
| chr19 | multik-off-v2 | 60.41 | 74680 | 13 | 14000 |
| chr19 | multik-pool-v2 | 113.12 | 76268 | 24 | 41980 |
| chr19 | multik-stable-v2 | 88.11 | 76768 | 24 | 41980 |
| chr20 | svx-v36 | 31.04 | 70584 | not instrumented | not instrumented |
| chr20 | multik-pool-v2 | 30.99 | 70872 | 29 | 14599 |
| chr20 | multik-stable-v2 | 44.07 | 71588 | 29 | 14599 |

Observed pooled candidate maxima are 24 on chr19 and 29 on chr20, below the fixed 64 bound, versus 13 on the disabled chr19 run. The graph count is approximately three times baseline and runtime rises materially. No shared Cargo target was used, and no benchmark run approached ten minutes. No simulation or sv-harness synthetic run was needed; real NovaSeq panels were the priority.

## Recommendation

**Reject adoption; keep both variants branch-only.** Final pooled recall falls on chr19 (strict 106 to 98; location 117 to 107) with essentially unchanged precision; chr20 gains five strict and five location truth events but strict precision falls (91.18% to 90.24%). Stability reaches Manta-level location precision on chr19 (96.77%) by losing fifteen baseline location truth events; it still falls short of Manta’s held-out location precision and recall. Relative to pooled v2, stability removes six strict FP at the cost of two strict truth events on chr19, and three FP at the cost of ten truth events on chr20. It cannot reject graph artifacts without losing real alleles here.

The development losses are decisive, so whole chr19/chr20 runs were not justified under the requested panel-first rule. Both required real panels and both frozen ablations were nevertheless evaluated, including the negative held-out stability result. The useful findings are bounded pooling can generate missing repeat alleles, graph stability is not a reliable hard filter, and competition from SV-free or alternate representations remains a larger obstacle than graph path availability. No further parameter tuning, changed benchmark rules, or case-specific rescue was attempted.
