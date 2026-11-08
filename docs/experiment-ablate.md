# Matched-background counterfactual scoring (ablate)

Base: committed svx v36, `9b82975`. Branch: `t3/matched-background-ablation`.
Frozen implementation commit: `8e945a3`.
This experiment is isolated from the parent's uncommitted old `sv-caller` changes.

Archived report commit: `3871f8e`. This report is copied into the parent branch
for the research record; the rejected caller changes remain only on
`t3/matched-background-ablation`.

## Decision

Do not adopt the default competition rule. Compared with v36, whole chr19 loses one
truth event and removes two strict false calls; whole chr20 loses two truth events
and removes three strict false calls. Both strict and location precision rise on both
chromosomes, but recall falls on both. There are no newly recovered truth alleles.
The complete missed-Manta inventories are unchanged: whole chr19 still misses 37
Manta strict and 75 Manta location truth alleles; chr20 still misses 44 and 75.
This does not meet the existing rule requiring a recall improvement on both contigs,
or improved recall without a precision loss. Keep rejected default behavior on this
branch only. The mapping operation and event-specific annotations remain useful
diagnostics; they are not evidence for adopting an additional scalar filter.

The panels justified the frozen whole check because precision rose on both panels
while chr20 recall stayed unchanged. No threshold was changed after either panel.
All three whole-chromosome truth losses are 50–99 bp tandem-repeat deletions;
every insertion truth class is unchanged. See all class counts below.

## Hypothesis and frozen design

The previous jgt model discarded sample indels from the null backgrounds. Consequently,
likelihood from nearby variation could be credited to an SV or its absence. Here every
original assembly candidate (including v36's substitution-background combinations) offers
one additional competitor per aligned event: replace haplotype `[hs,he)` with reference
`[rs,re)`. All haplotype bases outside that interval survive exactly, including SNPs,
small insertions/deletions, and other structural events. Coordinates come from the same
`asm::events` alignment used to interpret that specific haplotype, never from direct
reference indexing into an indel-bearing path.

The unit of removal is v36's complete event. Nearby loss/gain components joined by
`events()` form one atomic complex replacement, so both components and their intervening
sequence are restored together. This does not claim to retain small differences *inside*
that atomic replacement. Shifted equivalent events use their own path's coordinates;
existing `Ev::same` equivalence (same signed net size within 90%, starts within 50 bp)
is unchanged. Multiple equivalent occurrences on the selected homologues are all removed
for the matched-null annotation.

New counterfactuals participate in the existing diploid pair selection and per-event
read competition. They are deduplicated by full sequence, added after the existing graph
candidate budget, and not recursively ablated into an exponential subset lattice.
Their event mappings are recomputed with the existing alignment. No new filtering rule,
support threshold, prior, size cutoff, benchmark setting, discovery trigger, or read
placement model is introduced. This is the single frozen structural rule; there is no
parameter sweep. Existing direct calls and MEI generation retain their scoring.

Two INFO annotations report natural-log margins for selected assembled events:

- `ABLL`: chosen penalized pair score minus the best competing pair with no equivalent
  event. This asks whether an event-free combination in the available pool competes.
- `ABMATCH`: sequence log likelihood of the chosen pair minus that of the same pair
  with only the event restored on both homologues. The prior is held fixed; other
  background edits remain. The exact matched pair is generated even if a synthetic
  background won selection. Unlike QUAL against the generic reference pair, this
  removes the likelihood contribution of variation outside the event from the contrast.

`--no-ablate` disables both competitors and annotations, including their VCF header
declarations, to reproduce v36. Annotation evidence alone will not be converted into a
new filter in this experiment.

## Literature and distinction

[Cooke et al., 2021, Octopus](https://doi.org/10.1038/s41587-021-00861-3)
supports evaluating candidate haplotypes in a Bayesian genotyping model. The
[GATK haplotype/allele likelihood description](https://gatk.broadinstitute.org/hc/en-us/articles/360036227632-Evaluating-the-evidence-for-haplotypes-and-variant-alleles-HaplotypeCaller-and-Mutect2)
describes read-to-haplotype likelihoods and allele-wise maximization. These support
retaining local haplotype context; neither is cited as proposing this experiment's
counterfactual SV-removal algorithm. Our extension is surgical event ablation through
the existing assembly alignment, offered as explicit competitors and an exact matched
diploid likelihood contrast. v36's quality/MAPQ emissions and ungapped placement remain
in use; this is not an implementation of either paper's full model.

## Validation and reproducibility

All 17 svx tests passed. Four new mapping tests cover neighboring SNPs and small indels on
both sides of insertions/deletions, a joined loss/gain replacement, equivalent shifted
repeat deletions, and retaining a second structural allele when removing the first.
`git diff --check` passed. `--no-ablate` produced byte-identical VCFs, headers included,
to cached v36 on `chr19_02.8M`, `chr19_30.8M`, and `chr19_53.5M`. Their respective SHA256s:

```text
6d17ecb2c68d34c0d102514a394d0f951a1c49143c6f3bb8887ad5ca74f9e871
cdb369fd4c1770e1244620a2d51dee0009b6ff51a45aac8a7c007314a3467764
997f79197499e0f6dfb9bca6d8dec655dceb710c307a84f7a5de8df71b765d28
```

Binary SHA256:

```text
ablate-v1 45cdbf1d3c7b58714d1e49caad6503bf1dca33a437708b0959d6ccf448e07d8c
svx-v36   08431acd16334fed06feee267156fc9e868c63dbf23289eb2c359ea0d34ac481
```

The binary is `/home/brentp/.t3/worktrees/sv-caller/t3-7fce19c3/target/release/svx`.
It was built only in this checkout's private `target`, with `CXX=clang++-18`,
`CC=clang-18`, `CARGO_TARGET_DIR=$PWD/target`, and `cargo build --release -p svx --offline`.
The workspace's sibling `wfa2lib-rs` dependency was temporarily resolved to
`/home/brentp/src/wfa2lib-rs` in `crates/sv-caller/Cargo.toml`; that local path edit and
Cargo's unrelated lockfile cleanup were restored before committing. To reproduce in
another worktree, resolve that sibling path locally before the following commands;
do not commit the local dependency-path adjustment.

```bash
export CARGO_TARGET_DIR="$PWD/target" CXX=clang++-18 CC=clang-18
cargo test -p svx --offline
cargo build --release -p svx --offline
sha256sum "$CARGO_TARGET_DIR/release/svx"
export UV_CACHE_DIR=/tmp/ablate-uv
root=/home/brentp/src/sv-caller
binary="$PWD/target/release/svx"
uv run --no-project "$root/scripts/real-panel.py" call ablate-v1 "$binary" --contigs chr19 --sets 4 --workers 2
uv run --no-project "$root/scripts/real-panel.py" score ablate-v1 --contigs chr19 --sets 4 --workers 2
uv run --no-project "$root/scripts/real-panel.py" funnel ablate-v1 --contigs chr19 --sets 4 --workers 2
uv run --no-project "$root/scripts/real-panel.py" call ablate-v1 "$binary" --contigs chr20 --wide --workers 2
uv run --no-project "$root/scripts/real-panel.py" score ablate-v1 --contigs chr20 --wide --workers 2
uv run --no-project "$root/scripts/real-panel.py" funnel ablate-v1 --contigs chr20 --wide --workers 2
uv run --no-project "$root/scripts/real-panel.py" compare svx-v36 ablate-v1 --contigs chr19 --sets 4 --workers 2
uv run --no-project "$root/scripts/real-panel.py" call ablate-off "$binary" --contigs chr19 --sets 4 --only chr19_02.8M,chr19_30.8M,chr19_53.5M --workers 2 -- --no-ablate
```

`real-panel.py` was always invoked from the parent by absolute path so its ROOT,
GIAB input, slices, and baseline/Manta caches stayed correct. Actual panel counts
were 33 chr19 windows and 18 chr20 windows. All calls use identical recovered-MQ
NovaSeq slices and library settings (`380`, `164.5686`, `151`), with two workers at
most. No harness simulation was run. The rule was frozen before inspecting chr20;
held-out truth-ID tables below are mechanical inventories, not inputs to tuning.

Strict evaluation is the unchanged raw Truvari GIAB lane (`SKIP_REFINE=1`, 0.7
size/sequence similarity, truth >=50 bp, comparison >=30 bp, `--pick ac`, 2 kb
distance, 5 kb chunks, `--dup-to-ins`, `-B -1`). Location evaluation is exactly
the parent `scripts/sv-funnel.py`, using full VCFs including filtered and BRK records.
Precision always uses TP-comp/(TP-comp+FP); TP-base can differ from TP-comp.
Raw Truvari and funnel recall denominators differ because the funnel inventories
all sequence-length-qualified truth records while Truvari applies its benchmark
scope. Both denominators are stated below; no records or rules were changed.

Truth VCF IDs are all `.`. To disambiguate alleles at the same coordinate, the
inventories use `CHROM:POS:TYPE:absolute-length-change:HASH`, where HASH is the first
10 hex digits of SHA256(`REF + ">" + ALT`). Exact VCF allele keys, not these shortened
labels, were used for all set comparisons. Funnel class denominators include its
additional truth records; strict recall denominators come from TP-base+FN.

Artifact root: `/home/brentp/src/sv-caller/.sv-harness/realpanel`:

- `calls/ablate-v1/`: raw panel VCFs, per-window `/usr/bin/time -v` logs, command and checksum.
- `calls/ablate-off/`: three disable-flag checks.
- `scores/ablate-v1.chr19.sets4/` and `scores/ablate-v1.chr20.wide/`: raw benches and funnels.
- `scores/.ablate-v1.chr19.sets4/` and `scores/.ablate-v1.chr20.wide/`: merged all-filter VCFs.
- `whole/ablate-v1.chr{19,20}.vcf{,.gz}` and `.log`: frozen whole-chromosome calls and time/RSS.
- `whole/eval-ablate-v1-chr{19,20}/`: whole raw benches and funnel JSON/TSV/text.

Scratch analysis and diagnostics are in `/tmp/ablate-artifacts/`; this file contains
the results needed to review the experiment even after scratch files disappear.

Whole-chromosome commands (use a fresh unique label for a rerun; the committed rule
is unchanged between panel and whole evaluations):

```bash
whole="$root/.sv-harness/realpanel/whole"
ref=/media/brentp/transcend/workspace/hg002-30x/hs38DH.fa
for c in chr19 chr20; do
  /usr/bin/time -v "$binary" call --bam "$whole/$c.bam" --reference "$ref" \
    --out "$whole/ablate-v1.$c.vcf" --insert-median 380 --insert-sigma 164.5686 \
    --read-length 151 --sample HG002 > "$whole/ablate-v1.$c.log" 2>&1
  bcftools sort -Oz -o "$whole/ablate-v1.$c.vcf.gz" "$whole/ablate-v1.$c.vcf"
  bcftools index -ft "$whole/ablate-v1.$c.vcf.gz"
  SKIP_REFINE=1 PATH="$root/.sv-harness/novaseq/venv/bin:$PATH" \
    bash "$root/scripts/benchmark-real-svs.sh" "$ref" \
    "$root/data/giab/HG002_GRCh38_v5.0q_stvar.vcf.gz" "$whole/bench${c#chr}.bed" \
    "$whole/ablate-v1.$c.vcf.gz" "$whole/eval-ablate-v1-$c" 1
  uv run --no-project "$root/scripts/sv-funnel.py" \
    --bench "$whole/eval-ablate-v1-$c/bench" \
    --truth "$whole/eval-ablate-v1-$c/truth.no-star.vcf.gz" \
    --bed "$whole/bench${c#chr}.bed" --calls "$whole/ablate-v1.$c.vcf.gz" \
    --json "$whole/eval-ablate-v1-$c/funnel.json" --rows "$whole/eval-ablate-v1-$c/funnel.tsv"
done
```

Actual whole callers ran concurrently, one per chromosome, never more than two.
Each finished in under three minutes; no run was killed. The panels' elapsed wall
times were 55.7 s (chr19) and 21.0 s (chr20), excluding scoring. Runtime tables below
sum individual caller times, which differ from elapsed panel time with two workers.
Baseline panel times are cached, not a simultaneous paired performance experiment;
shared machine contention prevents a precise slowdown estimate. Prior documentation
reports whole v36 chr19 at 95 s / 544 MB, but its original time log is unavailable
under the provided whole baseline names. The new whole logs provide exact current
runtime/RSS measurements below (MiB = 1024 KiB).

## Causal diagnostics, gains and failures

The core-filtered chr19 panel removes exactly two PASS alleles, adding none. Raw slice
differences near padded window edges do not count as scored gains/losses. Whole chr19
adds one PASS exact allele and removes four; one addition/removal is a representation
shift of the same 748 bp deletion, leaving its truth match unchanged. Whole chr20
removes seven exact PASS alleles and adds none. Scored FP changes are shown separately
below because out-of-scope alleles and representation changes are not equivalent to
precision changes.

**Real benefit, missed background.** At the chr19 panel false deletion at 54,096,429
(142 bp), the 617 bp window originally offers seven paths and chooses reference plus
deletion (pair score -873.937, reference -954.6). Ablation adds two event-free
backgrounds of lengths 617 and 601 bp. The second retains a 16 bp background length
change; the equal-length path is also distinct from the reference. The new pair is
background 7 homozygous (-838.091); deletion plus that same background is -849.219,
11.128 nats worse. This is the intended separation of the SV from its associated
background: the call disappears without any new filter. v36 had SUPPORT 5, REFR 10,
QUAL 350.3 and BRIDGE 11 at this false deletion.

**Recall failure, competition in support rather than pair selection.** The chr19
78 bp TR deletion truth at 38,123,801 is represented by a call at 38,123,837. Before
and after ablation the identical winning pair (5,6) scores -1228.115 in the 886 bp
window. The existing event-free haplotype 6 is 885 bp, already retaining a sample
small indel. Four new backgrounds increase the pool from 7 to 11. The best no-event
pair (6,10) scores -1247.475, only 19.360 nats behind. `ABLL=ABMATCH=19.360`, while
generic-reference QUAL remains capped at 999 (generic-reference pair -1931.5).
The added non-carriers nevertheless steal per-read maxima: SUPPORT 7 to 3, REFR
unchanged at 14, SPAN 6,2 to 3,2, BRIDGE unchanged at 6. Existing filters then change
PASS to `LowSupport;LowAlleleFraction`. Thus the selected pair still supports the
SV, but the all-candidate read support competition removes it. This directly exposes
background likelihood lending, and also shows why adding null competitors alone
does not provide coherent event-level read support.

These two diagnostics were rerun with each absolute binary, the same slice and library
flags as the panel, and `SVX_DEBUG=38123801` on `chr19_37.8M`, or
`SVX_DEBUG=54096429` on `chr19_53.5M`. Logs and VCFs are in
`/tmp/ablate-artifacts/debug-{v36,ablate}-{38123801,54096429}.{log,vcf}`.
No held-out locus was used to modify the frozen rule or to formulate another filter.

**Annotation signal, no justified scalar rule.** All annotated scored true *and* false
calls have positive `ABMATCH`. Whole chr19 false calls have median 106.942 nats and
minimum 38.903; true calls have median 185.428 and minimum 6.810. Whole chr20 false
calls have median 162.507 and minimum 57.021; true calls median 221.135 and minimum
37.794. These overlap strongly. A principled positive-increment check would remove
none of the remaining annotated false calls; a stronger cutoff would be unsupported
parameter tuning. No such filter was attempted. Nonassembled direct/MEI calls have
no ablation annotation and would need an independently specified model.

**Limits.** Synthetic backgrounds do not prove the removed event is absent; they
are hypotheses in the same ungapped emission model that saturated at the MAPQ floor
in qll and jgt. They can preserve an erroneous background. The event partition and
50 bp shifted-equivalence rule are inherited, not redefined. Atomic complex events
do not distinguish independent variation embedded inside their replacement interval.
Single-event counterfactuals do not enumerate all subsets of three or more SVs, though
the selected-pair annotation always constructs its exact event-free matched pair.
No graph discovery, missing alleles, remote mates, or long-repeat copy number are
improved. Event support still uses the original all-haplotype maximum, which the
observed true-deletion loss identifies as an unresolved limitation.

## Results and mechanical inventories

Every table compares identical slices or whole BAMs against cached `svx-v36` and
Manta. Strict counts are raw Truvari, location counts are the unmodified funnel.
Manta IDs are listed for both definitions, with their v36 and ablate funnel states.
Held-out inventories were generated only after the implementation was frozen.

### chr19.sets4

| Build | Strict TP-base / truth (recall) | Strict TP-comp | Strict FP | Strict precision | Location found / truth (recall) | Location TP-comp | Location FP | Location precision |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| svx-v36 | 106/566 (18.73%) | 93 | 10 | 90.29% | 117/570 (20.53%) | 96 | 7 | 93.20% |
| ablate-v1 | 105/566 (18.55%) | 92 | 9 | 91.09% | 116/570 (20.35%) | 95 | 6 | 94.06% |
| manta | 77/566 (13.60%) | 72 | 8 | 90.00% | 104/570 (18.25%) | 90 | 3 | 96.77% |

| Funnel category | v36 | ablate | Manta |
| --- | --- | --- | --- |
| filtered:LowSupport | 177 | 178 | 0 |
| filtered:MaxDepth | 0 | 0 | 3 |
| filtered:MaxMQ0Frac | 0 | 0 | 1 |
| filtered:SampleFT | 0 | 0 | 14 |
| filtered:Small | 5 | 5 | 0 |
| filtered:Unbridged | 10 | 10 | 0 |
| ins-location | 11 | 11 | 27 |
| no-allele | 25 | 24 | 0 |
| none | 179 | 180 | 442 |
| one-end | 44 | 45 | 0 |
| strict | 106 | 105 | 77 |
| wrong-length | 5 | 5 | 2 |
| wrong-type | 8 | 7 | 4 |

| Truth class | Funnel n | v36 strict | ablate strict | Manta strict | Gain | Loss | v36 loc | ablate loc | Manta loc |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DEL     1k+    TR | 1 | 1 | 1 | 1 | 0 | 0 | 1 | 1 | 1 |
| DEL     1k+ nonTR | 18 | 12 | 12 | 9 | 0 | 0 | 12 | 12 | 9 |
| DEL   50-99    TR | 77 | 27 | 26 | 13 | 0 | 1 | 27 | 26 | 13 |
| DEL   50-99 nonTR | 9 | 5 | 5 | 4 | 0 | 0 | 5 | 5 | 4 |
| DEL 100-299    TR | 51 | 7 | 7 | 6 | 0 | 0 | 7 | 7 | 6 |
| DEL 100-299 nonTR | 20 | 12 | 12 | 11 | 0 | 0 | 12 | 12 | 11 |
| DEL 300-999    TR | 11 | 2 | 2 | 2 | 0 | 0 | 2 | 2 | 2 |
| DEL 300-999 nonTR | 15 | 10 | 10 | 10 | 0 | 0 | 10 | 10 | 10 |
| INS     1k+    TR | 38 | 0 | 0 | 0 | 0 | 0 | 3 | 3 | 4 |
| INS     1k+ nonTR | 38 | 2 | 2 | 1 | 0 | 0 | 4 | 4 | 5 |
| INS   50-99    TR | 69 | 5 | 5 | 7 | 0 | 0 | 6 | 6 | 9 |
| INS   50-99 nonTR | 7 | 5 | 5 | 5 | 0 | 0 | 5 | 5 | 5 |
| INS 100-299    TR | 83 | 5 | 5 | 6 | 0 | 0 | 5 | 5 | 9 |
| INS 100-299 nonTR | 20 | 4 | 4 | 0 | 0 | 0 | 4 | 4 | 5 |
| INS 300-999    TR | 61 | 0 | 0 | 0 | 0 | 0 | 5 | 5 | 7 |
| INS 300-999 nonTR | 52 | 9 | 9 | 2 | 0 | 0 | 9 | 9 | 4 |

| Strict FP call class (TR not inferred) | v36 FP | ablate FP | Manta FP | FP exact keys added vs v36 | FP exact keys removed vs v36 |
| --- | --- | --- | --- | --- | --- |
| DEL 100-299 | 3 | 2 | 1 | 0 | 1 |
| DEL 1k+ | 0 | 0 | 1 | 0 | 0 |
| DEL 300-999 | 2 | 2 | 1 | 0 | 0 |
| DEL 50-99 | 2 | 2 | 0 | 0 | 0 |
| INS 1k+ | 1 | 1 | 1 | 0 | 0 |
| INS 300-999 | 0 | 0 | 1 | 0 | 0 |
| INS 50-99 | 2 | 2 | 3 | 0 | 0 |

**Manta-found truth IDs missed by ablate, strict: 16; v36 missed 16. Newly missed 0, recovered 0.**

| Truth key (VCF ID is `.`) | v36 funnel | ablate funnel | Change vs v36 |
| --- | --- | --- | --- |
| chr19:1612551:DEL:356:07227cea5d | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:3444079:DEL:142:59c758dd29 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:6987452:DEL:329:6fb75371e2 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:6991970:INS:96:1134a25fa1 | ins-location | ins-location | still missed |
| chr19:22895243:DEL:51:7d0ea88792 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:32596479:INS:485:4d43c089dd | none | none | still missed |
| chr19:37789442:INS:1092:cbd2a8151d | none | none | still missed |
| chr19:39898333:DEL:544:d5a3823777 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:43679333:INS:601:228fae0e1e | none | none | still missed |
| chr19:43798137:INS:100:b86baa4760 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:43798184:INS:75:83e0176825 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:48342289:DEL:53:bb035eb0ef | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:50184647:INS:74:29f8b013c5 | filtered:Unbridged | filtered:Unbridged | still missed |
| chr19:52732364:DEL:208:01d0f18f1e | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:55998708:INS:76:12327e7a20 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:56098636:DEL:77:481c6214c0 | filtered:LowSupport | filtered:LowSupport | still missed |

All truth gains/losses vs v36, strict: +0 / -1.

| Changed truth ID | v36 funnel | ablate funnel |
| --- | --- | --- |
| chr19:38123801:DEL:78:2a42b12846 | strict | filtered:LowSupport |

**Manta-found truth IDs missed by ablate, location: 35; v36 missed 35. Newly missed 0, recovered 0.**

| Truth key (VCF ID is `.`) | v36 funnel | ablate funnel | Change vs v36 |
| --- | --- | --- | --- |
| chr19:1612551:DEL:356:07227cea5d | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:3444079:DEL:142:59c758dd29 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:4511479:INS:99:0a92a0868d | wrong-type | wrong-type | still missed |
| chr19:4511725:INS:198:c991928231 | wrong-type | wrong-type | still missed |
| chr19:4965573:INS:166:d345eb3094 | one-end | one-end | still missed |
| chr19:5131563:INS:328:7e09d6d7d8 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:5131575:INS:331:0cc4b452b6 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:6987452:DEL:329:6fb75371e2 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:7061735:INS:187:4a97df9edc | none | none | still missed |
| chr19:7061804:INS:801:5f25578288 | none | none | still missed |
| chr19:7061870:INS:561:fe99d0d7b0 | none | none | still missed |
| chr19:8621707:INS:7373:1b2f283589 | none | none | still missed |
| chr19:8621707:INS:7373:4e9e375d67 | none | none | still missed |
| chr19:10715007:INS:136:ed6243daea | none | none | still missed |
| chr19:22895243:DEL:51:7d0ea88792 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:23753136:INS:464:c23ca20518 | one-end | one-end | still missed |
| chr19:23973284:INS:2061:5ab19554c7 | none | none | still missed |
| chr19:23973284:INS:2058:cdb3503e99 | none | none | still missed |
| chr19:32596479:INS:485:4d43c089dd | none | none | still missed |
| chr19:33458800:INS:939:1cc145791e | filtered:Unbridged | filtered:Unbridged | still missed |
| chr19:33458800:INS:941:a4282a4f5c | filtered:Unbridged | filtered:Unbridged | still missed |
| chr19:37789442:INS:1092:cbd2a8151d | none | none | still missed |
| chr19:39898333:DEL:544:d5a3823777 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:41510088:INS:455:1434406cbe | filtered:Unbridged | filtered:Unbridged | still missed |
| chr19:41803755:INS:165:6ce5667821 | none | none | still missed |
| chr19:43679333:INS:601:228fae0e1e | none | none | still missed |
| chr19:43798137:INS:100:b86baa4760 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:43798184:INS:75:83e0176825 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:48342289:DEL:53:bb035eb0ef | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:48824223:INS:203:965dff1d99 | none | none | still missed |
| chr19:50184647:INS:74:29f8b013c5 | filtered:Unbridged | filtered:Unbridged | still missed |
| chr19:52732364:DEL:208:01d0f18f1e | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:55931716:INS:135:9cbf1fb0ba | one-end | one-end | still missed |
| chr19:55998708:INS:76:12327e7a20 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:56098636:DEL:77:481c6214c0 | filtered:LowSupport | filtered:LowSupport | still missed |

All truth gains/losses vs v36, location: +0 / -1.

| Changed truth ID | v36 funnel | ablate funnel |
| --- | --- | --- |
| chr19:38123801:DEL:78:2a42b12846 | strict | filtered:LowSupport |

**Changed-call diagnostics:** 3124 exact alleles shared; 68 have changed existing fields; 10 new and 50 absent alleles. PASS exact alleles +0 / -2. Changed fields: {"BRIDGE": 5, "FILTER": 11, "GAPR": 49, "GT:GQ:AD": 54, "PE": 1, "QUAL": 11, "REFR": 10, "SPAN": 22, "SR": 1, "SUPPORT": 48, "UNEXP": 13}.

| PASS changed key | v36 filter | ablate filter | ABLL | ABMATCH |
| --- | --- | --- | --- | --- |
| chr19:38123837:DEL:78:d1fd8ea927 | PASS | LowSupport;LowAlleleFraction | 19.36 | 19.36 |
| chr19:54096429:DEL:142:af1b4a693e | PASS | absent | — | — |

| Scored calls | Annotation | Annotated | Total | Minimum | Median | <=0 |
| --- | --- | --- | --- | --- | --- | --- |
| tp-comp | ABLL | 72 | 92 | 6.810 | 156.723 | 0 |
| tp-comp | ABMATCH | 72 | 92 | 6.810 | 168.720 | 0 |
| fp | ABLL | 7 | 9 | 41.739 | 70.911 | 0 |
| fp | ABMATCH | 7 | 9 | 41.739 | 95.729 | 0 |

### chr20.wide

| Build | Strict TP-base / truth (recall) | Strict TP-comp | Strict FP | Strict precision | Location found / truth (recall) | Location TP-comp | Location FP | Location precision |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| svx-v36 | 33/160 (20.62%) | 31 | 3 | 91.18% | 34/161 (21.12%) | 31 | 3 | 91.18% |
| ablate-v1 | 33/160 (20.62%) | 31 | 2 | 93.94% | 34/161 (21.12%) | 31 | 2 | 93.94% |
| manta | 35/160 (21.88%) | 30 | 1 | 96.77% | 43/161 (26.71%) | 37 | 0 | 100.00% |

| Funnel category | v36 | ablate | Manta |
| --- | --- | --- | --- |
| filtered:LowSupport | 40 | 38 | 0 |
| filtered:MaxDepth | 0 | 0 | 1 |
| filtered:MinQUAL | 0 | 0 | 1 |
| filtered:SampleFT | 0 | 0 | 6 |
| filtered:Small | 3 | 3 | 0 |
| filtered:Unbridged | 12 | 12 | 0 |
| ins-location | 1 | 1 | 8 |
| no-allele | 9 | 9 | 0 |
| none | 47 | 45 | 107 |
| one-end | 10 | 14 | 0 |
| strict | 33 | 33 | 35 |
| wrong-type | 6 | 6 | 3 |

| Truth class | Funnel n | v36 strict | ablate strict | Manta strict | Gain | Loss | v36 loc | ablate loc | Manta loc |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DEL     1k+ nonTR | 7 | 5 | 5 | 5 | 0 | 0 | 5 | 5 | 5 |
| DEL   50-99    TR | 15 | 7 | 7 | 5 | 0 | 0 | 7 | 7 | 5 |
| DEL   50-99 nonTR | 2 | 1 | 1 | 2 | 0 | 0 | 1 | 1 | 2 |
| DEL 100-299    TR | 9 | 2 | 2 | 2 | 0 | 0 | 2 | 2 | 2 |
| DEL 100-299 nonTR | 3 | 2 | 2 | 1 | 0 | 0 | 2 | 2 | 1 |
| DEL 300-999    TR | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| DEL 300-999 nonTR | 5 | 3 | 3 | 4 | 0 | 0 | 3 | 3 | 4 |
| INS     1k+    TR | 12 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 |
| INS     1k+ nonTR | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| INS   50-99    TR | 25 | 4 | 4 | 4 | 0 | 0 | 4 | 4 | 4 |
| INS   50-99 nonTR | 4 | 2 | 2 | 2 | 0 | 0 | 2 | 2 | 2 |
| INS 100-299    TR | 33 | 0 | 0 | 3 | 0 | 0 | 1 | 1 | 8 |
| INS 100-299 nonTR | 7 | 4 | 4 | 2 | 0 | 0 | 4 | 4 | 2 |
| INS 300-999    TR | 28 | 1 | 1 | 4 | 0 | 0 | 1 | 1 | 5 |
| INS 300-999 nonTR | 7 | 2 | 2 | 1 | 0 | 0 | 2 | 2 | 1 |

| Strict FP call class (TR not inferred) | v36 FP | ablate FP | Manta FP | FP exact keys added vs v36 | FP exact keys removed vs v36 |
| --- | --- | --- | --- | --- | --- |
| DEL 300-999 | 1 | 0 | 0 | 0 | 1 |
| DEL 50-99 | 2 | 2 | 0 | 0 | 0 |
| INS 50-99 | 0 | 0 | 1 | 0 | 0 |

**Manta-found truth IDs missed by ablate, strict: 15; v36 missed 15. Newly missed 0, recovered 0.**

| Truth key (VCF ID is `.`) | v36 funnel | ablate funnel | Change vs v36 |
| --- | --- | --- | --- |
| chr20:4811224:INS:62:58a783b127 | filtered:Small | filtered:Small | still missed |
| chr20:18675822:INS:370:3dcf58da30 | filtered:LowSupport | one-end | still missed |
| chr20:18675842:INS:330:3c87bc948e | filtered:LowSupport | one-end | still missed |
| chr20:19154873:DEL:53:18b23cf7e9 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:32739555:DEL:672:b9b561c407 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:43696486:INS:505:2769e6e476 | one-end | one-end | still missed |
| chr20:53913277:INS:72:26a89960ec | filtered:Small | filtered:Small | still missed |
| chr20:57190356:DEL:72:7e5684f327 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:57781073:INS:60:ed309296c2 | none | none | still missed |
| chr20:57886254:INS:73:c7b231cca2 | no-allele | no-allele | still missed |
| chr20:60764341:INS:184:f43eeb02ad | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:60764341:INS:180:a27b891436 | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:61337298:INS:298:269a933f65 | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:61337300:INS:313:5ca9fbcf9b | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:61383629:INS:304:54101457b0 | one-end | one-end | still missed |

All truth gains/losses vs v36, strict: +0 / -0.

**Manta-found truth IDs missed by ablate, location: 23; v36 missed 23. Newly missed 0, recovered 0.**

| Truth key (VCF ID is `.`) | v36 funnel | ablate funnel | Change vs v36 |
| --- | --- | --- | --- |
| chr20:4811224:INS:62:58a783b127 | filtered:Small | filtered:Small | still missed |
| chr20:18675822:INS:370:3dcf58da30 | filtered:LowSupport | one-end | still missed |
| chr20:18675842:INS:330:3c87bc948e | filtered:LowSupport | one-end | still missed |
| chr20:18695427:INS:199:1dbb5e6ed6 | none | none | still missed |
| chr20:19154873:DEL:53:18b23cf7e9 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:22882762:INS:163:b1506e6bea | no-allele | no-allele | still missed |
| chr20:22882762:INS:167:f829477ac1 | no-allele | no-allele | still missed |
| chr20:25601603:INS:876:d60e0ae727 | one-end | one-end | still missed |
| chr20:32739555:DEL:672:b9b561c407 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:43696486:INS:505:2769e6e476 | one-end | one-end | still missed |
| chr20:50258483:INS:204:2690cf622e | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:50258483:INS:188:64fc524f1e | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:53913277:INS:72:26a89960ec | filtered:Small | filtered:Small | still missed |
| chr20:57190356:DEL:72:7e5684f327 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:57781073:INS:60:ed309296c2 | none | none | still missed |
| chr20:57886254:INS:73:c7b231cca2 | no-allele | no-allele | still missed |
| chr20:57974891:INS:1150:6f31071303 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:57974891:INS:1135:fe105b2e94 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:60764341:INS:184:f43eeb02ad | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:60764341:INS:180:a27b891436 | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:61337298:INS:298:269a933f65 | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:61337300:INS:313:5ca9fbcf9b | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:61383629:INS:304:54101457b0 | one-end | one-end | still missed |

All truth gains/losses vs v36, location: +0 / -0.

**Changed-call diagnostics:** 962 exact alleles shared; 19 have changed existing fields; 2 new and 17 absent alleles. PASS exact alleles +0 / -2. Changed fields: {"BRIDGE": 1, "FILTER": 1, "GAPR": 10, "GT:GQ:AD": 12, "QUAL": 3, "REFR": 3, "SPAN": 1, "SUPPORT": 10, "UNEXP": 6}.

| Scored calls | Annotation | Annotated | Total | Minimum | Median | <=0 |
| --- | --- | --- | --- | --- | --- | --- |
| tp-comp | ABLL | 26 | 31 | 42.684 | 198.659 | 0 |
| tp-comp | ABMATCH | 26 | 31 | 60.942 | 214.104 | 0 |
| fp | ABLL | 2 | 2 | 240.012 | 305.320 | 0 |
| fp | ABMATCH | 2 | 2 | 235.867 | 303.247 | 0 |

### whole.chr19

| Build | Strict TP-base / truth (recall) | Strict TP-comp | Strict FP | Strict precision | Location found / truth (recall) | Location TP-comp | Location FP | Location precision |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| svx-v36 | 177/982 (18.02%) | 164 | 26 | 86.32% | 195/986 (19.78%) | 169 | 21 | 88.95% |
| ablate-v1 | 176/982 (17.92%) | 163 | 24 | 87.17% | 194/986 (19.68%) | 168 | 19 | 89.84% |
| manta | 138/982 (14.05%) | 130 | 16 | 89.04% | 191/986 (19.37%) | 154 | 9 | 94.48% |

| Funnel category | v36 | ablate | Manta |
| --- | --- | --- | --- |
| filtered:LowSupport | 306 | 308 | 0 |
| filtered:MaxDepth | 0 | 0 | 10 |
| filtered:MaxMQ0Frac | 0 | 0 | 1 |
| filtered:SampleFT | 0 | 0 | 22 |
| filtered:Small | 8 | 8 | 0 |
| filtered:Unbridged | 11 | 11 | 0 |
| ins-location | 18 | 18 | 53 |
| no-allele | 42 | 48 | 0 |
| none | 315 | 310 | 733 |
| one-end | 63 | 64 | 0 |
| strict | 177 | 176 | 138 |
| wrong-length | 19 | 18 | 13 |
| wrong-type | 26 | 24 | 15 |

| Truth class | Funnel n | v36 strict | ablate strict | Manta strict | Gain | Loss | v36 loc | ablate loc | Manta loc |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DEL     1k+    TR | 1 | 1 | 1 | 1 | 0 | 0 | 1 | 1 | 1 |
| DEL     1k+ nonTR | 34 | 24 | 24 | 15 | 0 | 0 | 24 | 24 | 15 |
| DEL   50-99    TR | 123 | 40 | 39 | 25 | 0 | 1 | 40 | 39 | 25 |
| DEL   50-99 nonTR | 18 | 7 | 7 | 6 | 0 | 0 | 7 | 7 | 6 |
| DEL 100-299    TR | 89 | 13 | 13 | 12 | 0 | 0 | 13 | 13 | 12 |
| DEL 100-299 nonTR | 30 | 16 | 16 | 15 | 0 | 0 | 16 | 16 | 15 |
| DEL 300-999    TR | 25 | 4 | 4 | 2 | 0 | 0 | 4 | 4 | 2 |
| DEL 300-999 nonTR | 31 | 21 | 21 | 20 | 0 | 0 | 21 | 21 | 20 |
| INS     1k+    TR | 65 | 0 | 0 | 0 | 0 | 0 | 3 | 3 | 6 |
| INS     1k+ nonTR | 49 | 2 | 2 | 2 | 0 | 0 | 4 | 4 | 8 |
| INS   50-99    TR | 138 | 16 | 16 | 14 | 0 | 0 | 17 | 17 | 20 |
| INS   50-99 nonTR | 24 | 10 | 10 | 14 | 0 | 0 | 10 | 10 | 16 |
| INS 100-299    TR | 157 | 8 | 8 | 10 | 0 | 0 | 12 | 12 | 16 |
| INS 100-299 nonTR | 24 | 4 | 4 | 0 | 0 | 0 | 4 | 4 | 6 |
| INS 300-999    TR | 103 | 0 | 0 | 0 | 0 | 0 | 8 | 8 | 14 |
| INS 300-999 nonTR | 74 | 11 | 11 | 2 | 0 | 0 | 11 | 11 | 9 |

| Strict FP call class (TR not inferred) | v36 FP | ablate FP | Manta FP | FP exact keys added vs v36 | FP exact keys removed vs v36 |
| --- | --- | --- | --- | --- | --- |
| DEL 100-299 | 8 | 6 | 3 | 0 | 2 |
| DEL 1k+ | 0 | 0 | 1 | 0 | 0 |
| DEL 300-999 | 6 | 6 | 2 | 0 | 0 |
| DEL 50-99 | 6 | 6 | 3 | 0 | 0 |
| INS 100-299 | 1 | 1 | 0 | 0 | 0 |
| INS 1k+ | 1 | 1 | 1 | 0 | 0 |
| INS 300-999 | 1 | 1 | 1 | 0 | 0 |
| INS 50-99 | 3 | 3 | 5 | 0 | 0 |

**Manta-found truth IDs missed by ablate, strict: 37; v36 missed 37. Newly missed 0, recovered 0.**

| Truth key (VCF ID is `.`) | v36 funnel | ablate funnel | Change vs v36 |
| --- | --- | --- | --- |
| chr19:350744:DEL:249:c6c789dd4e | wrong-length | wrong-length | still missed |
| chr19:837859:DEL:315:9882bafc9e | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:1612551:DEL:356:07227cea5d | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:3444079:DEL:142:59c758dd29 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:3820833:DEL:125:aa9ec5ad40 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:3866388:DEL:61:b1bb4fab71 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:4334809:INS:122:aeaf1d277a | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:4334816:INS:106:77b94a8af4 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:5761463:INS:155:44c66847bb | none | none | still missed |
| chr19:5850702:INS:2161:7260e5962e | none | none | still missed |
| chr19:5996252:INS:66:7d1fcc944c | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:6987452:DEL:329:6fb75371e2 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:6991970:INS:96:1134a25fa1 | ins-location | ins-location | still missed |
| chr19:7362011:DEL:72:f0b5a9cee9 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:9701671:DEL:102:e3e17496ae | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:14377333:DEL:67:26419acea5 | wrong-type | wrong-type | still missed |
| chr19:22895243:DEL:51:7d0ea88792 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:28747828:INS:73:8e2f848615 | filtered:Small | filtered:Small | still missed |
| chr19:32596479:INS:485:4d43c089dd | none | none | still missed |
| chr19:37789442:INS:1092:cbd2a8151d | none | none | still missed |
| chr19:38902484:DEL:82:2eb91bc350 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:39898333:DEL:544:d5a3823777 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:40920018:INS:66:61eb09bbfa | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:43679333:INS:601:228fae0e1e | none | none | still missed |
| chr19:43798137:INS:100:b86baa4760 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:43798184:INS:75:83e0176825 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:48342289:DEL:53:bb035eb0ef | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:49875293:DEL:72:0a067c3b53 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:50184647:INS:74:29f8b013c5 | filtered:Unbridged | filtered:Unbridged | still missed |
| chr19:52732364:DEL:208:01d0f18f1e | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:54999026:INS:50:d0dd2e6c41 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:55153755:INS:95:29e696596c | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:55998708:INS:76:12327e7a20 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:56098636:DEL:77:481c6214c0 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:58241164:INS:56:ece1856b4b | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:58241178:INS:57:87b675066e | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:58258467:DEL:105:c3f54fd50d | wrong-length | wrong-length | still missed |

All truth gains/losses vs v36, strict: +0 / -1.

| Changed truth ID | v36 funnel | ablate funnel |
| --- | --- | --- |
| chr19:38123801:DEL:78:2a42b12846 | strict | filtered:LowSupport |

**Manta-found truth IDs missed by ablate, location: 75; v36 missed 75. Newly missed 0, recovered 0.**

| Truth key (VCF ID is `.`) | v36 funnel | ablate funnel | Change vs v36 |
| --- | --- | --- | --- |
| chr19:350744:DEL:249:c6c789dd4e | wrong-length | wrong-length | still missed |
| chr19:835500:INS:413:f4a5a5b28c | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:835508:INS:609:35f7e27734 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:837859:DEL:315:9882bafc9e | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:1612551:DEL:356:07227cea5d | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:3444079:DEL:142:59c758dd29 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:3820833:DEL:125:aa9ec5ad40 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:3866388:DEL:61:b1bb4fab71 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:4334809:INS:122:aeaf1d277a | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:4334816:INS:106:77b94a8af4 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:4511479:INS:99:0a92a0868d | wrong-type | wrong-type | still missed |
| chr19:4511725:INS:198:c991928231 | wrong-type | wrong-type | still missed |
| chr19:4965573:INS:166:d345eb3094 | none | none | still missed |
| chr19:5131563:INS:328:7e09d6d7d8 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:5131575:INS:331:0cc4b452b6 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:5761463:INS:155:44c66847bb | none | none | still missed |
| chr19:5850702:INS:2161:7260e5962e | none | none | still missed |
| chr19:5996252:INS:66:7d1fcc944c | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:6987452:DEL:329:6fb75371e2 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:7061735:INS:187:4a97df9edc | none | none | still missed |
| chr19:7061804:INS:801:5f25578288 | none | none | still missed |
| chr19:7061870:INS:561:fe99d0d7b0 | none | none | still missed |
| chr19:7362011:DEL:72:f0b5a9cee9 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:8621707:INS:7373:1b2f283589 | none | none | still missed |
| chr19:8621707:INS:7373:4e9e375d67 | none | none | still missed |
| chr19:9701671:DEL:102:e3e17496ae | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:10715007:INS:136:ed6243daea | none | none | still missed |
| chr19:14377333:DEL:67:26419acea5 | wrong-type | wrong-type | still missed |
| chr19:16256442:INS:768:47e4c58319 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:17593635:INS:51:63092411da | none | none | still missed |
| chr19:17722272:INS:166:d0ae096bf8 | one-end | one-end | still missed |
| chr19:18116838:INS:353:e7eb907439 | one-end | one-end | still missed |
| chr19:18284518:INS:861:ae5ca2a751 | one-end | one-end | still missed |
| chr19:18689482:INS:498:33d487f974 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:22895243:DEL:51:7d0ea88792 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:23322941:INS:3025:47aef76fa4 | none | none | still missed |
| chr19:23322941:INS:3047:ac364a4c01 | none | none | still missed |
| chr19:23467268:INS:1762:79c8f5d86a | wrong-type | wrong-type | still missed |
| chr19:23467268:INS:1760:3dcbeb249b | wrong-type | wrong-type | still missed |
| chr19:23568277:INS:576:dd5dc56456 | no-allele | no-allele | still missed |
| chr19:23753136:INS:464:c23ca20518 | none | none | still missed |
| chr19:28747828:INS:73:8e2f848615 | filtered:Small | filtered:Small | still missed |
| chr19:32596479:INS:485:4d43c089dd | none | none | still missed |
| chr19:33458800:INS:939:1cc145791e | filtered:Unbridged | filtered:Unbridged | still missed |
| chr19:33458800:INS:941:a4282a4f5c | filtered:Unbridged | filtered:Unbridged | still missed |
| chr19:37789442:INS:1092:cbd2a8151d | none | none | still missed |
| chr19:38902484:DEL:82:2eb91bc350 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:39898333:DEL:544:d5a3823777 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:40920018:INS:66:61eb09bbfa | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:41510088:INS:455:1434406cbe | filtered:Unbridged | filtered:Unbridged | still missed |
| chr19:41803755:INS:165:6ce5667821 | none | none | still missed |
| chr19:43679333:INS:601:228fae0e1e | none | none | still missed |
| chr19:43798137:INS:100:b86baa4760 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:43798184:INS:75:83e0176825 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:48342289:DEL:53:bb035eb0ef | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:48824223:INS:203:965dff1d99 | none | none | still missed |
| chr19:49875293:DEL:72:0a067c3b53 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:50184647:INS:74:29f8b013c5 | filtered:Unbridged | filtered:Unbridged | still missed |
| chr19:52687533:INS:64:b786e53a37 | none | none | still missed |
| chr19:52687533:INS:65:11b820af6b | none | none | still missed |
| chr19:52720519:INS:74:62250138b0 | filtered:Small | filtered:Small | still missed |
| chr19:52732364:DEL:208:01d0f18f1e | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:52888406:INS:406:a4dad1581f | none | none | still missed |
| chr19:52919934:INS:86:1c8161d8fc | wrong-type | wrong-type | still missed |
| chr19:52919978:INS:198:170614ed7e | wrong-type | wrong-type | still missed |
| chr19:52920086:INS:452:b5614647cf | wrong-type | wrong-type | still missed |
| chr19:54999026:INS:50:d0dd2e6c41 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:55153755:INS:95:29e696596c | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:55153755:INS:95:7418152842 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:55931716:INS:135:9cbf1fb0ba | one-end | one-end | still missed |
| chr19:55998708:INS:76:12327e7a20 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:56098636:DEL:77:481c6214c0 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:58241164:INS:56:ece1856b4b | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:58241178:INS:57:87b675066e | filtered:LowSupport | filtered:LowSupport | still missed |
| chr19:58258467:DEL:105:c3f54fd50d | wrong-length | wrong-length | still missed |

All truth gains/losses vs v36, location: +0 / -1.

| Changed truth ID | v36 funnel | ablate funnel |
| --- | --- | --- |
| chr19:38123801:DEL:78:2a42b12846 | strict | filtered:LowSupport |

**Changed-call diagnostics:** 5235 exact alleles shared; 108 have changed existing fields; 18 new and 99 absent alleles. PASS exact alleles +1 / -4. Changed fields: {"BRIDGE": 8, "FILTER": 16, "GAPR": 69, "GT:GQ:AD": 80, "PE": 1, "QUAL": 25, "REFR": 18, "SPAN": 25, "SR": 1, "SUPPORT": 68, "UNEXP": 21}.

| PASS changed key | v36 filter | ablate filter | ABLL | ABMATCH |
| --- | --- | --- | --- | --- |
| chr19:950089:DEL:232:d5cb655ae7 | PASS | absent | — | — |
| chr19:2713556:DEL:748:e5c1299c82 | PASS | absent | — | — |
| chr19:2713577:DEL:748:bec907813e | absent | PASS | 37.106 | 47.106 |
| chr19:38123837:DEL:78:d1fd8ea927 | PASS | LowSupport;LowAlleleFraction | 19.36 | 19.36 |
| chr19:54096429:DEL:142:af1b4a693e | PASS | absent | — | — |

| Scored calls | Annotation | Annotated | Total | Minimum | Median | <=0 |
| --- | --- | --- | --- | --- | --- | --- |
| tp-comp | ABLL | 131 | 163 | 6.810 | 158.155 | 0 |
| tp-comp | ABMATCH | 131 | 163 | 6.810 | 185.428 | 0 |
| fp | ABLL | 17 | 24 | 2.594 | 82.613 | 0 |
| fp | ABMATCH | 17 | 24 | 38.903 | 106.942 | 0 |

### whole.chr20

| Build | Strict TP-base / truth (recall) | Strict TP-comp | Strict FP | Strict precision | Location found / truth (recall) | Location TP-comp | Location FP | Location precision |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| svx-v36 | 149/802 (18.58%) | 143 | 23 | 86.14% | 158/804 (19.65%) | 150 | 16 | 90.36% |
| ablate-v1 | 147/802 (18.33%) | 141 | 20 | 87.58% | 156/804 (19.40%) | 148 | 13 | 91.93% |
| manta | 136/802 (16.96%) | 123 | 9 | 93.18% | 170/804 (21.14%) | 143 | 3 | 97.95% |

| Funnel category | v36 | ablate | Manta |
| --- | --- | --- | --- |
| filtered:LowSupport | 249 | 247 | 0 |
| filtered:MaxDepth | 0 | 0 | 9 |
| filtered:MinQUAL | 0 | 0 | 6 |
| filtered:SampleFT | 0 | 0 | 18 |
| filtered:Small | 20 | 20 | 0 |
| filtered:Unbridged | 25 | 25 | 0 |
| ins-location | 9 | 9 | 34 |
| no-allele | 39 | 41 | 0 |
| none | 245 | 252 | 586 |
| one-end | 32 | 31 | 0 |
| strict | 149 | 147 | 136 |
| wrong-length | 11 | 9 | 7 |
| wrong-type | 25 | 23 | 8 |

| Truth class | Funnel n | v36 strict | ablate strict | Manta strict | Gain | Loss | v36 loc | ablate loc | Manta loc |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DEL     1k+    TR | 5 | 1 | 1 | 0 | 0 | 0 | 1 | 1 | 0 |
| DEL     1k+ nonTR | 17 | 14 | 14 | 9 | 0 | 0 | 14 | 14 | 9 |
| DEL   50-99    TR | 94 | 24 | 22 | 22 | 0 | 2 | 24 | 22 | 22 |
| DEL   50-99 nonTR | 21 | 13 | 13 | 14 | 0 | 0 | 13 | 13 | 14 |
| DEL 100-299    TR | 59 | 14 | 14 | 7 | 0 | 0 | 14 | 14 | 7 |
| DEL 100-299 nonTR | 14 | 7 | 7 | 8 | 0 | 0 | 7 | 7 | 8 |
| DEL 300-999    TR | 13 | 2 | 2 | 1 | 0 | 0 | 2 | 2 | 1 |
| DEL 300-999 nonTR | 33 | 25 | 25 | 21 | 0 | 0 | 25 | 25 | 21 |
| INS     1k+    TR | 49 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4 |
| INS     1k+ nonTR | 21 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5 |
| INS   50-99    TR | 101 | 12 | 12 | 16 | 0 | 0 | 12 | 12 | 20 |
| INS   50-99 nonTR | 23 | 7 | 7 | 7 | 0 | 0 | 8 | 8 | 8 |
| INS 100-299    TR | 170 | 8 | 8 | 14 | 0 | 0 | 12 | 12 | 24 |
| INS 100-299 nonTR | 23 | 10 | 10 | 7 | 0 | 0 | 11 | 11 | 7 |
| INS 300-999    TR | 134 | 5 | 5 | 9 | 0 | 0 | 7 | 7 | 18 |
| INS 300-999 nonTR | 27 | 7 | 7 | 1 | 0 | 0 | 8 | 8 | 2 |

| Strict FP call class (TR not inferred) | v36 FP | ablate FP | Manta FP | FP exact keys added vs v36 | FP exact keys removed vs v36 |
| --- | --- | --- | --- | --- | --- |
| DEL 100-299 | 4 | 4 | 1 | 0 | 0 |
| DEL 300-999 | 5 | 2 | 2 | 0 | 3 |
| DEL 50-99 | 6 | 6 | 0 | 0 | 0 |
| INS 100-299 | 3 | 3 | 4 | 0 | 0 |
| INS 1k+ | 1 | 1 | 0 | 0 | 0 |
| INS 300-999 | 1 | 1 | 0 | 0 | 0 |
| INS 50-99 | 3 | 3 | 2 | 0 | 0 |

**Manta-found truth IDs missed by ablate, strict: 44; v36 missed 44. Newly missed 0, recovered 0.**

| Truth key (VCF ID is `.`) | v36 funnel | ablate funnel | Change vs v36 |
| --- | --- | --- | --- |
| chr20:393038:DEL:123:2b9ba18b75 | wrong-length | wrong-length | still missed |
| chr20:2241044:DEL:83:5563422996 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:4482624:INS:65:f13ab619fa | none | none | still missed |
| chr20:4482624:INS:57:d2cedb1b01 | none | none | still missed |
| chr20:4811224:INS:62:58a783b127 | filtered:Small | filtered:Small | still missed |
| chr20:7719012:INS:296:16fa76881e | none | none | still missed |
| chr20:14619452:INS:98:ada348ee89 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:18675822:INS:370:3dcf58da30 | filtered:LowSupport | none | still missed |
| chr20:18675842:INS:330:3c87bc948e | filtered:LowSupport | none | still missed |
| chr20:19154873:DEL:53:18b23cf7e9 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:21046050:INS:225:e20f9696f8 | none | none | still missed |
| chr20:23314661:INS:109:17b5b1b3ca | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:31663045:INS:78:94860442cc | none | none | still missed |
| chr20:32739555:DEL:672:b9b561c407 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:35041058:INS:96:6b889787c8 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:38708340:DEL:70:4bba0093ca | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:38708354:DEL:64:95a50aa0f5 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:40558576:INS:136:f552bfbb3a | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:41257715:DEL:288:c4cf54331a | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:43696486:INS:505:2769e6e476 | one-end | one-end | still missed |
| chr20:45738910:DEL:84:a13e0d9ded | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:53415694:INS:183:73a4f3ed38 | none | none | still missed |
| chr20:53415694:INS:186:e7b5442a68 | none | none | still missed |
| chr20:53913277:INS:72:26a89960ec | filtered:Small | filtered:Small | still missed |
| chr20:55586281:INS:135:be43c55ffe | one-end | one-end | still missed |
| chr20:56388093:INS:61:dab64b5778 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:57190356:DEL:72:7e5684f327 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:57781073:INS:60:ed309296c2 | none | none | still missed |
| chr20:57886254:INS:73:c7b231cca2 | no-allele | no-allele | still missed |
| chr20:58695018:INS:551:0a5745740c | none | none | still missed |
| chr20:58695018:INS:546:50980bd216 | none | none | still missed |
| chr20:60314444:INS:751:822947afc9 | filtered:Small | filtered:Small | still missed |
| chr20:60439008:INS:76:ad0b8fcbe2 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:60764341:INS:184:f43eeb02ad | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:60764341:INS:180:a27b891436 | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:61337298:INS:298:269a933f65 | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:61337300:INS:313:5ca9fbcf9b | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:61383629:INS:304:54101457b0 | one-end | one-end | still missed |
| chr20:61546076:INS:147:d581f52942 | no-allele | no-allele | still missed |
| chr20:61620170:INS:80:42c68861f4 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:61653597:DEL:233:addd18afe6 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:62592939:INS:117:1debe62be3 | none | none | still missed |
| chr20:63220292:DEL:75:656d17ce9a | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:63445628:INS:61:c6a331f0dc | none | none | still missed |

All truth gains/losses vs v36, strict: +0 / -2.

**Manta-found truth IDs missed by ablate, location: 75; v36 missed 75. Newly missed 0, recovered 0.**

| Truth key (VCF ID is `.`) | v36 funnel | ablate funnel | Change vs v36 |
| --- | --- | --- | --- |
| chr20:393038:DEL:123:2b9ba18b75 | wrong-length | wrong-length | still missed |
| chr20:2241044:DEL:83:5563422996 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:4446660:INS:4808:a961fc3ac6 | none | none | still missed |
| chr20:4482624:INS:65:f13ab619fa | none | none | still missed |
| chr20:4482624:INS:57:d2cedb1b01 | none | none | still missed |
| chr20:4811224:INS:62:58a783b127 | filtered:Small | filtered:Small | still missed |
| chr20:7719012:INS:296:16fa76881e | none | none | still missed |
| chr20:14619452:INS:98:ada348ee89 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:18675822:INS:370:3dcf58da30 | filtered:LowSupport | none | still missed |
| chr20:18675842:INS:330:3c87bc948e | filtered:LowSupport | none | still missed |
| chr20:18695427:INS:199:1dbb5e6ed6 | none | none | still missed |
| chr20:19154873:DEL:53:18b23cf7e9 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:21046050:INS:225:e20f9696f8 | none | none | still missed |
| chr20:21121718:INS:1452:6eed864c3f | none | none | still missed |
| chr20:21721646:INS:443:ff2d80d3f3 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:21721646:INS:473:ca29fc54eb | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:22882762:INS:163:b1506e6bea | none | none | still missed |
| chr20:22882762:INS:167:f829477ac1 | none | none | still missed |
| chr20:23155579:INS:200:b6755a0cdb | none | none | still missed |
| chr20:23155579:INS:219:ef87906831 | none | none | still missed |
| chr20:23314661:INS:109:17b5b1b3ca | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:23765578:INS:79:5e08f3b9ed | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:25601603:INS:876:d60e0ae727 | one-end | one-end | still missed |
| chr20:31663045:INS:78:94860442cc | none | none | still missed |
| chr20:32739555:DEL:672:b9b561c407 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:35041058:INS:96:6b889787c8 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:38708340:DEL:70:4bba0093ca | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:38708354:DEL:64:95a50aa0f5 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:39089363:INS:1313:419d846597 | none | none | still missed |
| chr20:39089363:INS:1396:bde3034a71 | none | none | still missed |
| chr20:40558576:INS:136:f552bfbb3a | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:41257715:DEL:288:c4cf54331a | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:43696486:INS:505:2769e6e476 | one-end | one-end | still missed |
| chr20:44025526:INS:1777:60a25795f3 | none | none | still missed |
| chr20:45738910:DEL:84:a13e0d9ded | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:53415694:INS:183:73a4f3ed38 | none | none | still missed |
| chr20:53415694:INS:186:e7b5442a68 | none | none | still missed |
| chr20:53913277:INS:72:26a89960ec | filtered:Small | filtered:Small | still missed |
| chr20:55586281:INS:135:be43c55ffe | one-end | one-end | still missed |
| chr20:56284359:INS:2600:a5cc3256c4 | one-end | one-end | still missed |
| chr20:56284359:INS:2705:dd1ad3fed3 | one-end | one-end | still missed |
| chr20:56388093:INS:61:dab64b5778 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:57190356:DEL:72:7e5684f327 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:57781073:INS:60:ed309296c2 | none | none | still missed |
| chr20:57886254:INS:73:c7b231cca2 | no-allele | no-allele | still missed |
| chr20:57974891:INS:1150:6f31071303 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:57974891:INS:1135:fe105b2e94 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:58695018:INS:551:0a5745740c | none | none | still missed |
| chr20:58695018:INS:546:50980bd216 | none | none | still missed |
| chr20:59384367:INS:267:fc9eae08f0 | no-allele | no-allele | still missed |
| chr20:59384367:INS:328:817d419c7e | no-allele | no-allele | still missed |
| chr20:59384563:INS:59:c056d0899b | no-allele | no-allele | still missed |
| chr20:59384743:INS:59:4fb32ee6c5 | none | none | still missed |
| chr20:60314444:INS:751:822947afc9 | filtered:Small | filtered:Small | still missed |
| chr20:60314587:INS:782:cdf45c3c32 | filtered:Small | filtered:Small | still missed |
| chr20:60314587:INS:52:fce8a95ccd | filtered:Small | filtered:Small | still missed |
| chr20:60314711:INS:176:032017d026 | filtered:Small | filtered:Small | still missed |
| chr20:60439008:INS:76:ad0b8fcbe2 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:60764341:INS:184:f43eeb02ad | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:60764341:INS:180:a27b891436 | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:61337298:INS:298:269a933f65 | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:61337300:INS:313:5ca9fbcf9b | filtered:Unbridged | filtered:Unbridged | still missed |
| chr20:61383629:INS:304:54101457b0 | one-end | one-end | still missed |
| chr20:61546076:INS:147:d581f52942 | no-allele | no-allele | still missed |
| chr20:61620170:INS:80:42c68861f4 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:61653597:DEL:233:addd18afe6 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:62592939:INS:117:1debe62be3 | none | none | still missed |
| chr20:63016007:INS:85:e59750b1e5 | wrong-type | wrong-type | still missed |
| chr20:63220292:DEL:75:656d17ce9a | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:63235393:INS:558:721d02c1bb | no-allele | no-allele | still missed |
| chr20:63235393:INS:381:c0eed99159 | no-allele | no-allele | still missed |
| chr20:63361431:INS:836:49800b7b30 | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:63361431:INS:860:747e1aba5a | filtered:LowSupport | filtered:LowSupport | still missed |
| chr20:63445628:INS:61:c6a331f0dc | none | none | still missed |
| chr20:63445992:INS:152:d3d7b00a7a | none | none | still missed |

All truth gains/losses vs v36, location: +0 / -2.

**Changed-call diagnostics:** 4180 exact alleles shared; 87 have changed existing fields; 14 new and 71 absent alleles. PASS exact alleles +0 / -7. Changed fields: {"BRIDGE": 7, "FILTER": 12, "GAPR": 44, "GT:GQ:AD": 56, "QUAL": 18, "REFR": 17, "SPAN": 10, "SR": 2, "SUPPORT": 45, "UNEXP": 29}.

| Scored calls | Annotation | Annotated | Total | Minimum | Median | <=0 |
| --- | --- | --- | --- | --- | --- | --- |
| tp-comp | ABLL | 114 | 141 | 19.250 | 177.464 | 0 |
| tp-comp | ABMATCH | 114 | 141 | 37.794 | 221.135 | 0 |
| fp | ABLL | 17 | 20 | 15.718 | 134.353 | 0 |
| fp | ABMATCH | 17 | 20 | 57.021 | 162.507 | 0 |

### Panel runtime and memory

| Build | Scope | Windows | Sum caller wall s | Sum user+sys s | Max per-caller RSS MiB |
| --- | --- | --- | --- | --- | --- |
| svx-v36 | chr19.sets4 | 33 | 70.89 | 70.70 | 73.87 |
| svx-v36 | chr20.wide | 18 | 31.04 | 30.89 | 68.93 |
| ablate-v1 | chr19.sets4 | 33 | 109.93 | 104.59 | 72.96 |
| ablate-v1 | chr20.wide | 18 | 39.80 | 38.48 | 68.54 |

### Whole-chromosome runtime and memory

| Build | Scope | Caller wall s | User+sys s | Peak RSS MiB |
| --- | --- | --- | --- | --- |
| ablate-v1 | chr19 | 134.17 | 132.71 | 536.62 |
| ablate-v1 | chr20 | 110.26 | 107.58 | 561.45 |

