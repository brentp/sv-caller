# Extended-motif in-repeat read signal: chr19 feasibility screen

## Idea from the literature

ExpansionHunter Denovo (EHdn) identifies reads dominated by periodic sequence,
then uses an anchored in-repeat read (IRR)—one repeat read paired with a
confidently mapped non-repeat mate—to localize long repeats. Its default motif
search is 2–20 bp. GangSTR instead combines enclosing, flanking, spanning and
fully repetitive fragment classes in a joint repeat-length likelihood. Neither
approach is currently an sv-caller signal class: our repeat work has focused on
assembly paths, repeat-copy alternatives, depth and ordinary fragment spans.

**Candidate structural idea:** add a bounded repeat-read evidence lane that
recognizes longer reference tandem-repeat units (e.g. up to 100 bp), associates
repeat-dominated reads with confidently mapped mates, and clusters the anchors
around a repeat locus. Use this as independent evidence for repeat-associated
events or their repeat extent, not as a length estimate by itself. A useful
precision guard would require the read's inferred period/motif to be compatible
with the local reference repeat and require distinct fragments with unique
anchors. This is distinct from merely relaxing assembly/path filters: it seeks
evidence from reads that are currently invisible to the short-motif IRR model.

The hypothesis is motivated by the chr19 repeat-copy example at 410,763: a
296 bp called deletion corresponds to eight copies of a 37 bp motif, while the
nearby benchmark deletion is 37 bp. Prior fragment-span analysis did not resolve
its copy count. Repeat unit periods above 20 bp are therefore a plausible blind
spot for an EHdn-style signal.

## Initial bounded cached-BAM check

I used the indexed cached BAM `.sv-harness/precision-mini/chr19.bam` and the
existing 4 kb analysis windows. This is a feasibility check, not a panel
benchmark. Reads were primary, mapped, nonduplicate and non-QC-fail. For a
fixed period `k`, the proxy calls a read periodic when at least 80% of aligned
sequence positions satisfy `read[i] == read[i+k]`; a fragment is counted once
if either mate passes. “Anchored” means the same query name has a nonperiodic
read with MAPQ >=20 in the fetched window. This simple proxy does not perform
EHdn's motif canonicalization, exact mate retrieval, or locus-cluster merging.

| chr19 window | Fragments | k=20 IRR reads | k=37 IRR reads | k=37 IRR fragments | k=37 anchored fragments |
|---|---:|---:|---:|---:|---:|
| 410,000–411,500 (37 bp deletion example) | 259 | 0 | 80 | 59 | 29 |
| 408,762–412,763 (same locus, wider window) | 555 | 0 | 80 | 59 | 32 |
| 348,900–352,901 (repeat-rich comparison window) | 552 | 38 | 0 | 0 | 0 |
| 839,533–843,534 | 568 | 7 | 0 | 0 | 0 |
| 4,009,671–4,013,672 | 537 | 0 | 0 | 0 | 0 |

This initial check was exploratory only. It motivated measuring the feature
across the whole recovered-MQ chr19 callset rather than concluding from a
selected example.

## Frozen whole-call screen

To measure association across all calls, I froze the following feature on the
chr19 raw `mergedseed-v1` GIAB bench callsets, then ran it on chr20 without
inspecting individual chr20 events:

1. At each call breakpoint, test reference periods 2–100 in a 202 bp local
   window. A period is eligible when at least 80% of base pairs separated by
   that period agree over at least two motif copies. Keep the smallest eligible
   period and canonicalize its unit across rotations and reverse complement.
2. In primary mapped nonduplicate reads fetched within 500 bp of a breakpoint,
   call a read an IRR when at least 80% of bases agree at that reference period
   and its inferred consensus unit canonicalizes to the exact local reference
   motif.
3. Count an anchored fragment when one observed read is a compatible IRR and
   its observed non-IRR mate has MAPQ >=50. A call is feature-positive at one
   or more anchored fragments. This is a proxy for EHdn's anchor criterion; it
   does not retrieve a mate outside the fetched window.

The scan used `.sv-harness/realpanel/whole/chr{19,20}.bam`, the corresponding
cached raw Truvari `fp.vcf.gz` and `tp-comp.vcf.gz` calls, and the cached
chr19/20 reference. Calls with no local motif were negative. The script
[`screen_chr19.py`](experiment-extended-motif-irr/screen_chr19.py) accepts an
optional contig argument and writes event-level diagnostics. Each indexed
window scan took 0.9–1.0 s wall and 35 MB maximum RSS; no whole-BAM scan or
caller run was done.

| Contig | Group | Calls | Local repeat | >=1 compatible IRR | >=1 anchored IRR |
|---|---|---:|---:|---:|---:|
| chr19 | FP | 20 | 14 | 5 | 5 |
| chr19 | TP-comp | 189 | 113 | 16 | 12 |
| chr20 | FP | 22 | 13 | 5 | 5 |
| chr20 | TP-comp | 170 | 99 | 17 | 16 |

On chr19, anchored IRRs occur in 25.0% of FPs and 6.3% of TP-comp calls: risk
ratio 3.94, odds ratio 4.92, one-sided Fisher exact p=0.014. However, the
feature catches only 5/20 FPs and flags 12/189 matched calls. The nominal
enrichment p-value is exploratory: the rule was selected after inspecting
chr19 examples and related repeat experiments, so it is not a calibrated
confirmatory test. There were multiple related repeat-feature screens; no
multiple-testing correction is appropriate for this post hoc exploratory
statistic.

Chr20 aggregate-only validation retains the direction but weakens the
association: 22.7% of FPs vs 9.4% of TP-comp calls, risk ratio 2.42, odds ratio
2.83, one-sided Fisher exact p=0.072. The nominal p-value has the same
exploratory caveat. No chr20 individual records were examined.

## Filtered-callset rebench

I removed the screen-positive IDs from each cached whole-chromosome PASS VCF,
then reran raw GIAB Truvari with `scripts/benchmark-real-svs.sh` (`SKIP_REFINE=1`)
and location scoring with `scripts/sv-funnel.py`. The original VCFs, same truth
and confident BED, and same cached reference were used. Outputs are under
`/tmp/irr-filtered/bench-final19/` and `bench-final20/`.

| Contig / caller | Strict TP-base / truth | Strict TP-comp / FP | Strict recall / precision | Location found / truth | Location FP | Location recall / precision |
|---|---:|---:|---:|---:|---:|---:|
| chr19 baseline svx | 205/982 | 189/20 | 20.88% / 90.43% | 216/986 | 18 | 21.91% / 91.39% |
| chr19 filtered svx | 193/982 | 177/15 | 19.65% / 92.19% | 204/986 | 13 | 20.69% / 93.23% |
| chr19 Manta | 138/982 | 130/16 | 14.05% / 89.04% | 191/986 | 9 | 19.37% / 94.48% |
| chr20 baseline svx | 180/802 | 170/22 | 22.44% / 88.54% | 188/804 | 14 | 23.38% / 92.71% |
| chr20 filtered svx | 162/802 | 154/17 | 20.15% / 90.06% | 170/804 | 10 | 21.14% / 94.15% |
| chr20 Manta | 136/802 | 123/9 | 16.96% / 93.18% | 170/804 | 3 | 21.14% / 97.95% |

Paired truth rows, aligned by their common VCF row order, show no gained events.
This preserves distinct truth alleles that share position, type and size. The
filtered callset loses 12 strict and location-aware truth events on chr19, and
18 on chr20. The aggregate FP reductions are five strict / five location calls
on chr19, and five strict / four location calls on chr20. Thus the held-out
recall cost is larger than the development cost; precision improves but remains
below Manta on chr20 strict and both location-aware slices. Against Manta,
filtered svx has 32 strict / 73 location-only Manta-found events on chr19 and
37 / 67 on chr20. Baseline Manta-only counts from the same per-truth rows were
28 / 69 and 31 / 61, respectively. An earlier diagnostic comparison keyed rows
by chromosome/position/type/size and collapsed duplicate truth alleles; counts
here preserve all truth rows. The rule removes some false calls but also
discards events Manta finds, and increases the Manta-only gap.

## Decision and limits

The feature is enriched among FPs on both chromosomes, but full rebench shows a
clear sensitivity cost, particularly on chr20. Precision improves, while
strict recall falls by 1.22 percentage points on chr19 and 2.24 points on
chr20; the held-out location-aware found count drops by 18. It does not meet the
goal of preserving recall while reaching Manta precision. No production code
or parameters changed. The single 37 bp example is not representative: many
repeat calls have no compatible anchored reads, while a substantial number of
true calls do. If revisited, prioritize an independent repeat-dosage or allele
signal rather than widening the IRR period range further.

## Sources

- Dolzhenko et al. 2020, [ExpansionHunter Denovo: a computational method for
  locating known and novel repeat expansions in short-read sequencing
  data](https://doi.org/10.1186/s13059-020-02017-z). Methods describe the
  periodicity score, default motif range 2–20, anchored IRRs and anchor-region
  clustering.
- Mousavi et al. 2019, [Profiling the genome-wide landscape of tandem repeat
  expansions](https://doi.org/10.1093/nar/gkz501). GangSTR combines enclosing,
  spanning, flanking and fully repetitive fragment classes for joint repeat
  genotyping.

## Per-event funnel and reproducibility note

The complete truth-row classifications for baseline svx, the screened callset,
and Manta are preserved in [chr19.funnel.tsv](experiment-extended-motif-irr/chr19.funnel.tsv)
and [chr20.funnel.tsv](experiment-extended-motif-irr/chr20.funnel.tsv). They
preserve repeated truth rows by VCF order. Screen-positive records were **removed**
for this retrospective benchmark, rather than retained with a named FILTER. Thus
the screened funnel's category describes whatever other evidence remains at that
truth event; it does not label the removed call as filtered. This also means it is
not a full test of a future production filter implementation.

| Baseline svx category | chr19 | chr20 |
|---|---:|---:|
| Strict match / insertion location match | 205 / 11 | 180 / 8 |
| Filtered LowSupport / Small / Unbridged / LowAlleleFraction | 275 / 9 / 11 / 1 | 212 / 24 / 20 / 1 |
| OneEnd / NoAllele | 65 / 51 | 46 / 53 |
| Wrong length / wrong type / nothing | 14 / 27 / 317 | 21 / 23 / 216 |
