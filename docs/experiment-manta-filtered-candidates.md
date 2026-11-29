# Retaining svx calls supported by filtered Manta candidates

## Question and rule

The earlier [strict ensemble experiment](experiment-ensemble-consensus.md)
required a PASS call from both tools. This screen asks whether Manta records
that failed a Manta filter can add independent caller evidence for svx calls
without retaining many false calls.

Development used cached whole-chr19 calls. Before checking chr20, I fixed this
rule: retain an svx PASS record if either (a) it is a strict Truvari PASS match
to a Manta PASS record, or (b) it has a same-type match to a non-PASS record in
Manta's final `diploidSV.vcf.gz` with alternate PR+SR support greater than
zero. The broad match is position-based and does not require sequence or size
agreement: for deletions, both breakpoints must be within 100 bp of the Manta
breakpoints after applying Manta's CIPOS/CIEND intervals; for insertions and
duplications, the start must be within 100 bp after CIPOS. Manta records with
known size below 50 bp are excluded; unknown-length insertions are allowed.

The support is from Manta's paired-read and split-read counts. Candidate and
svx records arise from the same BAM, so this is independent caller processing,
not independent sequencing evidence. The rule depends on this Manta version,
its filters and its candidate representation.

## chr19 development

The cached Manta `diploidSV.vcf.gz` has PASS calls and records rejected by
`SampleFT`, `MinQUAL`, `MaxDepth`, and `MaxMQ0Frac`. Among svx calls that were
not strict PASS matches, non-PASS Manta candidates with alternate PR/SR support
matched 13/84 TP-comp calls and 0/19 FPs. The matched Manta records were
filtered by `SampleFT` (7), `MaxDepth` (4) and `MaxMQ0Frac` (2). This adds 13
call matches without adding a false call to the strict agreement subset.

Truth scores for the frozen union rule:

| Caller / rule | Strict TP-base / eligible truth | TP-comp / FP | Strict recall | Strict precision | Location found / truth | Location FP | Location recall | Location precision |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| svx baseline | 205 / 982 | 189 / 20 | 20.88% | 90.43% | 216 / 986 | 18 | 21.91% | 91.39% |
| Manta baseline | 138 / 982 | 130 / 16 | 14.05% | 89.04% | 191 / 986 | 9 | 19.37% | 94.48% |
| strict PASS agreement | 111 / 982 | 105 / 1 | 11.30% | 99.06% | 114 / 986 | 1 | 11.56% | 99.13% |
| **strict agreement + filtered Manta support** | **126 / 982** | **118 / 1** | **12.83%** | **99.16%** | **131 / 986** | **1** | **13.29%** | **99.16%** |

The location precision shown is the value reported by `sv-funnel.py`. Against
strict agreement, the rule adds 15 truth events while keeping one FP. Against
baseline svx, it removes 19/20 FPs and loses 79/205 strict TP-base events
(38.5%). It remains below Manta in strict recall by 12 truth events and in
location recall by 60.

## chr20 aggregate validation

The chr20 rule was applied unchanged; no individual chr20 records were
examined.

| Caller / rule | Strict TP-base / eligible truth | TP-comp / FP | Strict recall | Strict precision | Location found / truth | Location FP | Location recall | Location precision |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| svx baseline | 180 / 802 | 170 / 22 | 22.44% | 88.54% | 188 / 804 | 14 | 23.38% | 92.71% |
| Manta baseline | 136 / 802 | 123 / 9 | 16.96% | 93.18% | 170 / 804 | 3 | 21.14% | 97.95% |
| strict PASS agreement | 105 / 802 | 96 / 0 | 13.06% | 100.00% | 105 / 804 | 0 | 13.06% | 100.00% |
| **strict agreement + filtered Manta support** | **110 / 802** | **101 / 1** | **13.72%** | **99.02%** | **111 / 804** | **0** | **13.81%** | **100.00%** |

Filtered Manta evidence added five TP-comp calls and one FP on chr20. The union
removes 21/22 baseline svx FPs and loses 70/180 strict TP-base events (38.9%).
It remains below Manta by 26 strict and 59 location-aware truth events.

| Strict truth set difference | chr19 | chr20 |
|---|---:|---:|
| Manta truth events absent from the union rule | 28 | 31 |
| Union-rule truth events absent from Manta | 16 | 5 |

## Reproduction, cost and decision

Inputs are the cached whole-chromosome records under
`.sv-harness/realpanel/whole/manta19/results/variants/diploidSV.vcf.gz` and
`manta20/results/variants/diploidSV.vcf.gz`, svx PASS calls and matching
Truvari outputs in `eval-mergedseed-v1-chr{19,20}` and
`ensemble-concordance/chr{19,20}-strict`. The matching/count script is
`experiment-manta-filtered-candidates/match.py`; it uses `bcftools query` and
Python's standard library. The chr19 and chr20 passes were
sequential and took 0.08 s each with 13–14 MiB peak RSS. Filtering and indexing
the selected VCF plus Truvari bench and the location funnel took about 3 s per
chromosome. No caller was run. The cached Manta callset was reused; obtaining
the candidate evidence requires running Manta on the same BAM.

This broadens the strict intersection and recovers some true calls with very
few additional FPs on these two chromosomes. The tradeoff still loses about
39% of svx's strict truth detections and has lower recall than Manta. Keep it as
an optional downstream precision mode only; it does not justify a default
svx dependency on Manta.
