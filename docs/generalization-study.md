# Error and background-variation generalization study (2026-11-06)

The clean-background gains do **not** yet generalize. Keep the current production
caller as the reference implementation; do not claim Manta-level precision on
variant-rich reads from its original simulation scores.

## Controlled panels

GIAB HG002 ge50 sites within the supplied benchmark BED, seed 7, 30x paired 150 bp
reads; `--cases 240` for the initial chr19 control and SNP/error comparison, then
`--cases 40` for smaller indel experiments. Selection is stable and the 40-case
panel is a subset of the 240; comparisons below intersect case IDs exactly.
Control: base substitution error 0.002, no background SNPs or indels.
Stress: substitution error 0.005, heterozygous SNP rate 0.001, and (where indicated)
heterozygous 1–5 bp indel rate 0.0002 per reference base. These are controlled
stress settings, not a calibrated empirical error/variant spectrum. Both event
and paired null receive background variation. Scoring rules are unchanged.

| Same 40 event IDs | Matches / events | Recall | Event extras | Null extras | Precision |
|---|---:|---:|---:|---:|---:|
| chr19 control | 24/40 | 60.00% | 9 | 0 | 72.73% |
| chr19 errors + SNPs | 21/40 | 52.50% | 9 | 0 | 70.00% |
| chr19 errors + SNPs + indels | 20/40 | 50.00% | 16 | 1 | 54.05% |
| chr19 Manta, same indel stress | 10/40 | 25.00% | 3 | 0 | 76.92% |
| chr20 control | 27/40 | 67.50% | 8 | 0 | 77.14% |
| chr20 errors + SNPs + indels | 24/40 | 60.00% | 14 | 1 | 61.54% |

Manta-only events in the chr19 indel-stress panel: **0**. This caller retains all
ten Manta matches and adds ten, at a substantial specificity cost. Only aggregate
chr20 results were examined. Its control comes from the previous full anchored-path
report, restricted to these same 40 IDs; caller source is unchanged.

The initial chr19 control (240 events) has 159 matches, 44 event extras, no null
extras, 78.33% precision, 417 s panel wall time. The full SNP/error-only stress
run finished in 942 s: 147/240 matches (61.25% recall), 135 resolved, 45 event
extras and one null extra, 76.17% precision. Relative to control it gains eight
and loses twenty matches. Manta on exactly that profile/panel has 69/240 matches
(28.75% recall), 14 event extras and no null calls, 83.13% precision; six matches
are Manta-only. Caller miss outcomes: 41 no-aligner-signal, 24 imprecise,
16 candidate-not-called, 5 not-observed, 4 filtered, 2 aligner-lost-fragments,
and 1 wrong-type. The run exceeded ten minutes and was allowed to finish. Later iterations use 40 cases:
chr19 indel stress 251 s; chr20 144 s. Manta's matched 40-event run took 42 s plus
export/scoring. These are uncontrolled runtime observations, not CPU benchmarks.

Reports are retained in `.sv-harness/reports/generalization-2026-11-06/`.
Commands use `sv-harness run --reference <GRCh38 fasta> --contigs <chr19|chr20>
--sites data/giab/HG002_GRCh38_v5.0q_stvar.ge50.vcf.gz
--regions data/giab/HG002_GRCh38_v5.0q_stvar.benchmark.bed --seed 7 --threads 3
--cases <40|240> --base-error <rate> --background-snp-rate <rate>
--background-indel-rate <rate> --artifacts none --out <directory>`.
Manta uses BAMs exported with the same profile and scored using `--caller vcf`.
Docker bind mounts of sandbox `/tmp` did not expose exported files; placing them
under the repository fixed that. No Docker approval restriction remains.

## Findings and structural next steps

1. **Background-aware no-SV hypothesis.** The chr19 indel-stress null false call
   is a 53 bp contraction inside a 2,956 bp replacement with 2,903 bp of alternate
   sequence, in a tandem-repeat context. It has seven anchored-fit fragments.
   This suggests real background differences can make a wrong structural allele
   beat the plain reference. Test a counterfactual haplotype that preserves the
   allele's small substitutions/indels while undoing only its SV-sized gap. This
   separates evidence for background variation from evidence for the SV. This is
   a hypothesis from one development example, not a validated fix.
2. **Gap-tolerant whole-fragment placements.** Current `paths::fit_places` uses
   three spaced exact 31 bp seeds, then Hamming distance on equal-length slices.
   Its 2% substitution allowance does not handle small indels. A bounded gapped
   prototype found indel-containing reads, but failed cached-versus-full-haplotype
   probability equivalence. It was rejected and removed. First define one consistent
   placement universe, proper alignment spans and gap penalties for both reference
   caching and allele scoring, then test independent nulls and runtime.
3. **Avoid long exact-match dependence in proposals.** The graph still depends
   on exact k-mer support. Scoring tolerance does not establish proposal robustness.
   Compare funnel losses on matched IDs and test read correction or overlapping
   short-seed/approximate extension with independent-fragment corroboration.
4. **Bound variant-rich search cost structurally.** Background variants create
   many branches; the large SNP/error panel is much slower than the control.
   Investigate representing small phased alternatives without enumerating their
   Cartesian product. Do not reduce the search budget merely to hide hard cases.
5. See `manta-misses-generalization.md`: five of six original chr19 Manta-only
   misses are deletions already in candidates but rejected; one is an insertion
   with sparse junction evidence. These need separate evidence-combination and
   recruitment experiments, with nulls retained.

## Harness changes and limits

Commit e0c05cb adds optional phased background indels with a piecewise origin map.
Zero rate retains the old simulation path; old profiles deserialize to zero.
Tests verify insertion/deletion composition, shifted target footprints, shared
null/event backgrounds, mapping length conservation and parameter validation.
All 100 harness unit/integration/doctests passed, including 70 library tests;
static review found no concrete mapping or phase defect.

Indels touching/overlapping the target footprint are omitted in both event and
null; payload indels and truly overlapping compound alleles remain untested.
Simulation still uses independent substitutions rather than sequencing indels,
constant base qualities, and contig-limited mapping. No genome-wide precision
claim is supported. Continue with the gnomAD location panels/full catalog once
these controlled generalization failures are addressed.
