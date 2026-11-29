# Independent overlap-layout candidate diagnostic on chr19

## Scope and method

This is a bounded diagnostic of an independent candidate source: exact-overlap
layout of reads in local windows, followed by BWA-MEM alignment of the resulting
contigs to local reference intervals and literal VCF allele extraction. It did
not modify the caller. The exploratory 26-window set was selected from Manta
strict Truvari truth events that were absent from the cached svx truth set, with
one `tp-comp` and one `fp` control. That set is strongly truth- and caller-
selected and is not an unbiased accuracy estimate.

The follow-up sample is the primary generalization check. The reproducible
[`fresh_nonpass_sample.py`](experiment-manta-only-clip-windows/fresh_nonpass_sample.py)
selects 100 unique chr19 positions from non-PASS records in cached `mergedseed-v1`
using Python `random.Random(20261111)`. Selection uses no GIAB or Manta data.
Each selected position seeds a ±5 kb window; overlaps are merged before read
extraction and reference alignment. The prototype retains all primary
MAPQ≥20 contig alignments with a CIGAR insertion or deletion of at least 30 bp.
Layout uses MAPQ≥20 reads, exact 40 bp suffix-prefix overlaps, at most five
extensions and a 10 kb contig limit. Candidate genotypes are forced to `0/1`
solely so allele matching can run; they are placeholders, not genotype calls.

Candidates are left-normalized. For the union, a candidate is dropped only if
its exact normalized `CHROM/POS/REF/ALT` already exists as a baseline svx PASS
record; no truth information is used for deduplication. Truth and the GIAB
confident BED are used only after selection and calling are frozen. The exact
scoring BED is the intersection of the merged sample windows and GIAB confident
regions. The standard raw Truvari strict score is reported alongside the
experiment's location-aware insertion score (an insertion of any length is
nearby if it lies within the truth tandem repeat plus 100 bp, or within 100 bp
outside repeats; deletions remain strict). Truth events have a 50 bp minimum.

## Fresh seeded non-PASS sample: 100 positions

The 100 sampled positions formed 99 merged windows, covering 946,778 confident
bases, with 62 strict Truvari truth events and 63 location-aware funnel truth
rows. The run produced eight literal contig proposals
≥30 bp. Exact normalized PASS dedup removed one proposal, a DEL58 at 6,992,088
already present as a baseline PASS call. The remaining candidates were DEL50
at 1,482,639; DEL33, DEL42, and DEL45 at 57,011,109; DEL33 at 57,011,118;
DEL36 at 57,011,130; and DEL79 at 58,157,879. The smaller alleles were retained
as proposals; the 50 bp minimum applies to truth evaluation, not candidate
filtering.

| Calls on identical window BED | Strict TP / FP | Strict precision / recall | Location TP / FP | Location precision / recall |
|---|---:|---:|---:|---:|
| svx cached baseline | 7 / 1 | 87.50% / 11.29% | 7 / 1 | 87.50% / 11.11% |
| Manta | 5 / 1 | 83.33% / 8.06% | 8 / 0 | 100% / 12.70% |
| overlap candidates only | 1 / 2 | 33.33% / 1.61% | 1 / 2 | 33.33% / 1.59% |
| svx plus exact-deduplicated candidates | 7 / 3 | 70.00% / 11.29% | 7 / 3 | 70.00% / 11.11% |

The overlap candidates added no strict or location-aware truth match over svx and
added two false matches. Candidate-only truth match DEL58 at 6,992,088 was
already represented by the baseline PASS allele and was removed from the
union. Thus the union's recall was unchanged while precision fell. These are
small-window scores, not genome-wide accuracy estimates.

Manta found one strict truth event absent from svx and the union:
chr19:6,987,452 DEL329. Its union funnel category is `filtered:LowSupport`. Under the
location-aware insertion rule, Manta found three truth events absent from the
union: chr19:4,511,479 INS99 and 4,511,725 INS198 (both `wrong-type` in the
union), and the DEL329 above (`filtered:LowSupport`). Two other truth events are wrong type
for both svx and Manta in the raw strict set; they are not Manta-only events.
The per-truth row classifications use the full caller VCF, including non-PASS
records and `<BRK>` evidence, and are in the saved funnel tables. The baseline
svx and union funnels each classify the 63 truth rows as 7 strict, 23 filtered
`LowSupport`, 7 `OneEnd`, 11 `NoAllele`, 3 wrong length, 4 wrong type and 8
with nothing. Strict Truvari evaluates 62 truth events; the location-aware
funnel includes 63.

There were eight primary MAPQ≥20 alignments with qualifying CIGAR indels, and
zero mapped to a different merged reference interval than the interval from
which their contig was assembled. Merging overlapping reference windows avoids
the local-reference multimapping/MAPQ suppression that would result from
keeping overlapping windows as separate FASTA contigs. The run took 5.40 s and
peaked at 82,896 KiB RSS in the recorded run. A 10-position pilot took 1.27 s
and peaked at 67,116 KiB RSS; it had 10 merged windows, six truth events, one
candidate DEL79, and no svx or Manta truth match. These runtimes include local
assembly and contig alignment, not the three Truvari benchmarks.

## Targeted 26-window discovery slice

The initial screen used the first 24 Manta strict truth events absent from
cached svx `tp-base`, plus one `tp-comp` and one `fp` control. This was a
discovery set, not an evaluation sample. The first 24 targets included nine
insertions and 15 deletions, 51–2,161 bp. Each ±150 bp read window had 7–40
terminal clips of at least 10 bases, but none had a CIGAR insertion/deletion
of at least 30 bp within 100 bp of the reported target boundary. The longest
exact repeat run of period 1–6 in a 1 kb reference window was 6–32 bp.

The corrected overlap run made 9,506 distinct greedy paths in 26 source
windows; overlapping local reference intervals were merged into 24 alignment
targets. The earlier same-type/position/size screen found approximate contig
events at four selected Manta-only targets. A later literal-allele raw-Truvari
evaluation on the exact 26-window union BED had 41 truth events:

| Calls on identical BED | Strict TP / FP | Strict precision / recall | Location TP / FP | Location precision / recall |
|---|---:|---:|---:|---:|
| svx cached baseline | 7 / 2 | 77.78% / 17.07% | 8 / 1 | 88.89% / 19.51% |
| Manta | 27 / 0 | 100% / 65.85% | 30 / 0 | 100% / 73.17% |
| overlap candidates, ≥50 bp | 6 / 1 | 85.71% / 14.63% | 6 / 1 | 85.71% / 14.63% |
| svx plus exact-deduplicated candidates | 11 / 3 | 78.57% / 26.83% | 12 / 2 | 85.71% / 29.27% |

The union retained four strict gains over svx at 14,377,333 DEL67, 22,895,243
DEL51, 38,902,484 DEL82, and 49,875,293 DEL72. It also added an FP at
38,902,484 INS82; despite the net recall gain on this biased set, the union
remained below Manta and below Manta precision in the location-aware score.
The 22,895,243 proposal is DEL51; a nearby DEL47 proposal is below the 50 bp
candidate score threshold. The raw and location-aware results and row-level
funnels are saved under
[`results/biased-26`](experiment-manta-only-clip-windows/results/biased-26/).

A QNAME-hash split assembled from one half and required at least two held-out
fragments spanning every candidate junction, with each held-out read's BWA
alignment score against the candidate contig strictly exceeding its best score
against the merged local reference. Only DEL58 at 6,992,088 passed in all 26
windows. Candidate-only scored 1 TP and 0 FP. The raw union with svx scored
7 TP and 3 FP, versus baseline 7 TP and 2 FP; the retained candidate is an
exact normalized duplicate of a baseline PASS allele, so the truth-blind
deduplication rule would remove it and leave the baseline unchanged. This
held-out check is allele-comparative, but not a genotype or precision estimate.

## Reproduction and limitations

Run the fresh sample from the repository root with:

```sh
python3 docs/experiment-manta-only-clip-windows/fresh_nonpass_sample.py --n 100 --out /tmp/svx-nonpass-overlap
```

The 10-position pilot uses the same seeded list with `--n 10`. The frozen
selection, literal candidate VCF, exact BED, input hashes, and svx/Manta/
candidate/union funnel summaries are preserved under
[`results/nonpass-100`](experiment-manta-only-clip-windows/results/nonpass-100/).
The 26-window scripts are `overlap_layout.py`, `extract_literal_proposals.py`,
and `heldout_all_windows.py`; the fresh sample script contains its own frozen
assembly and scoring-data generation path.

This diagnostic did not call genotypes, use held-out support in the fresh
sample, or tune thresholds against truth. Sampled positions come from the
non-PASS portion of one cached svx VCF and therefore do not represent the
genome-wide discovery task. Candidate alleles are deliberately scored without
the fidelity and filters of the production caller. No change is justified from
these results: the unbiased-from-truth sample gained no truth events and lost
precision when candidates were unioned with svx.
