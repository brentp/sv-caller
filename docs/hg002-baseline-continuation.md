# HG002 frozen-baseline continuation

The complete public 30× BAM is verified: 43,667,905,004 bytes,
MD5 `7378e27ba9a623ccb5eb1a4353aaebd9`, matching source metadata;
`samtools quickcheck` passes. Provenance is saved under the external
`hg002-30x/provenance/full-bam-verified.json`.

Completed fixed chr19 0–5 Mb comparison, 203 GIAB truth alleles:

| Caller | Lane | TP-base | TP-comp | FP | FN | Recall | Precision |
|---|---|---:|---:|---:|---:|---:|---:|
| Frozen unsplit | raw and refined | 15 | 15 | 59 | 188 | 7.39% | 20.27% |
| Frozen tiled | raw and refined | 13 | 13 | 58 | 190 | 6.40% | 18.31% |
| Manta | raw | 21 | 20 | 4 | 182 | 10.34% | 83.33% |
| Manta | refined | 21 | 21 | 3 | 182 | 10.34% | 87.50% |

Raw original truth-key differences: Manta-only 12 versus unsplit and 14 versus
tiled. Unsplit has 779 unresolved PASS insertions in the confidence BED; tiled
has 780. Primary-lane precision excludes these unresolved calls. Neither caller
pilot has MQ mate tags in its input. The frozen binary evaluates this limitation
as-is; newer working-tree input checks are not part of this frozen baseline.

Tiling is not equivalent: it loses two true events. Full-chromosome tiled results
must therefore be labeled as an approximation, not an unsplit production score.
Exact record comparisons excluding IDs share 902 records, with 1,417 unsplit-only
and 1,406 tiled-only records (including score/filter changes). This is an avenue
for execution-context research, not evidence to promote an algorithm change.

A sequential chr19/chr20 full-chromosome run was launched using the frozen copy,
380/164.5686 insert model, 151 bp reads, two workers and a 3 GiB address-space cap
per worker. Outputs are `results/chr19/caller-tiles` then
`results/chr20/caller-tiles`; logs are `caller-tiles.log`. The enclosing command
scores each complete chromosome and writes `comparison.json`; failures stop the
pipeline without skipping tiles. At launch these results are **not complete**.
The 5 Mb tiled runtime (6,510 seconds) suggests approximately 22 hours for both
chromosomes with two workers, if representative. No algorithm or threshold was
changed to shorten runtime.

Completed pilot machine-readable comparisons are
`results/pilot-chr19-5m/{comparison,tiled-comparison}.json` under the external data
root. See `hg002-real-data.md` for complete comparator details and limitations.
