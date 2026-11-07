# Dysgu comparison

## Scope and method

Compared Dysgu 1.10.0 with the current caller and Manta on the identical exported `stress120` and `gnomad200` simulation manifests (chr19/chr20, seed 7). Each export batch's case BAMs were merged, matching the repository's Manta batching protocol; Dysgu ran in paired-end diploid mode with `-p 1 --low-mem`. Its VCFs were BGZF-compressed and scored by `sv-harness` using the original manifest, seed, panel profile and matching rules. Harness scoring was serial with one thread and a 2 GB virtual-memory limit. These exports are synthetic local windows, not whole-genome samples; pooled cases within a batch therefore do not reproduce a conventional sample-wide call.

## Results

### Primary comparison: size-harmonized Dysgu

The primary Dysgu comparison uses the `min50` Dysgu VCF exports and reports in `/tmp/dysgu-cmp/min50.*`, applying a 50 bp output-size filter to harmonize caller callsets with the current caller's event threshold. The truth panels retain exactly the same 120/200 loci and the original matching rules. One formerly matched call below 50 bp is removed by the output filter, lowering gnomAD chr19 matches from 109 to 108; truth is unchanged. Metrics below use matched truth events and non-edge extra calls; no null-window false observations were recorded in these Dysgu reports. Manta metrics come from the matching `base/manta.*.json` reports in the run summary. Manta-only and Dysgu-only are set differences of matched event IDs on the identical panel, not differences in raw VCF record counts.

| Panel / contig | Caller | Matched / events | Recall | Non-edge extras | Precision | Manta-only / Dysgu-only |
|---|---|---:|---:|---:|---:|---:|
| stress120 / chr19 | Dysgu 1.10.0, min50 | 16 / 120 | 13.33% | 29 | 35.56% | 20 / 1 |
| stress120 / chr19 | Manta | 35 / 120 | 29.17% | 8 | 81.40% | — |
| stress120 / chr20 | Dysgu 1.10.0, min50 | 22 / 120 | 18.33% | 35 | 38.60% | 18 / 4 |
| stress120 / chr20 | Manta | 36 / 120 | 30.00% | 4 | 90.00% | — |
| gnomad200 / chr19 | Dysgu 1.10.0, min50 | 108 / 200 | 54.00% | 32 | 77.14% | 42 / 7 |
| gnomad200 / chr19 | Manta | 143 / 200 | 71.50% | 11 | 92.86% | — |
| gnomad200 / chr20 | Dysgu 1.10.0, min50 | 118 / 200 | 59.00% | 21 | 84.89% | 23 / 9 |
| gnomad200 / chr20 | Manta | 132 / 200 | 66.00% | 19 | 87.42% | — |

Across the two stress panels (240 loci), size-harmonized Dysgu matched 38 loci (15.83% recall), had 64 non-edge extras and no null-window false observations (37.25% precision). Manta matched 71 (29.58%), had 12 extras and no null-window false observations (85.54% precision). Dysgu matched 5 loci that Manta missed; Manta matched 38 that Dysgu missed.

Across the two gnomAD panels (400 loci), size-harmonized Dysgu matched 226 loci (56.50% recall), had 53 non-edge extras and no null-window false observations (81.00% precision). Manta matched 275 (68.75%), had 30 extras and no null-window false observations (90.16% precision). Dysgu matched 16 loci that Manta missed; Manta matched 65 that Dysgu missed.

The size-harmonized Dysgu rows use the min50 report files; the previous unfiltered Dysgu results are retained below for comparison. These are sparse simulated loci from merged BAM batches, not whole-genome samples. Dysgu's sample-wide depth and probability model may behave differently on conventional sample-wide BAMs; pooled unrelated synthetic cases also mean the panel precision values should not be read as deployment estimates.

### Raw, unfiltered Dysgu results retained from the initial run

These are the earlier full-output Dysgu evaluations, before the 50 bp size harmonization. They are retained as historical results and should not be directly compared with the primary min50 table above.

| Panel / contig | Caller | Matched / events | Recall | Extras | Null calls | Precision | Manta-only / Dysgu-only |
|---|---|---:|---:|---:|---:|---:|---:|
| stress120 / chr19 | Dysgu 1.10.0 | 16 / 120 | 13.33% | 35 | 0 | 31.37% | 20 / 1 |
| stress120 / chr20 | Dysgu 1.10.0 | 22 / 120 | 18.33% | 42 | 0 | 34.38% | 18 / 4 |
| gnomad200 / chr19 | Dysgu 1.10.0 | 109 / 200 | 54.50% | 42 | 0 | 72.19% | 41 / 7 |
| gnomad200 / chr20 | Dysgu 1.10.0 | 118 / 200 | 59.00% | 26 | 0 | 81.94% | 23 / 9 |

### Current caller comparison

The frozen tandem reports are from `/tmp/resume-tandem-*`. The caller's precision here follows the harness report definition: primary matches divided by primary matches plus non-edge event extras and null-window calls. These are local simulation panels, with `min_sv_len=50`.

| Panel / contig | Source | Matched / events | Recall | Non-edge extras | Null calls | Precision |
|---|---|---:|---:|---:|---:|---:|
| gnomad200 / chr19 | frozen tandem | 193 / 200 | 96.50% | 7 | 0 | 96.50% |
| gnomad200 / chr20 | frozen tandem | 183 / 200 | 91.50% | 8 | 0 | 95.81% |
| stress120 / chr19 | frozen tandem | 77 / 120 | 64.17% | 20 | 0 | 79.38% |
| stress120 / chr20 | frozen tandem | 91 / 120 | 75.83% | 13 | 1 | 86.67% |

Bracket-style BND ALT alleles were absent from every exported raw Dysgu VCF checked: 28 uncompressed VCFs under `/tmp/dysgu-cmp` and 56 compressed/uncompressed exports under `/tmp/dysgu-export` (0 bracket records). Therefore this comparison does not establish how Dysgu BND records would pass through the import/scoring path; it is an importer caveat, not evidence that Dysgu emits no BNDs on other data.

## Findings from Dysgu's methods

Dysgu combines CIGAR gaps, discordant and supplementary alignments, soft clips, and depth. Its graph groups evidence using positional de Bruijn/minimizer sketches, then generates consensus breakpoint contigs and remaps one-ended clips to recover additional small variants. This offers a structural path worth exploring for the current caller: use clip-sequence minimizer sharing to seed reference-anchored graph paths when exact anchors are short or repetitive, then rank candidates using the whole fragment's fit. This may complement the existing anchored-path work without making long exact matches a prerequisite.

Dysgu also adds locus-level evidence for filtering: normalized read-depth fold change around each breakpoint (10 bp bins over 1 kb flanks), repeat motifs overlapping breakpoints, soft-clip quality correlation, local neighboring breakpoints, and mapping/sequence-error features. Its gradient-boosted probability classifier combines these nonlinear features; this suggests an avenue to improve precision after recall-oriented candidate generation. The paper cautions that depth fold-change is less useful for non-diploid or low allele-fraction events, and that training labels/generalization are a substantial limitation. Any learned score for this project should therefore be evaluated across the sequencing-error/SNP/indel panels and held-out chr20 aggregates before adoption.

The Dysgu CLI also supports a post-call probability filter; its documentation suggests paired-end pass-probability values around 0.35 but says thresholds depend on coverage, platform and cohort. This is a useful filtering experiment only after scoring probability thresholds on the same truth sets; it is not directly transferable as a fixed cutoff here.

## Sources

- [Dysgu repository and CLI documentation](https://github.com/kcleal/dysgu)
- Cleal and Baird, [Dysgu: efficient structural variant calling using short or long reads](https://doi.org/10.1093/nar/gkac039), *Nucleic Acids Research* 50(9), 2022.
