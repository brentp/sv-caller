# COLO829 Somatic SV Benchmark Setup

This document describes how the **COLO829 / COLO829R** somatic structural variant benchmark is constructed, stored, executed, and scored for `svx`.

## 1. Dataset & Truth Set

**COLO829** is a widely used paired human melanoma tumor (`COLO829T`) and matched normal B-lymphoblastoid (`COLO829R` / `COLO829BL`) cell-line pair from a male donor, with a multi-technology somatic SV truth set established by Valle-Inclan et al. (2022, *Cell Genomics*; Zenodo record [4716169](https://zenodo.org/records/4716169)).

- **Truth set**: `truthset_somaticSVs_COLO829.vcf` (GRCh37)
  - **68 unique somatic SV events** (134 breakend records across 19 contigs: `1, 3–12, 14–16, 18–20, 22, X`):
    - `38 DEL` (**32** with `SVLEN >= 50 bp`; 6 are `33–49 bp`)
    - `7 DUP` (`60 bp` to `153.5 kb`)
    - `3 INS` (`96 bp`, `100 bp` [PacBio-only], `255 bp`)
    - `7 INV` (`289 bp` to `161.0 kb`, mostly single-junction complex/fold-back rearrangements)
    - `13 BND` (interchromosomal translocations across all four VCFv4.2 bracket orientations)
  - **62 events** pass the standard `>= 50 bp` SV size threshold (with all 13 `BND` events included).
- **Published baseline VCFs** (from `updatedTools.zip` in Zenodo `4716169`):
  - `COLO829_somatic_gridss-2.10.2.vcf` (Illumina short-read somatic benchmark reference)
  - `COLO829_somatic_pbsv-2.4.vcf` and `COLO829_somatic_sniffles-1.0.12.vcf` (long-read references)
- **Short-read WGS alignments**: ENA study `PRJEB27698` (Hartwig Medical Foundation, Illumina HiSeq X Ten, `2×151 bp` paired-end, insert size `~527 ± 119 bp`, aligned to GRCh37 `human_g1k_v37.fasta` with BWA-MEM + GATK IndelRealigner, preserving both `NM:i` and `SA:Z` tags):
  - **Normal (`COLO829R`, ~35×)**: `ERR2752449` — `COLO829R_dedup.realigned.bam` (71.1 GB) + `.bai` (8.5 MB)
  - **Tumor (`COLO829T`, ~107×)**: `ERR2752450` — `COLO829T_dedup.realigned.bam` (196.8 GB) + `.bai` (9.1 MB)
- **Reference FASTA**: 1000 Genomes GRCh37 `human_g1k_v37.fasta` (`s3://1000genomes/technical/reference/human_g1k_v37.fasta.gz`, 3.0 GB uncompressed + `.fai`).

## 2. Local Workspace Layout

All downloaded data and derived panel CRAMs live outside the git repository at `/media/brentp/elements/workspace/colo829/`:

```text
/media/brentp/elements/workspace/colo829/
├── ref/
│   ├── human_g1k_v37.fasta
│   ├── human_g1k_v37.fasta.fai
│   └── human_g1k_v37.fasta.gz
├── truth/
│   ├── truthset_somaticSVs_COLO829.vcf
│   ├── truthset_somaticSVs_COLO829_hg38lifted.vcf
│   ├── updatedTools.zip
│   └── updatedTools/update_tools/
│       └── COLO829_somatic_gridss-2.10.2.vcf
├── COLO829R_dedup.realigned.bam.bai
├── COLO829T_dedup.realigned.bam.bai
├── colo829_panel.bed               # 84 merged regions, 5,703,422 bp (5.70 Mb) across 19 contigs
├── extract_colo829_ena.py          # 12-way parallel remote ENA BAM slicer -> indexed CRAMs
├── COLO829R.panel.cram             # 56 MiB indexed normal panel CRAM (+ .crai, 1,602,058 reads)
├── COLO829T.panel.cram             # 193 MiB indexed tumor panel CRAM (+ .crai, 5,349,217 reads)
└── colo829.svx.final.vcf           # latest svx somatic VCF output
```

## 3. Panel Construction & Data Acquisition

Downloading the full 268 GB ENA BAM pair over HTTP is slow (~100–300 KB/s per stream), and the AWS S3 SRA copies (`s3://sra-pub-run-odp/sra/ERR2752449` and `ERR2752450`) strip `SA:Z` supplementary alignment tags when archived in SRA format. Instead, we fetch only the `.bai` indexes locally and slice the exact panel regions directly from the ENA HTTPS BAMs via `samtools view -b -X <remote_bam_url> <local_bai>`, which preserves all original `NM` and `SA` tags and completes in ~5 minutes across 12 parallel workers.

### Step 1: Download truth set, reference, and BAM indexes

```bash
BASE=/media/brentp/elements/workspace/colo829
mkdir -p "$BASE/truth" "$BASE/ref"

# 1. Truth set & published tool VCFs (Zenodo 4716169)
curl -L "https://zenodo.org/api/records/4716169/files/truthset_somaticSVs_COLO829.vcf/content" \
  -o "$BASE/truth/truthset_somaticSVs_COLO829.vcf"
curl -L "https://zenodo.org/api/records/4716169/files/truthset_somaticSVs_COLO829_hg38lifted.vcf/content" \
  -o "$BASE/truth/truthset_somaticSVs_COLO829_hg38lifted.vcf"
curl -L "https://zenodo.org/api/records/4716169/files/updatedTools.zip/content" \
  -o "$BASE/truth/updatedTools.zip"
unzip -o "$BASE/truth/updatedTools.zip" -d "$BASE/truth/updatedTools/"

# 2. GRCh37 reference FASTA (1000 Genomes AWS S3)
aws s3 cp --no-sign-request \
  s3://1000genomes/technical/reference/human_g1k_v37.fasta.gz \
  "$BASE/ref/human_g1k_v37.fasta.gz"
gunzip -kf "$BASE/ref/human_g1k_v37.fasta.gz"
samtools faidx "$BASE/ref/human_g1k_v37.fasta"

# 3. ENA BAM indexes (~9 MB each)
curl -L "https://ftp.sra.ebi.ac.uk/vol1/run/ERR275/ERR2752449/COLO829R_dedup.realigned.bam.bai" \
  -o "$BASE/COLO829R_dedup.realigned.bam.bai"
curl -L "https://ftp.sra.ebi.ac.uk/vol1/run/ERR275/ERR2752450/COLO829T_dedup.realigned.bam.bai" \
  -o "$BASE/COLO829T_dedup.realigned.bam.bai"
```

### Step 2: Build the 5.70 Mb panel CRAMs

`extract_colo829_ena.py` constructs `colo829_panel.bed` (**84 merged intervals, 5.70 Mb**):

1. **±15 kb around every truth breakend** (all 134 breakends across all 68 truth SVs, merging intervals within 5 kb) so every `DEL`, `DUP`, `INS`, `INV`, and **both partner chromosomes** of all 13 interchromosomal `BND`s are fully covered.
2. **3 Mb of contiguous cancer WGS background** for somatic false-positive measurement:
   - `20:13,100,001–15,100,000` (2 Mb; spans 3 truth DELs)
   - `22:33,500,001–34,500,000` (1 Mb; spans 1 truth DEL)

The 84 intervals are split into 90 pieces (`<= 400 kb` each), balanced across 12 parallel `samtools view -b -X` workers, sorted, merged with exact boundary-record deduplication (`qname, flag, rname, pos`), encoded to CRAM against `human_g1k_v37.fasta`, and indexed with `samtools index`:

```bash
python3 /media/brentp/elements/workspace/colo829/extract_colo829_ena.py
```

*(Dependencies: `samtools`, `aws`, `curl`, `unzip`, `python3`.)*

## 4. Running `svx` & Scoring

Run `svx call` in whole-file tumor+normal somatic mode (omit `--region` so all 19 populated contigs are scanned and interchromosomal `BND`s are reciprocally mate-verified across chromosomes):

```bash
BASE=/media/brentp/elements/workspace/colo829

cargo build --release -p svx

./target/release/svx call \
  --bam "$BASE/COLO829T.panel.cram" \
  --normal-bam "$BASE/COLO829R.panel.cram" \
  --reference "$BASE/ref/human_g1k_v37.fasta" \
  --sample COLO829T \
  --threads 8 \
  --out "$BASE/colo829.svx.vcf"
```

Score both `svx` and `GRIDSS 2.10.2` on the exact same `colo829_panel.bed` using [`scripts/eval-colo829.py`](../scripts/eval-colo829.py):

```bash
python3 scripts/eval-colo829.py \
  --truth "$BASE/truth/truthset_somaticSVs_COLO829.vcf" \
  --calls "$BASE/colo829.svx.vcf" \
  --bed "$BASE/colo829_panel.bed" \
  --min-len 50 \
  --label "svx (>=50bp)" \
  --verbose

python3 scripts/eval-colo829.py \
  --truth "$BASE/truth/truthset_somaticSVs_COLO829.vcf" \
  --calls "$BASE/truth/updatedTools/update_tools/COLO829_somatic_gridss-2.10.2.vcf" \
  --bed "$BASE/colo829_panel.bed" \
  --min-len 50 \
  --label "GRIDSS 2.10.2 (>=50bp)"
```

*(When running on the full whole-genome `COLO829T_dedup.realigned.bam` / `COLO829R_dedup.realigned.bam` pair instead of the 5.70 Mb panel CRAMs, pass the full BAMs/CRAMs to `svx call` and omit `--bed` in `scripts/eval-colo829.py` to score genome-wide precision and recall.)*

### Matching Rules in `scripts/eval-colo829.py`

- **Event normalization**: Paired `BND` records (such as in the COLO829 truth VCF, GRIDSS, and `svx` interchromosomal calls) are deduplicated by `EVENT` / canonical breakend pair. Intrachromosomal `BND` pairs (GRIDSS format) are classified into `DEL`, `DUP`, or `INV` from their VCFv4.2 bracket orientation.
- **Panel restriction**: Both truth events and caller PASS events must have both breakends inside `colo829_panel.bed`.
- **Size filter (`--min-len 50`)**: Excludes truth and caller events with `0 < SVLEN < 50 bp` while retaining all `BND` and symbolic unknown-length `<INS>` calls (pass `--min-len 0` to score all 68 truth events including the six `33–49 bp` deletions).
- **Breakpoint matching (`--max-dist 500`)**: Matches one-to-one when chromosomes, SV type, and both breakends agree within `±500 bp` (small tandem duplications `< 500 bp` emitted as sequence-resolved `INS` match truth `DUP`s of compatible length, and truth `INS` matches `INS`/`DUP` within `±500 bp`).

## 5. Reference Results (`svx v28` vs `svx v27` vs `GRIDSS 2.10.2`)

Measured on `COLO829T.panel.cram` (~107×) + `COLO829R.panel.cram` (~35×):

| Caller | DEL (32) | DUP (7) | INS (3) | INV (7) | BND (13) | Overall TP (`>=50 bp`) | FP | Precision | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`svx v28` (CRAM)** | **31 (96.9%)** | **7 (100.0%)** | **2 (66.7%)** | **7 (100.0%)** | **13 (100.0%)** | **60 / 62 (96.8%)** | **0** | **100.0%** | **98.4%** |
| `svx v27` (CRAM) | 31 (96.9%) | 7 (100.0%) | 2 (66.7%) | 7 (100.0%) | 13 (100.0%) | 60 / 62 (96.8%) | 6 | 90.9% | 93.7% |
| **GRIDSS 2.10.2** | 30 (93.8%) | 7 (100.0%) | 1 (33.3%) | 7 (100.0%) | 13 (100.0%) | 58 / 62 (93.5%) | 0 | 100.0% | 96.7% |

### Breakdown of Missed Events & Improvements (`svx v27 -> v28`)

- **Missed truth events (2/62)**:
  - `truthset_30` (`DEL 129,568 bp`, `7:143959226–144088794`, `ARHGEF34P`, `NOT_VALIDATED`): Left breakend lies in a segmental duplication where every spanning read has `MAPQ = 2` (below `svx`'s `MAPQ >= 20` discordant-pair threshold).
  - `truthset_51` (`INS 100 bp`, `14:106333876`, `SUPP_SEQ=PB`): PacBio-only insertion without Illumina support.
- **Zero PASS FPs (`6 -> 0` inside panel BED; `0` outside panel BED as well — all 73 PASS records represent the 60 truth events)**:
  - **Transitive breakend-graph shadow suppression (`FILTER=Transitive`)**: Eliminated all 3 paired-end-only (`!assembled && sa_reads == 0`) shadow calls across short (`67–124 bp`) chained segments (`1:87337011 -> 10:33386464`, `3:26431916 -> 6:26194406`, `15:23712619–23717165`). Also revealed that `truthset_7` (`3:25400602 -> 12:72666892`, 44 PE + 28 SA) had previously been masked by its own shadow call because `3:25400602` sits in a 357× uniquely-mappable cancer amplicon (`> 2.8×` median depth); relaxing the upper depth cap on high-MAPQ (`low <= 0.35 * mq20`) somatic breakends recovers the true primary `truthset_7` breakend directly.
  - **Exact symmetric phased-haplotype matched-normal scoring (`NormalModel`)**: Preserving the exact phased `(alt_hap, no-SV bg_haps)` and `(ds, de, micro)` split-duplication junction models from tumor verification into `filter_calls_with_normal` (with `ma <= 4`, removing the asymmetric `bwa_clean_nm >= 4` normal veto, and adding bilateral discordant-mate checks for `<INS>` and widened imprecise-DEL pair matching) cleanly filters germline repeat/VNTR variants adjacent to flanking SNPs/indels (`15:23686070` `INS 60 bp`, plus `13 -> 5` FPs on the 58.6 Mb `HG002 chr19` 2:1 null check and `1 -> 0` FP on `somatic100x`).
  - **Relative normal-vs-tumor VAF enrichment (`na >= 1 && naf >= 0.25 * taf`)** and **direct-repeat / Alu-Alu breakpoint-homology one-sided read-origin guard (`>= 70%` 60-bp identity on both flanks with zero `MAPQ >= 20` reads from one flank)**: Eliminated Alu-Alu copy-collapse FPs (`5:178968014–178968329`, `20:15075950–15076392`, and out-of-panel `7:104499677–104500079`) with zero TP loss.

## 6. Caveats & Complementary Somatic Checks

- **Panel vs. whole-genome precision**: Because `colo829_panel.bed` covers 5.70 Mb (enriched around truth events plus 3 Mb of contiguous `chr20`/`chr22`), pair it with larger contiguous background checks:
  - **15 Mb real NovaSeq 1:1 null somatic check** (`.sv-harness/somatic100x/real_halfA.bam` vs `real_halfB.bam`, disjoint read-pair halves of HG002 `chr20:1–15M`): **`0` PASS FPs**.
  - **123 Mb real NovaSeq 2:1 depth-asymmetric null somatic check** (disjoint 67% ~22× vs 33% ~11× read-pair splits of whole HG002 `chr19` [58.6 Mb, Alu/VNTR-dense] and strictly blind `chr20` [64.4 Mb]): `chr19` dropped **`13 -> 5` PASS FPs** (`-62%`), blind `chr20` had **`3` PASS FPs** (**`8` FPs / 123 Mb = `0.065 FPs/Mb`**).
  - **100× synthetic multi-VAF somatic benchmark** (`.sv-harness/somatic100x/tumor_100x.bam` vs `normal_100x.bam` and `normal_30x.bam`, 90 somatic SVs across 5%/10%/20% VAF): **`71/90` strict (`78.9%`) / `74/90` location-aware (`82.2%`), `0` FP (`100.0%` precision)** on both 100× and 30× matched normals (see [`experiment-early-assembly.md`](experiment-early-assembly.md)).
- **Sparse-contig library stats**: On sparse panel contigs (`1–19`), `sample_bam_stats` may sample empty windows and fall back to default insert-size parameters (`380 ± 165`) until a densely populated contig (`chr20`, `527 ± 119`) is reached. On full WGS BAMs/CRAMs, every contig auto-estimates its true insert distribution directly.
- **Sex chromosomes**: COLO829 is a male donor (`X` is haploid in normal and hemizygous/rearranged in tumor). Somatic mode disables germline diploid depth-drop filters, so all 5 `chrX` `DMD` deletions (`truthset_64–68`) are called cleanly, though germline calling on `chrX`/`chrY` remains autosomal-diploid only.

## 7. Full chr19 + chr20 Tumor-Only Benchmark & `v29` Precision Improvements

Using the full repaired GRCh37 tumor BAM (`COLO829T_dedup.realigned.bam`, MD5 `feeec993550db2afb048c5823038eb3a`, 122.2 Mb across chr19 [`86.6×`] and chr20 [`124.6×`]) scored against the public GRCh37 long-read COLO829/COLO829BL truthsets from Zenodo `4716169` (`COLO829_COLO829BL.pacbio.pbsv.vcf` + `COLO829[BL].nanopore.sniffles.vcf` + `truthset_somaticSVs_COLO829.vcf`; Recall on `980` 2-tech `>=50 bp` Consensus events [`410 DEL`, `570 INS`], Precision on `2,667` `>=30 bp` Union events):

### Structural Precision Improvements (`svx v28 -> v29`)

1. **Assembled somatic `DEL >= 150 bp` Alu/direct-repeat collapse guard (`crates/svx/src/early.rs`, `call.rs`)**: Flags local-assembly somatic deletions with any of four homology-collapse signatures — non-alt/reference reads crossing the deletion junction cleanly (`ref_junc_frags >= 3 && 2 * ref_junc_frags >= alt_frags`), `< 2` `MAPQ >= 10` SV-supporting fragments, unshifted supporting-fragment `TLEN` (`med_tl < insert_median + 20 && p75_tl < insert_median + 0.30 * svlen` for `>= 180 bp`), or direct-repeat breakpoint homology (`>= 35/50` on both flanks with one-sided `MAPQ >= 20` read origin) — and filters them as `RepeatShift` **only when** `PE < 2` and `DEPTHR >= 0.72` (so genuine deletions with pair or depth support are never lost). Cuts chr19+chr20 tumor-only `DEL` FPs **`665 -> 171` (`-74.3%`)** at `-3/410` (`-0.7%`) DEL recall.
2. **Eliminate phantom soft-clip inflation on pair-only `INV`/`DUP` and add `SA`-only `>= 1 kb` `DEL` depth check (`crates/svx/src/rearr.rs`)**: When `SA == 0`, `refine_cluster_bps` refines coordinates from local clip piles without adding unrelated soft-clips to `call.frags` / `SR` or marking the call `PRECISE`; pair-only `INV`s require `PE >= 6` (reciprocal) or `>= 10` (single-orientation); `SA`-only `DEL >= 1 kb` with `PE == 0` requires `DEPTHR < 0.85`. Cuts chr19+chr20 `INV` FPs **`63 -> 32` (`-49.2%`)** with `0` TP loss.
3. **MEI alignment-length and bilateral support guard (`crates/svx/src/mei.rs`)**: Requires `aligned_max >= 40 bp` (or `>= 32 bp` with `>= 2` fragments per side), and for `SVA` (whose consensus carries a `(CCCTCT)n` hexamer/VNTR) requires `aligned_max >= 45 bp && min_side >= 2`. Cuts chr19+chr20 `MEI` FPs **`69 -> 26` (`-62.3%`)** with `0` TP loss (`29 -> 29` TPs; `100%` of `somatic100x` 5%–20% VAF Alu TPs retained).
4. **Prototyped & rejected (`P4`: tighter symbolic `<INS>` clip/TSD/low-MQ thresholds)**: Adding `low_mq / total > 0.40` or `min_hq_side = 2` on overhang `<INS>` and `(pos_r - pos_l).abs() <= 40` on `disc_mate_ins_calls` dropped `15` real tandem-repeat Consensus INS TPs (`PE = 30–167`), so it was reverted.

### Results on Full chr19 + chr20 (`122.2 Mb`, `>= 50 bp`, Tumor-Only vs Germline/Diploid)

| Caller & Mode | Calls | Strict P | Strict R | Strict F1 | Loc-aware P | Loc-aware R | Loc-aware F1 | Loc FPs | Manta-only (Loc) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`svx v29 --somatic` (tumor-only)** | **1,320** | **40.2%** | **46.1%** | **43.0%** | **59.5%** | **65.7%** | **62.4%** | **535** | **25** |
| `svx v28 --somatic` (tumor-only) | 1,892 | 28.4% | 46.4% | 35.2% | 41.8% | 66.0% | 51.2% | 1,101 | 26 |
| `Manta 1.6.0 --tumorBam` (tumor-only) | 931 | 39.6% | 31.4% | 35.1% | 47.4% | 38.0% | 42.1% | 490 | — |
| `svx` germline (repaired BAM) | 682 | 62.9% | 38.6% | 47.8% | 84.2% | 50.7% | 63.3% | 108 | 64 |
| `Manta 1.6.0` diploid (repaired BAM) | 529 | 73.5% | 34.3% | 46.8% | 83.9% | 39.3% | 53.5% | 85 | — |

All tumor-normal and synthetic somatic regression checks remained unchanged on `v29`: COLO829 5.70 Mb panel **`60/62 (96.8%), 0 FP (100.0% Prec)`**, `somatic100x` `tn100` **`74/90, 0 FP`**, and 15 Mb real NovaSeq null **`0 FP`**.

### Open Avenues for Further Tumor-Only Precision Gains
- **`INV` (`32` FPs) & `DUP` (`31` FPs)**: Remaining `DUP`/`INV` tumor-only calls are mostly tandem-repeat or segmental-duplication pair/SA clusters with flat copy-number depth (`DR ≈ 0.9–1.15`) or inverted-Alu micro-homology; checking breakend inverted-repeat homology and requiring reciprocal/copy-number support for low-AF non-SA `DUP`s in `TR` regions should further reduce these without hurting real somatic rearrangements.
- **Symbolic `<INS>` in tandem repeats (`10–49 bp` small indels)**: On HG002 GIAB v5.0q, `6/6` germline `sym_oh` FPs and `10/17` `--somatic` `sym_oh` FPs are genuine `10–49 bp` tandem-repeat insertions where `reenters_ref_small` cannot use unique 18-mers inside the repeat array; a tandem-repeat-aware phased length check (without blindly filtering heterozygous alleles via raw spanning CIGARs) could further close the last precision gap to Manta without sacrificing `3.4×` higher recall.

## 8. Insertion Precision Improvements (`svx v29 -> v30`)

To close the insertion (`INS`) precision gap to Manta without overfitting to COLO829 or regressing HG002 germline accuracy, all ideas were evaluated jointly across four independent benchmarks: **HG002 30× NovaSeq GRCh38 chr19+chr20** (germline & `--somatic`, GIAB v5.0q gold-standard truth: `1,846 >=50 bp` [`661 DEL`, `1,185 INS`]), **COLO829T 107× HiSeq X Ten GRCh37 chr19+chr20** (`122.2 Mb`, `--somatic` tumor-only), **`somatic100x`** (`5%/10%/20%` VAF T/N), and the **COLO829 5.70 Mb tumor-normal panel**.

### Structural Insertion Precision Improvements (`crates/svx/src/early.rs`)

1. **Paired-end inward-anchor confirmation for `>= 250 bp` MEIs**: Any genuine Alu (`~300 bp`), L1, or SVA insertion generates inward-facing interchromosomal or unmapped discordant mate anchors (`mate_tid != tid`) within `±500 bp` of the insertion site (including every `5%` VAF somatic Alu in `somatic100x`, min `7` anchors; every HG002 MEI TP, min `11`; every COLO829 LR_TP MEI, min `43`). Requiring `>= (0.06 * med).round().clamp(5, 7)` inward interchromosomal/unmapped mate fragments cuts COLO829 `MEI` FPs **`26 -> 9` (`-65%`, `52.7% -> 75.7%` prec)** and lifts HG002 germline `MEI` precision **`96.9% -> 100.0%` (`31/31`, `0` FP)** with zero TP loss on HG002 or `somatic100x`.
2. **Foreign-island / decoy-exon geometry guard, interchromosomal/unmapped anchor coherence, and local-reference clip guard in `disc_mate_ins_calls` (`sym_PE`)**:
   - **Foreign-island guard**: Reads from a remote retrocopy exon, dispersed repeat copy, or missing decoy contig map only to a short `[pos_l, pos_r]` island (`pos_r - pos_l > 25 bp`), producing a tight left-clip pile at `pos_l` and right-clip pile at `pos_r` where reads are trapped inside `[pos_l, pos_r]` (often double-clipped) rather than anchoring in the left (`< pos_l - 10`) and right (`> pos_r + 10`) flanks. Rejecting sites where `< 20%` of both clip piles extend past the opposite boundary (and `dbl_f >= 0.30 || !in_repeat`) eliminates high-support (`SR = 50–179, PE = 30–140`) foreign-island artifacts with zero TP loss.
   - **Anchor coherence & depth scaling**: Require `>= 50%` of each discordant anchor cluster to be interchromosomal or unmapped (rejecting same-chrom `|tlen| > 5 kb` DEL/DUP/INV artifacts while preserving real MEIs on Alu-rich chromosomes like `chr19`), and scale somatic `min_side = ((0.08 * med).round()).max(6)` (germline unchanged at `0.28 * med`).
   - **Local-reference clip guard**: Reject `disc_mate_ins_calls` piles where `>= 60%` of 12-bp junction-adjacent clip probes match local reference within `±200 bp` (small tandem-repeat indels miscalled as `<INS>`).
   - Together, these lift `sym_PE` precision from **`31.6% -> 66.7%` (`52 -> 10` FPs, `-81%`)** on COLO829, **`89.5% -> 100.0%` (`17/17`, `0` FP)** on HG002 germline, and **`80.0% -> 95.0%` (`5 -> 1` FP)** on HG002 `--somatic`.
3. **Collapsed total-depth (`MAPQ>=20 + MAPQ<20`) & low-MAPQ satellite guard on `OhPair` and `Assem_split`**: `call::finish`'s `MaxDepth` checks only `MAPQ >= 20` depth, missing pericentromeric/satellite collapses where `MAPQ < 20` reads inflate total depth `4×–15×`. Filtering `OhPair` and `Assem_split` `<INS>` calls when `(mq20_d + low_d) > 3.5 * med || low_d / (mq20_d + low_d) > 0.60` removes ~`60` pericentromeric/satellite FPs on COLO829 with zero HG002 germline TP loss.
4. **Somatic `OhPair` `AF >= 0.10` floor, non-TR foreign-island guard & `diff > 10` deletion-overhang check**: Requiring `AF >= 0.10` on unknown-length overhang-only `<INS>` in `--somatic` mode (all `somatic100x` 5%–20% VAF `sym_oh` TPs have `AF >= 0.11`; germline already requires `AF >= 0.25`), adding the non-TR foreign-island check, and tightening the `10 < diff <= 20` opposite-flank deletion check improves COLO829 `sym_oh` precision **`53.7% -> 61.1%` (`181 -> 130` FPs, `-28%`)**.
5. **Non-TR somatic `FlatDepth` guard on `Assem_split` (`cand.dup_span >= 300 bp`, `AF >= 0.25`)**: Extends the existing germline copy-number depth check (`DR < 1.15` somatic / `1.20` germline) to non-TR somatic split-overhang duplications, lifting HG002 `--somatic` `Assem_split` precision **`90.7% -> 95.1%` (`39/39` TPs, zero TP loss)** and COLO829 `Assem_split` **`66.7% -> 71.8%`**.

### Prototyped & Rejected / Refined Ideas (Documented to Prevent Regressions)
- **Raw spanning-read small-CIGAR (`8–47 bp`) filter on `OhPair`**: Rejected — killed `16` real heterozygous VNTR insertions on COLO829 where one allele carries a small `+15 bp` TR expansion and the other carries a `+150 bp` SV expansion.
- **Hard `mean_q >= 15–18` clip filter in `disc_mate_ins_calls`**: Rejected — Illumina NovaSeq poly-A/T tails systematically carry low base qualities, dropping `1–5` real HG002 germline MEI/insertion TPs.
- **Hard per-anchor `mate_tid != tid` filter in `disc_mate_ins_calls`**: Refined to `>= 50%` interchromosomal/unmapped per side — on Alu-dense `chr19`/`chr20`, a minority (`10–15%`) of real Alu insertion mates align to other Alus on the same chromosome.
- **Chromosome-median `oh_cov` scaling and `brk_n`-scaled `OhPair` `min_side`/`min_brk_frac`**: Rejected — GC-rich `30×` regions on `107×` `chr19` fail global `oh_cov`, and `brk_n` counts fragments over a `250–600 bp` window (`3×–5×` true depth), causing `27` lost COLO829 Consensus INS TPs; true breakpoint `AF = alt / (alt + ref_reads)` avoided this completely.

### Cross-Dataset Validation (`svx v29` vs `svx v30` vs `Manta`)

#### A. COLO829T Full chr19 + chr20 (`122.2 Mb`, 107× GRCh37, `--somatic` tumor-only; Recall on `977` Consensus `>=50 bp` [`446 DEL`, `531 INS`], Precision on Union `>=30 bp`)

| Caller | Scope | Calls | Strict P | Strict R | Strict F1 | Loc-aware P | Loc-aware R | Loc-aware F1 | Manta-only (Loc) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `svx v29 --somatic` | `DEL+INS` | 1,252 | 44.6% | 48.9% | 46.7% | 65.3% | 67.9% | 66.5% | 26 |
| **`svx v30 --somatic`** | **`DEL+INS`** | **1,125** | **49.6%** | **48.9%** | **49.3%** | **71.5%** | **67.7%** | **69.5%** | **28** |
| `Manta 1.6.0 --tumorBam` | `DEL+INS` | 734 | 51.5% | 34.3% | 41.2% | 56.3% | 38.0% | 45.3% | — |
| `svx v29 --somatic` | `INS` only | 761 | 29.4% | 33.1% | 31.2% | 63.3% | 68.0% | 65.6% | 4 |
| **`svx v30 --somatic`** | **`INS` only** | **634** | **35.2%** | **33.1%** | **34.1%** | **74.0%** | **67.6%** | **70.6%** | **6** |
| `Manta 1.6.0 --tumorBam` | `INS` only | 161 | 75.2% | 19.2% | 30.6% | 96.9% | 26.0% | 41.0% | — |

- Across **ALL SV types (`DEL+INS+DUP+INV`)**: `svx v30` achieves **`47.1%` Strict P / `67.8%` Loc-aware P (`384` FPs)** vs `svx v29`'s `42.7% / 62.2%` (`499` FPs) and Manta `--tumorBam`'s `46.5% / 50.6%` (`421` FPs). On `INS`, `svx v30` finds **`227` insertions missed by Manta** vs only **`6` Manta-only insertions**.
- **COLO829 `INS` subtype precision (`v29 -> v30`)**: `Assem_gap` `97.4% -> 97.4%` (`189/194`), `Assem_split` `66.7% -> 71.8%` (`28/39`), `MEI` `52.7% -> 75.7%` (`28/37`), `sym_PE` `31.6% -> 66.7%` (`20/30`), `sym_oh` `53.7% -> 61.1%` (`204/334`).
- **COLO829 `v30` missed-event funnel (`531` Consensus INS)**: `359` Found (`67.6%`), `22` Filtered (`Small`: 8, `LowSupport/RefGenotype`: 8, `MaxDepth`: 2, other: 4), `6` WrongType, `144` Nothing.

#### B. HG002 30× NovaSeq chr19 + chr20 (`123 Mb`, GRCh38 GIAB v5.0q confident BED: `1,846 >=50 bp` [`661 DEL`, `1,185 INS`], 1-to-1 matching)

| Caller & Mode | Scope | Calls | Strict P | Strict R | Strict F1 | Loc-aware P | Loc-aware R | Loc-aware F1 | Manta-only (Loc) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `svx v29` germline | `DEL+INS` | 645 | 71.2% | 24.9% | 36.9% | 95.8% | 33.5% | 49.6% | 29 |
| **`svx v30` germline** | **`DEL+INS`** | **642** | **71.5%** | **24.9%** | **36.9%** | **96.3%** | **33.5%** | **49.7%** | **29** |
| `Manta 1.6.0` diploid | `DEL+INS` | 293 | 82.6% | 13.1% | 22.6% | 94.2% | 15.0% | 25.8% | — |
| `svx v29` germline | `INS` only | 361 | 52.1% | 15.9% | 24.3% | 96.1% | 29.3% | 44.9% | 13 |
| **`svx v30` germline** | **`INS` only** | **358** | **52.5%** | **15.9%** | **24.4%** | **96.9%** | **29.3%** | **45.0%** | **13** |
| `svx v29 --somatic` | `INS` only | 410 | 47.3% | 16.4% | 24.3% | 92.2% | 31.9% | 47.4% | 11 |
| **`svx v30 --somatic`** | **`INS` only** | **401** | **48.4%** | **16.4%** | **24.5%** | **93.8%** | **31.7%** | **47.4%** | **11** |
| `Manta 1.6.0` diploid | `INS` only | 102 | 65.7% | 5.7% | 10.4% | 99.0% | 8.5% | 15.7% | — |

- **Zero germline regression**: `svx v30` germline preserves `100.0%` of `v29` recall (`618/618` overall, `347/347` INS, `271/271` DEL) while raising INS precision to **`96.9%`** (`MEI` `100.0%`, `sym_PE` `100.0%`) and overall precision to **`96.3%`** — outperforming Manta diploid in both precision (`96.3%` vs `94.2%`) and recall (`33.5%` vs `15.0%`; `371` svx-only TPs vs `29` Manta-only).
- **Tumor-normal somatic regression checks**: COLO829 5.70 Mb panel **`60/62 (96.8%), 0 FP (100.0% P, 98.4% F1)`**; `somatic100x` T/N **`74/90, 0 FP (100.0% P)`**.

## 9. Depth-Invariant Paralog Homology & Somatic Copy-Number Guards (`svx v30 -> v31`)

To close the remaining `INV`/`DUP` and tumor-only `DEL` precision gaps without introducing fixed depth cutoffs (preserving depth-invariance from `15×` to `300×+`) or overfitting:

### Structural Changes (`crates/svx/src/call.rs`, `rearr.rs`, `early.rs`)
1. **Unified breakend 11-mer paralog homology check (`call::breakend_kmer_sim`)**: Computes direct (`dir_sim`) and reverse-complement (`rc_sim`) 11-mer overlap across `±250 bp` flanking both breakends of pair-only (`SA == 0` / `IMPRECISE`) rearrangements:
   - **`INV` (`SA == 0`)**: Rejects pair-only inversions when `rc_sim >= 0.12 || dir_sim >= 0.12` (paralogous inverted/direct repeats such as Alu/LINE/segdup causing false `FF`/`RR` mate mismapping; all `14/14` COLO829 real somatic `INV` breakends have `rc_sim <= 0.03`).
   - **Somatic `DUP` (`SA == 0`)**: Rejects pair-only duplications when `dir_sim >= 0.15 && DR < 1.15`, or `DR < 1.00` (dropped/flat internal depth contradicting a duplication at any VAF), or `AF >= 0.25 && DR < 1.15` (preserving split-read-confirmed `SA > 0` tumor duplications and low-VAF `5%–20%` `somatic100x` duplications).
   - **`IMPRECISE` pair-only `DEL >= 1 kb`**: Filters as `RepeatShift` when `dir_sim >= 0.12 && DR >= 0.85` (paralogous direct-repeat pair mismapping) and as `FlatDepth` in somatic mode when `(AF >= 0.20 && DR >= 0.88) || DR >= 1.00`.
2. **High-AF somatic assembled `DEL` copy-number guard**: In `--somatic` mode, filters `>= 250 bp` deletions with `AF >= 0.40` and flat/elevated internal depth (`DR >= 0.88`) as `FlatDepth`, leaving all low-VAF (`5%–20%`) somatic deletions untouched.

### Results (`svx v30 -> v31`)
- **COLO829T full chr19 + chr20 (`122.2 Mb`, `--somatic` tumor-only)**:
  - **`ALL_SV` (`DEL+INS+DUP+INV`)**: Strict P **`47.2% -> 49.1%`**, Loc-aware P **`67.9% -> 70.9%`** (`+3.0 pp`, FPs `383 -> 334`, vs Manta `--tumorBam` `46.7% / 50.8%`).
  - **`DEL`**: Precision **`68.2% -> 71.0%`** (`+2.8 pp`, `-19` FPs) at unchanged Consensus recall **`67.7%` (`302/446`)**.
  - **`DUP`**: `34 -> 20` (`-41%`); **`INV`**: `33 -> 17` (`-48%`).
  - **`INS`**: Unmasking `<INS>` calls previously suppressed near false `INV` breakends gained **`+2` Consensus TPs** (`359 -> 361`, **`68.0%`** recall at **`74.1%`** Loc-aware P, **`70.9%`** F1).
  - **`DEL+INS` overall**: Loc-aware **`72.8% P / 67.9% R / 70.2% F1`** (`319` svx-only TPs vs `27` Manta-only).
- **HG002 30× chr19 + chr20 (`123 Mb`, GIAB v5.0q)**:
  - **Germline**: `INV` FPs dropped **`12 -> 4` (`-67%`)**, `DEL` unchanged (`95.4%`, `271/284`), `INS` gained **`+1` TP** (`347 -> 348`, `96.9%` P, `29.4%` R), overall **`96.3% P / 33.5% R / 49.7% F1`**.
  - **`--somatic` tumor-only**: `DEL` precision jumped **`86.9% -> 89.9%`** (`+3.0 pp`, `-11` FPs, `0` TP loss), `INV` dropped **`15 -> 4` (`-73%`)**, `DUP` dropped **`20 -> 9` (`-55%`)**, `INS` gained **`+2` TPs** (`376 -> 378`, `93.8%` P), overall `DEL+INS` Loc-aware **`92.1% P / 35.9% R / 51.7% F1`**.
- **Tumor-normal somatic regression checks**: COLO829 5.70 Mb panel **`60/62 (96.8%), 0 FP (100.0% P, 98.4% F1)`**; `somatic100x` T/N **`74/90, 0 FP (100.0% P)`**.

## 10. Overhang-Pair MEI Resolution, 1-Mismatch Stitching & Lazy `bg_haps` Scoring (`svx v31 -> v32`)

To resolve unknown-length `<INS>` calls (`OhPair`) to exact sequence/length without overfitting or introducing fixed depth cutoffs (`15×` to `300×+` depth-invariant):

### Structural Changes (`crates/svx/src/mei.rs`, `crates/svx/src/early.rs`)
1. **Overhang-pair MEI resolution (`mei::place_overhang_pair`)**: In `verify_cluster`, when an opposing assembled overhang pair (`OhPair`) passes bilateral read-likelihood verification, align both overhangs (`r_seq`, `l_seq`) against the MEI consensus library (excluding variable-VNTR `SVA`). When both ends agree on family/strand (or one end aligns `>= 40 bp` and the opposite overhang carries the matching 3' poly-A/T tail) and reach the consensus 3' end with `>= 150 bp` span, upgrade the symbolic `<INS>` to a sequence-resolved MEI call (`SVLEN`, exact oriented sequence, `MEI=<family>`). Exempt sequence-verified interspersed `MEI_OhPair` calls (`c.joined && c.family.is_some()`) from the local tandem-duplication `FlatDepth` check (`!c.joined && c.family.is_none()`) and the unknown-length somatic `AF < 0.10` floor (`c.family.is_none()`), preserving low-VAF somatic MEIs (`5%–10%` VAF) while retaining the `MaxDepth` satellite guard.
2. **1-mismatch tolerant overhang stitching (`stitch_overhangs`)**: When exact unique overlap fails for an opposing overhang pair, allow a single substitution mismatch (`mm <= 1`) across long (`>= 18 bp`) unique overlaps (`occurrences(local_ref, end/beg) == 0`), recovering exact inserted sequence when a single sequencing error sits in the overlap zone.
3. **Lazy `bg_haps` evaluation in `verify_cluster`**: Evaluate `< 50 bp` background contigs (`bg_haps`) only on candidate `OhPair` alt reads (`r.bwa_clean_nm == 255` and beating reference on `left_junc`/`right_junc`) with early exit once `bg_m <= 3 && bg_c <= min_cand_c + 2.0`, eliminating ~95% of redundant alignments with mathematically identical results.

### Prototyped & Reverted Ideas (Documented to Prevent Regressions)
- **Tip-probe widening in `reenters_ref_small` (`15-mer` tip / `350 bp` window) & `±4 bp` banded `bg_haps` scoring**: Tested to eliminate the remaining `6` HG002 germline `sym_oh` FPs (`chr19:17450776`, `23265565`, `29391076`, `48290282`, `chr20:31887855`, `57391962`). Inspection showed all `6/6` are genuine `18–44 bp` sub-threshold expansions inside `50–120 bp` STRs/homopolymers where neither overhangs nor spanning `bg_haps` reach unique flanking sequence; both changes removed `0/6` HG002 `sym_oh` FPs while dropping `7` real COLO829 Consensus insertions (including `1,456 bp`, `431 bp`, and `222 bp` events), so both were reverted.

### Cross-Dataset Validation (`svx v31` vs `svx v32` vs `Manta`)

#### A. HG002 30× NovaSeq chr19 + chr20 (`123 Mb`, GRCh38 GIAB v5.0q official Truvari + `scripts/sv-funnel.py`, `1,790` truth SVs)

| Caller & Mode | Strict TP | Strict FP | Strict P | Strict R | Strict F1 | Loc-aware TP | Loc-aware FP | Loc-aware P | Loc-aware R | Manta-only (Strict) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`svx v32` germline** | **503** | **40** | **92.1%** | **28.1%** | **43.1%** | **780** | **25** | **96.15%** | **43.6%** | **20** (vs **249** svx-only) |
| `Manta 1.6.0` diploid | 274 | 25 | 91.0% | 15.3% | 26.3% | 361 | 12 | 96.12% | 20.2% | — |
| `svx v32 --somatic` | 526 | 65 | 88.2% | 29.4% | 44.1% | 843 | 54 | 92.55% | 47.1% | — |

- **`MEI_OhPair` impact on HG002**: Upgraded `20` germline (`22` `--somatic`) `<INS>` calls in GIAB BED to full-length sequence-resolved `Alu`/`MEI` records with **`0` FPs (`100.0%` precision)**, lifting `INS 300–999 nonTR` Strict recall by **`+52%` (`21 -> 32` of `101`)**. `svx v32` germline beats Manta diploid in **both Strict precision (`92.1%` vs `91.0%`) and Location-aware precision (`96.15%` vs `96.12%`)** at **`1.84×` Strict / `2.16×` Location-aware recall**.
- **HG002 germline missed-event funnel (`1,790` truth SVs)**: `503` strict, `277` ins-location, `20` wrong-length, `70` wrong-type, `211` filtered (`LowSupport`: 107, `RepeatShift`: 44, `Small`: 23, `Unbridged`: 11, `MaxDepth`: 9, `FlatDepth`: 8, `LowQual`: 5, `LowAlleleFraction`: 3, `RefGenotype`: 1), `709` none.

#### B. COLO829T Full chr19 + chr20 (`122.2 Mb`, 107× GRCh37, `--somatic` tumor-only; `999` LR Consensus [`413 DEL`, `586 INS`], `1,821` LR+Somatic Union, `±500 bp` 1-to-1 matching)

| Caller | Scope | Calls | Strict P | Strict R | Strict F1 | Loc-aware P | Loc-aware R | Loc-aware F1 | Manta-only (Strict / Loc) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `svx v31 --somatic` | `DEL+INS` | 1,109 | 47.3% | 46.0% | 46.7% | 68.1% | 68.4% | 68.2% | — |
| **`svx v32 --somatic`** | **`DEL+INS`** | **1,110** | **47.5%** | **46.2%** | **46.9%** | **68.0%** | **68.4%** | **68.2%** | **33 / 23** (vs **165 / 330** svx-only) |
| `Manta 1.6.0 --tumorBam` | `DEL+INS` | 734 | 48.1% | 31.3% | 37.9% | 53.8% | 35.9% | 43.1% | — |
| `svx v31 --somatic` | `ALL_SV` | 1,146 | 46.5% | 46.0% | 46.3% | 66.7% | 68.4% | 67.5% | — |
| **`svx v32 --somatic`** | **`ALL_SV`** | **1,148** | **46.7%** | **46.2%** | **46.5%** | **66.6%** | **68.4%** | **67.4%** | — |
| `Manta 1.6.0 --tumorBam` | `ALL_SV` | 852 | 46.8% | 33.0% | 38.7% | 51.8% | 37.6% | 43.6% | — |

- **`MEI_OhPair` & stitching on COLO829**: `27/27 (100.0%)` Loc-aware and `25/27 (92.6%)` Strict precision on `MEI_OhPair`; `Assem_gap` grew `194 -> 200` (`190/200 = 95.0%` Loc-aware, `+2` Strict TPs, `0` lost TPs across both Strict and Loc-aware).
- **Tumor-normal somatic regression checks**: COLO829 5.70 Mb panel **`60/62 (96.8%), 0 FP (100.0% P, 98.4% F1)`**; `somatic100x` T/N **`74/90 (82.2%), 0 FP (100.0% P)`** (`21.6s`).

## 11. Tumor-only re-score on one scorer (`v31`, `v32`, `v34`, Manta), 2026-11-29

The script behind sections 7–10 was not kept, and their truth counts differ (980, 977, 999 events),
so earlier rows are not comparable with each other. `scripts/eval-colo829-tumoronly.py` now fixes
the method: recall on pbsv DEL/INS ≥ 50 bp (PASS, non-reference in tumor or normal) with a Sniffles
call (tumor or normal) of the same type within 500 bp (1,049 events: 449 DEL, 600 INS); precision
against the union of pbsv, both Sniffles sets and the somatic truth set (≥ 30 bp); one-to-one
matching for recall; strict also needs sizes within 0.7. Saved `v31`/`v32` VCFs and Manta's
`tumorSV.vcf.gz` were re-scored; `v34` (`0f1a25ee…`) was run with `--somatic`, tumor only, on
`COLO829T_dedup.realigned.bam` chr19 and chr20.

| Caller | Scope | Calls | Strict P | Strict R | Loc P | Loc R | Loc FP |
|---|---|---:|---:|---:|---:|---:|---:|
| `svx v31` | DEL+INS | 1,129 | 48.4% | 44.7% | 72.0% | 64.1% | 316 |
| `svx v32` | DEL+INS | 1,131 | 48.5% | 44.9% | 72.0% | 64.2% | 317 |
| **`svx v34`** | **DEL+INS** | **1,123** | **50.2%** | **46.2%** | **72.8%** | **64.4%** | **305** |
| Manta 1.6.0 `--tumorBam` | DEL+INS | 852 | 48.8% | 32.1% | 57.7% | 37.4% | 360 |
| `svx v32` | DEL | 472 | 69.1% | 65.0% | 73.1% | 67.7% | 127 |
| `svx v34` | DEL | 497 | 66.6% | 66.1% | 71.4% | 68.8% | 142 |
| `svx v32` | INS | 659 | 33.8% | 29.8% | 71.2% | 61.5% | 190 |
| `svx v34` | INS | 626 | 37.2% | 31.3% | 74.0% | 61.2% | 163 |

`v32 → v34`: insertions improve (strict P +3.4 pp, R +1.5 pp; 27 fewer location FPs); deletions gain
recall (+1.1 pp) but add 15 location FPs. Overall F1 rises 46.6% → 48.1% strict and 67.8% → 68.4%
location-aware.

Runtime: `v32` took 777 s (chr19) and 1,013 s (chr20). `v34` calling itself is now about 320 s and
380 s, but its mate-recruitment phase adds 558 s and 607 s for only 4 and 2 fills (409 and 390 sites,
about 2,000 region queries each), and peak RSS reaches 4.7–5.3 GB. At 87–125× in a BAM, the 20 kb
query windows chosen for CRAM containers decode thousands of reads per query. BAM input needs
narrow per-mate queries, or recruitment needs a depth-aware cap.

## 12. Tumor-only precision (S1+S3+S2) & local `<INS>` resolution (G2) on `sv-harness` (`bc7fdd2`), 2026-12-04

Baseline `sv-harness` (`bc7fdd2`, binary SHA256 `a805e8e8…`) vs final binary `4575a12c…`:

- **S1 + S3 (DEL/DUP precision)**:
  - Fixed `OverBridgedDel` (`filter.rs`) to compare `bridge` against un-inflated `gap_reads` (not `PE`-inflated `frags`) and fire for `PE < 4` (`b > 2*gap_reads` unconditionally, or `b > 1.5*gap_reads && !loss_shown`).
  - Added unpaired `>= 500 bp` assembled `DEL` guard (`PE == 0 && !loss_shown`).
  - Calibrated somatic `del_collapse_suspect` (`verify.rs`): `alt_tlens` cap `2000 + del_len`, `insert_sigma`-aware `tlen_unshifted` (`<= -200 bp`), indel-tolerant 11-mer `seq_kmer_sim >= 0.30` on one-sided HQ `dr_hom`, and `DEL_COLLAPSE_MIN_PAIRS` `2 -> 4`.
  - Required 2σ positive depth gain (`gain_shown_sigma(..., 2.0)`) on somatic `PE`-only `Rearr DUP` + unconditional `DupParalog` at `dir_sim >= 0.25` + intra-`rearr` imprecise `DUP` dedup under precise SA-`DUP` (`rearr.rs`).
  - Required 2σ depth loss (`loss_shown_sigma(..., 2.0)`) and assembly `N`-gap rejection (`call::spans_n_gap`) on `PairOnly DEL >= 1 kb`.
- **S2 (Tumor-only `<INS>` precision)**:
  - Added somatic VAF-invariant collapsed-paralog effective copy-depth guard on non-MEI `OhPair` (`(REFR + 0.5*SUP) >= 0.90*med` when `AF < 0.50`), TR somatic `OhPair` AF floor (`0.20` inside TR, `0.10` outside TR), `DiscMateIns` independent-PE check (`ovl/PE < 0.65`), and wired consensus `small_indels` background haplotypes into `verify_oh_pair`.
- **G2 (Local-only `<INS>` resolution, zero cross-contig I/O)**:
  - Included `hub_overhangs` in `stitch_overhangs` (`diff` `-65..=65`, keeping `OhPair` fallback for `>= 40 bp` stitches) and added `resolve_oh_pair_locally` (bounded acyclic `k=31/45/61` local path search over in-RAM tile reads with non-reference target k-mer guard).

| Caller (`COLO829T` `19+20`, n=1,049) | Scope | Calls | Strict P | Strict R | Strict F1 | Loc P | Loc R | Loc F1 | Loc FP |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `sv-harness` (`a805e8e8`) | DEL+INS | 1,123 | 49.7% | 45.7% | 47.6% | 72.8% | 64.4% | 68.4% | 305 |
| **`sv-harness` + S1+S3+S2+G2 (`4575a12c`)** | **DEL+INS** | **1,039** | **54.6%** | **46.3%** | **50.1%** | **78.8%** | **64.5%** | **71.0%** | **220** |
| `sv-harness` (`a805e8e8`) | DEL | 497 | 66.6% | 66.1% | 66.4% | 71.4% | 68.8% | 70.1% | 142 |
| **`4575a12c`** | **DEL** | **454** | **72.7%** | **65.9%** | **69.1%** | **78.0%** | **68.6%** | **73.0%** | **100** |
| `sv-harness` (`a805e8e8`) | INS | 626 | 36.3% | 30.3% | 33.0% | 74.0% | 61.2% | 67.0% | 163 |
| **`4575a12c`** | **INS** | **585** | **40.5%** | **31.7%** | **35.5%** | **79.5%** | **61.5%** | **69.3%** | **120** |

- **Somatic T/N & null splits (unchanged)**: COLO829 T/N panel **`60/62 (96.8% R), 0 FP (100.0% P, 98.4% F1)`** (vs GRIDSS `58/62`); `somatic100x` T+100×N and T+30×N **`72/90` strict / `74/90` loc, `0 FP`**; HG002 null splits **`4 PASS` (`chr19`) / `2 PASS` (`chr20`)**.
- **Runtime & RSS (SSD)**: `COLO829T` `19` `288.6s → 311.7s` (`4.46 → 4.41 GB` RSS), `20` `354.3s → 374.3s` (`5.09 → 5.08 GB` RSS).

## 13. Paired-End Physical Fragment Conservation, Per-Read Junction Likelihood & Empirical-CDF Insertion EoA (`phys8b`), 2026-12-06

Baseline `2e77a88` (`sv-harness`) vs `phys8b` (`target/release/svx`, SHA256 `28b96e60bfa22396f2798d5c2501999ef5df5cb528b256fab92b9c6f224b4479`):

### Structural Changes (`crates/svx/src/verify.rs`, `filter.rs`, `early.rs`, `call.rs`, `assemble.rs`, `vcf.rs`)
1. **Empirical insert-size CDF (`EarlyConfig::insert_cdf`, `verify::insert_cdf_le`)**: Retains up to 4,096 sorted concordant FR template lengths sampled per contig by `sample_bam_stats` for non-parametric right-tail CDF evaluation (with Laplace smoothing `0.5/(n+1)` and Gaussian fallback when `< 100` samples).
2. **Physical fragment-length conservation for assembled deletions (`DelPhysLen`)**: For assembled deletions `>= max(1.5*sigma, read_len)`, computes implied physical fragment length `del_alt_phys_len` across all four split-read geometries (`|TLEN| - del_len` when read and mate straddle the deletion; `|TLEN| + clip_len` for same-flank clipped reads) and subtracts the conditional REF right-tail background (`insert_cdf_le`) from spanning deletion pairs, using geometric expected spanning ratio `(mu - 2*rlen) / (2*(rlen - 2*JUNCTION_ANCHOR))`. Not bypassed by `loss_shown` (since inverted-Alu hairpins also dip coverage), exempting homozygous low-mappability deletions (`ref_reads == 0 && depth_ratio < 0.25`) and `PE >= 4`.
3. **Monotonic per-read junction likelihood advantage (`LowReadQual`)**: Stores unclamped haplotype log-likelihood ratio `Call::raw_qual` in `verify_local_cluster` and filters unpaired (`PE == 0`) `LocalHap` deletions `>= read_len` with `raw_qual / alt_gap < 13.0` (`< 3.0` nats = `< 20:1` average Bayes factor per ALT fragment over the best no-SV background).
4. **Empirical-CDF Evidence-of-Absence for `OhPair` insertions (`InsNoContract`)**: Replaces ad-hoc median contraction tests with a unified Bayes factor `ln P(data | S=0) - ln P(data | S=min_len)` over (a) fragment-deduplicated flanking-pair crossing survival (`frag & 1` left/right partitioning, `f_reach = x + rlen - 20 <= mu + sig`, crossing `F >= x + tr_w + S + rlen - 10`) around the 11-mer local repeat extent `[tr_lo, tr_hi]`, and (b) the complete censored likelihood of facing verified ALT fragments (`alt_sp_tr` empirical-CDF bin density with matching Laplace floor `0.5/(n+1)` + `alt_cens_d` censored CDF).
5. **General `filter.rs` / `early.rs` cleanups**: Extended `LowMeiPe` (`MEI_PE_DEPTH_FRAC = 0.06`, unchanged) to all `c.family.is_some()` calls (`OhPair`-upgraded MEIs); extended `PairOnly DEL` `LowMqMaxDepth` (`pairs > 3*med`, `tot_d > 3.5*med`, `low_d/tot_d > 0.60`) to somatic mode; added `PairDelHighMm` (`>= 2/3` diverged pairs with `!loss_shown` rescue); tightened somatic `Rearr DUP` (`sa_reads < 2` for `DupFlatDepth`/`DupParalog`) and added `DepthNoise`-based `loss_shown_sigma(..., 1.5)` guard when `pairs <= 1` on non-TR somatic `SplitDup` and `Rearr` `Kind::Dup`; scaled `SmallIndelObs` upper bound to `min_len.saturating_sub(5).max(4)`.

### Results: COLO829T Tumor-Only (Dev `chr19+20` & Blind Aggregates `chr18,21,22`)

| Slice & Caller | Scope | Calls | Strict P | Strict R | Strict F1 | Loc P | Loc R | Loc F1 | Loc FP |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Dev `19+20` (`2e77a88`) | DEL+INS | 1,039 | 54.6% | 46.3% | 50.1% | 78.8% | 64.5% | 71.0% | 220 |
| **Dev `19+20` (`phys8b`)** | **DEL+INS** | **982** | **57.5%** | **46.2%** | **51.3%** | **82.4%** | **64.3%** | **72.2%** | **173** |
| Dev `19+20` (`2e77a88`) | DEL | 454 | 72.7% | 65.9% | 69.1% | 78.0% | 68.6% | 73.0% | 100 |
| **Dev `19+20` (`phys8b`)** | **DEL** | **412** | **79.6%** | **65.7%** | **72.0%** | **84.5%** | **68.2%** | **75.4%** | **64** |
| Dev `19+20` (`2e77a88`) | INS | 585 | 40.5% | 31.7% | 35.5% | 79.5% | 61.5% | 69.3% | 120 |
| **Dev `19+20` (`phys8b`)** | **INS** | **570** | **41.6%** | **31.7%** | **36.0%** | **80.9%** | **61.3%** | **69.8%** | **109** |
| Dev `19+20` (`2e77a88`) | Resolved (`SVLEN!=None`) | 771 | 73.5% | 46.3% | — | 82.4% | — | — | 136 |
| **Dev `19+20` (`phys8b`)** | **Resolved (`SVLEN!=None`)** | **727** | **77.7%** | **46.2%** | — | **86.5%** | — | — | **98** |
| Blind `18,21,22` (`2e77a88`) | DEL+INS | 1,186 | 57.9% | 46.5% | 51.6% | 79.3% | 59.7% | 68.1% | 245 |
| **Blind `18,21,22` (`phys8b`)** | **DEL+INS** | **1,133** | **60.5%** | **46.5%** | **52.6%** | **82.3%** | **59.3%** | **68.9%** | **200** |
| Blind `18,21,22` (`2e77a88`) | DEL | 546 | 72.2% | 63.0% | 67.3% | 79.5% | 66.5% | 72.4% | 112 |
| **Blind `18,21,22` (`phys8b`)** | **DEL** | **513** | **76.6%** | **63.0%** | **69.2%** | **83.6%** | **65.8%** | **73.7%** | **84** |
| Blind `18,21,22` (`2e77a88`) | INS | 640 | 45.8% | 33.8% | 38.9% | 79.2% | 54.4% | 64.5% | 133 |
| **Blind `18,21,22` (`phys8b`)** | **INS** | **620** | **47.3%** | **33.8%** | **39.4%** | **81.3%** | **54.2%** | **65.1%** | **116** |
| Blind `18,21,22` (`2e77a88`) | Resolved (`SVLEN!=None`) | 924 | 74.4% | 46.5% | — | 84.0% | — | — | 148 |
| **Blind `18,21,22` (`phys8b`)** | **Resolved (`SVLEN!=None`)** | **891** | **77.0%** | **46.5%** | — | **86.5%** | — | — | **120** |

### Cross-Dataset Validation (Somatic T/N, Null Splits & HG002 Germline)
- **COLO829 T/N panel**: **`60/62 (96.8% R), 0 FP (100.0% P, 98.4% F1)`** (unchanged vs `2e77a88`).
- **`somatic100x` (`tn100` & `tn30`)**: **`72/90` strict (`80.0%`), `74/90` loc (`82.2%`), `0 FP`** (unchanged).
- **HG002 null splits**: **`chr19: 4 PASS`, `chr20: 2 PASS`** (unchanged).
- **HG002 germline 30× NovaSeq (`chr18–22`)**: **`1,067/1,067` (100%) strict TP and `1,585/1,585` (100%) loc TP preserved**, with `-5` strict FPs and `-5` loc FPs across blind `chr18, 21, 22` (`chr18`: `87.5% → 88.5%` strict P / `91.5% → 92.4%` loc P; `chr21`: `88.3% → 88.8%` / `92.5% → 93.0%`; `chr22`: `88.8% → 89.3%` / `92.9% → 93.4%`).
- **HG002 germline 30× BWA-MEM2 CRAM (`chr18–22`)**: `chr19` unchanged (`92.1%`/`94.1%`), `chr20` `93.1% → 93.9%` strict P / `96.1% → 96.9%` loc P (`-2` FPs, `0` TP loss), `chr21` `87.6% → 88.1%` / `92.0% → 92.5%` (`-1` FP, `0` TP loss), `chr22` `93.0% → 93.6%` / `95.5% → 96.0%` (`-1` FP, `0` TP loss), `chr18` `229 → 226` strict TP at `20` FP (`91.3% → 91.2%`).

### Prototyped & Rejected Ideas (Recorded to Avoid Re-testing)
- **Estimating `SVLEN` on symbolic `<INS>` via paired-end censored-normal/Tobit MLE, semi-supervised spanning-pair EM, flanking-pair survival curve, or wide-TR read-mass conservation**: Tested on dev `chr19+20`; because `71/175` real unknown-length `<INS>` are `>= 600 bp` (exceeding fragment length) and `140/175` lie in tandem repeats, no paired-end or depth estimator exceeded `35–40%` `0.7×` strict size accuracy (and Truvari scores symbolic `<INS>` once `SVLEN` is populated, so noisy `SVLEN` would degrade HG002 strict precision).
- **Extending `OverBridgedDel` (`bridge > 2*gap_reads`) to `50–179 bp` deletions**: Rejected — hit `37/178` TPs vs `4/29` FPs on COLO829T dev and `15/153` TPs vs `0/22` FPs on HG002 dev.
- **Adding `in_reference` to `mei::place_overhang_pair`**: Rejected — dev `INS_MEI_assem` FPs had `0.00–0.29` local-ref clip similarity while real TP `20:6424649` had `1.00`.
- **Evidence-of-Absence on `SplitDup < 1 kb`**: Rejected — hit `1/29` TPs vs `1/11` FPs on dev.

## 14. Insertion Recall Expansion with Contig-Wide Depth-Adjusted Span Confirmation (`ins12b`), 2026-12-06

Baseline `7065eaf` (`phys8b`) vs `ins12b` (`target/release/svx`, SHA256 `569a74ec77c4d0c726654814288797c07b2e8b01997b630e465cbf1107d7a461`). Full implementation details and germline CRAM/NovaSeq tables are in `docs/hg002-bwamem2-cram-eval.md`.

### Results: COLO829T Tumor-Only (Dev `19+20` & Blind Aggregates `18,21,22`)

| Slice & Caller | Scope | Calls | Strict P | Strict R | Strict F1 | Loc P | Loc R | Loc F1 | Loc FP |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Dev `19+20` (`7065eaf`) | DEL+INS | 982 | 57.5% | 46.2% | 51.3% | 82.4% | 64.3% | 72.2% | 173 |
| **Dev `19+20` (`ins12b`)** | **DEL+INS** | **1,039** | **54.3%** | **46.2%** | **49.9%** | **81.7%** | **66.6%** | **73.4%** | **190** |
| Dev `19+20` (`7065eaf`) | DEL | 412 | 79.6% | 65.7% | 72.0% | 84.5% | 68.2% | 75.4% | 64 |
| **Dev `19+20` (`ins12b`)** | **DEL** | **413** | **79.4%** | **65.7%** | **71.9%** | **84.5%** | **68.2%** | **75.5%** | **64** |
| Dev `19+20` (`7065eaf`) | INS | 570 | 41.6% | 31.7% | 36.0% | 80.9% | 61.3% | 69.8% | 109 |
| **Dev `19+20` (`ins12b`)** | **INS** | **626** | **37.9%** | **31.7%** | **34.5%** | **79.9%** | **65.5%** | **72.0%** | **126** |
| Dev `19+20` (`7065eaf`) | Resolved (`SVLEN!=None`) | 727 | 77.7% | 46.2% | — | 86.5% | — | — | 98 |
| **Dev `19+20` (`ins12b`)** | **Resolved (`SVLEN!=None`)** | **729** | **77.4%** | **46.2%** | — | **86.3%** | — | — | **100** |
| Dev `19+20` (`7065eaf`) | Unk-len `<INS>` | 255 | — | — | — | 70.6% | — | — | 75 |
| **Dev `19+20` (`ins12b`)** | **Unk-len `<INS>`** | **310** | — | — | — | **71.0%** | — | — | **90** |
| Blind `18,21,22` (`7065eaf`) | DEL+INS | 1,133 | 60.5% | 46.5% | 52.6% | 82.3% | 59.3% | 68.9% | 200 |
| **Blind `18,21,22` (`ins12b`)** | **DEL+INS** | **1,176** | **58.4%** | **46.6%** | **51.8%** | **82.3%** | **61.0%** | **70.1%** | **208** |
| Blind `18,21,22` (`7065eaf`) | DEL | 513 | 76.6% | 63.0% | 69.2% | 83.6% | 65.8% | 73.7% | 84 |
| **Blind `18,21,22` (`ins12b`)** | **DEL** | **513** | **76.6%** | **63.0%** | **69.2%** | **83.6%** | **65.8%** | **73.7%** | **84** |
| Blind `18,21,22` (`7065eaf`) | INS | 620 | 47.3% | 33.8% | 39.4% | 81.3% | 54.2% | 65.1% | 116 |
| **Blind `18,21,22` (`ins12b`)** | **INS** | **663** | **44.3%** | **34.0%** | **38.5%** | **81.3%** | **57.3%** | **67.2%** | **124** |
| Blind `18,21,22` (`7065eaf`) | Resolved (`SVLEN!=None`) | 891 | 77.0% | 46.5% | — | 86.5% | — | — | 120 |
| **Blind `18,21,22` (`ins12b`)** | **Resolved (`SVLEN!=None`)** | **893** | **77.0%** | **46.6%** | — | **86.6%** | — | — | **120** |
| Blind `18,21,22` (`7065eaf`) | Unk-len `<INS>` | 242 | — | — | — | 66.9% | — | — | 80 |
| **Blind `18,21,22` (`ins12b`)** | **Unk-len `<INS>`** | **283** | — | — | — | **68.9%** | — | — | **88** |

- **Somatic T/N & Null Splits (all measured, 0 regressions)**:
  - **COLO829 T/N panel**: **`60/62 (96.8% R), 0 FP (100.0% P, 98.4% F1)`** (vs GRIDSS `58/62`; unchanged).
  - **`somatic100x` (`tn100` & `tn30`)**: **`72/90` strict (`80.0%`), `74/90` loc (`82.2%`), `0 FP`** (unchanged).
  - **HG002 null splits**: **`chr19: 4 PASS` (`0.068/Mb`), `chr20: 2 PASS` (`0.031/Mb`)** (unchanged; confirms MEI exemption and Pass-2 `0.65` same-bin ceiling add `0` null-split FPs).
- **Note on Strict P**: Strict P on `DEL+INS`/`INS` reflects the denominator including new symbolic `<INS>` calls (`+55` dev, `+41` blind); on sequence-resolved calls (`SVLEN != None`), Strict P is flat (`77.0% → 77.0%` blind) while unknown-length `<INS>` precision rises (`+0.4%` dev, **`+2.0%` blind**: `+33` TP / `+8` FP = `80.5%` marginal precision).

