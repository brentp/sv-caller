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

## 5. Reference Results (`svx v27` vs `GRIDSS 2.10.2`)

Measured on `COLO829T.panel.cram` (~107×) + `COLO829R.panel.cram` (~35×), 8 threads, wall time **254.9s (4.2 min)**:

| Caller | DEL (32) | DUP (7) | INS (3) | INV (7) | BND (13) | Overall TP (`>=50 bp`) | FP | Precision | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **svx v27 (CRAM)** | **31 (96.9%)** | **7 (100.0%)** | **2 (66.7%)** | **7 (100.0%)** | **13 (100.0%)** | **60 / 62 (96.8%)** | 6 | 90.9% | 93.7% |
| **GRIDSS 2.10.2** | 30 (93.8%) | 7 (100.0%) | 1 (33.3%) | 7 (100.0%) | 13 (100.0%) | 58 / 62 (93.5%) | 0 | 100.0% | 96.7% |

### Breakdown of Missed Events & Non-Truth Calls (`svx v27`)

- **Missed truth events (2/62)**:
  - `truthset_30` (`DEL 129,568 bp`, `7:143959226–144088794`, `ARHGEF34P`, `NOT_VALIDATED`): Left breakend lies in a segmental duplication where every spanning read has `MAPQ = 2` (below `svx`'s `MAPQ >= 20` discordant-pair threshold).
  - `truthset_51` (`INS 100 bp`, `14:106333876`, `SUPP_SEQ=PB`): PacBio-only insertion without Illumina support.
- **Non-truth PASS calls (6)**:
  - **3 complex-cluster somatic junctions** (29–40× tumor support, 0–1 normal reads, all adjacent to clustered truth events):
    - `1:87337011 -> 10:33386464` (`BND`, `SUPPORT=40;SR=20;PE=31;NAD=32,1`) — links `truthset_1` to the left breakend of `truthset_41` (`10:33386453–36119061`).
    - `3:26431916 -> 6:26194406` (`BND`, `SUPPORT=35;SR=29;PE=17;NAD=22,1`) — links `truthset_9` across the 289 bp inversion `truthset_18` (`6:26194117–26194406`).
    - `15:23712619–23717165` (`DEL 4,546 bp`, `PE=29;DEPTHR=0.79;NAD=25,0`) — spans the interval between `truthset_20` (`15:23712617`) and `truthset_19` (`15:23717166`).
  - **3 true FPs** across 5.70 Mb (`0.53 FPs/Mb`; `0` FPs in the 1 Mb `chr22` slice, `1` FP in the 2 Mb `chr20` slice):
    - `5:178968014–178968329` (`DEL 315 bp`, `SUPPORT=7, BRIDGE=9, NAD=35,0`)
    - `15:23686070` (`INS 60 bp`, `SUPPORT=5, BRIDGE=1, TR, NAD=15,0`)
    - `20:15075950–15076392` (`DEL 442 bp`, `SUPPORT=4, BRIDGE=5, NAD=47,1`)

## 6. Caveats & Complementary Somatic Checks

- **Panel vs. whole-genome precision**: Because `colo829_panel.bed` covers 5.70 Mb (enriched around truth events plus 3 Mb of contiguous `chr20`/`chr22`), its precision number reflects ~0.5 FPs/Mb rather than a full 3 Gb WGS FP count. For larger contiguous background specificity checks, pair it with the **15 Mb real NovaSeq null somatic check** (`.sv-harness/somatic100x/real_halfA.bam` vs `real_halfB.bam`, disjoint read-pair halves of HG002 `chr20:1–15M`: **`0` PASS FPs**) and the **100× synthetic multi-VAF somatic benchmark** (`.sv-harness/somatic100x/tumor_100x.bam` vs `normal_100x.bam`, 90 somatic SVs across 5%/10%/20% VAF: **`74/90` TPs, `98.7%` precision**; see [`experiment-early-assembly.md`](experiment-early-assembly.md)).
- **Sparse-contig library stats**: On sparse panel contigs (`1–19`), `sample_bam_stats` may sample empty windows and fall back to default insert-size parameters (`380 ± 165`) until a densely populated contig (`chr20`, `527 ± 119`) is reached. On full WGS BAMs/CRAMs, every contig auto-estimates its true insert distribution directly.
- **Sex chromosomes**: COLO829 is a male donor (`X` is haploid in normal and hemizygous/rearranged in tumor). Somatic mode disables germline diploid depth-drop filters, so all 5 `chrX` `DMD` deletions (`truthset_64–68`) are called cleanly, though germline calling on `chrX`/`chrY` remains autosomal-diploid only.
