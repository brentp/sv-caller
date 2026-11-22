# svx

`svx` is a standalone, pure-Rust short-read structural variant (SV) caller for **human** germline and somatic calling across sequencing depths (15×–100×+).

It streams reads in overlapping genomic tiles, merges unambiguous overlapping read pairs, error-corrects singleton k-mers, runs iterative multi-*k* de Bruijn graph assembly (`k = 31, 61, 95, 135`), aligns contigs back to the reference, calls inversions (`INV`), large tandem duplications (`DUP`), and interchromosomal translocations (`BND`) from reciprocally MAPQ-verified discordant pairs, `SA` splits, and tight soft-clip piles, and verifies/genotypes SVs (deletions, insertions, tandem duplications, inversions, translocations/breakends, symbolic unknown-length `<INS>`, and mobile-element insertions).

## Scope & Requirements

- **Human genomes only**: `svx` is tuned and validated for human WGS (`GRCh37`/`GRCh38`) with a built-in human mobile-element library (`AluY`, `L1`, `SVA`, `HERV-K`). Non-human genomes are not supported out of the box (though `--no-mei` / `--mei-library` exist for experimentation).
- **~150 bp paired-end short reads**: Assembly *k*-mer ladder (`k = 31, 61, 95, 135`), pair-merging thresholds, and discordant-pair models are designed for standard Illumina ~150 bp paired-end WGS libraries (`2×150` / `2×151`). Very short reads (e.g. `2×75` / `2×100`), single-end reads, and long reads (PacBio/ONT) are not supported.
- **Autosomal diploidy only (no `chrX`/`chrY` haploid ploidy model)**: Germline genotyping and depth-ratio filters assume diploid copy number (2n). `svx` does not currently model haploid male `chrX`/`chrY` ploidy or PAR/non-PAR sex-chromosome regions, so germline calls on `chrX`/`chrY` (especially in XY samples) may have biased genotypes or depth filters.
- **`NM` tag required on BAM inputs**: Every mapped primary read in a BAM file must carry the standard SAM `NM` (edit distance) tag (written by `bwa mem`, `bwa-mem2`, `minimap2`, or `samtools calmd`). `svx` exits with an error if it detects a BAM without `NM` tags. For CRAM inputs (which omit redundant `NM` tags by specification), `svx` computes exact `NM` directly from `--reference`. `MQ` and `MC` tags are **not** required.

## Dependencies

### Build
- **Rust toolchain** with Rust 2024 edition support (`rustc >= 1.85` and `cargo`).

### Runtime
- **No external runtime libraries or binaries are required** to run `svx` itself — it compiles to a single self-contained binary using `noodles` for BAM, CRAM, and BGZF reading.
- **Input file requirements**:
  - Coordinate-sorted, indexed **BAM** (`.bam` + `.bam.bai`) with `NM` tags on mapped reads, **or** indexed **CRAM** (`.cram` + `.cram.crai`). `MQ` / `MC` tags are **not** required.
  - Reference FASTA with a `.fai` index (`.fa` + `.fa.fai`, e.g. created with `samtools faidx`), matching the reference used to align the BAM/CRAM.
- **Optional external tools** (for compressing/indexing output VCFs or running benchmarks):
  - `bgzip` and `tabix` (from `htslib`) to compress and index output VCFs.
  - `samtools` / `bcftools` for BAM/CRAM/VCF preparation.
  - `truvari` and `uv` (Python) for running the evaluation scripts in `scripts/`.
  - `curl` and `awk` only if rebuilding the built-in human MEI consensus FASTA via `scripts/fetch-mei-library.sh`.

## Build & Test

```bash
cargo build --release -p svx
cargo test -p svx
```

The compiled binary is written to `target/release/svx`.

## Subcommands

`svx` has a single calling subcommand: **`svx call`**.

Library statistics (median depth, insert-size median/sigma, and read length) are estimated automatically per contig from the BAM, and depth-dependent thresholds scale automatically across sequencing depths.

## Usage Examples

### 1. Whole-BAM / Whole-CRAM germline SV calling

Omit `--region` to process all contigs with reads in the BAM/CRAM that are present in the reference FASTA (empty contigs are skipped automatically via the index). Interchromosomal translocations (`BND`) require whole-file mode so both partner chromosomes are scanned and reciprocally mate-verified:

```bash
target/release/svx call \
  --bam sample.cram \
  --reference GRCh38.fa \
  --sample SAMPLE \
  --threads 8 \
  --out sample.vcf

bgzip -f sample.vcf && tabix -p vcf sample.vcf.gz
```

### 2. Single contig or region

`--region` accepts either a contig name (`chr20`) or a 1-based interval (`chr20:1-5000000`):

```bash
target/release/svx call \
  --bam sample.bam \
  --reference GRCh38.fa \
  --region chr20 \
  --sample SAMPLE \
  --threads 8 \
  --out sample.chr20.vcf
```

### 3. Tumor-only somatic / low-VAF calling (`--somatic`)

Enables 3-component mixture-VAF haplotype likelihoods, generalized likelihood-ratio genotyping, and disables germline diploid depth-drop filters (defaults adjust automatically to `--min-support 4`, `--min-allele-fraction 0.03`, `--min-support-fraction 0.0`, `--min-bridge-fraction 0.0`):

```bash
target/release/svx call --somatic \
  --bam tumor.bam \
  --reference GRCh38.fa \
  --region chr20 \
  --sample TUMOR \
  --threads 8 \
  --out tumor.chr20.vcf
```

### 4. Tumor + matched normal somatic calling (`--normal-bam`)

Supplying `--normal-bam` implies `--somatic`, scores passing tumor calls directly against reads from the matched normal BAM, annotates `NAD=<ref>,<alt>` and `SOMATIC` in `INFO`, and filters shared/germline calls as `Germline` (or `LowNormalDepth` when fewer than 3 normal reads span the reference locus):

```bash
target/release/svx call \
  --bam tumor.bam \
  --normal-bam normal.bam \
  --reference GRCh38.fa \
  --region chr20 \
  --sample TUMOR \
  --threads 8 \
  --out somatic.chr20.vcf
```

## Mobile-Element Insertions (MEI)

`svx call` includes built-in clip-based mobile-element insertion calling enabled by default.

### Built-in human library

A compact human MEI consensus library ([`resources/mei/human_mei.fa`](resources/mei/human_mei.fa), CC0 consensus sequences from Dfam) is compiled directly into the `svx` binary — no external data files are needed at runtime. It contains 16 consensus entries covering the mobile elements active in humans:

- **AluY** (6 subfamilies): `AluY`, `AluYa5`, `AluYb8`, `AluYb9`, `AluYc`, `AluYk4`
- **LINE-1** (3 pieces): `L1HS_5end`, `L1P1_orf2`, `L1HS_3end`
- **SVA** (6 subfamilies): `SVA_A`, `SVA_B`, `SVA_C`, `SVA_D`, `SVA_E`, `SVA_F`
- **HERV-K**: `HERVK`

To regenerate or inspect the Dfam accessions used, see [`scripts/fetch-mei-library.sh`](scripts/fetch-mei-library.sh).

### How MEI calling works

1. **Clip alignment**: Soft-clipped segments (`>= 20 bp`, from reads with `MAPQ >= 20`) are aligned on both strands against the consensus library using 11-mer seeding and banded Smith-Waterman (`>= 20 bp` aligned at `>= 80%` identity).
2. **Reference-copy suppression**: Each clip is checked against the local reference within its own reach (`±40 bp`); clips matching the reference at `>= 90%` identity over `>= 60%` of the clip are discarded so existing reference copies do not trigger false calls.
3. **Clustering & orientation**: Nearby clips are clustered (`<= 30 bp` gap, `<= 60 bp` span) and voted by element family and strand. A cluster must have evidence on both sides of the breakpoint, with a valid 3′ end (either a junction poly-A/T tail of `>= 10 bp` or an alignment reaching the consensus 3′ poly-A end) and an inferred insert length of at least `250 bp`.
4. **VCF representation**:
   - All MEI calls are annotated with `MEI=<family>` in the `INFO` field (e.g. `MEI=AluYa5`, `MEI=L1HS_3end`, `MEI=SVA_E`).
   - **Alu, L1, and HERVK** calls emit the inferred consensus interval as a sequence-resolved `ALT` allele (with `SVLEN`) by default, unless `--mei-symbolic` is passed.
   - **SVA** elements contain an internal variable-length VNTR (`0.5–4 kb`) whose copy number cannot be inferred from flanking short-read clips, so they are always emitted symbolically as `<INS>` (with `MEI=SVA_*` and no fabricated `SVLEN`).
   - MEI calls are deduplicated against locally assembled insertions at the same locus (and filtered against `--normal-bam` in tumor-normal somatic mode).

### Custom libraries & non-human genomes

- **Non-human genomes / disabling MEI calling**: Pass `--no-mei` to disable MEI calling when analyzing non-human organisms without an appropriate consensus library:
  ```bash
  target/release/svx call --no-mei --bam mouse.bam --reference mm39.fa --out mouse.vcf
  ```
- **Custom consensus FASTA**: Pass `--mei-library <FASTA>` to supply your own mobile-element consensus sequences (e.g. mouse B1/B2/L1/IAP or another species' Dfam/Repbase consensus FASTA). The **first whitespace-delimited token** of each `>` header line is used as the `MEI=<family>` label in the output VCF:
  ```bash
  target/release/svx call \
    --bam mouse.bam \
    --reference mm39.fa \
    --mei-library mouse_mei.fa \
    --out mouse.vcf
  ```
- **Symbolic MEI output**: Pass `--mei-symbolic` to write all MEI calls symbolically as `<INS>` with `SVLEN` and `MEI=<family>` instead of emitting the consensus sequence in `ALT`.

## Key `svx call` Options

| Option | Default | Description |
|---|---:|---|
| `--bam <PATH>` | *(required)* | Input coordinate-sorted, indexed BAM (`.bai`) or CRAM (`.crai`) (tumor in somatic mode) |
| `--normal-bam <PATH>` | *(none)* | Optional matched normal BAM or CRAM for tumor-normal somatic filtering (implies `--somatic`) |
| `--reference <PATH>` | *(required)* | Indexed reference FASTA (`.fai` required) |
| `--out <PATH>` | *(required)* | Output VCF path |
| `--region <REGION>` | *(all contigs)* | Optional contig or 1-based interval (e.g. `chr20` or `chr20:30000000-35000000`) |
| `--sample <NAME>` | `SAMPLE` | Sample name written to VCF header |
| `--threads <N>` | `8` | Worker threads (parallelized in 500 kb chunks) |
| `--somatic` | `false` | Enable somatic / low-VAF calling mode |
| `--mei-library <PATH>` | *(built-in human)* | Custom FASTA of mobile-element consensus sequences |
| `--no-mei` | `false` | Disable mobile-element insertion calling |
| `--mei-symbolic` | `false` | Emit all MEI calls symbolically as `<INS>` with `SVLEN` |
| `--min-len <BP>` | `50` | Minimum SV length in bp |
| `--min-support <N>` | `3` germline / `4` somatic | Minimum supporting fragments |
| `--min-allele-fraction <F>` | `0.25` germline / `0.03` somatic | Minimum alternate allele fraction |
| `--min-support-fraction <F>` | `0.15` germline / `0.0` somatic | Depth-scaled minimum support as a fraction of median depth |
| `--min-bridge-fraction <F>` | `0.10` germline / `0.0` somatic | Depth-scaled minimum read coverage across assembled alleles |
| `--insert-median`, `--insert-sigma`, `--read-length` | `0` (auto) | Override auto-estimated BAM library statistics |
| `--no-unknown-ins` | `false` | Disable symbolic `<INS>` calls from opposing assembled overhangs |

Run `target/release/svx call --help` for the full list of options.

## Roadmap / To-Do

- **Known SV / Pangenome allele genotyping (`--known-svs <VCF>`)**: Support an optional compact catalog of known population/pangenome SV alleles (e.g., HPRC, HGSVC, or gnomAD-SV) to construct local `(ref, alt)` haplotype pairs directly and genotype common alleles—especially VNTRs and repeat-embedded SVs longer than a short read—using `svx`'s existing haplotype pair-likelihood engine, while keeping *de novo* assembly for novel and somatic SVs.

## Development Notes & Benchmarks

- Experiment logs and HG002 / 100× germline & somatic benchmark results vs Manta 1.6.0 are documented in [`docs/experiment-early-assembly.md`](docs/experiment-early-assembly.md).
- The workspace also contains `crates/sv-caller` and `crates/sv-harness` for synthetic and gnomAD-based SV benchmarking.
