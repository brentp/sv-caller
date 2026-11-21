# svx

`svx` is a standalone, pure-Rust short-read structural variant (SV) caller for germline and somatic calling across sequencing depths (15×–100×+).

## Dependencies

### Build
- **Rust toolchain** with Rust 2024 edition support (`rustc >= 1.85` and `cargo`).

### Runtime
- **No external runtime libraries or binaries are required** to run `svx` itself — it compiles to a single self-contained binary using `noodles` for BAM/BGZF reading.
- **Input file requirements**:
  - Coordinate-sorted, indexed BAM (`.bam` + `.bam.bai`). `svx early` does **not** require `MQ`/`MC` tags; `svx call` requires `MQ` tags on aligned reads.
  - Reference FASTA with a `.fai` index (`.fa` + `.fa.fai`, e.g. created with `samtools faidx`).
- **Optional external tools** (for compressing/indexing output VCFs or running benchmarks):
  - `bgzip` and `tabix` (from `htslib`) to compress and index output VCFs.
  - `samtools` / `bcftools` for BAM/VCF preparation.
  - `truvari` and `uv` (Python) for running the evaluation scripts in `scripts/`.

## Build & Test

```bash
cargo build --release -p svx
cargo test -p svx
```

The compiled binary is written to `target/release/svx`.

## Subcommands

`svx` provides two calling subcommands:

- **`svx early`** *(recommended)* — Streams reads in overlapping genomic tiles, merges unambiguous overlapping read pairs, error-corrects singleton k-mers, runs iterative multi-*k* de Bruijn graph assembly (`k = 31, 61, 95, 135`), aligns contigs back to the reference, and verifies/genotypes SVs (deletions, insertions, tandem duplications, symbolic unknown-length `<INS>`, and built-in human MEIs: Alu/L1/SVA/HERVK). Auto-estimates depth, insert-size distribution, and read length from the BAM, scales thresholds across sequencing depths, and supports germline, tumor-only somatic, and tumor-normal somatic calling.
- **`svx call`** — Earlier evidence-first whole-BAM scanner with targeted local assembly. Scans the entire BAM for CIGAR gaps, split reads, discordant pairs, and soft-clip piles, then runs local assembly around candidate loci. Requires `--insert-median`, `--insert-sigma`, and `MQ` tags in the BAM.

## Usage Examples

### 1. Germline SV calling (`svx early`)

Works across sequencing depths (15×, 30×, 60×, 100×+); depth, insert size, and read length are estimated automatically from the BAM:

```bash
target/release/svx early \
  --bam sample.bam \
  --reference GRCh38.fa \
  --region chr20 \
  --sample SAMPLE \
  --threads 8 \
  --out sample.chr20.vcf

bgzip -f sample.chr20.vcf && tabix -p vcf sample.chr20.vcf.gz
```

`--region` accepts either a full contig (`chr20`) or a 1-based slice (`chr20:1-5000000`).

### 2. Tumor-only somatic / low-VAF calling (`svx early --somatic`)

Enables mixture-VAF haplotype likelihoods, generalized likelihood-ratio genotyping, and disables germline diploid depth-drop filters (defaults adjust automatically to `--min-support 4`, `--min-allele-fraction 0.03`, `--min-support-fraction 0.0`, `--min-bridge-fraction 0.0`):

```bash
target/release/svx early --somatic \
  --bam tumor.bam \
  --reference GRCh38.fa \
  --region chr20 \
  --sample TUMOR \
  --threads 8 \
  --out tumor.chr20.vcf
```

### 3. Tumor + matched normal somatic calling (`svx early --normal-bam`)

Supplying `--normal-bam` implies `--somatic`, scores passing tumor calls directly against reads from the matched normal BAM, annotates `NAD=<ref>,<alt>` and `SOMATIC` in `INFO`, and filters shared/germline calls as `Germline` (or `LowNormalDepth` when fewer than 3 normal reads span the reference locus):

```bash
target/release/svx early \
  --bam tumor.bam \
  --normal-bam normal.bam \
  --reference GRCh38.fa \
  --region chr20 \
  --sample TUMOR \
  --threads 8 \
  --out somatic.chr20.vcf
```

### 4. Evidence-first whole-BAM calling (`svx call`)

```bash
target/release/svx call \
  --bam sample.bam \
  --reference GRCh38.fa \
  --insert-median 380 \
  --insert-sigma 165 \
  --sample SAMPLE \
  --out sample.vcf
```

## Key `svx early` Options

| Option | Default | Description |
|---|---:|---|
| `--bam <PATH>` | *(required)* | Input coordinate-sorted, indexed BAM (tumor BAM in somatic mode) |
| `--normal-bam <PATH>` | *(none)* | Optional matched normal BAM for tumor-normal somatic filtering (implies `--somatic`) |
| `--reference <PATH>` | *(required)* | Indexed reference FASTA (`.fai` required) |
| `--region <REGION>` | *(required)* | Contig or 1-based interval (e.g. `chr20` or `chr20:30000000-35000000`) |
| `--out <PATH>` | *(required)* | Output VCF path |
| `--sample <NAME>` | `HG002` | Sample name written to VCF header |
| `--threads <N>` | `8` | Worker threads (parallelized in 500 kb chunks) |
| `--somatic` | `false` | Enable somatic / low-VAF calling mode |
| `--min-len <BP>` | `50` | Minimum SV length in bp |
| `--min-support <N>` | `3` germline / `4` somatic | Minimum supporting fragments |
| `--min-allele-fraction <F>` | `0.25` germline / `0.03` somatic | Minimum alternate allele fraction |
| `--min-support-fraction <F>` | `0.15` germline / `0.0` somatic | Depth-scaled minimum support as a fraction of median depth |
| `--min-bridge-fraction <F>` | `0.10` germline / `0.0` somatic | Depth-scaled minimum read coverage across assembled alleles |
| `--insert-median`, `--insert-sigma`, `--read-length` | `0` (auto) | Override auto-estimated BAM library statistics |
| `--no-unknown-ins` | `false` | Disable symbolic `<INS>` calls from opposing assembled overhangs |

Run `target/release/svx early --help` or `target/release/svx call --help` for the full list of options.

## Development Notes & Benchmarks

- Experiment logs and HG002 / 100× germline & somatic benchmark results vs Manta 1.6.0 are documented in [`docs/experiment-early-assembly.md`](docs/experiment-early-assembly.md).
- The workspace also contains `crates/sv-caller` and `crates/sv-harness` for synthetic and gnomAD-based SV benchmarking.
