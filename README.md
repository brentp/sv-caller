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

## How `svx` Works: Algorithms & Methods

`svx` combines local multi-*k* de Bruijn graph assembly, split-contig and overhang stitching, reciprocally mate-verified discordant-pair / split-read rearrangement calling, mobile-element clip alignment, and read-level haplotype likelihood verification in a single pass per contig (plus targeted lazy fetches for non-assembled breakends and matched-normal re-scoring).

### 1. Streaming, Library Calibration & Depth Scaling

- **Per-contig library estimation**: Before scanning a contig, `svx` samples up to 24 evenly spaced 4 kb windows (anchored to normal `.crai` slices on sparse/panel CRAMs) to estimate median depth, median read length, insert-size median and robust spread (`1.4826 * MAD`), and a 4,096-fragment **empirical insert-size CDF**. Downstream thresholds (discordant cutoffs, repeat-span bounds, flanking windows, and minimum support/bridge counts) scale to these empirical statistics rather than fixed library constants.
- **Parallel chunked streaming**: Contigs are processed in 500 kb chunks across worker threads with a shared CRAM reference repository and `.crai`-guided chunk skipping/coalescing. Each chunk streams primary alignments through a ~5 kb sliding window (`VecDeque`), assembling tiles on the fly while recording 100 bp binned `MAPQ >= 20` depth, `MAPQ < 20` depth, concordant spanning-pair counts and `TLEN` sums (via an O(1) difference array), discordant pairs, `SA:Z` splits, and clip signals.
- **Adaptive depth protection**: Contigs above `2,000×` median depth (e.g. mitochondrial or viral contigs) are deterministically fragment-hash downsampled to `500×` so mates stay paired across all stages; individual high-depth repeat tiles above `clamp(6 * median_depth, 200, 2000)` skip local assembly.

### 2. Local Multi-*k* De Bruijn Graph Assembly

- **Overlapping tiles & activity pre-filter**: Reads are assembled in 4 kb tiles stepping every 3 kb (1 kb overlap, `±450 bp` pad). Quiescent tiles are skipped unless they carry at least 2 signal fragments (unmapped mate, `>= 10 bp` high-quality soft clip, `>= 5 bp` CIGAR indel, discordant `TLEN`, or interchromosomal mate) or 4 low-MAPQ fragments.
- **Local mate-MAPQ rescue & pair merging**: Reads in a tile are paired by fragment name without requiring `MQ`/`MC` tags so an unmapped or low-MAPQ mate anchored by a well-mapped partner is rescued into assembly. Unambiguous overlapping inward pairs (`>= 12 bp` overlap) are merged into longer quality-combined super-reads, with tandem-repeat guards preventing deletion-like collapses across repeated overlaps.
- **K-mer error correction**: Fragment-deduplicated 25-mer counts identify solid k-mers; reads are walked from solid/non-solid transitions to fix up to 3 sequencing errors per read when a unique base substitution restores solid support.
- **Iterative multi-*k* DBG (`k = 31, 61, 95, 135`)**: Unitigs from `k_{i-1}` seed `k_i` alongside equal-length SNP bubbles and physically read-bridged (`>= 2` reads) unequal bubbles. Dead-end tips are trimmed (preserving lower-coverage tips in `--somatic` mode for 5% VAF overhangs). At `k = 31` and `k = 61`, a coordinate-consistent reference DAG check (`fast_ref`) exits clean reference/SNP-only tiles immediately without building larger *k* graphs.
- **Repeat-hub protection**: Tarjan strongly connected components (`SCC`) and high-degree (`in >= 2, out >= 2`) unitigs mark repeat hubs. Contig walks seed from non-hub unitigs and only traverse a hub when physically bridged by reads (`ReadIndex`), while separate passes extract one-sided flank→hub overhangs (for insertions) and novel SCC cycle junctions (for tandem duplications).

### 3. Contig Alignment, Split-Overhang Search & Insertion Resolution

- **Anchor chaining & Gotoh refinement**: Contigs are seeded against the local reference with a flat 15-mer index, extended into maximal exact matches, and chained with piecewise-linear indel DP (including long-anchor lookback across dense tandem-repeat clouds). Candidate gaps (`>= 30 bp` net) are refined with affine-gap Gotoh alignment and must anchor `>= 25 bp` into unique sequence past both sides of any touched tandem repeat.
- **Bidirectional split-overhang search**: Unaligned contig overhangs (`>= 35 bp`) are seeded with 17-mers against a wide reference window (`±60 kb` downstream for deletions, `±20 kb` upstream for tandem duplications), recovering exact sequence-resolved large `DEL`s (up to 60 kb) and tandem `DUP`s (up to 10 kb).
- **Overhang stitching & local path resolution**: Opposing overhangs within `±65 bp` with a unique overlap stitch directly into sequence-resolved insertions (`>= 40 bp`). Unstitched opposing pairs (`OhPair`) are matched in two passes: Pass 1 pairs classic graph-assembled overhangs (local or inside `repeat_extent` tandem arrays), while Pass 2 opens speculative channels — `Dbg+Clip` (from base-quality-weighted soft-clip consensus piles), `Dbg+Cycle`, positive wide gaps, and 11-mer self-homology regions — that require contig-wide spanning-pair confirmation. Non-speculative `OhPair`s (`<= 800 bp` gap) are further tested with a bounded acyclic DFS (`resolve_oh_pair_locally`, `k = 31, 45, 61`) over local tile reads targeting unique non-reference k-mers to resolve medium insertions into exact sequence.

### 4. Rearrangement & Non-Assembled SV Channels

All intrachromosomal discordant-pair channels reciprocally verify `MAPQ >= 20` on both mates without `MQ` tags:

- **Pair-only large deletions (`<DEL>`)**: Long FR pairs (`tlen > insert_median + 4 * insert_sigma`) are clustered against each cluster's running mean `tlen` (`±4.5 * sigma`) to prevent fragmentation from upper-tail pairs.
- **Intra-chromosomal `DUP`, `INV`, and `SA`-`DEL`**: Outward `RF` pairs + `SA:Z` splits call large tandem duplications (`500 bp–10 Mb`); `FF` and `RR` clusters merge reciprocally into balanced inversions (`>= 150 bp`); `SA:Z` splits also recover large deletions. Breakpoints are refined to modal `SA` coordinates (`PRECISE`) or directional soft-clip piles and checked for breakend mappability and assembly `N`-gaps.
- **Interchromosomal translocations (`BND`)**: Clustered interchromosomal reads and `SA:Z` splits are retained per contig, reciprocally mate-verified across contigs in whole-file mode, refined via `SA` or lazily fetched clip/depth/span windows, and emitted as paired VCFv4.2 `BND` records (`MATEID`, `EVENT`). A whole-genome junction-graph pass (`Transitive`) suppresses pair-only shadow calls transitively explained by two adjacent primary junctions.
- **Discordant-mate `<INS>`**: Combines inward `MAPQ >= 20` anchors whose mates are unmapped, interchromosomal, or `> 5 kb` distant with tight soft-clip piles. Pass 1 requires bilateral anchor clusters and bilateral non-reference clip piles; Pass 2 sweeps clip-peak-centered windows (allowing unilateral clips and a higher `0.65` same-donor mate fraction for templated/dispersed insertions) gated by contig-wide spanning-pair confirmation.
- **Mobile-element insertions (`MEI`)**: Called both from direct clip-alignment clusters and by upgrading assembled `OhPair`s against the built-in consensus library (see [Mobile-Element Insertions](#mobile-element-insertions-mei) below).

### 5. Read-Level Haplotype & Junction Verification

Local candidates (`<= 1.5 kb`) are clustered and verified jointly against unmerged tile reads using Phred-scaled mismatch log-odds (`ln(3(1-e)/e)`):

- **Multi-haplotype likelihoods (`verify_local_cluster`)**: Competes SV-carrying assembled haplotypes against `ref`, phased non-SV assembled contigs, consensus BWA sub-SV small-indel (`4..min_len-5 bp`) background haplotypes (preventing small repeat indels from hijacking SV deletion alleles), and per-event SV-reverted backgrounds. Germline mode computes exact diploid pair log-likelihoods; `--somatic` mode computes a 3-component mixture-VAF MLE against the best diploid background pair with a generalized likelihood-ratio genotype.
- **Split-junction & `OhPair` verification**: Large deletions and `SplitDup`s are scored directly across their 250 bp-flanked breakpoint junction (`verify_junction`). `OhPair` insertions are scored on both truncated junctions with a fast ungapped pass plus a `±4 bp` banded fallback for homopolymer/poly-A slippage (`verify_oh_pair`).
- **Paired-end physical & Evidence-of-Absence checks**:
  - **Deletion fragment conservation (`DelPhysLen`)**: For assembled deletions `>= max(1.5 * sigma, read_len)`, checks that implied physical fragment lengths (`|TLEN| - del_len` for spanning pairs, `|TLEN| + clip_len` for clipped pairs) are not systematically too short after subtracting the empirical-CDF conditional REF right-tail background, rejecting hairpin/loop-out artifacts.
  - **Insertion Evidence-of-Absence (`InsNoContract`)**: Evaluates a paired-end Bayes factor `ln P(data | S=0) - ln P(data | S=min_len)` from the empirical insert-size CDF combining fragment-deduplicated flanking-pair crossing survival and censored verified-ALT mate lengths.
  - **Contig-wide span confirmation (`SpanUnconfirmed`)**: Speculative `OhPair`s and Pass-2 discordant-mate `<INS>` must show either depth-adjusted Poisson spanning-pair depletion (separating heterozygous/homozygous insertions from fragment-level GC/G-quadruplex dropouts where depth and spanning pairs drop together) or a `>= 3σ` insert-size contraction relative to 5-bin median flanks offset by `insert_median + 3 * insert_sigma`.

### 6. Empirical Copy-Number Noise, Filtering & Matched-Normal Somatic Mode

- **Empirical `DepthNoise`**: For each contig, `svx` tiles 8 block lengths (`200 bp–50 kb`) plus 100 bp/300 bp flanks to measure the contig's empirical depth-ratio spread (`1.4826 * MAD / median`). Copy-number contradiction (`FlatDepth`, `BaseFlatDepth`, `DupFlatDepth`) and confirmation (`loss_shown`, `gain_shown`) scale to this contig-specific noise curve (using a 3σ Wilson lower bound on AF in somatic mode). Pair-only calls also check 11-mer breakend homology (`breakend_kmer_sim`) to reject paralogous-repeat artifacts (`PairDelParalog`, `DupParalog`, `InvParalog`).
- **Unified single-stage filtering**: Every call passes through one order-independent filter pass (`filter.rs`) so failing calls remain in the VCF with every triggered `FILTER` ID (such as `LowSupport`, `LowBwaSupport`, `Unbridged`, `OverBridgedDel`, `DelPhysLen`, `LowReadQual`, `InsNoContract`, `SpanUnconfirmed`, `RepeatShift`, `MaxDepth`, `LowMqMaxDepth`).
- **Matched-normal somatic filtering (`--normal-bam`)**: Re-scores every passing tumor call directly in the normal BAM/CRAM using the exact phased `LocalHap`, `Junction`, `OhPair`, or rearrangement model captured from the tumor, annotates `INFO/NAD=<ref>,<alt>` and `INFO/SOMATIC`, and marks shared variants `Germline` (or `LowNormalDepth` if `< 3` normal reference fragments span the site).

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
| `--no-unknown-ins` | `false` | Disable symbolic unknown-length `<INS>` calls (opposing overhangs and discordant-mate clusters) |

Run `target/release/svx call --help` for the full list of options.

## Roadmap / To-Do

- **Known SV / Pangenome allele genotyping (`--known-svs <VCF>`)**: Support an optional compact catalog of known population/pangenome SV alleles (e.g., HPRC, HGSVC, or gnomAD-SV) to construct local `(ref, alt)` haplotype pairs directly and genotype common alleles—especially VNTRs and repeat-embedded SVs longer than a short read—using `svx`'s existing haplotype pair-likelihood engine, while keeping *de novo* assembly for novel and somatic SVs.

## Development Notes & Benchmarks

- Experiment logs and benchmark evaluations against Manta 1.6.0 and GRIDSS are documented in [`docs/hg002-bwamem2-cram-eval.md`](docs/hg002-bwamem2-cram-eval.md) (HG002 germline), [`docs/somatic-benchmark.md`](docs/somatic-benchmark.md) (COLO829 somatic & tumor-only, `somatic100x`, null splits), and [`docs/experiment-early-assembly.md`](docs/experiment-early-assembly.md) (early assembly iterations).
- The workspace also contains `crates/sv-harness` for synthetic and gnomAD-based SV benchmarking.
