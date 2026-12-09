This tool is written 100% by LLMs and the code has not been read by humans.

# svx

`svx` is a standalone, pure-Rust short-read structural variant (SV) caller for **human** germline and somatic calling across sequencing depths (15×–100×+). It assembles reads locally with multi-*k* de Bruijn graphs, adds discordant-pair, split-read and mobile-element evidence, and verifies every candidate against the reads with haplotype likelihoods.

It calls deletions (`DEL`), insertions (`INS`, sequence-resolved or symbolic unknown-length `<INS>`), tandem duplications (`DUP`), inversions (`INV`), translocations and breakends (`BND`), and mobile-element insertions (Alu, L1, SVA, HERV-K).

## Scope & Requirements

- **Tuned and validated on human WGS** (`GRCh37`/`GRCh38`), with a built-in human mobile-element library. Other genomes are unvalidated; use `--no-mei` or a custom `--mei-library` (see [Custom libraries & non-human genomes](#custom-libraries--non-human-genomes)).
- **~150–160 bp paired-end short reads**: the assembly *k*-mer ladder (`k = 31, 61, 95, 135`), pair-merging thresholds and discordant-pair models are designed for standard Illumina paired-end WGS libraries (e.g. `2×150`, `2×151`, `2×159`). Very short reads (`2×75` / `2×100`), single-end reads and long reads (PacBio/ONT) are not supported.
- **Autosomal diploidy only**: germline genotyping and depth-ratio filters assume diploid copy number. `svx` does not model haploid `chrX`/`chrY` or PAR regions, so germline calls on the sex chromosomes (especially in XY samples) may have biased genotypes or depth filters.
- **Input files**:
  - A coordinate-sorted, indexed **BAM** (`.bam` + `.bai`) or **CRAM** (`.cram` + `.crai`).
  - BAM reads must carry the SAM `NM` tag (written by `bwa mem`, `bwa-mem2`, `minimap2` or `samtools calmd`); `svx` exits with an error if it finds none. For CRAM, `svx` computes `NM` from `--reference`. `MQ` and `MC` tags are **not** required.
  - A reference FASTA with a `.fai` index, matching the reference the reads were aligned to.

## Dependencies

- **Build**: a Rust toolchain with Rust 2024 edition support (`rustc >= 1.85` and `cargo`).
- **Runtime**: none. `svx` is a single self-contained binary (BAM, CRAM and BGZF are read with `noodles`).
- **Optional tools**:
  - `bgzip` and `tabix` (from `htslib`) to compress and index output VCFs.
  - `samtools` / `bcftools` for BAM/CRAM/VCF preparation.
  - `truvari` and `uv` (Python) for the evaluation scripts in `scripts/`.
  - `curl` and `awk` only to rebuild the built-in MEI library with `scripts/fetch-mei-library.sh`.

## Build & Test

```bash
cargo build --release -p svx
cargo test -p svx
```

The compiled binary is written to `target/release/svx`.

## Usage

Germline calling on a whole BAM or CRAM:

```bash
target/release/svx call \
  --bam sample.cram \
  --reference GRCh38.fa \
  --sample SAMPLE \
  --out sample.vcf

bgzip -f sample.vcf && tabix -p vcf sample.vcf.gz
```

Without `--region`, `svx` processes every reference contig that has reads. Interchromosomal translocations (`BND`) need this whole-file mode, so that both partner chromosomes are scanned and the pairs verified from both sides.

Variations on the same command:

| Add | Effect |
|---|---|
| `--region chr20` or `--region chr20:1-5000000` | Call one contig or 1-based interval. |
| `--somatic` | Tumor-only / low-VAF calling: 3-component mixture-VAF haplotype likelihoods, likelihood-ratio genotyping, no diploid depth-drop filters, and somatic defaults for the thresholds below. |
| `--normal-bam normal.bam` | Tumor + matched normal (implies `--somatic`): passing tumor calls are re-scored in the normal, annotated with `NAD` and `SOMATIC`, and shared calls are filtered as `Germline` (or `LowNormalDepth` when fewer than 3 normal reads span the locus). |

## Key `svx call` Options

| Option | Default | Description |
|---|---:|---|
| `--bam <PATH>` | *(required)* | Input coordinate-sorted, indexed BAM (`.bai`) or CRAM (`.crai`) (tumor in somatic mode) |
| `--reference <PATH>` | *(required)* | Indexed reference FASTA (`.fai` required) |
| `--out <PATH>` | *(required)* | Output VCF path |
| `--normal-bam <PATH>` | *(none)* | Optional matched normal BAM or CRAM for tumor-normal somatic filtering (implies `--somatic`) |
| `--region <REGION>` | *(all contigs)* | Optional contig or 1-based interval (e.g. `chr20` or `chr20:30000000-35000000`) |
| `--sample <NAME>` | `SAMPLE` | Sample name written to VCF header |
| `--threads <N>` | `8` | Worker threads (parallelized in 500 kb chunks) |
| `--somatic` | `false` | Enable somatic / low-VAF calling mode |
| `--mei-library <PATH>` | *(built-in human)* | Custom FASTA of mobile-element consensus sequences |
| `--no-mei` | `false` | Disable mobile-element insertion calling |
| `--mei-symbolic` | `false` | Emit MEI calls symbolically as `<INS>` (with `SVLEN` except for SVA) instead of consensus sequence |
| `--min-len <BP>` | `50` | Minimum SV length in bp |
| `--min-support <N>` | `3` germline / `4` somatic | Minimum supporting fragments |
| `--min-allele-fraction <F>` | `0.25` germline / `0.03` somatic | Minimum alternate allele fraction |
| `--min-support-fraction <F>` | `0.15` germline / `0.0` somatic | Depth-scaled minimum support as a fraction of median depth |
| `--min-bridge-fraction <F>` | `0.10` germline / `0.0` somatic | Depth-scaled minimum read coverage across assembled alleles |
| `--insert-median`, `--insert-sigma`, `--read-length` | `0` (auto) | Override auto-estimated library statistics |
| `--no-unknown-ins` | `false` | Disable symbolic unknown-length `<INS>` calls (opposing overhangs and discordant-mate clusters) |

Advanced options, rarely changed:

| Option | Default | Description |
|---|---:|---|
| `--hap-prior <F>` | `10.0` | Log-likelihood prior penalty per non-reference haplotype |
| `--mismap <F>` | `0.000001` | Mismapping probability floor for read-likelihood scoring |
| `--all-tiles` | `false` | Assemble every tile, skipping the activity pre-check (slow; for debugging) |

## Output

`svx` writes VCFv4.2 with one sample column (`FORMAT` = `GT:GQ:AD`). Calls that fail a filter stay in the VCF with every `FILTER` ID they triggered, so `PASS` selects the final call set.

<details>
<summary><b>INFO fields</b></summary>

| ID | Description |
|---|---|
| `SVTYPE`, `SVLEN`, `END` | SV type, net change in length, last reference base |
| `MATEID`, `EVENT` | Mate breakend and event IDs for `BND` records |
| `IMPRECISE` | Breakpoints from read pairs only |
| `SUPPORT` | Supporting fragments |
| `GAPR` | Fragments supporting a local haplotype or clip-assembled allele |
| `SR`, `PE` | Split-read fragments, discordant pairs |
| `REFR` | Reads spanning the locus unchanged |
| `BRIDGE` | Fewest closely fitting reads over any base of an assembled event |
| `DEPTHR` | Depth inside the event over flanking depth |
| `TR` | A breakpoint lies in a tandem repeat of at least two copies |
| `MEI` | Mobile-element consensus of an insertion (e.g. `AluYa5`, `L1HS_3end`, `SVA_E`) |
| `NAD` | Matched-normal reference and alternate supporting fragments |
| `SOMATIC` | Passed the matched-normal somatic check |

</details>

<details>
<summary><b>FILTER IDs</b></summary>

| Group | ID | Description |
|---|---|---|
| Support | `LowSupport` | Too few supporting fragments |
| | `LowBwaSupport` | Too few BWA-divergent supporting fragments for an assembled call |
| | `LowMeiPe` | Too few inward discordant or unmapped-mate anchors supporting an MEI |
| | `Small` | Net change below `--min-len` |
| Genotype | `RefGenotype` | Reads favor the reference genotype |
| | `LowQual` | Alternate allele not established |
| | `LowGq` | Both genotype quality and call quality below minimum |
| | `LowAlleleFraction` | Too few discriminating reads carry the alternate allele |
| | `LowOhAf` | Somatic overhang-pair insertion allele fraction below minimum |
| | `LowReadQual` | Unpaired assembled deletion has too little per-read likelihood advantage over reference |
| Assembly | `Unbridged` | Some base of the assembled allele lies in too few closely fitting reads |
| | `OverBridgedDel` | Assembled deletion without pair or depth support whose bridge coverage exceeds 1.5× gap-read support |
| | `HapDeltaConflict` | Assembled deletion haplotype carries a conflicting or opposite-sign change |
| Depth | `FlatDepth` | Deletion depth ratio contradicts the expected copy-number loss |
| | `BaseFlatDepth` | Short deletion base-resolution depth ratio contradicts a heterozygous loss |
| | `DupFlatDepth` | Duplication depth ratio contradicts a copy-number gain |
| | `PairDelNoLoss` | Pair-only deletion lacks depth loss or spans an assembly N-gap |
| | `SaDelNoLoss` | Split-read-only large deletion lacks depth loss |
| | `PairsOnly` | Imprecise deletion without sufficient pair or depth evidence |
| | `MaxDepth` | Breakend `MAPQ >= 20` depth exceeds the maximum multiple of contig median depth |
| | `LowMqMaxDepth` | Excessive total or low-MAPQ depth or pair pileup at a breakend |
| Repeats | `PairDelParalog`, `DupParalog`, `InvParalog` | Pair-only deletion, duplication or inversion between paralogous repeats |
| | `PairDelHighMm` | At least two-thirds of a pair-only deletion's pairs are highly divergent |
| | `RepeatShift` | Cancelling opposite-sign tandem-repeat pair |
| | `FlankHomology` | Deletion with one-sided high-quality support and flanking homology |
| | `UnpairedTrSv` | Large deletion (`>= 500 bp`) or tandem-repeat duplication without pair or depth confirmation |
| | `TrComplexSub` | Tandem-repeat substitution with both REF and ALT at least 40 bp |
| | `DelCollapse` | Somatic deletion flagged as a repeat/homology collapse without pair or depth confirmation |
| Paired-end | `DelPhysLen` | Assembled deletion violates paired-end fragment-length conservation |
| | `InsNoContract` | Overhang-pair insertion lacks insert-size contraction or crossing-survival evidence |
| | `SpanUnconfirmed` | Speculative insertion lacks spanning-fragment contraction or depletion |
| | `Transitive` | Pair-only shadow call explained by two adjacent primary junctions |
| Somatic | `Germline` | Alternate allele supported in the matched normal |
| | `LowNormalDepth` | Too few matched-normal reads span the locus to confirm somatic status |

</details>

## Accuracy

HG002 (GIAB v5.0q, ≥50 bp, inside the benchmark regions), 30× BWA-MEM2 CRAM, against Manta 1.6.0 on the same reads. Strict is Truvari with GIAB settings; location-aware counts a truth insertion as found when any PASS insertion, including one of unknown length, lies within its tandem repeat plus 100 bp (deletions stay strict). Development chromosomes are 19 and 20; blind chromosomes 18, 21 and 22 are scored but never inspected.

| Slice | Caller | Strict TP / FP (recall) | Location-aware TP / FP (recall) |
|---|---|---:|---:|
| Dev (`chr19+20`) | `svx` | 467 / 33 (26.2%) | 714 / 16 (39.9%) |
| | Manta | 279 / 28 (15.6%) | 381 / 10 (21.3%) |
| Blind (`chr18,21,22`) | `svx` | 513 / 48 (25.9%) | 732 / 39 (36.9%) |
| | Manta | 335 / 35 (16.9%) | 407 / 19 (20.5%) |

Somatic: on the COLO829 tumor/normal panel `svx` finds 60 of 62 validated somatic SVs ≥50 bp with 0 false positives (GRIDSS: 58 of 62). Full results and methods are in [`docs/`](docs/index.md).

## How `svx` Works

`svx` runs one pass per contig, combining local assembly, split-contig and overhang stitching, rearrangement calling from discordant pairs and split reads, mobile-element clip alignment, and read-level haplotype verification (plus targeted fetches for non-assembled breakends and matched-normal re-scoring).

1. **Streaming, library calibration & depth scaling.** Library statistics are estimated per contig, and reads are streamed in parallel 500 kb chunks.
   <details><summary>Details</summary>

   - **Per-contig library estimation**: Before scanning a contig, `svx` samples up to 24 evenly spaced 4 kb windows (anchored to `.crai` slices on sparse/panel CRAMs) to estimate median depth, median read length, insert-size median and robust spread (`1.4826 * MAD`), and a 4,096-fragment **empirical insert-size CDF**. Downstream thresholds (discordant cutoffs, repeat-span bounds, flanking windows, and minimum support/bridge counts) scale to these statistics rather than fixed library constants.
   - **Parallel chunked streaming**: Contigs are processed in 500 kb chunks across worker threads with a shared CRAM reference repository and `.crai`-guided chunk skipping/coalescing. Each chunk streams primary alignments through a ~5 kb sliding window, assembling tiles on the fly while recording 100 bp binned `MAPQ >= 20` depth, `MAPQ < 20` depth, concordant spanning-pair counts and `TLEN` sums (via an O(1) difference array), discordant pairs, `SA:Z` splits, and clip signals.
   - **Adaptive depth protection**: Contigs above `2,000×` median depth (e.g. mitochondrial or viral contigs) are deterministically fragment-hash downsampled to `500×` so mates stay paired across all stages; individual high-depth repeat tiles above `clamp(6 * median_depth, 200, 2000)` skip local assembly.

   </details>

2. **Local multi-*k* de Bruijn graph assembly.** Active 4 kb tiles are assembled with `k = 31, 61, 95, 135`, and repeat hubs are crossed only where reads bridge them.
   <details><summary>Details</summary>

   - **Overlapping tiles & activity pre-filter**: Reads are assembled in 4 kb tiles stepping every 3 kb (1 kb overlap, `±450 bp` pad). Quiescent tiles are skipped unless they carry at least 2 signal fragments (unmapped mate, `>= 10 bp` high-quality soft clip, `>= 5 bp` CIGAR indel, discordant `TLEN`, or interchromosomal mate) or 4 low-MAPQ fragments.
   - **Local mate-MAPQ rescue & pair merging**: Reads in a tile are paired by fragment name without requiring `MQ`/`MC` tags, so an unmapped or low-MAPQ mate anchored by a well-mapped partner is rescued into assembly. Unambiguous overlapping inward pairs (`>= 12 bp` overlap) are merged into longer quality-combined super-reads, with tandem-repeat guards preventing deletion-like collapses across repeated overlaps.
   - **K-mer error correction**: Fragment-deduplicated 25-mer counts identify solid k-mers; reads are walked from solid/non-solid transitions to fix up to 3 sequencing errors per read when a unique base substitution restores solid support.
   - **Iterative multi-*k* DBG (`k = 31, 61, 95, 135`)**: Unitigs from `k_{i-1}` seed `k_i` alongside equal-length SNP bubbles and physically read-bridged (`>= 2` reads) unequal bubbles. Dead-end tips are trimmed (preserving lower-coverage tips in `--somatic` mode for 5% VAF overhangs). At `k = 31` and `k = 61`, a coordinate-consistent reference check exits clean reference/SNP-only tiles immediately without building larger *k* graphs.
   - **Repeat-hub protection**: Tarjan strongly connected components and high-degree (`in >= 2, out >= 2`) unitigs mark repeat hubs. Contig walks seed from non-hub unitigs and only traverse a hub when physically bridged by reads, while separate passes extract one-sided flank→hub overhangs (for insertions) and novel cycle junctions (for tandem duplications).

   </details>

3. **Contig alignment, split-overhang search & insertion resolution.** Contigs are chained back to the reference; unaligned overhangs are searched nearby for deletions and duplications, or stitched into insertions.
   <details><summary>Details</summary>

   - **Anchor chaining & Gotoh refinement**: Contigs are seeded against the local reference with a flat 15-mer index, extended into maximal exact matches, and chained with piecewise-linear indel DP (including long-anchor lookback across dense tandem-repeat clouds). Candidate gaps (`>= 30 bp` net) are refined with affine-gap Gotoh alignment and must anchor `>= 25 bp` into unique sequence past both sides of any touched tandem repeat.
   - **Bidirectional split-overhang search**: Unaligned contig overhangs (`>= 35 bp`) are seeded with 17-mers against a wide reference window (`±60 kb` downstream for deletions, `±20 kb` upstream for tandem duplications), recovering exact sequence-resolved large `DEL`s (up to 60 kb) and tandem `DUP`s (up to 10 kb).
   - **Overhang stitching & local path resolution**: Opposing overhangs within `±65 bp` with a unique overlap stitch directly into sequence-resolved insertions (`>= 40 bp`). Unstitched opposing pairs (`OhPair`) are matched in two passes: Pass 1 pairs classic graph-assembled overhangs (local or inside tandem arrays), while Pass 2 opens speculative channels — `Dbg+Clip` (from base-quality-weighted soft-clip consensus piles), `Dbg+Cycle`, positive wide gaps, and 11-mer self-homology regions — that require contig-wide spanning-pair confirmation. Non-speculative `OhPair`s (`<= 800 bp` gap) are further tested with a bounded acyclic search (`k = 31, 45, 61`) over local tile reads targeting unique non-reference k-mers to resolve medium insertions into exact sequence.

   </details>

4. **Rearrangement & non-assembled SV channels.** Discordant pairs and `SA:Z` splits call large deletions, duplications, inversions, translocations and discordant-mate insertions, with `MAPQ >= 20` verified on both mates.
   <details><summary>Details</summary>

   - **Pair-only large deletions (`<DEL>`)**: Long FR pairs (`tlen > insert_median + 4 * insert_sigma`) are clustered against each cluster's running mean `tlen` (`±4.5 * sigma`) to prevent fragmentation from upper-tail pairs.
   - **Intra-chromosomal `DUP`, `INV`, and `SA`-`DEL`**: Outward `RF` pairs + `SA:Z` splits call large tandem duplications (`500 bp–10 Mb`); `FF` and `RR` clusters merge reciprocally into balanced inversions (`>= 150 bp`); `SA:Z` splits also recover large deletions. Breakpoints are refined to modal `SA` coordinates (`PRECISE`) or directional soft-clip piles and checked for breakend mappability and assembly `N`-gaps.
   - **Interchromosomal translocations (`BND`)**: Clustered interchromosomal reads and `SA:Z` splits are retained per contig, reciprocally mate-verified across contigs in whole-file mode, refined via `SA` or lazily fetched clip/depth/span windows, and emitted as paired `BND` records (`MATEID`, `EVENT`). A whole-genome junction-graph pass (`Transitive`) suppresses pair-only shadow calls explained by two adjacent primary junctions.
   - **Discordant-mate `<INS>`**: Combines inward `MAPQ >= 20` anchors whose mates are unmapped, interchromosomal, or `> 5 kb` distant with tight soft-clip piles. Pass 1 requires bilateral anchor clusters and bilateral non-reference clip piles; Pass 2 sweeps clip-peak-centered windows (allowing unilateral clips and a higher `0.65` same-donor mate fraction for templated/dispersed insertions) gated by contig-wide spanning-pair confirmation.
   - **Mobile-element insertions (`MEI`)**: Called both from direct clip-alignment clusters and by upgrading assembled `OhPair`s against the consensus library (see [Mobile-Element Insertions](#mobile-element-insertions-mei)).

   </details>

5. **Read-level haplotype & junction verification.** Candidates are scored against the reads with diploid (or somatic mixture) haplotype likelihoods, and checked against paired-end fragment lengths.
   <details><summary>Details</summary>

   Local candidates (`<= 1.5 kb`) are clustered and verified jointly against unmerged tile reads using Phred-scaled mismatch log-odds (`ln(3(1-e)/e)`):

   - **Multi-haplotype likelihoods**: Competes SV-carrying assembled haplotypes against `ref`, phased non-SV assembled contigs, consensus sub-SV small-indel (`4..min_len-5 bp`) background haplotypes (preventing small repeat indels from hijacking SV deletion alleles), and per-event SV-reverted backgrounds. Germline mode computes exact diploid pair log-likelihoods; `--somatic` mode computes a 3-component mixture-VAF MLE against the best diploid background pair with a generalized likelihood-ratio genotype.
   - **Split-junction & `OhPair` verification**: Large deletions and split duplications are scored directly across their 250 bp-flanked breakpoint junction. `OhPair` insertions are scored on both truncated junctions with a fast ungapped pass plus a `±4 bp` banded fallback for homopolymer/poly-A slippage.
   - **Deletion fragment conservation (`DelPhysLen`)**: For assembled deletions `>= max(1.5 * sigma, read_len)`, checks that implied physical fragment lengths (`|TLEN| - del_len` for spanning pairs; for split reads whose mate is on the same flank, `|TLEN|` plus the soft clip on the read's breakpoint side) are not systematically too short after subtracting the empirical-CDF reference right-tail background, rejecting hairpin/loop-out artifacts.
   - **Insertion evidence of absence (`InsNoContract`)**: Evaluates a paired-end Bayes factor `ln P(data | S=0) - ln P(data | S=min_len)` from the empirical insert-size CDF, combining fragment-deduplicated flanking-pair crossing survival and censored verified-ALT mate lengths.
   - **Contig-wide span confirmation (`SpanUnconfirmed`)**: Speculative `OhPair`s and Pass-2 discordant-mate `<INS>` must show either depth-adjusted Poisson spanning-pair depletion (separating heterozygous/homozygous insertions from fragment-level GC/G-quadruplex dropouts where depth and spanning pairs drop together) or a `>= 3σ` insert-size contraction relative to 5-bin median flanks offset by `insert_median + 3 * insert_sigma`.

   </details>

6. **Copy-number noise, filtering & matched-normal somatic mode.** Depth filters scale to each contig's measured noise; all filters run in one pass; tumor calls are re-scored in the normal.
   <details><summary>Details</summary>

   - **Empirical depth noise**: For each contig, `svx` tiles 8 block lengths (`200 bp–50 kb`) plus 100 bp/300 bp flanks to measure the contig's empirical depth-ratio spread (`1.4826 * MAD / median`). Copy-number contradiction (`FlatDepth`, `BaseFlatDepth`, `DupFlatDepth`) and confirmation scale to this contig-specific noise curve (using a 3σ Wilson lower bound on AF in somatic mode). Pair-only calls also check 11-mer breakend homology to reject paralogous-repeat artifacts (`PairDelParalog`, `DupParalog`, `InvParalog`).
   - **Single-stage filtering**: Every call passes through one order-independent filter pass, so failing calls remain in the VCF with every triggered `FILTER` ID (see [Output](#output)).
   - **Matched-normal somatic filtering (`--normal-bam`)**: Re-scores every passing tumor call directly in the normal BAM/CRAM using the exact haplotype, junction, overhang-pair, or rearrangement model captured from the tumor, annotates `INFO/NAD` and `INFO/SOMATIC`, and marks shared variants `Germline` (or `LowNormalDepth` if `< 3` normal reference fragments span the site).

   </details>

## Mobile-Element Insertions (MEI)

MEI calling is on by default.

### Built-in human library

A compact human MEI consensus library ([`resources/mei/human_mei.fa`](resources/mei/human_mei.fa), CC0 consensus sequences from Dfam) is compiled into the `svx` binary, so no data files are needed at runtime. It contains 16 consensus entries covering the mobile elements active in humans:

- **AluY** (6 subfamilies): `AluY`, `AluYa5`, `AluYb8`, `AluYb9`, `AluYc`, `AluYk4`
- **LINE-1** (3 pieces): `L1HS_5end`, `L1P1_orf2`, `L1HS_3end`
- **SVA** (6 subfamilies): `SVA_A`, `SVA_B`, `SVA_C`, `SVA_D`, `SVA_E`, `SVA_F`
- **HERV-K**: `HERVK`

To regenerate it or inspect the Dfam accessions used, see [`scripts/fetch-mei-library.sh`](scripts/fetch-mei-library.sh).

### How MEI calling works

1. **Clip alignment.** Soft clips are aligned to the consensus library on both strands.
   <details><summary>Details</summary>

   Soft-clipped segments (`>= 20 bp`, from reads with `MAPQ >= 20`) are aligned against the library using 11-mer seeding and banded Smith-Waterman (`>= 20 bp` aligned at `>= 80%` identity).

   </details>

2. **Reference-copy suppression.** Clips that match the nearby reference are discarded.
   <details><summary>Details</summary>

   Each clip is checked against the local reference within `±40 bp`; clips matching it at `>= 90%` identity over `>= 60%` of the clip are discarded, so existing reference copies do not trigger false calls.

   </details>

3. **Clustering & orientation.** Nearby clips are clustered and voted by family and strand; both junctions and a 3′ end are required.
   <details><summary>Details</summary>

   Nearby clips are clustered (`<= 30 bp` gap, `<= 60 bp` span) and voted by element family and strand. A cluster needs evidence on both sides of the breakpoint, a valid 3′ end (a junction poly-A/T tail of `>= 10 bp` or an alignment reaching the consensus 3′ poly-A end), and an inferred insert length of at least `250 bp`.

   </details>

4. **VCF representation.** Calls carry `MEI=<consensus>`; Alu, L1 and HERV-K are sequence-resolved, SVA is symbolic.
   <details><summary>Details</summary>

   - All MEI calls are annotated with `MEI=<consensus>` in `INFO` (e.g. `MEI=AluYa5`, `MEI=L1HS_3end`, `MEI=SVA_E`).
   - **Alu, L1 and HERV-K** calls emit the inferred consensus interval as a sequence-resolved `ALT` allele (with `SVLEN`), unless `--mei-symbolic` is passed.
   - **SVA** elements contain an internal variable-length VNTR (`0.5–4 kb`) whose copy number cannot be inferred from flanking short-read clips, so they are always emitted as `<INS>` with no `SVLEN`.
   - MEI calls are deduplicated against locally assembled insertions at the same locus (and filtered against `--normal-bam` in tumor-normal somatic mode).

   </details>

### Custom libraries & non-human genomes

- **Disabling MEI calling**: Pass `--no-mei` for organisms without a suitable consensus library:
  ```bash
  target/release/svx call --no-mei --bam mouse.bam --reference mm39.fa --out mouse.vcf
  ```
- **Custom consensus FASTA**: Pass `--mei-library <FASTA>` to supply your own consensus sequences (e.g. mouse B1/B2/L1/IAP, or another species' Dfam/Repbase consensus). The **first whitespace-delimited token** of each `>` header is used as the `MEI=` label:
  ```bash
  target/release/svx call \
    --bam mouse.bam \
    --reference mm39.fa \
    --mei-library mouse_mei.fa \
    --out mouse.vcf
  ```
- **Symbolic MEI output**: Pass `--mei-symbolic` to write MEI calls as `<INS>` with `SVLEN` (SVA calls have none) and `MEI=` instead of emitting the consensus sequence in `ALT`.

## Development Notes & Benchmarks

- Start with [`docs/index.md`](docs/index.md). Experiment logs and benchmarks against Manta 1.6.0 and GRIDSS are in [`docs/hg002-bwamem2-cram-eval.md`](docs/hg002-bwamem2-cram-eval.md) (HG002 germline) and [`docs/somatic-benchmark.md`](docs/somatic-benchmark.md) (COLO829 somatic and tumor-only, `somatic100x`, null splits).
- The workspace also contains `crates/sv-harness` for synthetic and gnomAD-based SV benchmarking.
- **Planned: known-SV genotyping (`--known-svs <VCF>`)**: genotype a catalog of known population/pangenome SV alleles (e.g. HPRC, HGSVC, gnomAD-SV) by building local `(ref, alt)` haplotype pairs and scoring them with the existing pair-likelihood engine. This targets common alleles, especially VNTRs and repeat-embedded SVs longer than a read, while *de novo* assembly continues to find novel and somatic SVs.
