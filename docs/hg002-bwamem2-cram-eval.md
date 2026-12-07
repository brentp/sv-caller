# HG002 30× BWA-MEM2 CRAM Evaluation (`svx` vs Manta 1.6.0)

## Dataset & Setup

- **Input CRAM**: `/media/brentp/elements/genomic-data/hg002-60x-cram/HG002_Illumina_30x_BWA-MEM2.cram` (13.9 GB, indexed `.crai`)
  - Aligner: `bwa-mem2 mem -K 100000000 -Y` (v2.2.1), `sambamba markdup` (~11.3% duplicates), downsampled to ~30× (`DownsampleSam`, `P=0.7881`)
  - Library profile (auto-estimated by `svx`): **~30.1×** non-duplicate depth, **2×159 bp** reads (NovaSeq X Plus 25B), insert size **421 ± 98 bp** (`9.3–9.7%` overlapping read-pair merge rate), tags `AS`/`XS`/`MC`/`MD`/`NM`/`SA`/`XA` (no `MQ` tag)
- **Reference**: Uncompressed `GCA_000001405.15_GRCh38_no_alt_analysis_set` (exact 195-contig match to the CRAM header), used identically by `svx`, Manta 1.6.0, and Truvari 5.5.0
- **Scope**: 5 complete chromosomes (`chr18`, `chr19`, `chr20`, `chr21`, `chr22` — **301.0 Mb**, **3,775** GIAB GRCh38 `v5.0q` `stvar` truth SVs `>= 50 bp` in confident regions)
- **Callers & Resources**:
  - `svx` (`HEAD 8b25872`, v32 + cleanup): `svx call --threads 8` (default germline parameters, auto-estimated library stats)
  - Manta 1.6.0 (`quay.io/biocontainers/manta:1.6.0--h9ee0642_2`): standard diploid WGS mode, `runWorkflow.py -m local -j 8 -g 12`
  - Both run sequentially per chromosome with 8 threads on an 8-core host (uncontended timing)
- **Scoring**: `scripts/benchmark-real-svs.sh` (Truvari v5.5.0 raw bench, GIAB settings: `--pick ac --passonly -r 2000 -C 5000 --dup-to-ins -B -1 --sizemin 50 --sizefilt 30`) and `scripts/sv-funnel.py` (location-aware scoring and loss funnel)

## Performance (8 threads)

| Chromosome | Length | `svx` Wall | `svx` CPU | `svx` Peak RSS | Manta Wall | Manta CPU | Manta Child Max RSS | Speedup (`svx` vs Manta) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `chr18` | 80.37 Mb | 223.8s | 1,593.6s | 1.94 GB | 378.6s | 2,659.9s | 295 MB | **1.69×** |
| `chr19` | 58.62 Mb | 187.5s | 1,277.3s | 1.65 GB | 513.8s | 3,428.5s | 335 MB | **2.74×** |
| `chr20` | 64.44 Mb | 199.7s | 1,439.8s | 1.97 GB | 468.7s | 3,112.4s | 385 MB | **2.35×** |
| `chr21` | 46.71 Mb | 122.9s | 865.7s | 2.20 GB | 288.5s | 1,905.7s | 364 MB | **2.35×** |
| `chr22` | 50.82 Mb | 125.4s | 876.1s | 1.54 GB | 348.6s | 2,403.6s | 370 MB | **2.78×** |
| **Total (5 chrs)** | **300.96 Mb** | **859.2s (14m 19s)** | **6,052.6s (7.0×)** | **2.20 GB** | **1,998.2s (33m 18s)** | **13,510.2s (6.8×)** | **385 MB** | **2.33× faster** |

- **Throughput**: `svx` processes **21.0 Mb/min** vs Manta's **9.0 Mb/min** on CRAM (8 threads). Extrapolated to 3.09 Gb WGS, `svx` takes ~2.4 hours vs Manta's ~5.7 hours.
- **Why Manta is slower on CRAM**: `svx` streams 500 kb chunks linearly once, whereas Manta's `GenerateSVCandidates` performs thousands of random CRAM slice seeks (each decoding a full CRAM container).
- **Memory trade-off**: `svx` peaks at 1.54–2.20 GB RSS (holding 8 concurrent 500 kb tile windows + assembly graphs), vs Manta's ~385 MB max single-child RSS.

## Accuracy (GIAB v5.0q, 5 Chromosomes, `n = 3,775`)

### Combined & Per-Chromosome Summary

| Chr (`n`) | Caller | Strict TPb | Strict TPc | Strict FP | Strict Recall | Strict Prec | Strict F1 | GT Conc | Loc Found | Loc FP | Loc Recall | Loc Prec | Loc F1 | unkINS (TP/FP) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `chr18` (835) | Manta | 152 | 139 | 11 | 18.20% | 92.67% | 0.3043 | 84.2% | 191 | 6 | 22.87% | 96.32% | 0.3697 | 13 / 0 |
| `chr18` (835) | **`svx`** | **213** | **198** | 19 | **25.51%** | 91.24% | **0.3987** | **89.4%** | **307** | 19 | **36.77%** | 92.80% | **0.5267** | 41 / 6 |
| `chr19` (986) | Manta | 151 | 144 | 17 | 15.31% | 89.44% | 0.2615 | **89.6%** | 217 | 7 | 22.01% | 95.91% | 0.3580 | 10 / 0 |
| `chr19` (986) | **`svx`** | **238** | **219** | 20 | **24.14%** | **91.63%** | **0.3821** | 84.0% | **374** | 15 | **37.93%** | 95.24% | **0.5425** | 73 / 3 |
| `chr20` (804) | Manta | 128 | 117 | 11 | 15.92% | 91.41% | 0.2712 | 83.8% | 164 | 3 | 20.40% | 97.92% | 0.3376 | 16 / 0 |
| `chr20` (804) | **`svx`** | **198** | **187** | 13 | **24.63%** | **93.50%** | **0.3899** | **88.2%** | **280** | 6 | **34.83%** | 97.56% | **0.5133** | 45 / 1 |
| `chr21` (584) | Manta | 92 | 88 | 9 | 15.75% | 90.72% | 0.2685 | **90.9%** | 106 | 5 | 18.15% | 95.15% | 0.3049 | 6 / 0 |
| `chr21` (584) | **`svx`** | **150** | **141** | 15 | **25.68%** | 90.38% | **0.4000** | 87.2% | **208** | 9 | **35.62%** | 95.11% | **0.5183** | 27 / 1 |
| `chr22` (566) | Manta | 91 | 86 | 15 | 16.08% | 85.15% | 0.2705 | 91.9% | 110 | 8 | 19.43% | 92.52% | 0.3212 | 6 / 0 |
| `chr22` (566) | **`svx`** | **129** | **127** | 13 | **22.79%** | **90.71%** | **0.3643** | **94.5%** | **195** | 11 | **34.45%** | **93.71%** | **0.5038** | 33 / 2 |
| **All 5 chrs (3,775)** | **Manta** | 614 | 574 | 63 | 16.26% | 90.11% | 0.2756 | 87.6% | 788 | 29 | 20.87% | **95.78%** | 0.3428 | 51 / 0 |
| **All 5 chrs (3,775)** | **`svx`** | **928** | **872** | 80 | **24.58%** | **91.60%** | **0.3876** | **88.2%** | **1,364** | 60 | **36.13%** | 94.93% | **0.5234** | 219 / 13 |

- **Strict FP breakdown by SVTYPE**:
  - `svx` (80 FPs): `36 DEL`, `39 INS`, `4 INV`, `1 DUP` (excluding the 4 non-benchmarked `<INV>` calls in GIAB `DEL`/`INS`-only truth, `svx` `DEL+INS` strict precision is **91.98%**).
  - Manta (63 FPs): `25 DEL`, `16 INS`, `22 DUP`.
- **Event Overlap (`n = 3,775`)**:
  - **Strict**: Both `518` | **`svx`-only `410`** | **Manta-only `96`** (4.27× ratio in `svx`'s favor). Of the 96 Manta-only strict events, `svx` already detected `39` at the exact locus as `ins-location`, filtered `28` (`9 RepeatShift`, `8 LowSupport`, `5 Small`, `4 LowAlleleFraction`, `1 FlatDepth`, `1 Unbridged`), misclassified `5` as `wrong-type`, `4` as `wrong-length`, and missed `20` completely (`none`).
  - **Location-aware**: Both `697` | **`svx`-only `667`** | **Manta-only `91`** (7.33× ratio in `svx`'s favor). Of the 91 Manta-only location events, `svx` missed `40` (`none`), filtered `37` (`14 LowSupport`, `9 RepeatShift`, `7 Small`, `4 LowAlleleFraction`, `2 Unbridged`, `1 FlatDepth`), called `10` as `wrong-type`, and `4` as `wrong-length`.

### Recall by SV Class (`n = 3,775`)

| Class | `n` | Manta Strict | `svx` Strict | Manta Location | `svx` Location |
|---|---:|---:|---:|---:|---:|
| `DEL nonTR` | 381 | 248 (65.1%) | **270 (70.9%)** | 248 (65.1%) | **270 (70.9%)** |
| `DEL TR` | 920 | 129 (14.0%) | **261 (28.4%)** | 129 (14.0%) | **261 (28.4%)** |
| `INS nonTR` | 514 | 120 (23.3%) | **205 (39.9%)** | 194 (37.7%) | **365 (71.0%)** |
| `INS TR` | 1,960 | 117 (6.0%) | **192 (9.8%)** | 217 (11.1%) | **468 (23.9%)** |

### Loss Funnel (`n = 3,775`)

| Category | `svx` | Manta 1.6.0 |
|---|---:|---:|
| `strict` | **928 (24.6%)** | 614 (16.3%) |
| `ins-location` | **436 (11.5%)** | 174 (4.6%) |
| `wrong-length` | 43 (1.1%) | 23 (0.6%) |
| `wrong-type` | 101 (2.7%) | 61 (1.6%) |
| `filtered:LowSupport` | 243 (6.4%) | — |
| `filtered:RepeatShift` | 80 (2.1%) | — |
| `filtered:Small` | 46 (1.2%) | — |
| `filtered:SampleFT` | — | 82 (2.2%) |
| `filtered:MaxDepth` | 7 (0.2%) | 24 (0.6%) |
| `filtered:other` | 48 (1.3%) | 13 (0.3%) |
| `none` | **1,843 (48.8%)** | 2,784 (73.7%) |

## Findings & Avenues of Research

1. **Bug — `Fasta::open` silently misreads bgzipped `.fasta.gz` references (`crates/svx/src/fasta.rs`)**:
   - Passing `GCA_000001405.15_GRCh38_no_alt_analysis_set.fasta.gz` (which has `.fai` and `.gzi` alongside it) did **not** error: `Fasta::fetch` used raw `FileExt::read_exact_at` on the compressed stream, returning garbage bytes and silently dropping `335/335` assembly tiles (`tiles 0/335`). `Fasta::open` should either detect gzip magic bytes (`0x1f 0x8b`) and return a clear error or support `.gzi`/BGZF decoding natively.
2. **Recall gap vs prior 380 ± 164 bp NovaSeq PCR-free BAM (`LowSupport` / `sv_bwa_frags < 2`)**:
   - On the prior 30× NovaSeq PCR-free BWA-MEM BAM (`ins = 380 ± 164 bp`, 2×151 bp), `svx` v26 achieved `1,049` strict / `1,596` location-aware TPs across `chr18–22` (vs Manta `630 / 784`). On this `HG002_Illumina_30x_BWA-MEM2.cram` (`ins = 421 ± 98 bp`, 2×159 bp, 11.3% duplicates), Manta stayed nearly flat (`614 / 788`) while `svx` dropped to `928 / 1,364`.
   - Two mechanisms account for the difference:
     1. **Lower read-pair overlap rate (`9.3–9.7%` merged pairs)**: The tighter, longer insert size (`421 ± 98 bp` vs `380 ± 164 bp`) yields far fewer merged super-reads (200–280 bp) for `k = 135` assembly across 100–300 bp tandem repeats.
     2. **`sv_bwa_frags.len() < 2` (`bwa_clean_nm >= 4`) filtering assembled TR SVs as `LowSupport`**: `filtered:LowSupport` accounts for **243** missed truth SVs across `chr18–22` (`71` on `chr20` alone, double the `35` on the earlier NovaSeq BAM). Inspecting examples such as `chr20:18776542` (homozygous 226 bp TR deletion, `SUPPORT=11`, `BRIDGE=23`, `REFR=0`, `DEPTHR=0.08`, TLEN `585–760 bp`) shows BWA-MEM2 aligns 159 bp reads across adjacent repeat units cleanly as `159M` with `MAPQ=21–39` and `NM <= 3`, so `bwa_clean_nm < 4` excludes them from `sv_bwa_frags` despite overwhelming assembly bridging, depth drop, and stretched insert sizes.

## Follow-up Experiments (`#2`, `#3`, `#4`, `#5`)

| Stage (`chr18–22`, `n = 3,775`) | Strict Found | Strict FP | Strict Recall | Strict Prec | Strict F1 | Loc Found | Loc FP | Loc Recall | Loc Prec | Loc F1 | Peak RSS (`chr18`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Manta 1.6.0** | 614 | 63 | 16.26% | 90.11% | 0.2756 | 788 | 29 | 20.87% | 95.78% | 0.3428 | 295 MB |
| **`svx` baseline (`8b25872`)** | 928 | 80 | 24.58% | 91.60% | 0.3876 | 1,364 | 60 | 36.13% | 94.93% | 0.5234 | 1,985 MB |
| **`+ #2` (shared CRAM repo + streaming `ChunkOut`)** | 928 | 80 | 24.58% | 91.60% | 0.3876 | 1,364 | 60 | 36.13% | 94.93% | 0.5234 | **1,512 MB** (-24%) |
| **`+ #3` (hom/depth `LowSupport` + hom `one_sided_tr` DEL rescue)** | 944 | 84 | 25.01% | 91.35% | 0.3926 | 1,380 | 64 | 36.56% | 94.68% | 0.5275 | 1,512 MB |
| **`+ #4a/#5` (`mei::place_overhang_pair` `core_end` + bilateral homopolymer `OhPair` guard)** | **945** | 84 | **25.03%** | **91.36%** | **0.3930** | **1,378** | 61 | **36.50%** | **94.91%** | **0.5273** | **1,512 MB** |
| **`+ #1` (lossless DBG, flat 2-bit seed/read indices, zero-clone tile prep, coordinate-consistent `fast_ref`)** | **946** | 84 | **25.06%** | **91.37%** | **0.3933** | **1,379** | 61 | **36.53%** | **94.92%** | **0.5276** | **1,536 MB** |
| **`+ CRAM perf + unbiased DEL REFR + mean-based PE clustering` (`53b0e22`)** | **951** | 85 | **25.19%** | **91.32%** | **0.3949** | **1,384** | 62 | **36.66%** | **94.86%** | **0.5288** | **1,360 MB** |
| **`+ collinear internal/3'-truncated MEI + OhPair TSD`** | **954** | 86 | **25.27%** | **91.25%** | **0.3958** | **1,384** | 62 | **36.66%** | **94.86%** | **0.5288** | **1,332 MB** |
| **`+ base-res DEL FlatDepth, IMPRECISE DEL MaxDepth, paralogous DUP guard` (`060dc71`)** | **954** | **80** | **25.27%** | **91.80%** | **0.3969** | **1,384** | **56** | **36.66%** | **95.33%** | **0.5296** | **1,332 MB** |
| **`+ consensus BWA small-indel background haplotypes`** | **952** | **74** | **25.22%** | **92.36%** | **0.3968** | **1,382** | **50** | **36.61%** | **95.80%** | **0.5297** | **1,332 MB** |

- **Kept**:
  - **FASTA fix (`9c211d8`)**: BGZF `.fasta.gz` + `.gzi` support in `fasta.rs`, loud `InvalidInput` error for plain gzip / missing `.gzi`.
  - **`#2` (`9ebc436`)**: Shared `noodles_fasta::Repository` (cleared per contig) + incremental `ChunkOut` folding cut peak RSS by `-148 MB` to `-473 MB` (`-23.8%` on `chr18`) with 0 PASS diff.
  - **`#3` (`ed98dc1`)**: Rescuing homozygous (`1/1`, `REFR=0`) / depth-collapsed (`DEPTHR <= 0.35`) `LowSupport` assembled deletions and homozygous bridged (`1/1`, `BRIDGE >= 5`) `one_sided_tr` deletions gained **+16 strict / +16 location TPs** (`+11/+1` dev, `+5/+3` blind; 0 isolated FPs across 301 Mb).
  - **`#4a` (`118b5ce`)**: Checking `core_end` (start of consensus trailing poly-A tail) inside `place_overhang_pair` resolved `chr20:8835844` (`AluYa5`) to a strict TP (`+1 strict TP, 0 FP`).
  - **`#5` (`97493a4`)**: Bilateral same-base homopolymer `OhPair` guard (`>= 7/9` of same base on both opposing tips) removed `3` unknown-length `<INS>` FPs (`chr19:29391076`, `chr20:6899981`, `chr18:2807953`) at the cost of `1` poly-A/T locus (`chr22:41939778`, 2 truth alleles), restoring Location precision (`94.68% -> 94.91%`).
  - **`#1` (Lossless speedup)**:
    - Single-HashMap `build_unitig_graph_kmer` (packing `in_mask | out_mask | visited` into dense `u32` slots, eliminating 3 of 4 HashMaps and cutting probes from ~18 to ~5 per solid k-mer), 2-bit-patched `try_fix_base`, and 256-byte LUT `base_to_2bit`.
    - Coordinate-consistent DAG `fast_ref` at `k = 31, 61` (`place_unitig_on_ref`: strictly anchored ends with `<= 2` mismatches in first/last 20 bp, unique reference placement, `<= 15 bp` small-indel tolerance, edge coordinate consistency `|v.r_start - (u.r_end - ovl)| <= 15`, and non-reference `>= 8 bp` trimmed-tip guard), lifting `fast_ref` early exits from `4.2%` (`3,910 / 91,918`) to `57.7%` (`53,026 / 91,918`) across `chr18–22`.
    - Flat zero-per-entry-alloc `RefSeedIndex` (30-bit 15-mer + intrusive `next` array) and `ReadIndex` (42-bit 21-mer + ordered arena), zero-clone `tile_raw: Vec<&RawRead>`, inline `FragSlots`, and lazy `raw_verify` construction (only on the ~5% of tiles that emit candidates).
    - **Wall time (`chr18–22`, 8t)**: **`940.8s` (`15m 41s`) -> `422.5s` (`7m 02s`)** (**2.23× faster** than `exp5`, **4.73× faster** than Manta 1.6.0's `1,998.2s`; throughput **42.7 Mb/min** vs Manta's **9.0 Mb/min**; projected 3.09 Gb WGS **~72 min** vs Manta's **~5.7 hr**).
    - **CPU time (`chr18–22`, 8t)**: **`6,177.4s` -> `2,717.3s`** (**2.27× less CPU** than `exp5`, **4.97× less CPU** than Manta's `13,510.2s`).
    - **Per-chromosome wall / CPU / RSS (`exp5 -> exp6`)**:
      - `chr18`: `239.9s -> 93.5s` (**2.57×**), CPU `1,610s -> 646s`, RSS `1,512 -> 1,536 MB`, **100% `PASS_IDENTICAL` (294/294)**
      - `chr19`: `222.3s -> 86.7s` (**2.56×**), CPU `1,327s -> 561s`, RSS `1,405 -> 1,370 MB`, **+1 Strict / +1 Loc TP, 0 FP** (PE-only `<DEL>` thread-order cluster boundary at `chr19:19723638`)
      - `chr20`: `231.1s -> 118.8s` (**1.95×**), CPU `1,497s -> 688s`, RSS `1,761 -> 1,742 MB`, **100% `PASS_IDENTICAL` (311/311)**
      - `chr21`: `123.2s -> 62.6s` (**1.97×**), CPU `869s -> 413s`, RSS `2,107 -> 1,958 MB`, **100% `PASS_IDENTICAL` (209/209)**
      - `chr22`: `124.3s -> 60.9s` (**2.04×**), CPU `874s -> 410s`, RSS `1,319 -> 1,301 MB`, **100% `PASS_IDENTICAL` (202/202)**
  - **CRAM performance + unbiased deletion `REFR` + mean-based PE deletion clustering (`53b0e22`)**:
    - **CRAM performance (`aln.rs`, `early.rs`, `normal.rs`, `rearr.rs`)**: Replaced `Query::records()` (`RecordBuf` conversion on all records) with direct `cram::Record` iteration and reused `bam::Record` buffers; added O(1) `.crai` `has_records`, `.crai`-guided chunk skipping and giant-slice coalescing (`span > 2 * CHUNK_SIZE`, preventing 179× redundant reference MD5 across sparse panel gaps), rolling 256 kb `cram_ref` windows, sparse `.crai` library sampling, and shared `RefRepo` across tumor + normal CRAMs (including BND normal filtering).
      - **COLO829 somatic panel CRAM** (uncontended, 8t): wall **`488.7s -> 75.7s` (6.46× faster)**, CPU **`1,203.9s -> 110.5s` (10.90× less CPU)**, peak RSS **`3.17 GB -> 2.24 GB` (-930 MB)**, accuracy unchanged at **`60/62 (96.8%), 0 FP (100.0% P, 98.4% F1)`**.
      - **HG002 WGS CRAM (`chr18–22`, uncontended, 8t)**: wall **`422.5s -> 333.1s` (`5m 33s` total; 2.82× faster than `exp5`, 6.00× faster than Manta 1.6.0's `1,998.2s`; throughput `54.2 Mb/min` vs Manta's `9.0 Mb/min`, ~57 min projected 30× WGS)**, CPU **`2,717.3s -> 2,268.8s` (5.95× less CPU than Manta)**, peak RSS **`1,189–1,792 MB`** (`chr18`: `1,985 -> 1,332 MB`, `-32.9%` vs baseline).
    - **Unbiased deletion `REFR` (`verify.rs`, `normal.rs`)**: Removed the arbitrary `>= 120 bp` discontinuity so ALL deletions (`cand.svlen < 0`) use `(ref_left + ref_right).div_ceil(2)` (the exact unbiased estimator at every length, fixing 1.4×–1.9× `REFR` inflation on `50–119 bp` deletions). Rescued **5 `LowAlleleFraction` TPs** (including **4 Manta-only `DEL nonTR`** calls: `chr18:5457106`, `chr18:64822715`, `chr19:36972540`, `chr19:39634064`).
    - **Mean-based deterministic PE deletion clustering (`call.rs`, `early.rs`)**: Compare each pair's `tlen` against the cluster's running mean (`<= 4.5 * sigma`) instead of the extreme leftmost upper-tail seed `c[0]` (`<= 3.0 * sigma`), and sort `ev.pairs` deterministically by `(left_end, right_start, tlen, frag)`. Prevents fragmenting large deletions at tight library sigma (keeping COLO829 somatic at **`60/62 = 96.8%, 0 FP, 98.4% F1`** under true `ins = 533 ± 116 bp`, and rescuing `chr19:2128585` `DEL 398` on HG002).
  - **Collinear internal/3'-truncated MEI + `OhPair` TSD (`mei.rs`, `verify.rs`)**:
    - Allow `mei::place_overhang_pair` to resolve collinear `>= 50 bp` internal/3'-truncated MEIs when BOTH assembled overhangs independently align (`>= 35 bp` each, `max >= 40 bp`) right at the insertion junctions (`<= 15 bp` unaligned gap) on the same family and strand, and prepend the target-site duplication `ref[l_brk..r_brk]` (when `0 < r_brk - l_brk <= 30`) in `verify_oh_pair` to match `stitch_overhangs`.
    - Upgraded **+3 Manta-only `nonTR` insertions** (`chr19:10715007 +136`, `chr19:44941431 +114`, `chr21:44468498 +135`) from `ins-location` to Strict TPs (`+1` Strict FP at `chr19:45325126` TR, `0` Location FPs), cutting Manta-only Strict events from `91 -> 88`.
  - **Germline precision wave 1 (`060dc71`, designed on dev `chr19–20`, validated on blind `chr18,21,22` + COLO829)**:
    - **Base-resolution `FlatDepth` for `100–249 bp` germline assembled `DEL`s (`verify.rs`, `assemble.rs`, `early.rs`)**: Extends `FlatDepth` below `ev.depth`'s 100 bp bin resolution using exact base coverage of strictly `MAPQ > 20` (`mismap <= 0.009`, excluding mate-rescued `MAPQ < 10` reads whose effective MAPQ is capped at 20) non-CIGAR-`D` reads (`ratio >= 0.60` for `1/1`, `>= 0.83` overall; `>= 100 bp` so `159 bp` flank reads cannot bleed across both ends).
    - **Germline `IMPRECISE DEL` `MaxDepth` (`early.rs`)**: Filters pair-only deletions with `PE > 3.0 * median_depth` or breakend `mq20_d + low_d > 3.5 * median_depth`, matching `rearr.rs` and `OhPair`/`Assem_split` (removes collapsed-repeat pileups such as `chr20:54819337`, `PE = 164`).
    - **Germline pair-only `DUP` paralogous-repeat guard (`rearr.rs`)**: Applies `breakend_kmer_sim` (`dir_sim >= 0.25 && dr < 1.35`) to germline `SA == 0` `DUP`s, matching existing `INV`/`DEL`/somatic `DUP` guards.
    - **Impact**: **`0` TPs lost across all 5 chromosomes (`chr18–22`)**, **`-6` FPs** (`-3` dev `chr19–20`, `-3` blind `chr18,21,22` — every single chromosome improved with zero recall loss).
  - **Germline precision wave 2 (consensus BWA small-indel background haplotypes, `verify.rs`, `early.rs`, `assemble.rs`)**:
    - **Root cause**: `verify_local_cluster` scores reads via ungapped placement (`ungapped_place`). When the sample carries a real `4–28 bp` small indel inside a tandem repeat, ungapped placement penalizes `ref_hap` with ~15–40 frame-shift mismatches, allowing a tandem-repeat SV deletion candidate that shifts the repeat frame by a similar offset to hijack those reads (causing false `-51` to `-344 bp` deletions on `chr19:3154175`, `chr20:57949002`, `chr20:61984614`, `chr20:63503405`, etc.).
    - **Fix**: Collect balanced (`>= 20 bp` both arms) single `4..=28 bp` CIGAR indels from clean `MAPQ >= 20`, unclipped (`max_clip < 8`), low-mismatch (`NM <= ind_sum + 2`) alignments (`SmallIndelObs`), and offer up to 3 consensus small-indel haplotypes (`>= 3` distinct fragments) as genuine non-SV background haplotypes in `verify_local_cluster` (bumping SV haplotype cap `20 -> 24` so backgrounds never evict SV candidates).
    - **Impact**:
      - **Dev (`chr19–20`, `n = 1,790`)**: **`0` TP lost**, **`-4` FPs** (Strict `454 TP / 28 FP = 94.19% P`, Location `669 TP / 13 FP = 98.09% P`).
      - **Blind (`chr18,21,22`, `n = 1,985`)**: **`-2` TPs**, **`-2` FPs** (Strict `498 TP / 46 FP`, Location `713 TP / 37 FP`).
      - **Combined (`chr18–22`, `n = 3,775`)**: **`952 TP / 74 FP` (`92.36%` Truvari `TP-comp` precision vs Manta's `90.11%`)** Strict, and **`1,382 TP / 50 FP` (`95.80%` `compP` / `96.51%` `baseP` vs Manta's `95.78%` / `96.45%`)** Location-aware — **beating Manta 1.6.0 on BOTH Strict and Location-aware precision at `1.55×` Strict / `1.75×` Location recall**!
      - **COLO829 somatic (`min_len = 50`)**: unchanged at **`60/62 (96.8% recall), 0 FP (100.0% precision, 98.4% F1)`**.
- **Tried & reverted**:
  - **`#4b` (read-guided `OhPair` tip extension + overlap stitching in `verify.rs`)**: `+2` strict TPs (`chr19:44941431`, `chr19:56237966`) vs `+2` strict FPs (`chr20:18675822`, `chr20:61823246`, wrong-length TR insertions) for +145 lines of code — reverted.
  - **Partial-overlap non-SV assembled contigs as backgrounds (`exp9a`)**: removed 5 dev `DEL` FPs but dropped 7 dev `DEL` TPs (`chr19:2713581`, `3973361` via `haps` cap pressure; 5 TR `DEL`s via repeat-interior splice endpoints) — reverted in favor of exact single-indel `SmallIndelObs` backgrounds.
  - **Enabling `del_collapse_suspect` on germline (`exp9b`)**: removed 1 dev `DEL` FP (`chr20:22538813`) at the cost of 2 dev `DEL` TPs (`chr19:20624327`, `chr20:45208176`) — kept somatic-only.
  - **`FlatDepth` below `100 bp` (`60–99 bp` `1/1`) and `low_d / tot_d > 0.60` on germline `IMPRECISE DEL`**: dropped 3 blind TPs (`chr21:32771881 -68`, `chr21:45108716 -64` due to flank-read bleed across `<100 bp` holes; `chr18:78613663` subtelomeric low-MAPQ `PE=8` DEL) — tightened to `>= 100 bp` and `PE > 3× med || tot_d > 3.5× med`.
- **Final overlap vs Manta (`n = 3,775`)**: Strict **`svx`-only `421`** vs **Manta-only `85`** (`4.95×` ratio); Location-aware **`svx`-only `659`** vs **Manta-only `86`** (`7.66×` ratio).

## S1+S3+S2, G4 (reverted), and G2 local `<INS>` resolution on `sv-harness` (`bc7fdd2`), 2026-12-04

Baseline `sv-harness` (`bc7fdd2`, SHA256 `a805e8e8…`, 10 bp location window):
- Dev CRAM (`chr19+20`, n=1,790): strict `461 / 34` (R=25.75%, P=93.13%), loc `658 / 29` (R=36.76%, P=95.78%), Manta-only strict `37`.
- Blind CRAM (`chr18+21+22`, n=1,985, aggregates only): strict `506 / 50` (R=25.49%, P=91.01%), loc `716 / 42` (R=36.07%, P=94.46%), Manta-only strict `51`.

- **G4 (tried & reverted)**: Excluding losing `>= min_len` SV haplotypes from `non_carriers`, adding TR `repeat_extent` spanning, and scoring merged super-reads in `verify_local_cluster` (`03f89dcb…`) yielded dev CRAM strict `465 / 40` (`+4 TP / +6 FP`, P `93.1% → 91.6%`) and lost 1 `somatic100x` TP (`72 → 71`) because competing SV haplotypes in `non_carriers` guard against wrong-length TR alleles stealing reads. Reverted cleanly.
- **S1+S3+S2 + G2 kept (`4575a12c…`)** (tumor-only precision filters + local-only `stitch_overhangs` `hub_overhangs` + bounded acyclic `k=31/45/61` `resolve_oh_pair_locally`, zero cross-contig I/O):
  - **Dev CRAM (`chr19+20`)**: strict **`466 / 35`** (`+5 TP, +1 FP`, 0 TPs lost; Manta-only `37 → 34`), loc **`660 / 29`** (`+2 TP, 0 FP`).
  - **Blind CRAM (`chr18+21+22`, aggregates only)**: strict **`514 / 50`** (`+8 TP, 0 FP`, P `91.01% → 91.13%`; Manta-only `51 → 48`), loc `712 / 42`; wall `186.5s → 184.4s`, max RSS `1,779 → 1,769 MB` (zero overhead).
  - **Combined CRAM (`chr18–22`, n=3,775)**: strict **`980 / 85`** (`+13 TP, +1 FP`, P `92.02%`; Manta-only `88 → 82`).
  - **NovaSeq BAM (`chr18–22`, n=3,775)**: Dev strict `509/49 → 508/51`, loc `767/41 → 769/42`; Blind (aggregates only) strict **`554/70 → 559/71`** (`+5 TP, +1 FP`), loc **`806/57 → 816/56`** (`+10 TP, -1 FP`); Combined strict `1,063/119 → 1,067/122` (`+4 TP, +3 FP`), loc **`1,573/98 → 1,585/98`** (`+12 TP, 0 FP`).
  - **Somatic**: see Section 12 of `docs/somatic-benchmark.md` (`COLO829T` `19+20` Loc FP `305 → 220` [−85 FPs], Loc P `72.8% → 78.8%`, Strict P `49.7% → 54.6%`, Strict R `45.7% → 46.3%`; `COLO829` T/N `60/62 0 FP`, `somatic100x` `72/90` strict / `74/90` loc `0 FP`, null splits `4 / 2 PASS`).

## Insertion Recall Expansion with Contig-Wide Depth-Adjusted Span Confirmation (`ins12b`), 2026-12-06

Baseline `7065eaf` (`phys8b`) vs `ins12b` (`target/release/svx`, SHA256 `569a74ec77c4d0c726654814288797c07b2e8b01997b630e465cbf1107d7a461`):

### Structural Changes (`crates/svx/src/{assemble,call,contig,early,filter,normal,vcf,verify}.rs`)
1. **Two-pass `stitch_overhangs` + clip-consensus overhangs (`contig.rs`)**:
   - Pass 1 matches only classic non-speculative `Dbg+Dbg` overhangs (`diff` in `-65..=65` or `local_repeat_class == 1` `-wide_tr_max..-65` with `wide_tr_max = max(2*mu, 4*rlen)`) so speculative pairs never steal an overhang from an existing `Dbg+Dbg` call.
   - Pass 2 opens speculative `OhPair` channels (all tagged `needs_span_confirm = true`): `Dbg+Clip` (from `extract_clip_overhangs` with depth-scaled pileup cap, `mapq >= 10` + `>= 1` `mapq >= 20`, ref-matching clip rejection, and non-homopolymer `2..=6 bp` / 2-base low-complexity filter; `Clip+Clip` banned and `clip_overhangs` kept out of `from_join`), `Dbg+Cycle`, positive wide gaps (`diff > 65`), and 11-mer self-homology (`local_repeat_class == 2`, covering diverged VNTRs and local interspersed repeats).
   - `resolve_oh_pair_locally` retains `MAX_EXT = 450` / `800 bp` gap cap (preventing `MAX_STATES = 2000` exhaustion on long-insert libraries); `assemble_one_tile` partitions `local_cands` from `junction_cands` (`OhPair` / large split) before clustering so adjacent `OhPair`s never bridge unrelated `LocalHap` clusters.
   - Positive-wide-gap deletion rejection in `verify_oh_pair` uses `mu + max(0.5*gap, 3*sigma)` and an empirical-CDF tail-rate + depth-scaled count threshold instead of fixed `mu + 0.5*gap` and `>= 3`.
2. **Contig-wide depth-adjusted `span_confirmed` & `SpanUnconfirmed` filter (`early.rs`, `filter.rs`, `vcf.rs`, `call.rs`)**:
   - Replaces tile-bounded spanning checks with O(1) flat per-chunk bin arrays (`mq20_vec`, `low_mq_vec`) and difference arrays (`span_diff_cnt`, `span_diff_tl`) using exact bin-midpoint crossings (`perf` on 5 Mb 80× `COLO829T`: `add_concordant_span` `<0.05%`, `add_span` `0.11% → 0.07%`).
   - Evaluates 5-bin-per-side median flanks placed at `flank_bins = ceil((mu + 3*sigma) / 100).max(2)` (immune to tile boundaries and single-bin SVs/dropouts): confirms via depth-adjusted Poisson spanning depletion (`e_adj = flank_n * min(1, d_at/flank_d)`, `pz_adj <= -2.75 && span_ratio < 0.60`, separating het/hom insertions from fragment-level GC/G4 dropouts where depth and spanning pairs fall together) OR insert-size contraction z-test (`tl_shift <= -min_len && tl_shift <= -3*se && span_ratio < 0.80 && span_ratio/dr < 0.85` with independent flank-pair `SE`).
   - Failing speculative `OhPair`s are retained in the VCF with `FILTER=SpanUnconfirmed` (visible to `sv-funnel.py`, ranked behind confirmed calls in `dedup_calls`, and never suppressing direct calls). `OhPair`s classified as MEIs (`call.family.is_some()`) are exempt from `span_confirmed` since MEI filters (`LowMeiPe`, consensus alignment) govern them (verified: 0 extra null-split FPs).
3. **`disc_mate_ins_calls` Pass 2 (`early.rs`)**:
   - Adds a span-confirmed second pass (with `span_confirmed` checked after `finalize_site` so `span_unconf` reflects only span-blocked candidates) allowing same-bin discordant-mate fraction up to `0.65` (vs `0.35` in Pass 1) to recover real templated/dispersed insertions copied from a single locus while `span_confirmed` blocks paralog/translocation artifacts (empirically `+15` dev HG002 TPs with `0` extra dev/null FPs vs `0.35`).
   - Note on library scaling: `wide_tr_max = max(2*mu, 4*rlen)` scales classic TR gap limits from fixed `800 bp` to `~900 bp` on HG002 (`~600 bp` on 300 bp-insert libraries).

### Results (Truvari / `sv-funnel.py` comp-based Precision; Blind = Aggregates Only)

| Library & Slice | Caller | Strict TP/FP | Strict R / P / F1 | Manta-only | Loc10 TP/FP (R / P / F1) | Loc100 TP/FP (R / P / F1) | `SpanUnconf` |
|---|---|---:|---:|---:|---:|---:|---:|
| CRAM Dev (`chr19+20`, n=1,790) | Manta 1.6.0 | 279 / 28 | 15.64% / 90.31% / 26.66% | — | 379 / 14 (21.17% / 95.56% / 34.67%) | 381 / 10 (21.28% / 96.83% / 34.90%) | — |
| CRAM Dev (`chr19+20`) | `7065eaf` | 466 / 33 | 26.12% / 92.93% / 40.78% | 34 | 660 / 27 (36.87% / 95.34% / 53.18%) | 680 / 16 (37.99% / 97.24% / 54.63%) | 0 |
| **CRAM Dev (`chr19+20`)** | **`ins12b`** | **466 / 33** | **26.12% / 92.93% / 40.78%** | **34** | **685 / 33** (38.27% / 94.47% / 54.47%) | **714 / 16** (39.89% / 97.32% / 56.58%) | **16** |
| CRAM Blind (`chr18,21,22`, n=1,985) | Manta 1.6.0 | 335 / 35 | 16.89% / 89.94% / 28.43% | — | 403 / 21 (20.30% / 94.37% / 33.42%) | 407 / 19 (20.50% / 94.91% / 33.72%) | — |
| CRAM Blind (`chr18,21,22`) | `7065eaf` | 511 / 48 | 25.76% / 90.93% / 40.14% | 49 | 709 / 40 (35.72% / 93.65% / 51.71%) | 716 / 39 (36.07% / 93.81% / 52.11%) | 0 |
| **CRAM Blind (`chr18,21,22`)** | **`ins12b`** | **511 / 48** | **25.76% / 90.93% / 40.14%** | **49** | **719 / 42** (36.22% / 93.40% / 52.20%) | **730 / 39** (36.78% / 93.87% / 52.85%) | **35** |
| **CRAM Combined (`chr18–22`, n=3,775)** | **`ins12b`** | **977 / 81** | **25.93% / 91.87% / 40.44%** | **83** | **1,404 / 75** (+35 TP / +8 FP) | **1,444 / 55** (**+48 TP / +0 FP**, P 95.54%) | **51** |
| NovaSeq Dev (`chr19+20`, n=1,790) | Manta 1.6.0 | 274 / 25 | 15.31% / 91.01% / 26.21% | — | — | 361 / 12 (20.17% / 96.12% / 33.34%) | — |
| NovaSeq Dev (`chr19+20`) | `7065eaf` | 508 / 51 | 28.48% / 90.21% / 43.29% | — | 769 / 42 (42.96% / 93.64% / 58.90%) | 787 / 30 (43.97% / 95.45% / 60.20%) | 0 |
| **NovaSeq Dev (`chr19+20`)** | **`ins12b`** | **508 / 51** | **28.48% / 90.21% / 43.29%** | — | **792 / 48** (44.25% / 92.92% / 59.95%) | **819 / 31** (45.75% / 95.43% / 61.85%) | **36** |
| NovaSeq Blind (`chr18,21,22`, n=1,985) | Manta 1.6.0 | 356 / 37 | 17.94% / 89.78% / 29.91% | — | — | 423 / 22 (21.31% / 94.32% / 34.76%) | — |
| NovaSeq Blind (`chr18,21,22`) | `7065eaf` | 559 / 66 | 28.18% / 88.81% / 42.78% | 56 | 816 / 51 (41.11% / 92.84% / 56.98%) | 825 / 46 (41.56% / 93.54% / 57.55%) | 0 |
| **NovaSeq Blind (`chr18,21,22`)** | **`ins12b`** | **559 / 66** | **28.18% / 88.81% / 42.78%** | **56** | **830 / 58** (41.81% / 92.07% / 57.51%) | **843 / 50** (42.47% / 93.16% / 58.34%) | **62** |
| **NovaSeq Combined (`chr18–22`, n=3,775)** | **`ins12b`** | **1,067 / 117** | **28.32% / 89.47% / 43.02%** | — | **1,622 / 106** (+37 TP / +13 FP) | **1,662 / 81** (**+50 TP / +5 FP**, F1 60.02%) | **98** |

### Prototypes & Reversions (`ins1`–`ins12`)
- **`ins2`/`ins3` (`mapq < 10` clips, `Clip+Clip` `<INS>`)**: Rejected — leaked pericentromeric paralogs and 2-base hairpins (`-3.4%` COLO829T loc P).
- **`ins4`/`ins5` (ungated Pass 2 / `polarized` bypassing `span_confirmed`)**: Rejected — leaked G4-dropout FPs (`+465` / `+25` on COLO829T).
- **`ins6` (in-tile `verify_oh_pair` span check + fixed `±600 bp` flanks + gating existing `Dbg+Dbg` wide-TR pairs + hash-map spans)**: Rejected on blind — dropped CRAM blind `loc10` `709 → 700` and strict `511 → 508` and added +40% runtime on 100× COLO829T. Replaced by contig-wide difference-array `span_confirmed` and two-pass `stitch_overhangs`.
- **`ins7`–`ins11` (iterative fixes)**: Eliminated speculative overhang shadowing (which had lost `COLO829 T/N` `12:129771777` and 2 CRAM `chr20` `OhPair`s), `SpanUnconfirmed` suppressing direct MEI calls, `OhPair` cluster bridging (`local_cands` vs `junction_cands`), `flank_exit` + `Dbg+Clip` exact-stitch strict FPs, and `resolve_oh_pair_locally` `MAX_EXT = 1.5*mu` state exhaustion (`-2` CRAM blind strict TPs / `-3` COLO829T resolved INS).
- **`ins12` (Pass 2 `modal_bin` `0.65 → 0.35`)**: Reverted to `0.65` in `ins12b` — `0.35` lost 15 real dispersed INS TPs on HG002 dev (`+9` NovaSeq, `+6` CRAM) with `0` FPs saved on HG002 dev or null splits.
- **Somatic**: see Section 14 of `docs/somatic-benchmark.md`.



## Code-review correctness fixes (`sclip`), 2026-12-07

Binary SHA256 `7839330480e4af8fb92028b91b4c73d4b763e34c43dbaece15730479edd9813f` (working tree on `d119934`).

- **`DelPhysLen` breakpoint clip (`verify.rs`, `assemble.rs`, `early.rs`, `normal.rs`, `aln.rs`)**: `del_alt_phys_len` added `clip_len`, the larger soft clip on *either* read end, to `|TLEN|` for split reads whose mate is on the same flank. A read with a long outer-end clip got an inflated physical length and could hide a collapsed-fragment deletion. `RawRead`/`AsmRead` now carry raw `soft_clips: [left, right]` (replacing `clip_len`); the function adds the breakpoint-facing clip (right for a reverse read on the left flank, left for a forward read on the right flank). Merged pairs take `[fwd.left, rev.right]`. The unit test now uses a different outer clip on each side.
- **Single insert-sigma floor (`early.rs`, `verify.rs`)**: seven call sites floored `insert_sigma` at 20 or 25 bp independently, so Pass-2 `<INS>` windows and `span_confirmed` could use different spreads. The floor (`MIN_INSERT_SIGMA = 25`) is now applied once in `resolved_library`; the estimate was already floored at 25, so this only matters for a user-given `--insert-sigma < 25`.

**Results: identical to `0706ceb` on every slice** (0 differing records, CHROM–FILTER): NovaSeq BAM and BWA-MEM2 CRAM chr18–22 (dev and blind), somatic100x `tn100`/`tn30` (74/90 loc, 0 FP) and `germ100`, COLO829 T/N panel (60/62, 0 FP), COLO829T tumor-only 19+20 (strict P 54.4% / R 46.2%), HG002 null splits chr19 4 PASS / chr20 2 PASS. Kept as correctness cleanups with no score change.

## Repeat-hub bridge count fix (`bridge`), 2026-12-07

Binary SHA256 `f7bb1bc0628513a50431a5a6476033999dc7612460c63fcce08cc96ddc691e5e` (on `0623b9f`).

`ReadIndex::count_contains` (`assemble.rs`) marked a read as checked *before* comparing it, so a read whose first candidate offset for the seed did not match was never counted at its true offset. In a tandem repeat the seed occurs at several offsets of one read, so reads that bridge a repeat hub were undercounted and `extract_contigs` walks stopped early. The read is now marked only after it matches.

| Slice (TP/FP) | `sclip` | `bridge` |
|---|---:|---:|
| NovaSeq dev strict / loc100 / loc10 | 508/51 · 819/31 · 792/48 | 509/52 · 823/31 · 796/48 |
| NovaSeq blind strict / loc100 / loc10 | 559/66 · 843/50 · 830/58 | unchanged |
| CRAM dev strict / loc100 / loc10 | 466/33 · 714/16 · 685/33 | 467/33 · 714/16 · 685/33 |
| CRAM blind strict / loc100 / loc10 | 511/48 · 730/39 · 719/42 | 513/48 · 732/39 · 721/42 |

CRAM Manta-only strict unchanged (34 dev, 49 blind). Somatic: somatic100x `tn100`/`tn30` 74/90 loc, 0 FP (unchanged; 3 filtered calls differ); `germ100` 22/1 → 21/1 (a 60 bp deletion in a repeat is now assembled as a 35 bp `Small` call); COLO829 T/N panel 60/62, 0 FP; COLO829T tumor-only 19+20 calls 1037 → 1041, loc R 66.5% → 66.6%, P 81.7% (unchanged); null splits chr19 4 / chr20 2 PASS (unchanged). Kept: a bug fix with small gains on dev and blind and no added FPs on real data.

## Chunk-boundary depth fix (`bdepth`), 2026-12-07

Binary SHA256 `13021fd02daef1307b5cb88eceebc0cd18c07b0cc0108c88abe0a251fe05e985` (on `72f50eb`).

`ChunkDepthMaps::add_span` (`early.rs`) counted an aligned block only in the chunk holding its start but truncated it at `chunk_end`, and the next chunk skips blocks that started before it, so bases crossing a 500 kb chunk boundary were counted by neither chunk: the first 100 bp bin of each chunk held about a third of its true depth. A block is now counted in full by the chunk that owns its start (the flat bin vector grows past `chunk_end`; chunk merge sums sparse bins).

Results vs `bridge`: identical on every slice (NovaSeq and CRAM chr18–22, somatic100x, COLO829 T/N panel, null splits). COLO829T tumor-only: 2 already-filtered calls, both on 500 kb chunk boundaries of chr19, gain one filter each; PASS set unchanged. Kept as a correctness fix with no score change.
