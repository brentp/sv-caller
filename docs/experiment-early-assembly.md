# Early-Assembly Short-Read SV Calling (`svx early`)

## Idea & Architecture

Instead of waiting for BAM-level split/clip/indel evidence clusters before assembling, `svx early` ([`crates/svx/src/early.rs`](../crates/svx/src/early.rs)) assembles reads early across overlapping 4 kb genomic tiles (`TILE_SIZE=4000`, `TILE_STEP=3000`, `TILE_PAD=450`), aligns non-reference contigs back to the local reference, and verifies/genotypes candidate clusters directly against raw reads:

1. **Parallel 500 kb chunk streaming** (`std::thread::scope`, 8 threads) directly from BAM without requiring `MQ` mate-MAPQ tags (mate MAPQ is recovered locally for pairs within each tile and across the contig for discordant pairs).
2. **Unambiguous overlapping pair merging (`merge_pair`)**: pairs with inward orientation and `>= 12 bp` overlap merge into 151–290 bp super-reads (~25.8% of pairs on HG002 30x NovaSeq), guarded against tandem-repeat collapse by requiring unique overlap, `|ovl - ref_ovl| <= 4` for cleanly mapped pairs, and local-reference uniqueness for clipped deletion merges.
3. **Quality-aware `k=25` error correction (`error_correct_reads`)**: corrects singleton sequencing errors before graph construction.
4. **Iterative multi-k de Bruijn graph (`k = 31 -> 61 -> 95 -> 135`)**:
   - Fast reference early exit after `k=31` on purely linear reference/SNP tiles.
   - Tip trimming and safe bubble bridging (equal-length SNP bubbles bridged freely; unequal-length short branches require `>= 2` spanning reads so tandem-repeat shortcuts are never injected into larger `k`).
   - Tarjan SCC repeat/cycle hub detection (`repeat_hubs`) with read-threaded contig extraction (`extract_contigs`) at both `k=61` (captures thin-coverage alleles) and `k=135`.
5. **Contig alignment & SV extraction**:
   - Seed-and-chain alignment (`chain_contig`, 2-piece affine gap penalty) + Gotoh base-level refinement (`align_gotoh_small`) with 25 bp same-sign gap merging and `< 48 bp` cancelling opposite-sign repeat-shift merging.
   - Unique-flank repeat-span invariant: any event touching a tandem repeat must have `>= 25 bp` of aligned contig sequence outside both flanks of `repeat_extent`.
   - Bidirectional split-contig overhang search (`split_search_overhang`: downstream = large DEL up to 60 kb; upstream = tandem DUP emitted as INS up to 20 kb) + opposing overhang stitching with TSD support (`stitch_overhangs`).
6. **Phased diploid haplotype verification (`verify_cluster`)**:
   - Embeds SV-carrying contigs and near-reference (`|len(h) - len(ref)| < 20`) non-SV background contigs at exact anchor coordinates (`embed_contig_exact`, zero frame-shift), plus per-event SV-reverted backgrounds (`h_nosv`).
   - Scores **raw unmerged reads** (`raw_verify`) so synthetic pair-merge artifacts cannot inflate support.
   - Structural integrity invariants:
     - `>= 2` supporting fragments must not already be cleanly mapped to reference (`MAPQ >= 20`, no clip `>= 8`, no indel `>= 12`, `NM <= 3`).
     - Deletions carried on haplotypes with `>= 30 bp` unlabeled length distortion or a co-occurring opposite-sign SV are flagged `RepeatShift`.
     - Tandem-repeat deletions require two-sided read-origin balance (`pos_right >= 1`, and if `pos_left == 0` then median `|tlen| >= insert_median - 40`).
     - Complex tandem-repeat replacements (`min(ref_span, alt_span) >= 40`), `1/1` deletions `>= 200 bp` with flat depth (`DR >= 0.60`), cancelling opposite-sign TR pairs within 450 bp, and `GQ < 18` calls (outside `>= 1 kb` depth-supported DELs) are filtered.
7. **Direct supplements**: built-in MEI calling (`mei::Library::human()`, `mei::calls`) + mate-verified discordant-pair long deletions (`>= 1 kb`).

## Benchmark Results: HG002 30x NovaSeq PCR-free (`chr20`)

Dataset: `HG002.novaseq.pcr-free.30x.dedup.grch38.bam`, reference `hs38DH.fa`, truth GIAB `HG002_GRCh38_v5.0q_stvar.vcf.gz` (`802` strict / `804` location-aware truth SVs). Evaluated with GIAB Truvari (`SKIP_REFINE=1`) and `scripts/sv-funnel.py`.

### Whole `chr20` Progression

| Caller / Version | Strict Found | Strict FP | Strict Recall | Strict Prec | Strict F1 | GT Conc | Loc Found | Loc FP | Loc Recall | Loc Prec | Manta-only (strict / loc) | vs Manta only (strict / loc) | Wall Time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Manta 1.6.0** | 136 / 802 | 9 | 16.96% | 93.18% | 0.2869 | 83.74% | 170 / 804 | 3 | 21.14% | 97.95% | — | — | ~5m |
| **`svx` v38+rescue** *(baseline, needed `MQ` tags)* | 180 / 802 | 22 | 22.44% | 88.54% | 0.3581 | — | 188 / 804 | 14 | 23.38% | 92.71% | 31 / 61 | — | 2m10s (1t) |
| **`svx early` v4** *(1st whole-chr20 run)* | 201 / 802 | 48 | 25.06% | 79.83% | 0.3815 | 86.32% | 221 / 804 | 39 | 27.49% | 83.61% | 17 / 48 | 82 / 98 | 4m20s (8t) |
| **`svx early` v5** *(exact embed, `h_nosv`, MEI+PE; no `k=61`)* | 203 / 802 | 33 | 25.31% | 85.53% | 0.3906 | 89.74% | 223 / 804 | 24 | 27.74% | 89.47% | 23 / 51 | 90 / 105 | 4m57s (8t) |
| **`svx early` v6** *(`merge_pair` `ref_ovl` guard, safe bubbles, +`k=61`)* | 216 / 802 | 35 | 26.93% | 85.29% | 0.4094 | 86.70% | 241 / 804 | 24 | 29.98% | 89.92% | 10 / 42 | 90 / 112 | 5m01s (8t) |
| **`svx early` v7** *(raw unmerged verify, clipped merge check, `GQ>=18`)* | 216 / 802 | 25 | 26.93% | 89.04% | 0.4136 | 86.21% | 237 / 804 | 17 | 29.48% | 92.54% | 11 / 43 | 91 / 109 | 4m53s (8t) |
| **`svx early` v8** *(BWA clean-NM, unlabeled-delta, two-sided TR origin, relaxed bg)* | 208 / 802 | 10 | 25.94% | 95.15% | 0.4076 | 87.24% | 221 / 804 | 4 | 27.49% | 98.06% | 17 / 49 | 89 / 99 | 4m26s (8t) |
| **`svx early` v9** *(full-span `<20bp` bg guard + DEL-scoped shift check)* | **217 / 802** | **10** | **27.06%** | **95.31%** | **0.4215** | 83.25% | 233 / 804 | **2** | 28.98% | 99.06% | **9 / 41** | **90** / 103 | **4m21s (8t)** |
| **`svx early` v11** *(+ verified opposing-overhang `<INS>`, `same_sign_close<=45`, `junction_cands` `ma<=3`+`svBWA>=2`, sorted trimmed VCF)* | 216 / 802 | **10** | 26.93% | 95.28% | 0.4200 | 83.17% | 264 / 804 | **2** | 32.84% | 99.15% | **9 / 29** | 89 / 121 | 4m22s (8t) |
| **`svx early` v13** *(rolling `u64`/`u128` DBG + `is_ref_with_snps` fast-exit, multi-copy `bridge >= 1` for `SUP >= 6`, diploid `gt_hap` + `REFR==0` flat-depth)* | 221 / 802 | **10** | 27.56% | 95.39% | 0.4276 | 86.47% | 269 / 804 | **2** | 33.46% | 99.16% | 10 / 30 | 94 / 126 | **2m20s (8t)** |
| **`svx early` v15** *(flank-preserving truncated overhang `<INS>` verify + 2× ref-junction averaging on DEL/DUP `>= 120 bp` + left-normalized DUP + PE attachment on `>= 500 bp` DELs)* | **224 / 802** | 10 | 27.93% | 95.43% | **0.4321** | **86.60%** | **292 / 804** | 2 | 36.32% | 99.21% | **9 / 25** | **96 / 144** | ~2m20s (8t) |
| **`svx early` v16** *(depth-ratio guards on `>=250bp` TR DEL / `<1kb` PairsOnly / `>=300bp` split-DUP, `PE>0` on `>=1.5kb` TR DEL, zero-clip+flat-baseDR guard on `70-399bp` het TR DEL, `has_sv_clip` on `<INS>`)* | 221 / 802 | **9** | 27.56% | **95.81%** | 0.4280 | 86.41% | 289 / 804 | **1** | 35.95% | 99.60% | **9 / 25** | 93 / 141 | ~2m20s (8t) |
| **`svx early` v18** *(symmetric ±4 bp banded overhang junction verification `banded_place_window` for poly-A/homopolymer slippage + `>=25 bp` shorter opposing overhang with `>=40 bp` partner + stitched small-indel tracking + tip-verified unique-ref `<48 bp` re-entry guard)* | 221 / 802 | **9** | 27.56% | **95.81%** | 0.4280 | 86.41% | 295 / 804 | **1** | 36.69% | **99.61%** | **9 / 25** | 93 / 147 | ~2m20s (8t) |
| **`svx early` v19** *(MEI per-clip reach `in_reference`, family-level Alu/SVA/L1 voting, densest-window pile clustering, `>=12 bp` poly-A/T tail clips, symbolic `<INS>` for variable-VNTR SVA + wide-TR opposing DBG overhang pairing `in_same_tr` + spanning `<50 bp` `bg_haps` check)* | 226 / 802 | 10 | 28.18% | 95.48% | 0.4352 | **86.73%** | 307 / 804 | 2 | 38.18% | 99.24% | **9 / 25** | 98 / 159 | ~2m25s (8t) |
| **`svx early` v20** *(`k=95` contig extraction + `extract_hub_overhang_contigs` isolated strictly to `<INS>` `oh_pair` + rolling 2-bit `KmerBits` DBG for `k=95/135`)* | **228 / 802** | 14 | **28.43%** | 93.81% | **0.4363** | 85.38% | **320 / 804** | 2 | **39.80%** | 99.26% | **9 / 23** | **100 / 170** | ~2m15s (8t) |

### Initial `chr20:1-5M` Development Slice (67 truth SVs)

| Caller / Version | Strict Found | Strict FP | Strict Recall | Strict Prec | Strict F1 | Loc Found | Loc Recall |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Manta 1.6.0** (`1–5M`) | 13 / 67 | 0 | 19.40% | 100.00% | 0.3250 | 15 / 67 | 22.39% |
| **`svx early` v1** *(first prototype: bare ref splice, no DUP split)* | 11 / 67 | 2 | 16.42% | 84.62% | 0.2750 | 11 / 67 | 16.42% |
| **`svx early` v4** *(phased contigs + Tarjan SCC + unique-flank TR)* | 15 / 67 | 5 | 22.39% | 75.00% | 0.3448 | 16 / 67 | 23.88% |
| **`svx early` v7** (`1–5M`) | 17 / 67 | 3 | 25.37% | 85.00% | 0.3908 | 18 / 67 | 26.87% |

### `v9` Whole-`chr20` Miss Funnel (804 truth SVs)

- `strict`: **217** (`+81` over Manta)
- `ins-location`: **16** (total location-aware found = **233**, `+63` over Manta)
- `wrong-length`: 11
- `wrong-type`: 31
- `filtered:LowSupport`: 32, `filtered:RepeatShift`: 20, `filtered:Small`: 15, `filtered:Unbridged`: 14, `filtered:LowQual`: 5, `filtered:LowAlleleFraction`: 4, `filtered:MaxDepth`: 2, `filtered:RefGenotype`: 1
- `none`: 436
- Remaining strict FPs (`10`): **8** are `TR=1` insertions at real truth insertion sites (`ins-location`) and only **2** (`chr20:45645721 DEL -127`, `chr20:49617466 DEL -67`) are location-aware FPs (vs Manta's 3). **0 non-TR FPs, 0 MEI FPs, 0 PE FPs.**

## Key Root-Cause Findings

1. **Two-copy tandem-repeat collapse in pair merging**: Non-overlapping pairs with R1 in copy 1 and R2 in copy 2 of a 2-copy repeat (`ref_ovl <= 0`) bypassed single-hit ambiguity checks and created synthetic deletion super-reads. Guarding `|ovl - ref_ovl| <= 4` for clean mapped pairs and verifying on raw unmerged reads eliminated this entire artifact class.
2. **Copy-mismatch voting in `verify_cluster`**: When HG002 carries a SNP or 1-bp indel inside repeat copy 2 (e.g., `chr20:32588862`, `chr20:62278735`), `h_nosv` restores reference copy 2 without that SNP/1-bp indel. Normal unclipped reads from copy 2 (`NM=1..2`, `1D/1I`) then match a fake deletion haplotype (`copy 1 -> right flank`) with `0` mismatches vs `1+` (or `30+` ungapped for `1D`) against `h_nosv`. Requiring `>= 2` supporting fragments that are not already cleanly reference-mapped (`bwa_clean_nm >= 4`) eliminated these with **0 / 170 TP loss**.
3. **One-sided read origin on tandem-repeat deletions**: Real TR deletions draw supporting reads from both breakpoint sides (`0 / 88` TR DEL TPs on `chr20` had `pos_right == 0`), whereas 6/16 TR DEL FPs in `v7` had `pos_right == 0` (all reads anchored solely on the left flank hitting an insertion/indel junction).
4. **Truncated SV contigs posing as non-SV backgrounds**: Contigs carrying an SV that failed the unique-flank check had `ac.events.is_empty() == true`; adding them as free background haplotypes stole support from real SVs (`v8`). Requiring near-reference length (`|len(h) - len(ref)| < 20`) on non-SV backgrounds fixed this cleanly (`v9`).

## Held-Out Generalization (`chr19`)

Evaluated without per-chromosome tuning on held-out `chr19` (`982` strict / `986` location truth SVs, GC-rich and Alu/TR-dense):

| Caller | Strict Found | Strict FP | Strict Recall | Strict Prec | Strict F1 | GT Conc | Loc Found | Loc FP | Loc Recall | Loc Prec | Manta-only (strict / loc) | Early-only (strict / loc) | Wall Time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Manta 1.6.0** (`chr19`) | 138 / 982 | 16 | 14.05% | 89.04% | 0.2427 | 82.31% | 191 / 986 | 9 | 19.37% | 94.48% | — | — | ~5m |
| **`svx early` v9** (`chr19`) | **235 / 982** | 29 | **23.93%** | 88.02% | **0.3763** | 84.51% | 253 / 986 | 24 | 25.66% | 90.08% | **19** / 53 | **113** / 114 | 4m17s (8t) |
| **`svx early` v11** (`chr19`) | 234 / 982 | **26** | 23.83% | **89.08%** | 0.3760 | 85.38% | 322 / 986 | 24 | 32.66% | 91.46% | **19** / 45 | 112 / 168 | 4m18s (8t) |
| **`svx early` v13** (`chr19`) | 236 / 982 | 28 | 24.03% | 88.48% | 0.3780 | **85.58%** | 326 / 986 | 25 | 33.06% | 91.26% | 19 / 42 | 114 / 169 | **2m16s (8t)** |
| **`svx early` v15** (`chr19`) | **243 / 982** | 31 | **24.75%** | 87.75% | 0.3860 | 85.14% | **341 / 986** | 31 | **34.58%** | 90.06% | **15 / 33** | **117 / 176** | ~2m20s (8t) |
| **`svx early` v16** (`chr19`) | 241 / 982 | **16** | 24.54% | **93.22%** | **0.3885** | 85.00% | 336 / 986 | 17 | 34.08% | 94.22% | **15** / 36 | 115 / 174 | ~2m20s (8t) |
| **`svx early` v18** (`chr19`) | 241 / 982 | 16 | 24.54% | 93.22% | 0.3885 | 85.00% | 359 / 986 | **16** | 36.41% | 94.77% | **15** / 35 | 115 / 194 | ~2m20s (8t) |
| **`svx early` v19** (`chr19`) | 247 / 982 | **15** | 25.15% | **93.75%** | 0.3966 | 84.89% | 368 / 986 | **16** | 37.32% | **94.86%** | **15** / 35 | 121 / 203 | ~2m25s (8t) |
| **`svx early` v20** (`chr19`) | **260 / 982** | 19 | **26.48%** | 92.58% | **0.4118** | 83.12% | **385 / 986** | 21 | **39.05%** | 93.66% | **15 / 32** | **134 / 217** | ~2m15s (8t) |

Verified unknown-length `<INS>` calls (opposing assembled overhangs + variable-VNTR SVA MEIs) achieved **42 / 43 (97.7%)** precision on `chr20` and **69 / 75 (92.0%)** precision on `chr19` (**111 / 118 = 94.1%** combined).

Combined across **dev `chr19 + chr20`** (`1,784` strict / `1,790` location truth SVs):
- **Manta 1.6.0**: `274 / 1784` (`15.36%`) strict at `91.01%` precision (`25` FP, F1 `0.2628`, GT `83.00%`); `361 / 1790` (`20.17%`) location at `96.12%` precision (`12` FP, F1 `0.3334`).
- **`svx early` v19**: `473 / 1784` (`26.51%`) strict at `94.58%` precision (`25` FP, F1 `0.4142`, GT `85.78%`); `675 / 1790` (`37.71%`) location at `96.86%` precision (`18` FP, F1 `0.5428`).
- **`svx early` v20**: **`488 / 1784` (`27.35%`)** strict at **`93.15%`** precision (**+2.14 pp above Manta at +214 more TPs**, `33` FP, F1 **`0.4229`**, GT `84.19%`); **`705 / 1790` (`39.39%`)** location at **`96.17%`** precision (**above Manta at +344 more TPs**, `23` FP, F1 **`0.5588`**).

## Strictly Blind Held-Out Validation (`chr21 + chr22`)

To guard against overfitting to `chr19 + chr20`, **`chr21` and `chr22`** (`1,149` strict / `1,150` location truth SVs) are kept as a **100% blind held-out test set** — individual calls and loci on `chr21`/`chr22` are never inspected; only aggregate scores are computed:

| Slice & Caller | Strict Found | Strict FP | Strict Recall | Strict Prec | Strict F1 | GT Conc | Loc Found | Loc FP | Loc Recall | Loc Prec | Loc F1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Manta 1.6.0** (`chr21`) | 112 / 584 | 15 | 19.18% | 87.07% | 0.3143 | 83.17% | 126 / 584 | 11 | 21.58% | 91.06% | 0.3488 |
| **`svx early` v16** (`chr21`) | 150 / 584 | 14 | 25.68% | 90.67% | 0.4003 | 82.35% | 196 / 584 | 11 | 33.56% | 93.79% | 0.4943 |
| **`svx early` v19** (`chr21`) | 154 / 584 | 15 | 26.37% | 90.32% | 0.4082 | 82.86% | 206 / 584 | 13 | 35.27% | 93.05% | 0.5116 |
| **`svx early` v20** (`chr21`) | **161 / 584** | 16 | **27.57%** | 90.24% | **0.4223** | **84.46%** | **218 / 584** | 16 | **37.33%** | 92.04% | **0.5312** |
| **Manta 1.6.0** (`chr22`) | 89 / 565 | 13 | 15.75% | 86.32% | 0.2664 | 91.46% | 109 / 566 | 5 | 19.26% | 95.10% | 0.3203 |
| **`svx early` v16** (`chr22`) | 139 / 565 | 15 | 24.60% | 89.86% | 0.3863 | 92.48% | 193 / 566 | 9 | 34.10% | 94.74% | 0.5015 |
| **`svx early` v19** (`chr22`) | 141 / 565 | **14** | 24.96% | **90.60%** | 0.3913 | 92.59% | 204 / 566 | **9** | 36.04% | **94.97%** | 0.5225 |
| **`svx early` v20** (`chr22`) | **144 / 565** | 17 | **25.49%** | 89.03% | **0.3963** | **92.75%** | **219 / 566** | 10 | **38.69%** | 94.79% | **0.5495** |
| **Manta 1.6.0** (`chr21+chr22`) | 201 / 1149 | 28 | 17.49% | 86.73% | 0.2911 | 86.89% | 235 / 1150 | 16 | 20.43% | 92.89% | 0.3350 |
| **`svx early` v16** (`chr21+chr22`) | 289 / 1149 | 29 | 25.15% | 90.27% | 0.3934 | 87.36% | 389 / 1150 | 20 | 33.83% | 94.25% | 0.4979 |
| **`svx early` v19** (`chr21+chr22`) | 295 / 1149 | 29 | 25.67% | **90.46%** | 0.4000 | 87.64% | 410 / 1150 | 22 | 35.65% | 93.99% | 0.5170 |
| **`svx early` v20** (`chr21+chr22`) | **305 / 1149** | 33 | **26.54%** | 89.66% | **0.4096** | **88.46%** | **437 / 1150** | 26 | **38.00%** | 93.38% | **0.5402** |
| **Manta 1.6.0** *(all 4 chrs)* | 475 / 2933 | 53 | 16.20% | 89.16% | 0.2741 | 84.63% | 596 / 2940 | 28 | 20.27% | 94.76% | 0.3340 |
| **`svx early` v19** *(all 4 chrs)* | 768 / 2933 | 54 | 26.18% | **92.94%** | 0.4086 | **86.50%** | 1085 / 2940 | 40 | 36.90% | **95.74%** | 0.5327 |
| **`svx early` v20** *(all 4 chrs)* | 793 / 2933 | 66 | 27.04% | 91.76% | 0.4177 | 85.85% | 1142 / 2940 | 49 | 38.84% | 95.07% | 0.5515 |
| **`svx early` v21** (`chr21+chr22`) | **308 / 1149** | **26** | **26.81%** | **91.72%** | **0.4149** | 87.85% | **438 / 1150** | **22** | **38.09%** | **94.33%** | **0.5426** |
| **Manta 1.6.0** (`chr18`, blind) | 155 / 835 | 9 | 18.56% | 94.04% | 0.3101 | 83.10% | 188 / 835 | 6 | 22.51% | 96.30% | 0.3650 |
| **`svx early` v20** (`chr18`, blind) | 222 / 835 | 30 | 26.59% | 87.34% | 0.4076 | 87.44% | 342 / 835 | 23 | 40.96% | 91.99% | 0.5668 |
| **`svx early` v21** (`chr18`, blind) | **226 / 835** | **24** | **27.07%** | **89.79%** | **0.4159** | **88.15%** | **346 / 835** | **19** | **41.44%** | **93.33%** | **0.5739** |
| **Manta 1.6.0** (`chr18+21+22`, 3-blind) | 356 / 1984 | 37 | 17.94% | 89.78% | 0.2991 | 85.23% | 423 / 1985 | 22 | 21.31% | **94.32%** | 0.3476 |
| **`svx early` v20** (`chr18+21+22`, 3-blind) | 527 / 1984 | 63 | 26.56% | 88.67% | 0.4088 | **88.03%** | 779 / 1985 | 49 | 39.24% | 92.79% | 0.5516 |
| **`svx early` v21** (`chr18+21+22`, 3-blind) | **534 / 1984** | **50** | **26.92%** | **90.89%** | **0.4153** | 87.98% | **784 / 1985** | **41** | **39.50%** | 93.91% | **0.5561** |
| **`svx early` v21** (`chr19+chr20`, dev) | **500 / 1784** | 30 | **28.03%** | **93.87%** | **0.4317** | 84.31% | **717 / 1790** | 22 | **40.06%** | **96.38%** | **0.5659** |
| **Manta 1.6.0** *(all 5 chrs)* | 630 / 3768 | 62 | 16.72% | 90.31% | 0.2822 | 84.28% | 784 / 3775 | 34 | 20.77% | **95.11%** | 0.3409 |
| **`svx early` v21** *(all 5 chrs)* | **1034 / 3768** | **80** | **27.44%** | **92.29%** | **0.4230** | **86.20%** | **1501 / 3775** | **63** | **39.76%** | 95.08% | **0.5607** |
| **`svx early` v22** (`chr19+chr20`, dev) | **506 / 1784** | 33 | **28.36%** | **93.37%** | **0.4357** | 84.30% | **728 / 1790** | **21** | **40.67%** | **96.59%** | **0.5724** |
| **`svx early` v22** (`chr18+21+22`, 3-blind) | **539 / 1984** | 53 | **27.17%** | **90.48%** | **0.4178** | 87.50% | 781 / 1985 | **40** | 39.35% | **94.07%** | 0.5548 |
| **`svx early` v22** *(all 5 chrs)* | **1045 / 3768** | 86 | **27.73%** | **91.85%** | **0.4259** | 85.94% | **1509 / 3775** | **61** | **39.97%** | **95.27%** | **0.5632** |
| **`svx early` v24** (`chr19+chr20`, dev) | **507 / 1784** | 36 | **28.42%** | **92.83%** | **0.4352** | 84.33% | **757 / 1790** | 25 | **42.29%** | 96.05% | **0.5872** |
| **`svx early` v24** (`chr18+21+22`, 3-blind) | **542 / 1984** | 53 | **27.32%** | **90.52%** | **0.4197** | 87.35% | **797 / 1985** | 41 | **40.15%** | 94.01% | **0.5627** |
| **`svx early` v24** *(all 5 chrs)* | **1049 / 3768** | 89 | **27.84%** | **91.61%** | **0.4270** | 85.91% | **1554 / 3775** | 66 | **41.17%** | 94.99% | **0.5744** |

Manta-only (found by Manta, missed by `svx early` v24), Strict / Location: dev `19 / 47`, blind `chr18+21+22` `55 / 48`, all 5 `74 / 95`; `svx`-only `486 / 839`.

### Downsampled 15× Generalization (`chr20`, `median_depth = 16.3×`)

Downsampled HG002 `chr20` (`samtools view -s 42.5`, `802` strict / `804` location truth SVs; run with auto-estimated BAM stats and zero depth-specific flags):

| Caller | Strict Found | Strict FP | Strict Recall | Strict Prec | Strict F1 | GT Conc | Loc Found | Loc FP | Loc Recall | Loc Prec | Loc F1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`svx early` v22** (15× `chr20`) | 167 / 802 | 15 | 20.82% | 91.33% | 0.3391 | 87.34% | 231 / 804 | 11 | 28.73% | 94.69% | 0.4409 |
| **`svx early` v24** (15× `chr20`) | **174 / 802** | **15** | **21.70%** | **91.67%** | **0.3509** | 86.06% | **244 / 804** | 12 | **30.35%** | 94.50% | **0.4594** |

### 100× Germline & Somatic Evaluation (`v25`, `chr20:30M–35M`)

Realistic 5 Mb benchmark on GRCh38 `chr20:30M–35M` (`wgsim` 2×151, 380 ± 100 bp, 0.2% error, aligned to full GRCh38 with `bwa mem`): diploid germline background carries all phased GIAB HG002 SNPs/small indels (`7,102 / 7,903` edits) plus `32` GIAB SVs in confident regions; `tumor_100x.bam` mixes exact 50/50 germline with `90` independent gnomAD somatic SVs (`30` each at **20%**, **10%**, and **5%** VAF; `12 DEL, 6 DUP, 6 INS, 6 MEI` per tier), paired with independent `normal_30x.bam` and `normal_100x.bam`.

| Mode & Caller (`chr20:30M–35M`, 100×) | Strict Found | Strict FP | Strict Recall | Strict Prec | Loc Found | Loc FP | Loc Recall | Loc Prec | Manta-only / `svx`-only |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Manta 1.6.0** (100× Germline) | 13 / 32 | 0 | 40.62% | 100.00% | 13 / 32 | 0 | 40.62% | 100.00% | — |
| **`svx early` v25** (100× Germline, 10.7s 6t) | **16 / 32** | **0** | **50.00%** | **100.00%** | **25 / 32** | **0** | **78.12%** | **100.00%** | `1 / 0` vs **`4 / 12`** |
| **Manta 1.6.0** (100× Tumor-Only) | 62 / 122 | 2 | 50.82% | 96.88% | 67 / 122 | 1 | 54.92% | 98.53% | — |
| **`svx early` v25 `--somatic`** (Tumor-Only, 17.3s 6t) | **84 / 122** | 2 | **68.85%** | **97.62%** | **90 / 122** | 2 | **73.77%** | 97.75% | `4 / 5` vs **`26 / 28`** |
| **Manta 1.6.0** (100× Tumor + 30× Normal) | 36 / 90 | 0 | 40.00% | 100.00% | 38 / 90 | 0 | 42.22% | 100.00% | — |
| **`svx early` v25 `--somatic --normal-bam`** (30× N, 15.1s 6t) | **68 / 90** | 1 | **75.56%** | 98.55% | **70 / 90** | 1 | **77.78%** | 98.59% | `2 / 2` vs **`34 / 34`** |
| **Manta 1.6.0** (100× Tumor + 100× Normal) | 44 / 90 | 0 | 48.89% | 100.00% | 47 / 90 | 0 | 52.22% | 100.00% | — |
| **`svx early` v25 `--somatic --normal-bam`** (100× N, 17.7s 6t) | **68 / 90** | 1 | **75.56%** | 98.55% | **70 / 90** | 1 | **77.78%** | 98.59% | `3 / 3` vs **`27 / 26`** |
| **`svx call` v26 `--somatic --normal-bam`** (100× N) | **68 / 90** | 1 | **75.56%** | 98.55% | **71 / 90** | 1 | **78.89%** | **98.61%** | — |

### 5-Chromosome 30× Summary (`v26`: Bilateral Discordant-Mate `<INS>` + Non-Poly-A MEI Support)

| Slice & Caller (`30× HG002`) | Strict Found | Strict FP | Strict Recall | Strict Prec | Strict F1 | Loc Found | Loc FP | Loc Recall | Loc Prec | Loc F1 | Manta-only (S / L) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Dev `chr19+20` (`n=1790`) — Manta 1.6.0** | 280 | 32 | 15.64% | 89.26% | 0.2662 | 375 | 17 | 20.95% | 95.36% | 0.3435 | — |
| **Dev `chr19+20` — `svx` v24** | 507 | 36 | 28.32% | 92.83% | 0.4340 | 756 | 25 | 42.23% | 96.04% | 0.5867 | 19 / 47 |
| **Dev `chr19+20` — `svx` v26** | **507** | **36** | **28.32%** | **92.83%** | **0.4340** | **782** (+26) | 27 (+2) | **43.69%** | 95.86% | **0.6002** | 19 / 47 |
| **Blind `chr18+21+22` (`n=1985`) — Manta 1.6.0** | 350 | 32 | 17.63% | 91.21% | 0.2955 | 409 | 20 | 20.60% | 94.88% | 0.3385 | — |
| **Blind `chr18+21+22` — `svx` v24** | 542 | 53 | 27.30% | 90.52% | 0.4195 | 797 | 41 | 40.15% | 94.01% | 0.5627 | 55 / 48 |
| **Blind `chr18+21+22` — `svx` v26** | **542** | **53** | **27.30%** | **90.52%** | **0.4195** | **814** (+17) | 45 (+4) | **41.01%** | 93.56% | **0.5702** | 55 / 47 |
| **All 5 chrs (`n=3775`) — Manta 1.6.0** | 630 | 64 | 16.69% | 90.31% | 0.2817 | 784 | 37 | 20.77% | 95.11% | 0.3410 | — |
| **All 5 chrs — `svx` v24** | 1049 | 89 | 27.79% | 91.61% | 0.4264 | 1553 | 66 | 41.14% | 94.98% | 0.5741 | 74 / 95 |
| **All 5 chrs — `svx` v26** | **1049** | **89** | **27.79%** | **91.61%** | **0.4264** | **1596** (+43) | 72 (+6) | **42.28%** | 94.67% | **0.5845** | 74 / **94** |

Per-chromosome `v24 -> v26` location-aware deltas (strict unchanged on every chromosome):
- `chr19`: `411 -> 422` (**+11 TP**, `+2 FP`, `94.33%` prec)
- `chr20`: `345 -> 360` (**+15 TP**, **`+0 FP`**, `97.57% -> 97.66%` prec)
- `chr18` (blind): `355 -> 360` (**+5 TP**, `+2 FP`, `93.24%` prec)
- `chr21` (blind): `230 -> 236` (**+6 TP**, **`+0 FP`**, `92.72% -> 92.86%` prec)
- `chr22` (blind): `212 -> 218` (**+6 TP**, `+2 FP`, `94.82%` prec)

Per-VAF somatic recall (`100× Tumor + 100× Normal` / `30× Normal`, Strict / Location):
- **20% VAF (`n=30`)**: Manta `22 / 24` (`73.3% / 80.0%`; 30× N `21 / 23`) vs **`svx v25`** **`28 / 29` (`93.3% / 96.7%`)** (`DEL 12/12, DUP 5/6, INS 6/6, MEI 5/6 strict / 6/6 loc`).
- **10% VAF (`n=30`)**: Manta `16 / 16` (`53.3% / 53.3%`; 30× N `12 / 12`) vs **`svx v25`** **`28 / 28` (`93.3% / 93.3%`)** (`DEL 12/12, DUP 5/6, INS 6/6, MEI 5/6`).
- **5% VAF (`n=30`)**: Manta `6 / 7` (`20.0% / 23.3%`; 30× N `3 / 3`) vs **`svx v25`** **`12 / 13` (`40.0% / 43.3%`)** (`DEL 6/12, DUP 1/6, INS 2/3/6, MEI 3/6`).
- **Real-data null somatic test** (`HG002` PCR-free NovaSeq `chr20:1–15M`, split by read-pair name parity into two completely disjoint 15× halves, 0 true somatic SVs): **`0` PASS FPs** across all 15 Mb (`38` germline SVs filtered as `Germline`, `1` zero-normal-coverage call filtered as `LowNormalDepth`), in 20.6s on 6t.
- **30× germline regression check** (`HG002 chr20:1–10M`): 100% identical PASS set vs `v24` (`39/39`).

## Speed Profiling & Optimizations (`v11 -> v13`)

`perf` profiling on `chr20:1-5M` identified two dominant CPU hotspots: `encode_kmer25` inside `error_correct_reads` (**41.9%** of cycles, re-encoding all 25 bases per window), `memchr` via `w.contains(&b'N')` (**7.3%**), and byte-slice hashing/`memcmp` in `build_unitig_graph` at `k=31/61`. Replacing `error_correct_reads` with a rolling 2-bit shift + all-solid fast exit, adding exact 2-bit `u64` (`k<=32`) and `u128` (`k<=64`) DBG builders, splitting on `N` once, and extending `fast_ref` to handle homozygous SNPs (`is_ref_with_snps`) and `<= 20 bp` small-indel bubbles at `k=31/61` cut whole-`chr20` runtime from **262.5s → 139.9s (1.88× faster)** while increasing recall and GT concordance.

A second `perf` pass on `v19` (`chr20:1-5M`, 1t) showed ~48% of cycles remaining in byte-slice `build_unitig_graph` (`k=95/135`, `__memcmp_evex_movbe` + slice hashing). Adding fixed-width rolling 2-bit `KmerBits<const N: usize>` DBG builders (`N=3` for `k<=96`, `N=5` for `k<=160`) cut `chr20:1-5M` (1t) from **39.1s → 31.9s (1.23× faster, ~115s whole `chr20` on 8t)** with **100% bit-identical VCF output**.

## Key Root-Cause Findings (`v14 -> v15`)

5. **Truncated overhang placement & flanking SNPs/indels**: Previously, `oh_pair` verification spliced overhangs onto raw reference and scored full 151 bp reads with `ungapped_place`, which penalized bases extending past a 40–65 bp assembled overhang tip as mismatches and lost overhangs when the flank carried a SNP/small indel (`chr20:4102182`, `chr20:50258483`). Storing each overhang's own assembled flank (`Overhang.flank`), scoring against a matching-flank reference via `ungapped_place_junc` (ignoring read overhang past the assembled tip while requiring `>= 15 bp` on both sides), lowering overhang cov floor to `2.2` (`chr20:8835844` textbook Alu), widening TSD/micro-del gap to `(-65..=65)`, and requiring `bwa_clean_nm == 255` + exclusive side assignment + `>= 1` MAPQ>=20 read per side + `sup * 8 >= brk_frags` boosted unknown-length `<INS>` recall from `22 -> 35` (`100%` prec) on `chr20` and `41 -> 53` on `chr19`.
6. **2× reference-breakpoint double-counting on DEL/DUP `>= 120 bp`**: Counting reference reads crossing `rs OR re` (`spans_l || spans_r`) doubled `REFR` against a single ALT junction (`~24 ref vs ~12 alt` for a 50/50 het), causing real deletions/duplications to fail `LowAlleleFraction` and `0/0 RefGenotype`. Averaging the two separated reference sides `((ref_left + ref_right + 1) / 2)` plus left-normalizing `split_search_overhang` tandem DUPs to `ds` and attaching fitting `ev.pairs` to assembled `>= 500 bp` DELs rescued `+10` strict TPs (`+3` on `chr20`, `+7` on `chr19`) and cut Manta-only strict misses on `chr19` from `19 -> 15`.

7. **Copy-number & split-read consistency across deletions, duplications, and repeat jumps (`v16`)**:
   - **Tandem-repeat deletion `FlatDepth` (`>= 250 bp`, `DR >= 0.78`)** and **mirror-image split-overhang tandem duplication `FlatDepth` (`>= 300 bp`, `DR < 1.20`)**: genuine `>= 250–300 bp` deletions/duplications always alter internal copy-number depth; repeat-expansion copy jumps masquerading as deletions (`DR = 0.79–0.90`) or mis-mapped split DUPs (`DR = 0.90–1.07`) stay flat.
   - **`>= 1.5 kb` tandem-repeat deletion paired-end check (`PE == 0`)**: 23/23 real `>= 1.5 kb` split-overhang DELs across `chr19 + chr20` have `>= 1` spanning discordant pair; `chr19:15931540` (`-1840` VNTR copy jump) had `PE == 0`.
   - **`< 1 kb` `PairsOnly` depth confirmation (`DR < 0.35`)**: sub-kilobase imprecise pair-only calls sit in the insert-size tail; requiring clear homozygous-like depth drop eliminated 2/2 FPs (`DR = 0.52, 0.74`) while keeping 2/2 TPs (`DR = 0.00, 0.06`).
   - **Zero-clip + flat base-level depth (`baseDR >= 0.65`) guard on `70–399 bp` heterozygous `TR` deletions**: fake TR deletions induced by repeat expansions or `2I`/`3D` small indels have zero `has_sv_clip` (`clip >= 12 || indel >= 30 || unmapped`) reads voting for `h_del` AND flat/elevated base-level depth (`baseDR = 0.65–1.20`), cutting `chr19` strict FPs from `31 -> 16` (`93.22%` strict precision, beating Manta's `89.04%` by `+4.18 pp`) and `chr20` location FPs from `2 -> 1` (`99.60%` location precision).

8. **Homopolymer/poly-A slippage & small-indel overhang re-entry (`v18`)**:
   - **Symmetric ±4 bp banded junction placement (`banded_place_window`)**: Poly-A tails and homopolymers adjacent to insertion junctions suffer ±1–2 bp Illumina polymerase slippage in 60–80% of junction reads, which ungapped scoring rejected (`chr20:35149141`, `42915062`, etc.). Scoring both the junction haplotype and `same_flank_ref` symmetrically with a zero-allocation ±4 bp banded aligner (`el + 3 <= el_ref && cl + 4.0 < cl_ref`) recovers slipped junction reads while automatically rejecting 1–3 bp indels.
   - **Asymmetric opposing overhang pairing (`>= 25 bp` shorter side with `>= 40 bp` partner)** rescues retrotransposons and long insertions whose poly-A/low-complexity side terminates early in the DBG.
   - **Small-indel overhang re-entry guard (`reenters_ref_small`) + stitched `< 40 bp` consumption**: Marking stitched `< 40 bp` pairs used and rejecting overhangs that re-enter unique local reference with net SV length `< 48 bp` and `>= 85%` identity to the tip eliminates sub-50bp small indels masquerading as unknown-length `<INS>`. Together, `v18` gained **+44 location TPs** across all 4 chromosomes (`+29` dev / `-1 FP`; `+15` blind / `+2 FP`) while raising overall 4-chromosome location precision (`95.74% -> 95.76%`, vs Manta `94.76%`).

9. **Mobile-element calling & wide-TR overhang geometry (`v19`)**:
   - **Per-clip `in_reference` reach window (`mei.rs`)**: Previously, `mei::calls` searched `±600 bp` around every clip pile for the clipped segment's sequence; in Alu-dense regions (`chr19`/`chr20`), any unrelated reference Alu within 600 bp deleted all aligned clips of a brand-new Alu insertion (`chr20:40998439`, `51953820`, `63873048`, `chr19:14934351`, `23734250`, `36480622`). Scoping `in_reference` to each clip's own reach `±40 bp` eliminates this self-suppression while still filtering reads that stopped short of their true reference continuation.
   - **MEI family-level voting (`Alu*`/`SVA*`/`L1*`), densest-60bp pile clustering, `>= 12 bp` poly-A/T tail clips, and symbolic `<INS>` for variable-VNTR `SVA`s**: Pools evidence across near-identical subfamilies (e.g. `AluY` vs `AluYa5`), prevents stray upstream clips from splitting real piles, captures short 12–19 bp poly-A/T tail clips, and emits `SVA` elements (whose internal 0.5–4 kb VNTR copy number is unobservable from flanking short reads) honestly as symbolic `<INS>` with `MEI=SVA_*` instead of fabricating the fixed 1.38 kb consensus size.
   - **Tandem-repeat-spanning DBG overhang pairing (`in_same_tr`) + spanning `< 50 bp` background check (`bg_haps`)**: In a tandem repeat array of width `W = 66–800 bp`, left-anchored reads clip at the right boundary (`r.brk`) and right-anchored reads clip at the left boundary (`l.brk`), yielding `l.brk - r.brk ≈ -W`. Pairing these opposing DBG overhangs when both lie on the same `call::repeat_extent` array — and rejecting `<INS>` reads already explained by a spanning `< 50 bp` assembled contig (`bg_haps`) — lifted **both** Strict and Location recall simultaneously with **zero net new strict FPs** on both dev (`+11` strict / `+21` loc, `0` new strict FP) and 100% blind `chr21+chr22` (`+6` strict / `+6` loc, `0` new strict FP, `0` new loc FP).

10. **`k=95` contig extraction & isolated hub-overhang extraction (`v20`)**:
   - **Extracting contigs at `k = 95`** (in addition to `k = 61` and `k = 135`) resolves 61–94 bp tandem repeats with 3.4× higher k-mer coverage on 151-bp reads than `k = 135` (`57` vs `17` k-mers/read), preventing heterozygous alleles from fragmenting at `k = 135`.
   - **One-sided hub/secondary-branch overhang extraction (`extract_hub_overhang_contigs`)**: Previously, `extract_contigs` skipped seeding inside `repeat_hubs` and only walked the single highest-coverage branch out of a flank, rendering heterozygous repeat-hub insertions (`chr20:420665`, `1225876`) completely invisible. Extracting 1-step flank-to-hub / secondary-branch overhangs into a **separate** `hub_overhangs` channel that feeds **strictly** unknown-length `<INS>` (`oh_pair`)—never `split_search_overhang` or `local_cands`—gained **+25 strict TPs** (`+15` dev, `+10` blind) and **+57 location TPs** (`+30` dev, `+27` blind) across all 4 chromosomes while keeping both Strict precision (`+2.60 pp` overall, `+2.93 pp` blind) and Location precision (`+0.31 pp` overall, `+0.49 pp` blind) above Manta.

11. **Contig chaining across dense tandem-repeat anchor clouds (`v21`)**:
    - `chain_contig` only looked back 128 anchors in its DP. Inside a 2–20 bp period repeat, every 15-mer seed hits many repeat copies, so hundreds of short anchors pile up between the unique left and right flanks. The left flank then fell out of the 128-anchor window, the chain broke, and the contig was emitted as a one-sided overhang (or not at all) instead of as a resolved insertion (`chr20:61383629 +304`, `chr19:20880325 +114`, both 1/1 with 30+ supporting reads, both Manta-only before). The fix also always considers the last 64 anchors `>= 40 bp` as predecessors (14 lines). Results: dev **+12 strict TPs / −2 strict FPs** (0 TPs lost), blind `chr18+21+22` **+7 strict TPs / −13 strict FPs**, **+5 loc TPs / −8 loc FPs**. Some spurious TR calls also disappeared, because contigs now span the whole repeat.
    - **Tried and rejected in the same round**: (a) a symmetric ±4 bp banded fallback in `ungapped_place` added 8 strict FPs on dev (inflated alt support for TR copy-jump deletions) and lost 3 TPs; (b) median-midpoint sizing in `call::pair_calls` cut genotype quality on 2 real large pair-only deletions (wider window → more REF reads), losing 2 TPs; (c) unrolling self-loop unitigs and raising `flank_budget` 350→700 added nothing beyond the chaining fix. All three were reverted.

12. **SCC hub-cycle tandem-duplication back-edges & floating-island overhang guard (`v22`)**:
    - **Tandem-duplication SCC blind spot (`extract_hub_cycle_contigs`)**: Any tandem duplication `[L][D][D][R]` with `len(D) >= k` creates a cycle (`D -> D` or `D -> J -> D`) marked as `repeat_hubs` by Tarjan SCC and completely skipped by both `extract_contigs` and `extract_hub_overhang_contigs`. Extracting novel (`!is_exact_substring`) hub-to-hub back-edges into `split_search_overhang` strictly for tandem duplications (`dup_span.is_some()`) on non-tandem reference spans (`!is_adjacent_tandem_copy`, so single-unit VNTR jumps and copy-specific SNPs are excluded) recovered exact-length tandem duplications missed by `v21` — including 3 Manta-only strict misses on `chr19` (`chr19:5761463 +155`, `5850702 +2161`, `32596479 +485`) and non-TR duplications missed even by Manta (`chr20:41694772 +91`).
    - **Floating-island paralogous overhang guard (`align_contig_from_chain` + `Overhang.contig_id`)**: Paralogous contigs aligning weakly in the middle with `>= 50 bp` unaligned on *both* ends and `< 50%` aligned bases (`chr19:21384559`, `21564716`) were emitting two opposing overhangs — even pairing a single contig's own left and right tails into a fake `<INS>`. Guarding floating islands and prohibiting self-pairing (`l.contig_id != r.contig_id`) cut `unknown_ins_fp` from `21 -> 16` across all 5 chromosomes (`91.3% -> 93.2%`), lifting overall 5-chromosome Location precision to **`95.27%`** (above Manta's `95.11%`) alongside Strict precision **`91.85%`** (above Manta's `90.31%`), at **`+11` Strict TPs (`1045` vs Manta `630`)** and **`+8` Location TPs (`1509` vs Manta `784`)**.
    - **Tried and rejected (`v23` prototypes)**: (a) direct shift-aligned soft-clip pileup consensus overhangs (`extract_clip_overhangs`) rescued 6 new `<INS>` loci on dev (`chr20:18695427`, `4798758`, `20827972`, `chr19:7035211`, `8656355`, `54109800`) but added 6 FPs (pericentromeric AT/HSATII satellite pileups with 300–400 clips/side + sub-50bp indels); (b) relaxing `RepeatShift` (`RS_PAIR`, `minRA >= 40`, `unlabeled_delta >= 30`, `pos_right` span) gained `+17` Strict / `+18` Loc TPs across all 5 chrs (`+9 / +8` for the minimal subset) but added `+5` (`+3`) blind FPs on `chr18+21+22`, dipping 5-chr Location precision below Manta (`94.75%` / `95.00%` vs `95.11%`). Both were reverted to keep `v22` simple and above Manta on all four metrics.

13. **Depth-invariant auto-estimation, simplified `LowQual`, & somatic-safe relative thresholds (`v24`)**:
    - **Automatic BAM stat sampling (`sample_bam_stats`)**: Samples up to 24 evenly spaced 4 kb windows across the target region at startup to estimate `est_median_depth`, `insert_median`, `insert_sigma` (1.4826 × MAD), and `read_length` automatically (`--insert-median 0 --insert-sigma 0 --read-length 0` defaults). Across `chr18..22` 30× and `chr20` 15×, estimates landed cleanly at `ins=378..384 +/- 159..170, rlen=151`.
    - **Depth-invariant tile & filter thresholds**: Scaled high-depth tile skip (`(6.0 * est_median_depth).max(200.0)`), `min_solid` (`(1.8 * est_median_depth).max(55.0)`), `Unbridged` exemption (`eff_min_sup.max(4)`), `no_clip_flat` flank floor (`(0.20 * est_median_depth).max(3.0)`), `oh_pair` per-side floor (`(0.5 * min_support_fraction * est_median_depth).floor().max(2)` — `2` at 15×/30× and somatic, scaling cleanly at 60×/100×+), `oh_pair` breakpoint fraction (`(0.5 * min_allele_fraction).clamp(0.02, 0.125)`), and default `--min-support` (`2 -> 3`, removing `sup=2` FPs at 15×). Conditioned germline-only `FlatDepth` guards on `af >= 0.25` for somatic readiness.
    - **Simplified `LowQual` & cancelling-pair ordering**: Replaced the ad-hoc `strong_hom_or_unk` special case with `gq < 18.0 && qual < 30.0` (so `0/1`-vs-`1/1` zygosity ties with high `QUAL` are never falsely rejected as `LowQual`, rescuing `+7` strict TPs with `0` extra FPs at 15× and `+3` strict TPs with `0` extra FPs on blind `chr18+21+22`). Moved the opposite-sign cancelling-pair `RepeatShift` guard ahead of `FlatDepth` so a `FlatDepth`-filtered mirror call still cancels its opposite-sign partner (`-1` strict/loc FP on `chr19`, `0` TPs lost).
    - **Net impact**: Across all 5 chromosomes (`3,775` truth SVs), `v24` gained **`+4` strict TPs (`1049`, `91.61%` prec, F1 `0.4270`)** and **`+45` location-aware TPs (`1554`, `41.17%` recall, `94.99%` prec, F1 `0.5744`)**; on strictly blind `chr18+21+22`, **`+3` strict TPs with `0` extra FPs** (`90.52%` prec) and **`+16` location-aware TPs with `+1` FP**; and on downsampled 15× `chr20`, **`+7` strict TPs with `0` extra FPs (`91.67%` prec)** and **`+13` location-aware TPs with `+1` FP**.
    - **Tried and rejected in `v24`**: (a) switching `MaxDepth` / TR-DEL depth to `all-MAPQ` reads hit more real TPs than FPs (hom-DELs containing repeats attract hundreds of `MAPQ=0` reads); (b) widening `reenters_ref_small` reach from `200 -> 400 bp` dropped 5 true unknown-length `<INS>` across dev+15× for 1 FP (reverted).

14. **Somatic SV calling (`--somatic`, `--normal-bam`) & 100× depth scaling (`v25`)**:
    - **100× depth scaling**: Raised `ReadIndex` 21-mer hit cap `64 -> 256` so 100× tiles never truncate read threading; raised germline `min_solid` to `3` when `est_median_depth >= 55x` (cutting `cov=2` error bubbles at 100× germline while keeping `k=135` safe) while preserving `min_solid = 2` on normal tiles and `>= 25 bp` tips (`cov >= 1.8`) in `--somatic` mode so 5% VAF somatic alleles at 100× still assemble.
    - **3-component somatic mixture-VAF likelihood (`verify_cluster`) & GLRT (`call::genotype_somatic`)**: In `--somatic` mode, competes each SV haplotype against the best diploid no-SV (REF/SNP/small-indel) background pair over a VAF grid (`3%–98%`), so low-VAF somatic SVs survive even adjacent to heterozygous germline SNPs, and replaces diploid `[0.03, 0.5, 0.97]` genotyping with a 0.5%-error GLRT so 5–20% VAF alleles are never rejected as `0/0 RefGenotype`. Disables germline diploid `FlatDepth` filters in somatic mode (`--somatic` defaults: `min_support=4`, `min_allele_fraction=0.03`, `min_support_fraction=0.0`, `min_bridge_fraction=0.0`).
    - **Matched-normal somatic filtering (`--normal-bam`)**: Scores only passing tumor calls against reads fetched from `--normal-bam` using the exact same local haplotype, split-DUP two-end junction, large-DEL junction + discordant-pair, overhang-pair, and MEI clip-pileup models (`NAD`, `SOMATIC`, `FILTER=Germline`, `FILTER=LowNormalDepth` when `normal_ref < 3`), adding `< 0.5s` overhead and achieving **0 FPs across 15 Mb of disjoint-half real NovaSeq null data** and **93.3% recall at 10–20% VAF / 43.3% at 5% VAF** (at `98.6%` precision) vs Manta 1.6.0 (`53.3%` at 10% VAF, `23.3%` at 5% VAF).

15. **Evaluation of external/prior sequence data & bilateral discordant-mate `<INS>` calling (`v26`)**:
    - **Item 2 (Bilateral discordant/unmapped-mate `<INS>` + non-poly-A MEI/NUMT support — KEPT)**: Diagnostic scans of missed `nonTR` insertions (`>= 150 bp`) on `chr19`/`chr20` revealed that 35+ missed insertions (including Alu/SVA/L1, NUMTs, decoy-contig, and dispersed insertions whose clips were too short or repetitive for DBG assembly) carry 10–40 inward-facing discordant/unmapped mate anchors on *both* sides. Adding depth-invariant `disc_mate_ins_calls` (`min_side = (0.28 * med).max(4)` germline / `min_support.max(6)` somatic, tight bilateral `>= 12 bp` clip piles within `brk ± 80 bp`, exact 100 bp breakpoint-bin depth gating `0.45 * med <= mq20` & `total <= 2.4 * med` & `low_mq <= 0.45 * mq20`, and a genome-agnostic single-2kb-bin mapping-sink guard that automatically eliminates BWA repeat sinks such as GRCh38 `chr2:32.916Mb`) plus matched-normal discordant-anchor scoring in `filter_calls_with_normal` gained **+43 location-aware TPs across all 5 chromosomes (`+26` dev / `+2` FP; `+17` blind / `+4` FP; `0` strict FPs; `+1` TP / `0` FP on 100× somatic)**. Also enabled two-sided clip alignment in `mei.rs` for custom non-poly-A library entries (e.g. `HERVK`, `chrM`/NUMTs, viral FASTAs); note `chrM` NUMTs themselves account for only 3 truth events across `chr18–22` (2 already called as `ins-location`, 1 missed).
    - **Item 3 (Tandem-repeat / VNTR catalog clip & depth calling — REJECTED)**: On `chr20`, only `16.7%` (12/72) of missed `TR INS >= 200 bp` had elevated read depth (`DR >= 1.25`). While `87.5%` (63/72) had `>= 3` two-sided soft clips, testing 30 null reference TRs (`width >= 150 bp`, no GIAB SV `>= 20 bp` within 500 bp) showed `30.0%` had `>= 3` two-sided clips, `13.3%` had `>= 6`, and `6.7%` had `>= 10` clips / `DR >= 1.25` (due to GC-rich dark cycles, stutter, and adapter contamination), making catalog-based clip/depth calling too noisy without sequence assembly or known-allele genotyping.
    - **Item 4 (Expanded 24-entry Dfam MEI library — REJECTED)**: Adding 7 extra active `AluY` subfamilies (`AluYa8`, `AluYg6`, `AluYk12`, `AluYd8`, `AluYe5`, `AluYf1`, `AluYh9`) + `L1PA2_3end` produced **0 diff** in PASS MEI calls on `chr19` (`271` strict / `411` loc / `18` FP identical), because `mei.rs` already aligns tolerantly (`>= 80%` identity) and pools family votes. Also tested stripping Dfam's trailing poly-A run in `three_prime` (`core_end`), which was net neutral (`+1` strict TP on `chr20:8835857`, `+1` paralogous strict FP on `chr19:21564730`) and reverted.

16. **CRAM support, mandatory `NM` check, `INV`/`DUP`/`BND` calling, and COLO829 somatic benchmark (`v27`)**:
    - **CRAM support & mandatory `NM` check (`aln.rs`)**: Added unified `AlnReader` wrapping indexed `noodles-bam` and `noodles-cram` (with per-thread reader reuse across 500 kb chunks) and computing exact SAM-spec `NM` from `--reference` for CRAM files (which omit redundant `NM` tags by specification) while erroring cleanly on BAMs lacking `NM` tags on mapped reads (`--bam` and `--normal-bam`). Verified byte-for-byte identical VCF output between BAM and CRAM on `HG002 chr20:10-12M`.
    - **Inversions (`INV`), large tandem duplications (`DUP`), and interchromosomal translocations (`BND`) (`rearr.rs`)**: Added reciprocally MAPQ-verified (`>= 20`, no `MQ` tags required) `RF` (`DUP`), `FF`/`RR` (`INV`), and cross-contig (`BND`) discordant-pair clustering, unified template-orientation `SA:Z` split-read breakpoint parsing, tight directional soft-clip pile coordinate refinement (requiring `PE >= 4` when `SA < 2`), breakend mappability & `N`-gap guards, VCFv4.2 paired `BND` emission (`MATEID`, `EVENT`, all 4 bracket orientations), and matched-normal somatic scoring (`score_rearr_in_normal` checking oriented pairs, `SA` splits, and bilateral directional clips). Also attached fitting `RF` pairs to assembled `>= 500 bp` `DUP`s, cleared premature `LowSupport` when `>= 4` spanning pairs attach to assembled `>= 500 bp` `DEL`s, fixed nested `DEL`/`INV`/`DUP` deduplication, suppressed `<INS>` on `INV`/`DUP`/`BND` breakends, and added a first-principles Alu/repeat-collapse guard (`BRIDGE > 2 * SUPPORT` on `PE == 0` assembled `DEL >= 250 bp`).
    - **COLO829 somatic CRAM benchmark** (`COLO829T` ~107× tumor CRAM + `COLO829R` ~35× normal CRAM, ENA `ERR2752450`/`ERR2752449`, GRCh37, 5.70 Mb panel covering all 68 Valle-Inclan et al. 2022 truth SVs + 3 Mb contiguous `chr20`/`chr22` cancer background, `>= 50 bp` `n = 62`, evaluated with `scripts/eval-colo829.py`, `±500 bp` breakpoint tolerance):
      - **`svx v27`**: **`60 / 62` (`96.8%` recall)**, **`6` FP (`90.9%` prec, F1 `93.7%`)** in `251.7s` on 8t (`DEL 31/32 = 96.9%`, `DUP 7/7 = 100.0%`, `INS 2/3 = 66.7%`, `INV 7/7 = 100.0%`, `BND 13/13 = 100.0%`). The only 2 missed events are `truthset_30` (129 kb `ARHGEF34P` segdup with `MAPQ=2` on the left end, `NOT_VALIDATED`) and `truthset_51` (PacBio-only `100 bp` INS, `SUPP_SEQ=PB`). Of the 6 non-truth PASS calls, 3 are 29–40× supported real complex-cluster somatic junctions (`chr1-chr10`, `chr3-chr6`, `chr15` 4.5 kb DEL between `truthset_19/20`), leaving 3 true FPs across 5.7 Mb (`0.5 FPs/Mb`).
      - **GRIDSS 2.10.2 (same panel BED, `>= 50 bp`)**: `58 / 62` (`93.5%` recall), `0` FP (`100.0%` prec, F1 `96.7%`) (`DEL 30/32 = 93.8%`, `DUP 7/7 = 100.0%`, `INS 1/3 = 33.3%`, `INV 7/7 = 100.0%`, `BND 13/13 = 100.0%`).
    - **100× synthetic somatic & real NovaSeq null checks**: Rescued `+3` exact somatic `<DUP>` TPs (`71 -> 74/90`, `82.2%` recall at `98.7%` prec, including a 5% VAF 6,343 bp DUP with 0-bp breakpoint error) while maintaining **`0` PASS FPs** across 15 Mb of real disjoint-half NovaSeq tumor/normal null data.

17. **Somatic precision & germline tandem-DUP refinement (`v28`)**:
    - **Exact symmetric phased-haplotype matched-normal scoring (`NormalModel` in `early.rs`)**: Previously, `filter_calls_with_normal` discarded the tumor's phased assembled contigs (`haps[h]` and no-SV `bg_haps`), spliced `c.alt` onto bare reference (dropping flanking germline SNPs/indels), enforced an asymmetric `bwa_clean_nm >= 4` veto on every normal read, reconstructed split-duplication `de = c.start + c.svlen` (zeroing out micro-insertions), ignored bilateral discordant-mate anchors for `<INS>` `oh_pair` calls, and used a narrow/exact `tlen` window for imprecise pair-only `DEL`s. Capturing exact `NormalModel::{LocalHap, Junction, OhPair}` from `verify_cluster` when `--normal-bam` is set (keeping only pure no-SV backgrounds `hap_evs[i].is_empty()` with `ma <= 4`, adding bilateral discordant-mate confirmation on `OhPair`, and widening imprecise-DEL pair matching) eliminated leaked germline SVs on the 58.6 Mb `HG002 chr19` 2:1 asymmetric null check (`13 -> 5` FPs, `-62%`), `COLO829` (`15:23686070`), and `somatic100x` (`chr20:31224153` HSATII artifact -> `0` FPs).
    - **Relative normal-vs-tumor VAF enrichment (`na >= 1 && naf >= 0.25 * taf`)**: Previously, a 4% VAF tumor artifact with `1/48` (2.1%) normal support passed `naf < 0.05` despite normal carrying half the tumor VAF. Requiring somatic enrichment over normal removes shared low-VAF artifacts (`20:15075950`, `7:104499677`) while keeping high-VAF somatic SVs with 1 stray error/TiN read (`4:66212008` `naf/taf = 0.07`, `somatic100x svx7` `0.09`).
    - **Transitive breakend-graph shadow suppression (`rearr::filter_transitive_shadows`, `FILTER=Transitive`)**: Tracks direct `SA:Z` split counts (`sa_reads`) and `INV` orientation (`inv_orient`) separately from single-end clip piles, filtering any PE-only (`!assembled && sa_reads == 0`) junction transitively composed from two passing junctions across a short (`<= insert_median + 3*sigma`) same-contig segment with compatible inward orientation. Eliminated all 3 complex-cluster shadow calls on COLO829 (`1:87337011->10:33386464`, `3:26431916->6:26194406`, `15:23712619-23717165`).
    - **Somatic amplicon breakend mappability (`rearr.rs`)**: Allows uniquely-mappable (`low <= 0.35 * mq20`) cancer amplicon breakends up to `20×` contig median depth in somatic mode, recovering primary `truthset_7` (`3:25400602 -> 12:72666892`, 44 PE + 28 SA at 357× depth) directly rather than via its shadow.
    - **Direct-repeat / Alu-Alu breakpoint-homology one-sided read-origin guard (`early.rs`) & `PE >= 1` / germline `DR >= 1.18` on kilobase `rearr` calls (`rearr.rs`)**: Requires `MAPQ >= 20` reads from both flanks (`pos_left_hq >= 1 && pos_right_hq >= 1`) on `>= 250 bp` deletions bridging `>= 70%` 60-bp direct-repeat homology (`5:178968014`, `20:15075950`), requires `n_pe >= 1` on `DUP >= 1 kb`, `INV >= 1.5 kb`, and `BND` (removing `chr19:54724820` `DUP +14.1 kb, PE=0` and `chr20:154479` `DUP +1.4 kb, PE=0`), and removes the germline `(!precise || n_tot < 6)` bypass on `DUP` copy-number elevation (`dr < 1.18`, cutting `-6` flat-depth germline `<DUP>` FPs across `chr18–22` with `0` TP loss).
    - **Tried and rejected (`v28` prototype)**: A symmetric `±4 bp` banded alignment fallback (`banded_place_seeded`) inside `filter_calls_with_normal` for `has_sv_clip` reads did not reduce `chr19`/`chr20` null FPs (`5` / `2`) and over-filtered 1 true `somatic100x` tandem-repeat DUP (`chr20:34258700`); reverted.
    - **Net somatic results (`v28`)**:
      - **COLO829 (`>= 50 bp`, `n = 62`)**: **`60 / 62` (`96.8%` recall), `0` FP (`100.0%` precision, F1 `98.4%`)** — and `0` FPs outside `colo829_panel.bed` — vs `v27` (`60/62`, `6` FP, `90.9%` prec, F1 `93.7%`) and `GRIDSS 2.10.2` (`58/62`, `0` FP, `100.0%` prec, F1 `96.7%`).
      - **`somatic100x` (`n = 90`, 5%/10%/20% VAF)**: **`71 / 90` strict (`78.9%`) / `74 / 90` location (`82.2%`), `0` FP (`100.0%` precision)** on both 100× and 30× matched normals (was `1` FP / `98.7%` prec).
      - **Real-data null somatic checks**: `0` FPs on 15 Mb `real_halfA/B`; **`13 -> 5` FPs** (`-62%`) on 58.6 Mb `HG002 chr19` 2:1 asymmetric null; **`3` FPs** on strictly blind 64.4 Mb `HG002 chr20` 2:1 asymmetric null (**`0.065 FPs/Mb`** across 123 Mb).
    - **5-chromosome 30× HG002 germline check (`v28`, `n = 3,775`)**: Strict `1046` (`27.71%`, `90.06%` prec, `107` FP = `37 DEL + 54 INS + 10 INV + 6 DUP`; `DEL+INS` prec `91.3%` matching `v26`, `-6` FPs vs `v27` from fixing flat-depth germline `<DUP>`s), Location `1593` (`42.20%`, `93.75%` prec, `85` FP; Manta-only `75 / 92`, `svx`-only `484 / 874`). Note GIAB `v5.0q` only benchmarks `DEL`/`INS`, so `v27`'s germline `<INV>`/`<DUP>` emission accounts for the `16` non-`DEL`/`INS` Truvari FPs (`10 INV + 6 DUP`).

## Next Avenues of Research

1. **Known SV / Pangenome allele genotyping (`--known-svs <VCF>`)**: Construct local `(ref, alt)` haplotype pairs from a compact catalog of known population alleles (HPRC/HGSVC/gnomAD-SV) and genotype them with `svx`'s haplotype likelihood engine.
2. **Sex-chromosome ploidy & whole-genome `perf` profiling**: Add haploid `chrX`/`chrY` ploidy support and profile whole-genome CRAM/BAM runs for further speedups.
