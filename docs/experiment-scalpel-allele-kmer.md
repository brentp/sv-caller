# Scalpel-style allele k-mer coverage screen

## Question and relation to prior work

Scalpel’s published indel quality screen uses two quantities: alternative allele
coverage (`C_alt`) and a goodness-of-fit chi-square statistic computed from the
reference and alternate allele k-mer coverages. It sets expected reference and
alternate coverage to their mean, so a balanced diploid call has a low score.
The 2014 validation paper found that lower alternate coverage and higher chi-square
both tracked higher indel error rates; its recommended thresholds were stratified
by alternate coverage. This is **not the same measurement** as the existing
[GT/AD balance screen](experiment-genotype-balance-screen.md): that screen used
caller-reported per-read `AD`, compared its fraction to the reported GT, and filtered
whole VCF calls. A k-mer statistic instead measures sequence-specific coverage of
both reconstructed alleles, potentially testing whether the assembled allele itself
has adequate coherent sequence support.

## Bounded chr19 feasibility screen

I implemented a read-only 31-mer proxy for 20 SHA256-selected strict `tp-comp` and
20 SHA256-selected strict `fp` records from the cached `mergedseed-v1` chr19
benchmark. All eligible literal DEL/INS alleles between 50 and 3,000 bp were
eligible; symbolic alleles and alleles with no discriminative k-mers were skipped.
For each record, I fetched the local reference sequence with 200 bp flanks on each
side, applied the VCF REF→ALT replacement, and formed sets of 31-mers unique to the
reference haplotype and alternate haplotype. In the corresponding ±200 bp BAM window,
I counted matching 31-mer occurrences from primary nonduplicate reads. Coverage is
the total matching k-mer occurrences divided by the number of discriminative
k-mers for that allele. The chi-square proxy is
`2 * (C_ref - C_alt)^2 / (C_ref + C_alt)`. This is a lightweight feasibility
approximation, not Scalpel’s implementation: it uses one k, reconstructed VCF
haplotypes, and unweighted read occurrences; it does not model base qualities,
fragment deduplication, or allele-specific coverage across a graph path.

| Class | Selected | Usable | Median ref k-mer coverage | Median alt k-mer coverage | Median chi-square |
|---|---:|---:|---:|---:|---:|
| Strict TP-comp | 20 | 13 | 8.90 | 11.79 | 1.21 |
| Strict FP | 20 | 16 | 12.41 | 8.60 | 10.63 |

Rank AUC for distinguishing TP-comp from FP was 0.630 using alternate k-mer
coverage (higher favors TP-comp) and 0.654 using chi-square (lower favors
TP-comp), over 208 usable pairs. The screen suggests a weak feasibility signal,
but it is too small and weak to support a filtering rule. Records were selected by
hash for reproducibility, but this is still a small, deletion/insertion-mixed
retrospective sample from one individual; it is not an unbiased precision estimate.

The repeated read-balance test already found that genotype/AD balance only
modestly changed precision and cost true matches. This k-mer proxy is distinct,
but its weak AUC does not show enough incremental signal to justify implementation.
A viable next test would need the true per-allele k-mer coverage from the caller’s
assembled path evidence (including base/fragment quality and repeat-aware handling),
then a chr19-only screen paired against AD and support count on the exact same cases.
Only if it adds clear separation should an aggregate-only chr20 evaluation follow.

## Frozen-cutoff whole-chr19 test

Because the pilot was weak, the whole-callset test used the literature’s published
`χ² > 20` rejection cutoff unchanged, with no fitted threshold. Missing or
non-discriminative k-mer evidence abstained and left a call unchanged. This
retrospective test ran on all 207 eligible literal 50–3,000 bp PASS DEL/INS calls
in the cached whole-chr19 VCF; 43 had missing evidence and were unchanged, and 61
of the remaining calls exceeded the cutoff. Symbolic/non-DEL/INS calls and calls
outside the size range were unchanged. The filtered calls were then rescored with
the unmodified GIAB raw Truvari lane and location-aware funnel.

| chr19 setting | Strict found / truth | Strict FP | Strict precision | Location found / truth | Location FP | Location precision | Manta-only strict events |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cached svx baseline | 205 / 982 | 20 | 90.43% | 216 / 986 | 18 | 91.39% | 28 |
| χ² > 20 proxy filtered | 149 / 982 | 15 | 90.13% | 158 / 986 | 13 | 91.45% | 69 |
| Manta | 138 / 982 | 16 | 89.04% | 191 / 986 | 9 | 94.48% | — |

The filter removed 56 baseline strict matches while removing five strict false
calls. Location-aware recall fell by 58 truth insertions/deletions while removing
five false calls. Strict precision fell slightly and location-aware precision
improved by only 0.06 percentage points; Manta’s location-aware precision is
still 3.03 points higher. Manta-only strict events rose from 28 to 69. This does
not justify a held-out chr20 run or a caller change. The literature’s scalar
allele-balance cutoff performs poorly on this proxy, and the result is consistent
with the earlier AD-balance screen’s warning that balance-based filtering loses
true events. Do not interpret this as a fair reimplementation of Scalpel: k-mer
set construction and occurrence coverage here are approximate, and per-read
occurrences are not fragment-deduplicated.

## Reproduction and resources

Run from the repository root, with `pysam`, `chr19.bam` and its index, the two-contig
FASTA, and the cached benchmark lanes present:

```sh
/usr/bin/time -f 'elapsed=%e maxrss_kib=%M' \
  python3 docs/experiment-scalpel-allele-kmer/chr19_screen.py
```

For the pilot, observed runtime was 0.57 s wall and maximum RSS 31,984 KiB. The
frozen whole-chr19 filter pass took 4.01 s wall and peaked at 32,328 KiB; the GIAB
raw benchmark completed in 4.42 s wall and peaked at 148,288 KiB. The benchmark
uses Truvari 5.5.0 and `SKIP_REFINE=1`, as specified for the raw bench lane. No
caller build or production change was made. The filtered VCF and evaluation files
were written under `/tmp`.

Reproduce the frozen chr19 test from the repository root:

```sh
python3 docs/experiment-scalpel-allele-kmer/filter_whole_chr19.py \
  --output /tmp/mergedseed-kmer20.chr19.vcf
bgzip -c /tmp/mergedseed-kmer20.chr19.vcf > /tmp/mergedseed-kmer20.chr19.vcf.gz
tabix -f -p vcf /tmp/mergedseed-kmer20.chr19.vcf.gz
PATH="$PWD/.sv-harness/novaseq/venv/bin:$PATH" SKIP_REFINE=1 \
  bash scripts/benchmark-real-svs.sh \
  .sv-harness/realpanel/chr19-chr20-reference.fa \
  data/giab/HG002_GRCh38_v5.0q_stvar.vcf.gz \
  .sv-harness/realpanel/whole/bench19.bed \
  /tmp/mergedseed-kmer20.chr19.vcf.gz /tmp/eval-kmer20-chr19 1
python3 scripts/sv-funnel.py \
  --bench /tmp/eval-kmer20-chr19/bench \
  --truth /tmp/eval-kmer20-chr19/truth.no-star.vcf.gz \
  --bed /tmp/eval-kmer20-chr19/confident.bed \
  --calls /tmp/mergedseed-kmer20.chr19.vcf.gz
```

## Sources

- Narzisi et al. 2014, [Accurate de novo and transmitted indel detection in
  exome-capture data using micro-assembly](https://doi.org/10.1038/nmeth.3069).
- Fang et al. 2014, [Reducing INDEL calling errors in whole genome and exome
  sequencing data](https://genomemedicine.biomedcentral.com/articles/10.1186/s13073-014-0089-z),
  which defines the alternative/reference k-mer coverage chi-square statistic and
  reports its relationship with validation error.
- Fang et al. 2017, [Indel variant analysis of short-read sequencing data with
  Scalpel](https://doi.org/10.1038/nprot.2016.150), which documents the practical
  `C_alt` and chi-square filtering options.
