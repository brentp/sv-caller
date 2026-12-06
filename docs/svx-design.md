# svx: evidence-first rewrite

`svx` (crates/svx) replaces the assemble-everything pipeline of `sv-caller`, which on the
first real NovaSeq panel windows found 8 of 88 truth events with 28 false positives (Manta:
10 with 1) at about 17 minutes per Mb. Its false positives came from path search over
every region with any read disagreement: long reference-derived "deletions" that jump
between repeat copies, preferred by reads because they carry the sample's own SNPs, with
flat depth and no stretched pairs.

## Principles

- **Evidence first.** A candidate exists only where reads point at an SV: CIGAR gaps,
  split reads, discordant pairs, and (later) quality-checked soft-clip piles. Nothing is
  assembled or searched where no read disagrees with the reference by an SV-sized amount.
- **Orthogonal checks for large events.** A large deletion must also lower depth or
  stretch pairs; a junction alone is not enough.
- **Iteration speed is the priority.** A 1.1 Mb panel window must run in seconds, so the
  whole real panel can be called and scored in about a minute. Every stage logs counts.
- **Real data is the metric.** `scripts/real-panel.py` (9 fixed chr19 windows for
  development, 9 chr20 windows held out, Manta on the same slices) decides changes.
  Simulated panels are a regression check only, because their reads lack background
  variation and degraded tails.

## Pipeline

1. One BAM pass. Sequence is decoded only for reads with an SV-sized CIGAR gap or an SA
   tag. Kept per contig: read spans (for reference support), concordant fragment spans,
   gap observations, split junctions, discordant pairs, depth in 100 bp bins, and signal
   positions (soft clips of at least 10 bp with mean quality at least 20, gaps of at least
   5 bp) that seed assembly.
2. Direct candidates: gap observations clustered by position and size; split junctions
   clustered by both breakpoints; discordant pairs attached to those, or clustered alone
   into imprecise deletions.
3. Local assembly (`asm.rs`) at runs of signal from at least 3 fragments. The window is
   extended over any tandem repeat and by 100 bp of flank, at most 3 kb, with the
   smallest k (25 to 71) whose k-mers are unique in it. Reads come from the BAM index:
   primary, MAPQ at least 10, trimmed to their part within 30 bp of the window, plus
   unmapped mates of confidently placed reads. Mates are also recruited (v38): a read with
   MAPQ at least 20 within the insert median plus two sigmas of the window, in an inward
   pair facing it, brings in its low-MAPQ mate, fetched by position and name, whose own
   placement is ignored. Reads from extra repeat copies are often placed with MAPQ 0, so
   this is how the expanded allele's sequence reaches the graph. A recruited mate is
   credited with its anchor's mapping chance, capped at MAPQ 20, and informs the
   likelihood only: it is never counted as support, allele fraction or a spanning read.
   `--no-recruit-mates` turns this off. Best-first search over the read k-mer graph
   gives up to 16 paths between the window's end k-mers. Reads choose the likeliest
   haplotype pair by quality-aware mismatch costs at their best seeded ungapped placement,
   on haplotypes padded with flanking reference. A mismatch costs ln(3(1 - e)/e) for its
   base's error chance e (capped at Q40). Each read's likelihood mixes that with its own
   mapping error chance, 10^(-MAPQ/10) and at least 1e-6, so one read favors a haplotype by
   at most ln(1/chance) nats. Events of the chosen
   pair come from affine alignment to the window. Assembled calls replace direct calls of
   the same event. Where a window has right-clipped reads at one junction and left-clipped
   reads at a later one, a haplotype joining the two clipped sequences on their longest
   unique exact overlap is also offered; the k-mer graph cannot find it when the overlap is
   shorter than k. Such an allele is checked for gaps rather than for depth.
4. Genotypes for direct calls from supporting fragments against reads spanning the
   breakpoints, or the repeat around them, unchanged.
5. Filters: support, size, genotype, QUAL at least 20, depth for deletions of 200 bp or
   more, and pair-only deletions without depth (1 kb or more). A deletion is unsupported
   when its depth ratio (inside over the mean of the flanks) is above the heterozygous 0.5
   by three standard deviations of the ratio, the spread measured from the contig's own
   depth at the block lengths involved (see the depth section of
   [svx-experiments.md](svx-experiments.md)).
6. Soft clips of at least 20 bp are aligned to a consensus library of
   mobile elements (`mei.rs`). Piles with clips on both sides of one family and strand give
   insertions of at least 250 bp, sequence-resolved from the library interval. The 5' end
   of an insert must be aligned, and its 3' end must be a poly-A tail or an aligned end near
   the consensus's own poly-A end. They join the direct candidates before genotyping and
   filters. See the mobile-element section of
   [svx-experiments.md](svx-experiments.md).
   The human library (`resources/mei/human_mei.fa`, Dfam consensus sequences, rebuilt by
   `scripts/fetch-mei-library.sh`) is built in; `--mei-library` replaces it and `--no-mei`
   turns these calls off.

See [svx-experiments.md](svx-experiments.md) for the iteration log and current numbers.

## Depth caps

- **Per-tile assembly ceiling (`MAX_TILE_DEPTH`, default `2,000x`; override at compile time with `SVX_MAX_DEPTH=<N>`):** Local DBG assembly skips tiles whose post-merge depth exceeds `min(max(6 * contig_median_depth, 200x), MAX_TILE_DEPTH)`. A lossless pre-merge check (`mapped MAPQ >= 10 raw depth > 2 * ceiling`) skips extreme repeat/centromeric pileups before pair-merging.
- **Ultra-high-copy contigs (`> MAX_TILE_DEPTH`):** Any contig whose sampled median depth exceeds `MAX_TILE_DEPTH` (e.g. `MT`/`chrM` or high-copy viral/plasmid contigs) is deterministically fragment-hash downsampled by QNAME hash to `~500x` effective depth (keeping R1/R2 mates together and applying the same filter to direct-call span fetching), bounding runtime and memory without hardcoding contig names.

## Reporting misses

Clip piles with enough fragments that no call explains are written as non-PASS `<BRK>`
records (`OneEnd` when clips face one way only, `NoAllele` when both sides are clipped but
no allele was assembled), with `LEFT` and `RIGHT` fragment counts. `scripts/sv-funnel.py`
(or `real-panel.py funnel`) uses them, with filtered calls, to say where each missed truth
event was lost, and reports a location-aware score in which an insertion at the right
place counts whatever its length (see AGENTS.md).

