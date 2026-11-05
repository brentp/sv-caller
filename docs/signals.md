# Collecting SV Signals From Short Reads

## Scope

This is an evidence/literature survey for the full caller, not an instruction to
implement every signal before producing calls. The current architecture and pass
budget are in [caller-design.md](caller-design.md). Initial discovery uses CIGAR
indels, explicit splits, discordant pairs, clips, and anchored-unmapped-mate
observations. The [site harness](testing-harness.md) makes this evidence path
iterable from FASTA/known-site VCF inputs. Depth, assembly, hidden splits, repeat/TE,
somatic, and cohort features are staged extensions.

This note is about **signal collection**, not downstream SV calling, consensus building, breakpoint refinement, or genotyping. The question is: **what evidence for structural variation is actually present in short-read whole-genome data, and how should it be harvested from BAM/CRAM?**

The central point from both classic and recent literature is that short-read SV evidence is still dominated by three families of signals:

1. **Discordant paired-end mappings**: unexpected fragment size, orientation, or chromosome assignment. Classic short-read SV discovery was built on this idea. See [Korbel et al., 2007](https://doi.org/10.1126/science.1149504) and [Chen et al., 2009](https://doi.org/10.1038/nmeth.1363).
2. **Split-read / soft-clipped breakpoint evidence**: one read spans a breakpoint junction and aligns in two pieces, or appears clipped in the BAM until re-aligned. See [Ye et al., 2009](https://academic.oup.com/bioinformatics/article/25/21/2865/2112044) and [Zhang et al., 2011](https://pubmed.ncbi.nlm.nih.gov/21787423/).
3. **Read-depth / copy-number imbalance**: dosage-altering SVs perturb local coverage. See [Abyzov et al., 2011](https://pubmed.ncbi.nlm.nih.gov/21324876/) and [the Genome Research full text](https://genome.cshlp.org/content/21/6/974.long).

Modern pipelines nearly always combine these signals because each one fails in a different part of the genome. A useful conceptual paper here is [Layer et al., 2014](https://genomebiology.biomedcentral.com/articles/10.1186/gb-2014-15-6-r84), which explicitly treats SV evidence as multiple breakpoint-supporting signal types rather than a single detector.

## The Core Short-Read Signals

### 1. Discordant paired-end signals

These come from fragments whose mapped ends do not match the empirical library model.

What to measure:

| Signal | Operational definition in BAM/CRAM | Typical interpretation |
|---|---|---|
| Insert-size outlier | `TLEN` / inferred fragment length far outside the proper-pair distribution | Deletion, insertion, or other size-changing event |
| Unexpected orientation | Pair orientation differs from the library's normal orientation | Tandem duplication or inversion breakpoint support |
| Interchromosomal mate | Mates map to different chromosomes | Translocation or reference mis-mapping |
| Mate-position inconsistency | Ends map too far apart or in incompatible order | Breakpoint-spanning fragment |

Fundamentals:

- The paired-end signal is **fragment-level**, not base-level. It usually localizes an SV to an interval, not an exact breakpoint.
- Its resolution is limited by the **fragment size distribution**. That is why paired-end evidence is good at saying "something happened between these two anchors" but poor at precisely reconstructing junction sequence.
- It is strongest for events whose size is well above the noise in the insert-size distribution and whose anchors map uniquely.

Classic references:

- [Korbel et al., 2007](https://doi.org/10.1126/science.1149504): established paired-end mapping as a scalable SV signal.
- [Chen et al., 2009](https://doi.org/10.1038/nmeth.1363): formalized short-read discordant-pair detection in BreakDancer.

Important practical detail:

- The insert-size model must be learned from **high-confidence proper pairs in the same library**, not hard-coded. A recent paper still uses the basic rule of marking deletion-supporting pairs when insert size exceeds `mu + 3*sigma`; see [SurVIndel2, 2024](https://doi.org/10.1038/s41467-024-53087-7).

### 2. Split reads and soft-clipped reads

These are the most direct short-read breakpoint signals.

What they look like:

- A read has a supplementary alignment (`SA` tag) or multiple alignments that place different parts of the read on opposite sides of a breakpoint.
- A read has substantial soft clipping in its `CIGAR`; the clipped sequence often belongs across the breakpoint.
- In practice, many BAMs contain more **soft-clipped** breakpoint evidence than explicitly split alignments, because the aligner may stop after the best local alignment.

Why they matter:

- Split reads can give **near base-pair breakpoint resolution**.
- They are the main short-read signal that can recover micro-homology or non-templated sequence at a junction, if the clipped portion is rescued or assembled.

Key references:

- [Ye et al., 2009](https://academic.oup.com/bioinformatics/article/25/21/2865/2112044): Pindel showed how breakpoint-spanning reads can be used to detect breakpoints of deletions and medium insertions.
- [Zhang et al., 2011](https://pubmed.ncbi.nlm.nih.gov/21787423/): explicit split-read SV identification from gapped/clipped alignments.
- [Layer et al., 2014](https://genomebiology.biomedcentral.com/articles/10.1186/gb-2014-15-6-r84): split-read and paired-end evidence are complementary and not strongly correlated.

Operational point:

- In BAM/CRAM, "split-read signal" really means **supplementary alignments plus recoverable soft-clipped sequence**. If you only count `SA` records, you will miss useful breakpoint evidence.

### 3. Read-depth signal

Read-depth is not a breakpoint signal. It is a **dosage signal**.

What it can tell you:

- Coverage drop: deletion or copy-number loss.
- Coverage increase: duplication / amplification.
- Allele-specific depth or B-allele distortion can strengthen dosage interpretation, but that is already a step toward genotyping rather than raw signal collection.

What it cannot tell you well:

- Balanced events like inversions and many reciprocal translocations.
- Precise breakpoints.

Key reference:

- [Abyzov et al., 2011](https://pubmed.ncbi.nlm.nih.gov/21324876/): CNVnator is still the canonical short-read read-depth paper.

What matters technically:

- Bin size controls the tradeoff between sensitivity and noise.
- GC bias, mappability, masked regions, and low-MAPQ pileups must be handled explicitly.
- A useful reminder from the CNVnator implementation notes is that the method reports both normalized depth and low-quality-mapping fraction (`q0`), because mappability directly contaminates RD signal; see [CNVnator GitHub](https://github.com/abyzovlab/CNVnator).

### 4. One-end-anchored, unmapped-mate, and clipped-mate evidence

This is especially relevant for **insertions relative to the reference**, including mobile-element insertions and breakpoints containing novel sequence.

Typical patterns:

- One mate maps confidently; the other is unmapped.
- One mate maps; the other has low MAPQ or many alternative placements.
- A read or mate has a large clipped tail whose sequence does not map locally.
- The clipped or unmapped sequence aligns better to a **repeat consensus**, a mobile-element family, or a distant donor locus than to the local reference.

Interpretation:

- The sample carries sequence absent from the reference, or a breakpoint traverses enough non-reference sequence that ordinary linear alignment cannot represent it cleanly.
- The same insertion can generate evidence at more than one coordinate system: the local anchor on the reference, a donor locus elsewhere in the reference, and a repeat / TE consensus.

This is not a separate signal family so much as a **practical subcase of split-read and paired-end evidence**. But it matters because large insertions are a known blind spot of short reads unless clipped sequence or local assembly rescues them. The benchmark in [Cameron et al., 2019](https://www.nature.com/articles/s41467-019-11146-4) states this directly: large insertions require assembly, and small events require split-read analysis or assembly.

Insertion-specific studies make the same point more sharply. [Rajaby et al., 2023](https://doi.org/10.1038/s41467-023-38870-2) note that standard short-read callers they tested consistently detected fewer than 40% of insertions, and that insertion-related reads often align to different locations because the inserted sequence is absent from the reference or only imperfectly represented there. In their benchmarks, only 22% of inserted sequences in HG002 and 44% in HGSVC2 were accurately represented in the reference. [The 2020 low-recall insertion analysis](https://doi.org/10.1186/s12864-020-07125-5) reached a similar conclusion from truth-set analysis: only about 17-28% of insertions were discoverable with short-read callers, with especially poor recall for tandem-repeat insertions.

### 5. Insertion-specific signals deserve first-class treatment

For deletions and many inversions, the core evidence usually stays on the reference genome. Insertions are different. If you want to do well on insertions, it helps to think in the following signal families:

- **Local anchored breakend evidence**: soft clips, split reads, and one-end-anchored fragments at the insertion site.
- **Remote partner evidence**: the mate or clipped tail may align to a donor locus, a mobile-element consensus, or a repetitive decoy rather than to the insertion site itself.
- **Assembly evidence**: locally assembled contigs from clipped, unmapped, and discordant reads can recover inserted sequence that no single read represents cleanly. This is a recurring theme from [NovelSeq, 2010](https://academic.oup.com/bioinformatics/article/26/10/1277/194099), [PopIns, 2016](https://doi.org/10.1093/bioinformatics/btv273), [Pamir, 2017](https://doi.org/10.1093/bioinformatics/btx254), [GRIDSS, 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5741059/), and [SvABA, 2018](https://genome.cshlp.org/content/28/4/581.long).
- **Repeat-content evidence**: tandem-repeat insertions and repeat expansions may be better recognized by motif content or repeat-k-mer enrichment than by ordinary local alignment. [STRling, 2022](https://doi.org/10.1186/s13059-022-02826-4) explicitly counts reads that are soft-clipped, unaligned, or aligned into large STRs in the reference because repeat-supporting reads are frequently mis-mapped.
- **Single-breakend evidence**: only one side of the breakpoint may be placeable on the reference. [GRIDSS2, 2021](https://doi.org/10.1186/s13059-021-02423-x) argues that this is not a corner case in somatic genomes but an essential representation for insertions, low-mappability partners, and foreign / non-reference sequence.

The practical consequence is that insertion evidence should not be squeezed into a deletion-style model of "two well-mapped anchors plus optional split reads." Many true insertions will instead look like a cloud of clips, one-ended pairs, ambiguous mate placements, short breakend assemblies, and repeat-family hints.

[xTea, 2021](https://doi.org/10.1038/s41467-021-24041-8) makes an especially useful signal-level point for mobile-element insertions: general SV callers often underperform because they expect a two-cluster breakpoint pattern, while TE insertions frequently produce a strong local cluster only on one side plus TE-family-specific sequence hallmarks. That same intuition generalizes beyond TE insertions.

### 6. Orientation- and breakpoint-type-specific patterns

Short-read signals are easiest to collect if you think in terms of expected local patterns around each SV class:

| SV type | Most informative short-read signals |
|---|---|
| Deletion | Long insert-size discordant pairs, split reads spanning the novel junction, local depth drop |
| Tandem duplication | Outward-facing / abnormal-orientation pairs, split reads at duplicated junction, local depth rise |
| Inversion | Unexpected pair orientation, split reads on inversion breakpoints; RD often flat |
| Translocation | Interchromosomal pairs, split reads crossing chromosomes; RD often uninformative unless copy number changes |
| Insertion of novel or repetitive sequence | One-end-anchored pairs, clipped reads, single breakends, repeat/TE-consensus hits, local assembly of clipped or unmapped sequence; RD usually weak unless the inserted sequence is duplicated elsewhere |

This is why a "signal collector" should usually emit **typed evidence objects** rather than generic flags. Relevant source kinds include `cigar_indel`, `discordant_pair`, `split_read`,
`soft_clip`, and `one_end_anchored`, with orientation and quality. Normalized
single breakends are derived from those observations; depth anomalies and
partner hypotheses are optional extensions, not extra required raw tables.

## How To Collect Signals From BAM/CRAM

### A. Learn The Library Model Within The Discovery Scan

Bootstrap from a bounded sample of proper high-MAPQ pairs during extraction.
Replay buffered compact pair summaries once the model is frozen; other evidence
can be extracted immediately. Candidate statistics include:

- read length distribution
- fragment length distribution (`mu`, `sigma`, tails)
- expected pair orientation
- duplicate rate
- local MAPQ and clipping baseline

Size/orientation-based pair rules need a supported library model. If it cannot
be estimated, disable the affected rules explicitly while retaining other evidence.
The initial robust model and fallback are in [extraction-rules.md](extraction-rules.md).

### B. Extract discordant pairs as explicit records

For each pair, collect:

- read names
- chrom/start/end for each end
- strand/orientation
- inferred fragment length
- MAPQ for both ends
- flags for duplicate, secondary, supplementary, QC-fail

Then classify:

- insert-size outlier
- unexpected orientation
- interchromosomal
- same-chromosome but incompatible order

Useful implementation references:

- [samblaster](https://github.com/GregoryFaust/samblaster): fast extraction of discordant and split alignments from streaming SAM.
- [lumpy-sv](https://github.com/arq5x/lumpy-sv): includes practical scripts such as `pairend_distro.py` for empirical paired-end modeling.

### C. Extract CIGAR Indels, Split Junctions, And Soft Clips

Primary CIGAR `I`/`D` operations can already describe an SV without `SA` or a
terminal clip. Extract those at the configured SV-size threshold and retain query
insertion length/sequence separately from deleted reference span. `N` operations
are not ordinary deletion evidence. Normalize explicit indels and split junctions
into the same two-anchor geometry while retaining source provenance.

Keep unresolved clips distinct until refinement:

Do not collapse these too early.

For every primary or supplementary alignment, collect:

- `SA` tag presence
- CIGAR operations with clip size and side
- aligned reference interval
- query interval consumed
- number of mismatches / indels if available
- MAPQ
- supplementary / secondary status

Keep at least two layers of evidence:

- **explicit split alignments**: already represented by supplementary or multi-part mapping
- **candidate split reads**: large soft clips or suspicious mismatch-heavy alignments that may need rescue

This separation matters because recent work shows that in repeats, many breakpoint-spanning reads are not emitted as ordinary split reads at all.

### D. Extend Insertion Evidence Through Targeted Refinement

If insertions matter, a generic split-read extractor is not enough.

The initial extractor keeps clips/OEA. Full-caller targeted refinement may add:

- large soft clips even when no supplementary alignment is present
- one-end-anchored pairs and unmapped mates
- mate / clip realignments against repeat consensuses, TE consensuses, or donor-locus hypotheses
- low-complexity or repeat-unit summaries of clipped / unmapped sequence
- local assemblies built from clips, one-ended pairs, unmapped reads, and nearby discordant fragments
- explicit **single-breakend** records when only one side of a breakpoint is placeable on the reference

This is the design pattern used, in different forms, by insertion-focused methods such as [NovelSeq, 2010](https://academic.oup.com/bioinformatics/article/26/10/1277/194099), [PopIns, 2016](https://doi.org/10.1093/bioinformatics/btv273), [Pamir, 2017](https://doi.org/10.1093/bioinformatics/btx254), [xTea, 2021](https://doi.org/10.1038/s41467-021-24041-8), and [INSurVeyor, 2023](https://doi.org/10.1038/s41467-023-38870-2).

One important detail from [xTea, 2021](https://doi.org/10.1038/s41467-021-24041-8) and related mobile-element work is that the inserted sequence often carries recognizable hallmarks such as target-site duplication, polyA tails, or family-specific consensus sequence. Those are not final calls, but they are still **signal-layer attributes** and are worth preserving.

### E. Track depth as a genome-wide signal, not a local afterthought

When depth/CNV is enabled, accumulate tiles in the same discovery scan;
normalization/segmentation runs on the summaries afterward. Do not add a separate
alignment pass merely to compute depth:

- compute per-bin coverage
- optionally compute unique-only coverage
- annotate bins by GC, low-complexity, and mappability / mask
- store counts of low-MAPQ reads and `MAPQ==0` pileups

If you do not annotate low-mappability bins, you will confuse reference ambiguity with dosage change.

### F. Preserve evidence clusters, not just per-read flags

Raw reads are noisy. What becomes useful later is a clustered representation:

- discordant-pair clusters
- clip clusters
- split-read junction clusters
- single-breakend clusters
- local insertion-assembly contigs
- coverage segments / bins

Even if the downstream caller is not written yet, the signal collector should preserve enough metadata to support later clustering and benchmarking.

## Fundamental Limits Of Short-Read SV Signals

### Insertions are underdetected for structural reasons

Insertions are not just "another SV type with somewhat lower recall." They are often **structurally disadvantaged** in short-read data:

- the inserted sequence may be absent from the reference
- it may be similar to many loci, scattering supporting reads
- tandem repeats and low-complexity insertions often do not yield clean breakpoint alignments
- read depth is weak for balanced or copy-neutral insertions

[The 2020 low-recall insertion analysis](https://doi.org/10.1186/s12864-020-07125-5) found that only 17-28% of truth-set insertions were discoverable with short-read callers. They also showed that real insertion truth sets are enriched for hard cases: roughly 63% were tandem-repeat expansions, about 70% lay in simple repeats, and about 38% had breakpoint homology >10 bp. In the same study, recall was much lower for tandem-repeat insertions than for mobile-element insertions.

[Rajaby et al., 2023](https://doi.org/10.1038/s41467-023-38870-2) makes the same point from a complementary angle: many insertions are missed because reads from the same event align to different loci, and much of the inserted sequence is not faithfully represented in the reference at all.

### Repeats and homology erase breakpoint evidence

This is the most important recent takeaway.

[SurVIndel2, 2024](https://doi.org/10.1038/s41467-024-53087-7) shows that many CNVs in tandem repeats do **not** produce ordinary split reads, because a breakpoint-spanning read may align end-to-end to a homologous reference copy with only a few mismatches. The paper calls these **hidden split reads**. In HG002, only a minority of tandem-repeat deletions and tandem duplications had ordinary split-read support, and adding hidden split reads more than doubled the potentially recoverable support in those regions.

For signal collection, the consequence is simple:

- reads with substantial mismatch burden near repetitive candidates should not automatically be discarded as noise
- a useful collector should preserve "nearly split" or "mismatch-heavy but otherwise clean" reads as candidate breakpoint evidence

### Paired-end-only evidence is fragile on modern libraries

[Cameron et al., 2019](https://www.nature.com/articles/s41467-019-11146-4) is still one of the clearest benchmark papers here. Their simulations show:

- paired-end-only methods lose power when fragments become short relative to read length
- overlapping mates can sharply reduce PE-only sensitivity
- split-read and assembly-aware methods are much better for small events and breakpoint resolution

For a collector, this argues against building an architecture that assumes discordant pairs are the primary signal and everything else is secondary.

### Read depth is powerful but coarse

Read depth is excellent for dosage but remains weak for:

- balanced events
- precise breakpoint placement
- complex rearrangements in unevenly mappable sequence

That limitation was already clear in [Abyzov et al., 2011](https://pubmed.ncbi.nlm.nih.gov/21324876/) and still holds.

### Population-scale short-read catalogs are useful but incomplete

[Collins et al., 2020](https://www.nature.com/articles/s41586-020-2287-8) is a good large-scale reminder that short-read WGS can recover many medically interpretable SVs at scale, but remains systematically limited for repeat-mediated SVs and small insertions. Their discussion explicitly notes that short-read WGS is blind to a disproportionate fraction of repeat-mediated SVs and small insertions compared with long-read methods.

That matters when designing signal collection:

- absence of split-read evidence is often a property of the locus, not necessarily of the event
- insertion evidence should be collected aggressively from clipped and one-end-anchored reads
- repeat annotations should be attached to all signal objects early

### Orthogonal copy-number consistency can reveal missed large events

Although cancer-focused, [Raimondi et al., 2023](https://pubmed.ncbi.nlm.nih.gov/37945902/) is worth reading because it emphasizes another signal family: local **copy-number mass-balance violations** or "loose ends." That is beyond ordinary PE/SR/RD extraction, but it is still fundamentally a signal-layer idea rather than a caller-layer idea. It is a useful reminder that once copy number is segmented, graph consistency itself becomes evidence for unresolved breakpoints.

### Somatic and mosaic samples push the signal layer into the low-count regime

For somatic SVs, especially subclonal or mosaic events, the main issue is often not that the signal class is absent, but that the number of supporting fragments is extremely small.

[The 2021 review on somatic SV detection from short-read NGS](https://academic.oup.com/bib/article-abstract/22/3/bbaa056/5831479) notes that increasing tumor sequencing coverage strongly improves somatic SV sensitivity at low VAF. [The 2025 ultra-low benchmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC12458932/) goes further: at ultra-low allele fractions, the best short-read callers had much lower average recall than the best long-read callers, showing that low-VAF SV detection remains a major short-read limitation.

This matters especially for insertion-like events. [GRIDSS2, 2021](https://doi.org/10.1186/s13059-021-02423-x) shows that single breakends are essential in somatic genomes because one side of a breakpoint may be non-reference or unplaceable in repeats. It also explicitly tracks **unique fragment counts** to avoid double-counting evidence from the same molecule. That is a signal-layer lesson, not just a caller detail.

[RetroNet, 2025](https://doi.org/10.1038/s41467-025-64237-w) is a somatic mobile-element insertion paper, but it is useful here because it demonstrates the same extraction problem in the low-tAF regime: with 200x Illumina WGS and simulated 1% tissue allele fraction, low-support insertion evidence can still be real, and some true somatic MEIs in tumor/cfDNA data fell below the default support thresholds of standard short-read MEI callers.

For signal collection, the implications are:

- preserve evidence with as few as one or two **unique fragments**
- store tumor and normal evidence counts separately
- do not collapse single-breakend or clip-only evidence just because it does not yet form a high-confidence two-sided breakpoint
- count fragments, not reads, whenever possible
- retain reference-supporting counts as well as variant-supporting counts

### Cohort-aware discovery changes what counts as useful signal

Once discovery is done across many samples, the value of weak evidence changes.

If one sample has strong evidence for a breakpoint or insertion, then in other samples you are no longer asking "is there enough evidence here for de novo discovery?" You are asking the much easier question: **is there any compatible evidence near this candidate, and if not, is the locus actually callable?**

This is especially important for insertions:

- the same insertion may land with slightly different local alignments across samples
- one sample may yield a good local assembly while another only has a few clips or one-end-anchored reads
- in repetitive sequence, absence of ordinary split reads in one sample does not mean absence of the event

Population-scale insertion methods such as [PopIns, 2016](https://doi.org/10.1093/bioinformatics/btv273) and [Pamir, 2017](https://doi.org/10.1093/bioinformatics/btx254) make this point operationally: aggregating evidence across individuals helps recover insertion sequence and improves downstream genotyping. Large short-read catalogs such as [Collins et al., 2020](https://www.nature.com/articles/s41586-020-2287-8) make the same broader point for SVs at scale.

For signal collection, the implications are:

- preserve subthreshold but typed evidence, not just high-confidence discovery evidence
- store sample identity on every signal object
- make signals queryable by **anchor window** and not only by exact breakpoint
- for insertion-like evidence, preserve some notion of **sequence similarity** or repeat/TE class, not just genomic position
- keep reference-support and local callability information, because "no variant evidence" is only informative if the region was actually interrogable

## Practical Design Recommendations For A Signal Collector

For the full caller, the following are possible artifacts rather than a required
initial file set. Persist them only for demonstrated reuse/query needs, and
collect reference fragments through targeted follow-up or an explicit ordinary-read
cache rather than assuming sparse alt records already contain them:

- an empirical library model: read length, fragment-size distribution, expected orientation, duplicate fraction
- a CIGAR-indel observation stream and discordant-pair summaries with typed classes
- a split/supplementary alignment table
- a soft-clip table with clipped sequence length and side
- a one-end-anchored / unmapped-mate table
- one-sided candidate output derived from clips/OEA, without a redundant raw `be` table
- an optional local-assembly contig table for insertion candidates
- a depth track with GC and low-mappability annotations
- optional "candidate hidden split read" records for mismatch-heavy but non-clipped reads in repetitive sequence
- repeat / TE-consensus annotations and simple insertion-hallmark fields such as polyA, target-site-duplication, and repeat-unit summaries when recoverable
- per-sample unique-fragment and reference-support counts for somatic use
- stable sample identifiers and enough metadata to support later cohort-level re-query
- anchor-window and sequence-class fields that let one sample's strong event seed lookup in other samples
- optional cohort candidate and per-sample support summaries, even if final calling and genotyping happen later

The main mistake to avoid is throwing away borderline evidence too early. Recent work argues that what looked like alignment noise in repetitive sequence can be real SV signal.

## Papers Worth Reading First

### Fundamentals

- [Korbel et al., 2007. Paired-end mapping reveals extensive structural variation in the human genome. Science.](https://doi.org/10.1126/science.1149504)
- [Chen et al., 2009. BreakDancer: an algorithm for high-resolution mapping of genomic structural variation. Nature Methods.](https://doi.org/10.1038/nmeth.1363)
- [Ye et al., 2009. Pindel: a pattern growth approach to detect break points of large deletions and medium sized insertions from paired-end short reads. Bioinformatics.](https://academic.oup.com/bioinformatics/article/25/21/2865/2112044)
- [Zhang et al., 2011. Identification of genomic indels and structural variations using split reads. BMC Genomics.](https://pubmed.ncbi.nlm.nih.gov/21787423/)
- [Abyzov et al., 2011. CNVnator: an approach to discover, genotype, and characterize typical and atypical CNVs from family and population genome sequencing. Genome Research.](https://pubmed.ncbi.nlm.nih.gov/21324876/)
- [Layer et al., 2014. LUMPY: a probabilistic framework for structural variant discovery. Genome Biology.](https://genomebiology.biomedcentral.com/articles/10.1186/gb-2014-15-6-r84)

### Recent and Still Useful

- [Cameron et al., 2019. Comprehensive evaluation and characterisation of short read general-purpose structural variant calling software. Nature Communications.](https://www.nature.com/articles/s41467-019-11146-4)
- [Collins et al., 2020. A structural variation reference for medical and population genetics. Nature.](https://www.nature.com/articles/s41586-020-2287-8)
- [Towards a better understanding of the low recall of insertion variants with short-read based variant callers, 2020. BMC Genomics.](https://doi.org/10.1186/s12864-020-07125-5)
- [Chu et al., 2021. Comprehensive identification of transposable element insertions using multiple sequencing technologies. Nature Communications.](https://doi.org/10.1038/s41467-021-24041-8)
- [Cameron et al., 2021. GRIDSS2: comprehensive characterisation of somatic structural variation using single breakend variants and structural variant phasing. Genome Biology.](https://doi.org/10.1186/s13059-021-02423-x)
- [STRling: a k-mer counting approach that detects short tandem repeat expansions at known and novel loci, 2022. Genome Biology.](https://doi.org/10.1186/s13059-022-02826-4)
- [Rajaby et al., 2023. INSurVeyor: improving insertion calling from short read sequencing data. Nature Communications.](https://doi.org/10.1038/s41467-023-38870-2)
- [Raimondi et al., 2023. Most large structural variants in cancer genomes can be detected without long reads. Nature Communications.](https://pubmed.ncbi.nlm.nih.gov/37945902/)
- [SurVIndel2, 2024. Improving copy number variant calling from next-generation sequencing using hidden split reads. Nature Communications.](https://doi.org/10.1038/s41467-024-53087-7)
- [Comprehensive benchmarking of somatic structural variant detection at ultra-low allele fractions, 2025.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12458932/)
- [Tan et al., 2025. Image-based DNA sequencing encoding for detecting low-mosaicism somatic mobile element insertions. Nature Communications.](https://doi.org/10.1038/s41467-025-64237-w)

### Insertion-Focused Classics

- [Hajirasouliha et al., 2010. Detection and characterization of novel sequence insertions using paired-end next-generation sequencing. Bioinformatics.](https://academic.oup.com/bioinformatics/article/26/10/1277/194099)
- [Kehr et al., 2016. PopIns: population-scale detection of novel sequence insertions. Bioinformatics.](https://doi.org/10.1093/bioinformatics/btv273)
- [Kavak et al., 2017. Discovery and genotyping of novel sequence insertions in many sequenced individuals. Bioinformatics.](https://doi.org/10.1093/bioinformatics/btx254)
- [Cameron et al., 2017. GRIDSS: sensitive and specific genomic rearrangement detection using positional de Bruijn graph assembly. Genome Research.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5741059/)
- [Wala et al., 2018. SvABA: genome-wide detection of structural variants and indels by local assembly. Genome Research.](https://genome.cshlp.org/content/28/4/581.long)

## GitHub Repositories Worth Inspecting

These are useful mainly because they show what mature tools actually extract from BAM/CRAM:

- [GregoryFaust/samblaster](https://github.com/GregoryFaust/samblaster): streaming extraction of discordant and split alignments.
- [arq5x/lumpy-sv](https://github.com/arq5x/lumpy-sv): practical paired-end plus split-read evidence handling.
- [abyzovlab/CNVnator](https://github.com/abyzovlab/CNVnator): read-depth collection, GC correction, `q0`, and masking ideas.
- [talkowski-lab/gnomad-sv-pipeline](https://github.com/talkowski-lab/gnomad-sv-pipeline): large-scale short-read SV production pipeline using multiple evidence streams.

## Implications For The Full Caller

For short reads, the signal layer is still:

- **discordant fragments** for coarse breakpoint localization
- **split/clipped reads** for junction-level evidence
- **depth** for dosage
- **one-end-anchored, single-breakend, and mismatch-heavy reads** for insertion-like and repeat-masked events
- **local breakend assembly and repeat/TE-content summaries** for the insertions that ordinary alignments do not represent cleanly
- **per-sample support and callability metadata** so strong evidence in one sample can be tested efficiently in the rest of the cohort

The recent literature changes the emphasis more than the categories. The big updates are:

- a lot of real SV evidence in repeats is present but **not emitted as clean split reads**
- insertions are dramatically underdetected unless you preserve clips, one-ended pairs, single breakends, and sequence payloads
- in somatic or mosaic samples, the signal layer has to operate in a **low-fragment-count regime**
- in cohort workflows, low-level evidence that is useless for de novo discovery may still be extremely valuable for candidate follow-up and genotyping

If you are starting a new collector, preserving that borderline insertion and low-count evidence is probably the most important design choice.
