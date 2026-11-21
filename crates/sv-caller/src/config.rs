//! Tunable defaults. Each is a general property of the method, never of a site.

/// A library's insert-size model. Supplied in Milestone 1; bootstrapped later.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Library {
    pub median: f64,
    pub sigma: f64,
    pub read_len: u32,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Config {
    /// Smallest size change reported, in bases.
    pub min_sv_len: u32,
    /// Smallest MAPQ for an anchor to count as evidence.
    pub min_mapq: u8,
    /// Smallest aligned length beside a CIGAR indel, or of a split segment.
    pub min_flank: u32,
    /// Smallest terminal soft clip retained.
    pub min_clip: u32,
    /// Discordant-pair threshold, in robust standard deviations above the median.
    pub pe_z: f64,
    /// Two precise breakpoints within this distance can be one allele.
    pub cluster_radius: u64,
    /// Bases of a clip consensus that must match exactly to place it.
    pub realign_seed: u32,
    /// How far from a breakpoint to search for a clip's far side.
    pub realign_window: u32,
    /// Largest mismatch fraction for a clip placement.
    pub realign_max_mismatch: f64,
    /// Opposing clips can be the two sides of an insertion if they are within this many
    /// read lengths. An aligner extends each flank into the insert while bases happen
    /// to match, so the sides can overrun each other, by at most about a read.
    pub insertion_pair_reads: f64,
    /// Smallest overlap to join the two sides of an insertion.
    pub insertion_min_overlap: u32,
    /// Require independently repeated clip payload on each flank of unknown insertions.
    pub validate_unknown_insertions: bool,
    /// How far an aligner can extend a read past a junction before clipping it. A
    /// pair's inner edge can overrun a true breakpoint by about this much.
    pub pair_overrun: i64,
    /// Same-type candidates this close are treated as one event, in units of the
    /// median fragment length. One read length of evidence can only place a breakpoint
    /// so well in a repeat, and a sample rarely has two such events this close.
    pub locus_window: f64,
    /// Largest mismatch fraction for a whole read to fit an allele.
    pub fit_max_mismatch: f64,
    /// Bases a read must have on each side of a junction to test it.
    pub fit_min_overhang: u32,
    /// Test candidates by aligning reads to their alleles with WFA, which tolerates
    /// gaps, rather than the ungapped fit.
    pub score_alleles: bool,
    /// How much better a read must score on an allele than on the reference to support
    /// it. Two mismatches, so a single sequencing error cannot decide.
    pub alt_margin: i32,
    /// Scores at or above this mean a read does not fit a contig at all.
    pub max_read_score: i32,
    /// Longest duplicated sequence turned into an allele.
    pub max_allele_seq: i64,
    /// Longest repeat unit looked for when deciding whether candidates share a repeat.
    pub max_repeat_period: usize,
    /// Longest span between candidates tested for sharing a repeat.
    pub max_repeat_span: i64,
    /// Identity at the best period for a span to count as repetitive. Ordinary sequence
    /// scores about 0.3, while loose low-complexity repeats score about 0.6.
    pub min_repeat_identity: f64,
    /// Alleles at one locus with at least this share of the best read support are treated
    /// as equally supported, and the one keeping the most sequence is chosen.
    pub allele_support_fraction: f64,
    /// Fewest fragments spanning a locus, and its repeat, for their lengths to judge a size.
    pub span_min_fragments: usize,
    /// Bases each read must keep in a flank to be placed, for fragment-length evidence.
    pub span_anchor: f64,
    /// A chosen insertion this many log-likelihood units below the likeliest gain reports
    /// an unknown length rather than a size the fragments contradict. 0 is off. Twice the
    /// gap is a likelihood ratio on two free parameters (size and allele fraction), so a
    /// gap `T` has nominal `p = exp(-T / lambda)`, where `lambda` is the inflation of the
    /// median gap over tested calls relative to chi-squared. This is nominal `p = 0.001` at
    /// the development estimate of 1.56. It is not calibrated: `lambda` was 2.64 on another
    /// contig, and fragments inside repeats break the model's assumptions.
    pub span_reject: f64,
    /// Longest net change considered when judging a size by fragment lengths.
    pub span_reach: i64,
    /// A read above this score on REF and every supported local ALT fits none.
    /// 32 admits, for example, a ten-base gap plus a mismatch; 0 disables the test.
    pub unexplained_score: i32,
    /// Minimum fraction of all examined fragments fitting no available haplotype.
    /// This exploratory threshold is not a calibrated genotype likelihood.
    pub unexplained_fraction: f64,
    /// Choose among the alleles at a locus with one diploid likelihood. See `crate::genotype`.
    pub genotype: bool,
    /// Lowest `-10 log10 P(reference homozygote)` for a genotyped allele to pass: Manta's MinGQ.
    pub genotype_min_gq: f64,
    /// Require the reported allele, not only a nonreference locus, to meet that confidence.
    pub require_allele_confidence: bool,
    /// Most alleles scored at one locus, the best-supported first. Pairs grow as its square.
    pub genotype_max_alleles: usize,
    /// Also apply the read-balance test to genotyped alleles.
    pub genotype_read_balance: bool,
    /// Also apply the fragment-span veto to genotyped alleles.
    pub genotype_span_veto: bool,
    /// Assemble reads that disagree with the reference, to find alleles directly.
    pub assemble: bool,
    /// Also assemble with ambiguous reads placed in a locus by `XA` or by MAPQ 0.
    pub asm_recruit_alternatives: bool,
    /// Add a second assembly pass that chooses the longest supported k-mer context
    /// at each extension, falling back to shorter contexts where coverage thins.
    pub asm_multi_context: bool,
    /// Follow the bases an assembly could not place through reads with no reliable place
    /// of their own, wherever they mapped. See `crate::pool`.
    pub asm_pool: bool,
    /// A k-mer in more pool reads than this is a high-copy repeat, and recruits nothing:
    /// following it would gather every copy in the genome rather than this one.
    pub asm_pool_max_kmer_reads: usize,
    /// Most reads recruited at one locus.
    pub asm_pool_max_reads: usize,
    /// Longest contig walked from recruited reads.
    pub asm_pool_max_contig: usize,
    /// Most contigs walked from recruited reads at one locus.
    pub asm_pool_max_contigs: usize,
    /// Most k-mer observations in a walk over recruited reads, which bounds its memory.
    pub asm_pool_max_observations: usize,
    /// Ordinary-length fragments that must cross every base of an allele from recruited
    /// reads. See `crate::pool::bridging_fragments`.
    pub asm_pool_min_bridging: u32,
    /// Also search for whole haplotypes between reference anchors. See `crate::paths`.
    pub asm_paths: bool,
    /// Offer assembly carrier/background pairs to the final read-balance test.
    pub asm_balance_background: bool,
    /// Retain graph alleles for independent local read/genotype testing.
    pub asm_retain_graph: bool,
    /// Reject large claimed deletions contradicted by both depth and fragment evidence.
    pub deletion_support_check: bool,
    /// Most alleles compared by that search at one locus.
    pub asm_paths_max: usize,
    /// Sizes the anchored search and walks pass on from one locus, the likeliest by whole
    /// fragments. Fewer than `genotype_max_alleles`, leaving room for other kinds of evidence.
    pub asm_paths_keep: usize,
    /// Log likelihood a second allele must add to the likeliest, as the other haplotype, to
    /// stay a candidate at its locus. Nominal `p = 0.001` as for `span_reject`, uncalibrated.
    pub asm_paths_second: f64,
    /// Fragments that must agree on a two-part read placement to propose its allele. Those
    /// reads must also look like a real junction; see `hidden_split_alleles`. 0 is off.
    pub asm_hidden_split_frags: usize,
    /// How many fewer mismatches two parts must have than the whole read in one piece.
    pub asm_hidden_split_margin: usize,
    /// Smallest terminal clip that marks a read for assembly. Shorter than `min_clip`,
    /// because an aligner often clips only a few bases of a read crossing a repeat event.
    pub asm_min_clip: u32,
    /// Smallest CIGAR gap that marks a read for assembly.
    pub asm_min_indel: u32,
    /// Fewest substitutions that mark a read for assembly: more than sequencing errors
    /// explain in one read, so its alignment is probably wrong.
    pub asm_min_mismatch: u32,
    /// Fewest fragments with signal for a locus to be assembled.
    pub asm_min_reads: u32,
    /// How far around a read with signal to keep ordinary reads. They carry contigs out
    /// of a repeat and into sequence that fixes where the contig belongs.
    pub asm_context: i64,
    /// Longest locus assembled as one.
    pub asm_max_region: i64,
    /// Reference on each side of a locus to align contigs against.
    pub asm_pad: i64,
    /// K-mer sizes tried. Short ones assemble thin coverage, long ones resolve repeats.
    pub asm_kmers: Vec<usize>,
    /// Fewest reads with a k-mer for it to be part of a contig.
    pub asm_min_kmer_count: u32,
    /// Most contigs from one locus at one k-mer size.
    pub asm_max_contigs: usize,
    /// Longest extension of a contig each way from its seed.
    pub asm_max_contig: usize,
    /// Highest contig alignment score attempted, which bounds time and memory.
    pub asm_max_score: i32,
    /// Fewest aligned contig bases required beyond each side of an event.
    pub asm_min_anchor: usize,
    /// Differences on a contig this close join into one event.
    pub asm_merge_gap: usize,
    /// Reject contigs whose graph walk encountered a cycle (experimental precision profile).
    pub asm_reject_looped: bool,
    /// Propose alleles at reference tandem repeats that differ by whole copies.
    pub expand_repeats: bool,
    /// Longest repeat unit considered for expansion.
    pub expand_max_period: usize,
    /// Reference searched for repeats on each side of a region with signal.
    pub expand_pad: i64,
    /// Longest region with signal handled as one.
    pub expand_max_region: i64,
    /// Lowest identity between neighbouring copies for a repeat to expand.
    pub expand_min_repeat_identity: f64,
    /// Most repeats expanded around one region, longest first.
    pub expand_max_repeats: usize,
    /// Most copy changes tried per sign at one repeat. Beyond this they are thinned.
    pub expand_max_changes: usize,
    /// Most alleles per repeat aligned to reads, those with the most votes.
    pub expand_max_scored: usize,
    /// Bases a read needs on each side of a junction to vote for it.
    pub expand_min_overhang: usize,
    /// Also propose gains of whole copies, not only losses.
    pub expand_gains: bool,
    /// Fewest fragments preferring an expanded allele to propose it.
    pub expand_min_support: u32,
    /// Fewest fragments with signal reads for a region to be searched for expansions.
    pub expand_min_signal: u32,
    /// Share of a read length that some supporting read must reach on each side of an
    /// expanded allele's junction.
    pub expand_min_side: f64,
    /// Minimum fragment-span ALT-vs-REF log likelihood for a repeat candidate to pass.
    /// Candidates below this threshold remain in output with a FILTER annotation.
    pub expand_min_span_log_likelihood: f64,
    /// Fewest outward-facing pairs that must agree with a long tandem duplication's junction.
    /// A junction read and such a pair are separate lines of evidence, and a chimera can make
    /// either. At 30x a heterozygous copy has about fifteen pairs, so few are needed.
    pub dup_min_outward: u32,
    /// Depth across a long tandem duplication, relative to its flanks, that can stand in for
    /// outward-facing pairs. Halfway, on a log scale, from no change to one extra copy in two.
    pub dup_min_depth_ratio: f64,
    /// Depth across a long tandem duplication, relative to its flanks, below which no copy was
    /// added whatever else says so. One extra copy in two gives 1.5; 1.1 leaves room for bias.
    pub dup_flat_depth_ratio: f64,
    /// Fewest unique fragments for a call to pass.
    pub min_support: u32,
    /// Fewest unique fragments for a pair-only candidate to clear LowSupport.
    /// A sequence-supported junction is still needed for the call to pass.
    pub min_pe_only_support: u32,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            min_sv_len: 50,
            min_mapq: 20,
            min_flank: 20,
            min_clip: 12,
            pe_z: 4.0,
            cluster_radius: 10,
            realign_seed: 18,
            realign_window: 10_000,
            realign_max_mismatch: 0.1,
            insertion_pair_reads: 1.0,
            insertion_min_overlap: 15,
            validate_unknown_insertions: false,
            pair_overrun: 30,
            locus_window: 1.0,
            fit_max_mismatch: 0.01,
            fit_min_overhang: 6,
            score_alleles: false,
            alt_margin: 8,
            max_read_score: 150,
            max_allele_seq: 100_000,
            max_repeat_period: 200,
            max_repeat_span: 20_000,
            min_repeat_identity: 0.5,
            allele_support_fraction: 0.8,
            span_min_fragments: 6,
            span_anchor: 30.0,
            span_reject: 10.8,
            span_reach: 1000,
            unexplained_score: 32,
            unexplained_fraction: 0.1,
            genotype: true,
            genotype_min_gq: 20.0,
            require_allele_confidence: false,
            genotype_max_alleles: 7,
            genotype_read_balance: true,
            genotype_span_veto: true,
            assemble: true,
            asm_recruit_alternatives: true,
            asm_multi_context: true,
            asm_pool: true,
            asm_pool_max_kmer_reads: 100,
            asm_pool_max_reads: 4_000,
            asm_pool_max_contig: 40_000,
            asm_pool_max_contigs: 6,
            asm_pool_max_observations: 8_000_000,
            asm_pool_min_bridging: 2,
            asm_paths: true,
            asm_balance_background: false,
            asm_retain_graph: false,
            deletion_support_check: false,
            asm_paths_max: 24,
            asm_paths_keep: 1,
            asm_paths_second: 10.8,
            asm_hidden_split_frags: 2,
            asm_hidden_split_margin: 2,
            asm_min_clip: 5,
            asm_min_indel: 2,
            asm_min_mismatch: 3,
            asm_min_reads: 3,
            asm_context: 300,
            asm_max_region: 5_000,
            asm_pad: 500,
            asm_kmers: vec![31, 41, 51, 61, 71, 81, 91, 101, 111, 121, 131],
            asm_min_kmer_count: 2,
            asm_max_contigs: 3,
            asm_max_contig: 3_000,
            asm_max_score: 4_000,
            asm_min_anchor: 20,
            asm_merge_gap: 30,
            asm_reject_looped: false,
            expand_repeats: false,
            expand_max_period: 300,
            expand_pad: 2_000,
            expand_max_region: 10_000,
            expand_min_repeat_identity: 0.75,
            expand_max_repeats: 4,
            expand_max_changes: 128,
            expand_max_scored: 12,
            expand_min_overhang: 12,
            expand_gains: false,
            expand_min_support: 3,
            expand_min_signal: 3,
            expand_min_side: 1.0 / 3.0,
            expand_min_span_log_likelihood: 10.8,
            dup_min_outward: 2,
            dup_min_depth_ratio: 1.22,
            dup_flat_depth_ratio: 1.1,
            min_support: 2,
            min_pe_only_support: 3,
        }
    }
}
