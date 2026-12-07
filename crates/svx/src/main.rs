//! svx: a standalone short-read structural variant caller using tiled multi-k local assembly.

mod aln;
mod assemble;
mod call;
mod contig;
mod early;
mod fasta;
mod filter;
mod mei;
mod normal;
mod rearr;
mod scan;
mod seq;
mod vcf;
mod verify;

use std::path::PathBuf;

use clap::{Parser, Subcommand};

#[derive(Parser)]
#[command(name = "svx", about = "Short-read structural variant caller")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Call germline or somatic SVs from a coordinate-sorted, indexed BAM or CRAM.
    ///
    /// Depth caps: local assembly skips tiles above `min(max(6 * contig_median_depth, 200x), MAX_TILE_DEPTH)`
    /// (default `MAX_TILE_DEPTH = 2000x`; override at compile time with `SVX_MAX_DEPTH=<N>`).
    /// Contigs whose sampled median depth exceeds `MAX_TILE_DEPTH` (e.g. mitochondrial or high-copy
    /// viral contigs) are deterministically fragment-hash downsampled to ~500x before scanning so
    /// mates stay paired and runtime stays bounded.
    Call {
        /// Coordinate-sorted, indexed BAM (.bai) or CRAM (.crai); tumor alignment in somatic mode.
        #[arg(long)]
        bam: PathBuf,
        /// Indexed reference FASTA (.fai required).
        #[arg(long)]
        reference: PathBuf,
        /// Output VCF path.
        #[arg(long)]
        out: PathBuf,
        /// Optional contig or 1-based region (e.g. chr20 or chr20:1-5000000).
        /// Omit to process all contigs with reads in the BAM.
        #[arg(long)]
        region: Option<String>,
        /// Sample name written to the VCF header.
        #[arg(long, default_value = "SAMPLE")]
        sample: String,
        /// Worker threads (parallelized across 500 kb genomic chunks).
        #[arg(long, default_value_t = 8)]
        threads: usize,
        /// Median insert size (0 = auto-estimate from BAM).
        #[arg(long, default_value_t = 0.0)]
        insert_median: f64,
        /// Insert size standard deviation (0 = auto-estimate from BAM).
        #[arg(long, default_value_t = 0.0)]
        insert_sigma: f64,
        /// Read length in bp (0 = auto-estimate from BAM).
        #[arg(long, default_value_t = 0)]
        read_length: i64,
        /// Minimum SV length in bp.
        #[arg(long, default_value_t = 50)]
        min_len: i64,
        /// Minimum supporting fragments (default: 3 germline, 4 somatic).
        #[arg(long)]
        min_support: Option<usize>,
        /// Minimum allele fraction (default: 0.25 germline, 0.03 somatic).
        #[arg(long)]
        min_allele_fraction: Option<f64>,
        /// Depth-scaled support fraction (default: 0.15 germline, 0.0 somatic).
        #[arg(long)]
        min_support_fraction: Option<f64>,
        /// Depth-scaled bridge fraction (default: 0.10 germline, 0.0 somatic).
        #[arg(long)]
        min_bridge_fraction: Option<f64>,
        /// Log-likelihood prior penalty per non-reference haplotype.
        #[arg(long, default_value_t = 10.0)]
        hap_prior: f64,
        /// Mismapping probability floor for read-likelihood scoring.
        #[arg(long, default_value_t = 0.000001)]
        mismap: f64,
        /// Somatic / low-VAF calling mode (mixture-VAF likelihood, GLRT genotyping, no diploid depth-drop filter).
        #[arg(long)]
        somatic: bool,
        /// Optional matched normal BAM or CRAM for tumor-normal somatic filtering (implies --somatic).
        #[arg(long)]
        normal_bam: Option<PathBuf>,
        /// Custom FASTA of mobile-element consensus sequences for clip-based MEI calling.
        /// Defaults to the built-in human library (AluY, L1, SVA, HERVK from Dfam).
        #[arg(long)]
        mei_library: Option<PathBuf>,
        /// Disable mobile-element insertion calling (e.g. for non-human genomes without a custom library).
        #[arg(long)]
        no_mei: bool,
        /// Emit mobile-element insertions symbolically as <INS> (with SVLEN, except SVA) instead of consensus sequence.
        #[arg(long)]
        mei_symbolic: bool,
        /// Assemble every tile unconditionally, skipping the activity pre-check.
        #[arg(long)]
        all_tiles: bool,
        /// Disable unknown-length <INS> calls from verified opposing assembled overhangs.
        #[arg(long)]
        no_unknown_ins: bool,
    },
}

fn main() -> std::io::Result<()> {
    match Cli::parse().command {
        Command::Call {
            bam,
            reference,
            out,
            region,
            sample,
            threads,
            insert_median,
            insert_sigma,
            read_length,
            min_len,
            min_support,
            min_allele_fraction,
            min_support_fraction,
            min_bridge_fraction,
            hap_prior,
            mismap,
            somatic,
            normal_bam,
            mei_library,
            no_mei,
            mei_symbolic,
            all_tiles,
            no_unknown_ins,
        } => {
            let somatic = somatic || normal_bam.is_some();
            early::run(early::EarlyConfig {
                bam,
                normal_bam,
                reference,
                out,
                region,
                sample,
                threads,
                insert_median,
                insert_sigma,
                insert_cdf: Vec::new(),
                read_length,
                min_len,
                min_support: min_support.unwrap_or(if somatic { 4 } else { 3 }),
                min_allele_fraction: min_allele_fraction.unwrap_or(if somatic { 0.03 } else { 0.25 }),
                min_support_fraction: min_support_fraction.unwrap_or(if somatic { 0.0 } else { 0.15 }),
                min_bridge_fraction: min_bridge_fraction.unwrap_or(if somatic { 0.0 } else { 0.10 }),
                hap_prior,
                mismap,
                somatic,
                mei_library,
                no_mei,
                mei_symbolic,
                all_tiles,
                emit_unknown_ins: !no_unknown_ins,
            })
        }
    }
}
