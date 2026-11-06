//! `sv-caller call`: one scan of a coordinate-sorted BAM to a VCF.

use std::fs::File;
use std::io::{BufReader, BufWriter};
use std::path::PathBuf;
use std::time::Instant;

use clap::{Parser, Subcommand};
use sv_caller::bam::BamScan;
use sv_caller::vcf::{write_candidates, write_vcf};
use sv_caller::{Config, Extractor, Fasta, Library, call_evidence};

#[derive(Parser)]
#[command(
    name = "sv-caller",
    about = "Call structural variants from short reads"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Scan a coordinate-sorted BAM once and write a VCF.
    Call {
        #[arg(long)]
        bam: PathBuf,
        #[arg(long)]
        reference: PathBuf,
        /// Output VCF.
        #[arg(long)]
        out: PathBuf,
        /// Insert-size median. Bootstrap from the BAM arrives in a later milestone.
        #[arg(long)]
        insert_median: f64,
        /// Insert-size robust standard deviation.
        #[arg(long)]
        insert_sigma: f64,
        #[arg(long, default_value_t = 150)]
        read_length: u32,
        #[arg(long, default_value = "SAMPLE")]
        sample: String,
        /// Smallest net variant size to pass (use 20 for a sub-50bp lane).
        #[arg(long, default_value_t = 50, value_parser = clap::value_parser!(u32).range(1..))]
        min_sv_len: u32,
        /// Also write every candidate, including unresolved ones, to this TSV.
        #[arg(long)]
        candidates: Option<PathBuf>,
    },
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let Command::Call {
        bam,
        reference,
        out,
        insert_median,
        insert_sigma,
        read_length,
        sample,
        candidates,
        min_sv_len,
    } = Cli::parse().command;
    let start = Instant::now();
    let config = Config {
        min_sv_len,
        ..Config::default()
    };
    let library = Library {
        median: insert_median,
        sigma: insert_sigma,
        read_len: read_length,
    };
    let reference = Fasta::open(&reference)?;
    let mut scan = BamScan::open(BufReader::new(File::open(&bam)?))?;
    let contigs = scan.contigs.clone();
    let mut extractor = Extractor::new(&config, &library, &contigs);
    let mut n = 0u64;
    scan.for_each(|a| {
        extractor.push(&a);
        n += 1;
        if n.is_multiple_of(5_000_000) {
            eprintln!("[{:>7.1}s] {n} records", start.elapsed().as_secs_f64());
        }
        Ok(())
    })?;
    eprintln!(
        "[{:>7.1}s] scanned {n} records, clustering",
        start.elapsed().as_secs_f64()
    );
    let evidence = extractor.finish();
    eprintln!(
        "[{:>7.1}s] indexed {} assembly reads at {} XA/MAPQ0 placements ({} malformed XA entries)",
        start.elapsed().as_secs_f64(),
        evidence.alternatives.reads.len(),
        evidence.alternatives.hits.len(),
        evidence.diagnostics.malformed_xa,
    );
    let set = call_evidence(evidence, &contigs, &reference, &config, &library)?;
    write_vcf(
        BufWriter::new(File::create(&out)?),
        &contigs,
        &set.calls,
        &reference,
        &sample,
    )?;
    if let Some(path) = candidates {
        write_candidates(BufWriter::new(File::create(path)?), &set, &contigs)?;
    }
    let passed = set.calls.iter().filter(|c| c.is_pass()).count();
    eprintln!(
        "[{:>7.1}s] wrote {} calls ({passed} PASS), {} candidates",
        start.elapsed().as_secs_f64(),
        set.calls.len(),
        set.candidates.len()
    );
    Ok(())
}
