//! `sv-caller call`: one scan of a coordinate-sorted BAM to a VCF.

use std::fs::File;
use std::io::{BufReader, BufWriter};
use std::path::PathBuf;
use std::time::Instant;

use clap::{Parser, Subcommand};
use sv_caller::bam::{BamScan, MATE_TAG_EARLY_CHECK, MateTagCoverage};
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
        /// Minimum fragment-span log likelihood ratio for repeat alleles; 0 is permissive.
        #[arg(long, default_value_t = 10.8, value_parser = finite_f64, allow_hyphen_values = true)]
        repeat_span_min_llr: f64,
        /// Enable experimental repeat-copy allele discovery.
        #[arg(long, conflicts_with = "no_repeat_expansion")]
        repeat_expansion: bool,
        /// Disable proposing repeat-copy alleles.
        #[arg(long, conflicts_with = "repeat_expansion")]
        no_repeat_expansion: bool,
        /// Reject assembly contigs whose graph walk encountered a loop.
        #[arg(long, conflicts_with = "allow_looped_contigs")]
        reject_looped_contigs: bool,
        /// Use the default behavior, allowing looped assembly contigs.
        #[arg(long, conflicts_with = "reject_looped_contigs")]
        allow_looped_contigs: bool,
        /// Use multi-context assembly (the default).
        #[arg(long, conflicts_with = "fixed_k_only")]
        multi_context: bool,
        /// Use only the original independent fixed-k assembly passes.
        #[arg(long, conflicts_with = "multi_context")]
        fixed_k_only: bool,
        /// Offer assembly carrier/background haplotypes to the final read-balance test.
        #[arg(long)]
        assembly_background_balance: bool,
        /// Retain graph alleles for independent local read/genotype testing.
        #[arg(long)]
        retain_graph_alleles: bool,
        /// Require orthogonal support for long, mostly deleted replacement intervals.
        #[arg(long)]
        require_deletion_support: bool,
        /// Require independent repeated payload at both unknown-insertion clip flanks.
        #[arg(long)]
        validate_unknown_insertions: bool,
        /// Require genotype allele confidence to meet the existing site confidence threshold.
        #[arg(long)]
        require_allele_confidence: bool,
        /// Also write every candidate, including unresolved ones, to this TSV.
        #[arg(long)]
        candidates: Option<PathBuf>,
    },
}

fn finite_f64(text: &str) -> Result<f64, String> {
    let value: f64 = text
        .parse()
        .map_err(|_| "expected a finite number".to_owned())?;
    value
        .is_finite()
        .then_some(value)
        .ok_or_else(|| "expected a finite number".to_owned())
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
        repeat_span_min_llr,
        repeat_expansion,
        no_repeat_expansion,
        reject_looped_contigs,
        allow_looped_contigs,
        multi_context: _,
        fixed_k_only,
        assembly_background_balance,
        retain_graph_alleles,
        require_deletion_support,
        validate_unknown_insertions,
        require_allele_confidence,
    } = Cli::parse().command;
    let start = Instant::now();
    let config = Config {
        min_sv_len,
        expand_repeats: repeat_expansion && !no_repeat_expansion,
        asm_reject_looped: reject_looped_contigs && !allow_looped_contigs,
        asm_multi_context: !fixed_k_only,
        asm_balance_background: assembly_background_balance,
        asm_retain_graph: retain_graph_alleles,
        deletion_support_check: require_deletion_support,
        validate_unknown_insertions,
        require_allele_confidence,
        expand_min_span_log_likelihood: repeat_span_min_llr,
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
    let mut mate_tags = MateTagCoverage::default();
    scan.for_each(|a| {
        mate_tags.observe(&a);
        if mate_tags.eligible == MATE_TAG_EARLY_CHECK {
            mate_tags.check()?;
        }
        extractor.push(&a);
        n += 1;
        if n.is_multiple_of(5_000_000) {
            eprintln!("[{:>7.1}s] {n} records", start.elapsed().as_secs_f64());
        }
        Ok(())
    })?;
    mate_tags.check()?;
    eprintln!(
        "[{:>7.1}s] scanned {n} records, clustering; of {} reads with mapped mates, {} have MQ and {} have MC",
        start.elapsed().as_secs_f64(),
        mate_tags.eligible,
        mate_tags.mq,
        mate_tags.mc,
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

#[cfg(test)]
mod tests {
    use super::*;

    fn parse_repeat_flags(flags: &[&str]) -> Result<Cli, clap::Error> {
        let mut args = vec![
            "sv-caller",
            "call",
            "--bam",
            "unused.bam",
            "--reference",
            "unused.fa",
            "--out",
            "unused.vcf",
            "--insert-median",
            "350",
            "--insert-sigma",
            "50",
        ];
        args.extend_from_slice(flags);
        Cli::try_parse_from(args)
    }

    #[test]
    fn looped_contigs_are_allowed_by_default_and_switches_conflict() {
        let Command::Call {
            reject_looped_contigs,
            allow_looped_contigs,
            ..
        } = parse_repeat_flags(&[]).unwrap().command;
        assert!(!reject_looped_contigs && !allow_looped_contigs);
        let Command::Call {
            reject_looped_contigs,
            ..
        } = parse_repeat_flags(&["--reject-looped-contigs"])
            .unwrap()
            .command;
        assert!(reject_looped_contigs);
        assert!(
            parse_repeat_flags(&["--reject-looped-contigs", "--allow-looped-contigs"]).is_err()
        );
    }

    #[test]
    fn multi_context_is_default_and_fixed_k_switch_conflicts_with_opt_in() {
        assert!(Config::default().asm_multi_context);
        let Command::Call {
            multi_context,
            fixed_k_only,
            ..
        } = parse_repeat_flags(&[]).unwrap().command;
        assert!(!multi_context && !fixed_k_only);
        let Command::Call {
            multi_context,
            fixed_k_only,
            ..
        } = parse_repeat_flags(&["--multi-context"]).unwrap().command;
        assert!(multi_context && !fixed_k_only);
        let Command::Call { fixed_k_only, .. } =
            parse_repeat_flags(&["--fixed-k-only"]).unwrap().command;
        assert!(fixed_k_only);
        assert!(parse_repeat_flags(&["--multi-context", "--fixed-k-only"]).is_err());
    }

    #[test]
    fn repeat_threshold_defaults_and_finite_negative_overrides_parse() {
        let Command::Call {
            repeat_span_min_llr,
            no_repeat_expansion,
            ..
        } = parse_repeat_flags(&[]).unwrap().command;
        assert_eq!(repeat_span_min_llr, 10.8);
        assert!(!no_repeat_expansion);
        let Command::Call {
            repeat_span_min_llr,
            no_repeat_expansion,
            ..
        } = parse_repeat_flags(&["--repeat-span-min-llr", "-2.5", "--no-repeat-expansion"])
            .unwrap()
            .command;
        assert_eq!(repeat_span_min_llr, -2.5);
        assert!(no_repeat_expansion);
        for invalid in ["NaN", "inf", "-inf"] {
            assert!(parse_repeat_flags(&["--repeat-span-min-llr", invalid]).is_err());
        }
    }
    #[test]
    fn repeat_discovery_is_opt_in_and_conflicting_switches_are_rejected() {
        for flags in [vec![], vec!["--repeat-span-min-llr", "0"]] {
            let Command::Call {
                repeat_expansion, ..
            } = parse_repeat_flags(&flags).unwrap().command;
            assert!(!repeat_expansion);
        }
        let Command::Call {
            repeat_expansion,
            no_repeat_expansion,
            ..
        } = parse_repeat_flags(&["--repeat-expansion"]).unwrap().command;
        assert!(repeat_expansion);
        assert!(!no_repeat_expansion);
        assert!(parse_repeat_flags(&["--repeat-expansion", "--no-repeat-expansion"]).is_err());
    }
}
