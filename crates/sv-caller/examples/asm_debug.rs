//! Show what local assembly finds in a BAM: regions, contigs, and alleles.
//! usage: asm_debug READS.bam REF.fa

use sv_caller::assemble::{ContigAligner, active_regions, assemble};
use sv_caller::bam::read_bam;
use sv_caller::{Config, Extractor, Fasta, Library, RefSource};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let (contigs, records) = read_bam(std::fs::File::open(&args[1])?)?;
    let reference = Fasta::open(&args[2])?;
    let config = Config::default();
    let library = Library {
        median: 352.5,
        sigma: 49.6,
        read_len: 150,
    };
    let mut x = Extractor::new(&config, &library, &contigs);
    for r in &records {
        x.push(r);
    }
    let e = x.finish();
    println!("{} retained, {} rescued", e.reads.len(), e.rescued.len());
    let mut aligner = ContigAligner::new(config.asm_max_score);
    for g in active_regions(&e, &config, &library) {
        let name = &contigs[g.tid as usize].0;
        println!(
            "region {}-{} reads {} rescued {}",
            g.start,
            g.end,
            g.reads.len(),
            g.rescued.len()
        );
        let sequence_storage = g.seqs(&e);
        let seqs: Vec<&[u8]> = sequence_storage.iter().map(|s| s.as_ref()).collect();
        let lo = (g.start - config.asm_pad).max(0);
        let w = reference.fetch(name, lo as u64, (g.end + config.asm_pad) as u64)?;
        for &k in &config.asm_kmers {
            for c in assemble(
                &seqs,
                k,
                config.asm_min_kmer_count,
                config.asm_max_contigs,
                config.asm_max_contig,
            ) {
                let v = aligner.variants(
                    &c.seq,
                    &w,
                    i64::from(config.min_sv_len),
                    config.asm_min_anchor,
                    config.asm_merge_gap,
                );
                let small = aligner.variants(&c.seq, &w, 1, 0, 0);
                println!(
                    "  k{k} len {} looped {} events {:?} all {:?}",
                    c.seq.len(),
                    c.looped,
                    v.iter()
                        .map(|x| (lo + x.start, lo + x.end, x.alt.len()))
                        .collect::<Vec<_>>(),
                    small
                        .iter()
                        .map(|x| (lo + x.start, x.end - x.start, x.alt.len()))
                        .take(8)
                        .collect::<Vec<_>>()
                );
            }
        }
    }
    let calls = sv_caller::calling::call_evidence(e, &contigs, &reference, &config, &library)?;
    for c in calls.candidates {
        println!(
            "candidate {:?} {}-{} len {:?} support {} fit {:?} filters {:?}",
            c.kind,
            c.start,
            c.end,
            c.inserted,
            c.fragments.len(),
            c.alt_support,
            c.filters
        );
    }
    Ok(())
}
