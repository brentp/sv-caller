//! Whether the anchored search reaches a known allele, and where it ranks it.
//! usage: path_debug REF.fa CONTIG TRUTH.tsv, with lines of: id bam start end alt outcome
//! Analysis only: this reads truth, and production code must not.

use std::time::Instant;

use sv_caller::assemble::{
    LocusFit, active_regions, assemble_longest_context, path_params, scored_paths,
};
use sv_caller::bam::read_bam;
use sv_caller::paths::trace_known;
use sv_caller::pool::PoolIndex;
use sv_caller::{Config, Extractor, Fasta, Library, RefSource};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let reference = Fasta::open(&args[1])?;
    let contig = &args[2];
    let config = Config::default();
    let library = Library {
        median: 352.5,
        sigma: 49.6,
        read_len: 150,
    };
    for line in std::fs::read_to_string(&args[3])?.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (id, bam, start, end, alt, outcome) = (
            f[0],
            f[1],
            f[2].parse::<i64>()?,
            f[3].parse::<i64>()?,
            f[4],
            f[5],
        );
        let net = alt.len() as i64 - (end - start);
        let (contigs, records) = read_bam(std::fs::File::open(bam)?)?;
        let mut x = Extractor::new(&config, &library, &contigs);
        for r in &records {
            x.push(r);
        }
        let e = x.finish();
        let pool = PoolIndex::new(&e.pool, config.asm_pool_max_kmer_reads);
        let mut printed = false;
        for g in active_regions(&e, &config, &library) {
            if g.end + 1000 < start || g.start - 1000 > end {
                continue;
            }
            printed = true;
            let lo = (g.start - config.asm_pad).max(0);
            let hi = g.end + config.asm_pad;
            let w = reference.fetch(contig, lo as u64, hi as u64)?;
            let seqs = g.seqs(&e);
            let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_ref()).collect();
            let seeds = assemble_longest_context(
                &refs,
                &config.asm_kmers,
                config.asm_min_kmer_count,
                config.asm_max_contigs,
                config.asm_max_contig,
            );
            let recruited = pool.recruit(
                seeds.iter().map(|c| c.seq.as_slice()),
                &w,
                config.asm_pool_max_reads,
            );
            let nearby = reference.fetch(contig, (lo - 2000).max(0) as u64, (hi + 2000) as u64)?;
            let t = Instant::now();
            let scored = scored_paths(&g, &e, &w, &nearby, lo, &recruited, &config, &library);
            let ms = t.elapsed().as_millis();
            let truth = (start >= lo && end <= hi).then(|| {
                let mut h = w[..(start - lo) as usize].to_vec();
                h.extend_from_slice(alt.as_bytes());
                h.extend_from_slice(&w[(end - lo) as usize..]);
                h
            });
            let rank = truth
                .as_ref()
                .and_then(|h| scored.iter().position(|s| &s.path.haplotype(&w) == h));
            let by_cost = rank.map(|r| {
                scored
                    .iter()
                    .filter(|s| s.path.cost < scored[r].path.cost)
                    .count()
            });
            let trace = truth.as_ref().map_or("outside".to_owned(), |h| {
                let mut input = refs.clone();
                let have: std::collections::HashSet<&[u8]> = refs.iter().copied().collect();
                input.extend(
                    recruited
                        .iter()
                        .map(|(_, s)| s.as_slice())
                        .filter(|s| !have.contains(s)),
                );
                let signal = sv_caller::paths::unexplained(&input, &w, config.fit_max_mismatch);
                trace_known(
                    &input,
                    Some(&signal),
                    &w,
                    ((g.start - lo) as usize, (g.end - lo) as usize),
                    h,
                    (start - lo) as usize,
                    &path_params(&config, &library),
                )
            });
            let truth_ll = (start >= lo && end <= hi).then(|| {
                let held = g.seqs_by_fragment(&e);
                let local = held.len() - g.seqs_from_alternatives(&e);
                let mut placed: Vec<(u32, &[u8])> = held[..local]
                    .iter()
                    .map(|(f, s)| (*f, s.as_ref()))
                    .collect();
                placed.extend(recruited.iter().map(|(f, s)| (*f, s.as_slice())));
                let fit = LocusFit::new(&placed, &w, &library);
                fit.allele((start - lo) as usize, (end - lo) as usize, alt.as_bytes())
                    .likelihood
                    - fit.reference()
            });
            let top: Vec<String> = scored
                .iter()
                .take(5)
                .map(|s| {
                    format!(
                        "{:+}@{}:c{}:ll{:.1}",
                        s.path.change(),
                        lo + s.path.start as i64 - start,
                        s.path.cost,
                        s.likelihood - s.reference
                    )
                })
                .collect();
            println!(
                "{id}\t{outcome}\t{net}\tregion={}\treads={}\trec={}\tn={}\trank={:?}\tcost_rank={:?}\tms={ms}\t{}\ttruth_ll={truth_ll:.1?}\t{trace}",
                g.end - g.start,
                refs.len(),
                recruited.len(),
                scored.len(),
                rank,
                by_cost,
                top.join(" ")
            );
        }
        if !printed {
            println!("{id}\t{outcome}\t{net}\tno_region");
        }
    }
    Ok(())
}
