//! svx: an evidence-first short-read SV caller. See docs/svx-design.md.

mod asm;
mod call;
mod fasta;
mod mei;
mod scan;
mod vcf;

use std::fs::File;
use std::io::{BufReader, BufWriter};
use std::path::PathBuf;
use std::time::Instant;

use clap::{Parser, Subcommand};
use noodles_bam as bam;
use rustc_hash::FxHashSet;

use crate::asm::{AsmCounts, AsmParams, Clip, LocusRead, DEFAULT_QUAL};
use crate::call::{Call, CallParams};

#[derive(Parser)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Call SVs from a coordinate-sorted, indexed BAM with MQ tags.
    Call {
        #[arg(long)]
        bam: PathBuf,
        #[arg(long)]
        reference: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long)]
        insert_median: f64,
        #[arg(long)]
        insert_sigma: f64,
        #[arg(long, default_value_t = 150)]
        read_length: i64,
        #[arg(long, default_value = "SAMPLE")]
        sample: String,
        #[arg(long, default_value_t = 2)]
        min_support: usize,
        #[arg(long, default_value_t = 50)]
        min_len: i64,
        #[arg(long, default_value_t = 20)]
        min_gap: u32,
        /// Skip local assembly.
        #[arg(long)]
        no_assembly: bool,
        /// Disable repeat entry/exit read threading (restore v36 assembly).
        #[arg(long)]
        no_read_threads: bool,
        /// Lowest MAPQ of a read used in local assembly.
        #[arg(long, default_value_t = 10)]
        min_read_mapq: u8,
        /// Lowest chance a read comes from somewhere other than its locus. A read's chance is
        /// its MAPQ's, 10^(-MAPQ/10), where that is higher. The default is the chance at
        /// MAPQ 60, the highest MAPQ BWA reports.
        #[arg(long, default_value_t = 0.000001)]
        mismap: f64,
        /// Lowest share of discriminating reads that carry the alternate allele.
        #[arg(long, default_value_t = 0.25)]
        min_allele_fraction: f64,
        /// Support needed as a share of median depth, if above --min-support.
        #[arg(long, default_value_t = 0.15)]
        min_support_fraction: f64,
        /// Closely fitting reads needed over every base of an assembled event, as a share
        /// of median depth.
        #[arg(long, default_value_t = 0.1)]
        min_bridge_fraction: f64,
        /// Log-likelihood cost of each haplotype that is not the reference.
        #[arg(long, default_value_t = 10.0)]
        hap_prior: f64,
        /// FASTA of mobile-element consensus sequences for insertion calls from clips; by
        /// default the built-in human library (Alu, L1, SVA, HERVK from Dfam).
        #[arg(long)]
        mei_library: Option<PathBuf>,
        /// No mobile-element insertion calls, as for a non-human genome without a library.
        #[arg(long)]
        no_mei: bool,
        /// Write mobile-element insertions symbolically, as <INS> with SVLEN.
        #[arg(long)]
        mei_symbolic: bool,
    },
}

/// Shortest soft clip that is aligned to the mobile-element library.
const MEI_MIN_CLIP: u32 = 20;

/// Bases of a read kept beyond its locus window.
const TRIM_MARGIN: i64 = 30;
/// Shortest soft clip at a locus end that is kept as a junction sequence.
const MIN_CLIP: usize = 10;

type Indexed = bam::io::IndexedReader<noodles_bgzf::io::Reader<File>>;

/// Reads over `[start, end)`, in reference orientation. Unmapped mates placed here are
/// turned to face the way an inward pair would.
fn locus_reads(
    reader: &mut Indexed,
    header: &noodles_sam::Header,
    contig: &str,
    start: i64,
    end: i64,
    min_mapq: u8,
    mismap_floor: f64,
) -> std::io::Result<Vec<LocusRead>> {
    let region: noodles_core::Region = format!("{contig}:{}-{}", start.max(0) + 1, end)
        .parse()
        .map_err(|e| std::io::Error::other(format!("{e:?}")))?;
    let mut out = Vec::new();
    for record in reader.query(header, &region)?.records() {
        let record = record?;
        let flags = u16::from(record.flags());
        if flags & (scan::SECONDARY | scan::SUPPLEMENTARY | scan::DUPLICATE | scan::QC_FAIL) != 0 {
            continue;
        }
        // Reads placed with little confidence may come from a paralog, and then build
        // and support paths through its sequence.
        let mut mapq = record.mapping_quality().map_or(255, u8::from);
        if flags & scan::UNMAPPED != 0 {
            let mate_mapq = match record
                .data()
                .get(&noodles_sam::alignment::record::data::field::Tag::MATE_MAPPING_QUALITY)
                .transpose()?
            {
                Some(v) => v.as_int().unwrap_or(0),
                None => 0,
            };
            if flags & scan::MATE_UNMAPPED != 0 || mate_mapq < i64::from(min_mapq) {
                continue;
            }
            // The placed mate's MAPQ is its own, so the mate's stands for this read's.
            mapq = u8::try_from(mate_mapq).unwrap_or(255);
        } else if mapq < min_mapq {
            continue;
        }
        let mut seq: Vec<u8> = record.sequence().iter().collect();
        // Base qualities, which the sequence's trimming and reversal follow. 0xFF is missing.
        let mut qual: Vec<u8> = record
            .quality_scores()
            .iter()
            .map(|q| if q == 0xff { DEFAULT_QUAL } else { q })
            .collect();
        if qual.len() != seq.len() {
            qual = vec![DEFAULT_QUAL; seq.len()];
        }
        let mut clip: Option<Clip> = None;
        if flags & scan::UNMAPPED == 0 {
            // Only the part of the read aligned near the window, so that the sample's
            // variants beyond it neither build paths nor favor a haplotype.
            let Some(pos) = record.alignment_start().transpose()? else { continue };
            let (lo, hi) = (start - TRIM_MARGIN, end + TRIM_MARGIN);
            let mut r = usize::from(pos) as i64 - 1;
            let r0 = r;
            let mut q = 0usize;
            let (mut q_lo, mut q_hi) = (usize::MAX, 0usize);
            let ops: Vec<(u8, usize)> = record
                .cigar()
                .as_bytes()
                .chunks_exact(4)
                .map(|c| {
                    let v = u32::from_le_bytes([c[0], c[1], c[2], c[3]]);
                    (b"MIDNSHP=X"[(v & 0xf) as usize % 9], (v >> 4) as usize)
                })
                .collect();
            let last = ops.len().saturating_sub(1);
            for (i, &(op, len)) in ops.iter().enumerate() {
                match op {
                    b'M' | b'=' | b'X' => {
                        let (a, b) = (r.max(lo), (r + len as i64).min(hi));
                        if a < b {
                            q_lo = q_lo.min(q + (a - r) as usize);
                            q_hi = q_hi.max(q + (b - r) as usize);
                        }
                        r += len as i64;
                        q += len;
                    }
                    b'I' => {
                        if r >= lo && r <= hi {
                            q_lo = q_lo.min(q);
                            q_hi = q_hi.max(q + len);
                        }
                        q += len;
                    }
                    b'S' => {
                        if (i == 0 && r >= lo && r <= hi) || (i == last && r >= lo && r <= hi) {
                            q_lo = q_lo.min(q);
                            q_hi = q_hi.max(q + len);
                        }
                        q += len;
                    }
                    b'D' | b'N' => r += len as i64,
                    _ => {}
                }
            }
            // Soft clips at the locus ends, in reference orientation, from the full sequence.
            clip = match (ops.first(), ops.last()) {
                (Some(&(b'S', n)), Some(&(op, _))) if n >= MIN_CLIP && op != b'S' => Some(Clip {
                    right: false,
                    junction: r0,
                    bases: seq[..n].to_vec(),
                }),
                (Some(&(op, _)), Some(&(b'S', n))) if n >= MIN_CLIP && op != b'S' => Some(Clip {
                    right: true,
                    junction: r,
                    bases: seq[seq.len() - n..].to_vec(),
                }),
                _ => None,
            }
            .filter(|c| (start..=end).contains(&c.junction));
            if q_lo >= q_hi {
                continue;
            }
            qual = qual[q_lo.min(qual.len())..q_hi.min(qual.len())].to_vec();
            seq = seq[q_lo..q_hi.min(seq.len())].to_vec();
        } else {
            if flags & scan::MATE_REVERSE == 0 {
                seq = revcomp(&seq);
                qual.reverse();
            }
        }
        let name = record.name().map_or(&b""[..], |n| n.as_ref());
        let pos = record.alignment_start().transpose()?.map_or(start, |p| usize::from(p) as i64 - 1);
        out.push(LocusRead { seq, qual, mismap: read_mismap(mapq, mismap_floor), frag: scan::frag_id(name), pos, clip });
    }
    Ok(out)
}

/// Chance a read at this MAPQ is placed somewhere other than it came from: the mapper's own
/// estimate, 10^(-MAPQ/10), but never below `floor`. A missing MAPQ (255) takes the floor.
fn read_mismap(mapq: u8, floor: f64) -> f64 {
    if mapq == 255 {
        floor
    } else {
        10f64.powf(-f64::from(mapq) / 10.0).max(floor)
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

#[allow(clippy::too_many_arguments)]
fn assemble_contig(
    ev: &mut scan::ContigEvidence,
    contig: &str,
    fasta: &fasta::Fasta,
    reader: &mut Indexed,
    header: &noodles_sam::Header,
    ap: &AsmParams,
    counts: &mut AsmCounts,
    skipped: &mut u64,
    direct: &[Call],
) -> std::io::Result<Vec<Call>> {
    let mut loci = asm::loci(&mut ev.signals, ap);
    // A deletion found by split reads or pairs is assembled whole, so that one window holds
    // both breakpoints, which clip piles alone would assemble apart.
    loci.extend(
        direct
            .iter()
            .filter(|c| c.kind == call::Kind::Del && c.frags.len() >= 2 && c.end - c.start <= ap.max_window - 2 * ap.flank)
            .map(|c| (c.start, c.end)),
    );
    // Windows reach past any repeat around the signal, into unique flanks.
    let mut spans: Vec<(i64, i64)> = Vec::new();
    for (s, e) in loci {
        let lo = (s - 600).max(0);
        let seq = fasta.fetch(contig, lo, e + 600);
        if seq.is_empty() {
            continue;
        }
        let (a, _) = call::repeat_extent(&seq, (s - lo) as usize, 100);
        let (_, b) = call::repeat_extent(&seq, ((e - lo) as usize).min(seq.len()), 100);
        let from = (lo + a as i64).min(s) - ap.flank;
        let to = (lo + b as i64).max(e) + ap.flank;
        spans.push((from.max(0), to));
    }
    spans.sort_unstable();
    let mut windows: Vec<(i64, i64)> = Vec::new();
    for (from, to) in spans {
        match windows.last_mut() {
            Some(w) if from <= w.1 => w.1 = w.1.max(to),
            _ => windows.push((from, to)),
        }
    }
    let debug = std::env::var("SVX_DEBUG").ok().and_then(|v| v.parse::<i64>().ok());
    if let Some(at) = debug {
        let near: Vec<_> = ev.signals.iter().filter(|s| (s.0 - at).abs() < 300).map(|s| s.0).collect();
        eprintln!("debug {at}: {} signals within 300: {near:?}", near.len());
        for w in windows.iter().filter(|w| w.0 - 1000 <= at && at <= w.1 + 1000) {
            eprintln!("debug window {}-{} len {}", w.0, w.1, w.1 - w.0);
        }
    }
    let mut out = Vec::new();
    for (from, to) in windows {
        if to - from > ap.max_window {
            *skipped += 1;
            if debug.is_some_and(|at| from <= at && at < to) {
                eprintln!("reason: window {from}-{to} longer than {}", ap.max_window);
            }
            continue;
        }
        let window = fasta.fetch(contig, from, to);
        let reads = locus_reads(reader, header, contig, from, to, ap.min_read_mapq, ap.mismap)?;
        let pad = 200;
        let left = fasta.fetch(contig, from - pad, from);
        let right = fasta.fetch(contig, to, to + pad);
        for f in asm::assemble(&reads, &window, from, &left, &right, ap, counts) {
            let net = f.alt.len() as i64 - (f.end - f.start);
            let mut c = Call::new(ev.tid, f.start, f.end, Some(f.alt), net);
            c.assembled = true;
            c.frags = f.alt_frags.iter().copied().collect::<FxHashSet<u64>>();
            c.ref_reads = f.ref_reads;
            c.span = Some(f.span);
            c.unexplained = Some(f.unexplained);
            c.bridge = Some(f.bridge);
            c.joined = f.joined;
            // The haplotype pair says the event exists; its own reads say how many copies.
            let (gt, gq, _) = call::genotype(c.frags.len() as u32, c.ref_reads);
            (c.gt, c.gq, c.qual) = (if gt == (0, 0) { f.gt } else { gt }, gq, f.qual);
            out.push(c);
        }
    }
    Ok(out)
}

/// One call per event, from finished calls: an assembled call that passes, else a direct
/// call that passes, else the assembled call.
fn merge(direct: Vec<Call>, assembled: Vec<Call>, p: &CallParams) -> Vec<Call> {
    let mut out: Vec<Call> = Vec::with_capacity(direct.len() + assembled.len());
    let same = |a: &Call, b: &Call| {
        a.kind == b.kind
            && call::similar(a.svlen, b.svlen, 0.7)
            && a.start - p.gap_window <= b.end
            && b.start - p.gap_window <= a.end
    };
    let mut assembled = assembled;
    for d in direct {
        let matches: Vec<usize> = (0..assembled.len()).filter(|&i| same(&assembled[i], &d)).collect();
        if matches.is_empty() {
            out.push(d);
            continue;
        }
        let assembled_passes = matches.iter().any(|&i| assembled[i].filters.is_empty());
        if !assembled_passes && d.filters.is_empty() {
            // The direct call stands for the event; its assembled versions go.
            for &i in matches.iter().rev() {
                assembled.remove(i);
            }
            out.push(d);
        }
    }
    for mut a in assembled {
        if out.iter().any(|o| o.assembled && same(o, &a) && o.alt == a.alt) {
            continue;
        }
        a.gap_reads = a.frags.len() as u32;
        out.push(a);
    }
    out
}

fn main() -> std::io::Result<()> {
    let Command::Call {
        bam: bam_path,
        reference,
        out,
        insert_median,
        insert_sigma,
        read_length,
        sample,
        min_support,
        min_len,
        min_gap,
        no_assembly,
        no_read_threads,
        min_read_mapq,
        mismap,
        min_allele_fraction,
        min_support_fraction,
        min_bridge_fraction,
        hap_prior,
        mei_library,
        no_mei,
        mei_symbolic,
    } = Cli::parse().command;
    let started = Instant::now();
    let fasta = fasta::Fasta::open(&reference)?;
    let library = match (no_mei, mei_library.as_deref()) {
        (true, _) => None,
        (false, Some(path)) => Some(mei::Library::load(path)?),
        (false, None) => Some(mei::Library::human()),
    };
    let mei_debug = std::env::var("SVX_DEBUG").ok().and_then(|v| v.parse::<i64>().ok());
    let scan_params = scan::ScanParams {
        min_gap,
        merge_gap: 8,
        min_gap_mapq: 5,
        min_mapq: 20,
        min_clip: 10,
        min_clip_quality: 20.0,
        min_signal_gap: 5,
        discordant: (insert_median + 4.0 * insert_sigma) as i64,
        max_fragment: 1_000_000,
        min_mei_clip: if library.is_some() { MEI_MIN_CLIP } else { 0 },
    };
    let call_params = CallParams {
        insert_median,
        insert_sigma,
        read_len: read_length,
        gap_window: 150,
        size_similarity: 0.75,
        split_window: 20,
        min_support,
        min_len,
        anchor: 20,
        depth_min_len: 1_000,
        depth_test_min_len: 200,
        min_pair_only: 3,
        min_qual: 20.0,
        min_allele_fraction,
        min_support_fraction,
        min_bridge_fraction,
        // Manta's default for its breakend depth check.
        max_depth_factor: 3.0,
    };
    let asm_params = AsmParams {
        min_signal_frags: 3,
        signal_gap: 50,
        flank: 100,
        max_window: 3_000,
        ks: vec![25, 31, 41, 51, 61, 71],
        min_kmer_count: 2,
        max_paths: 16,
        max_expansions: 20_000,
        max_visits: 6,
        max_gain: 1_000,
        min_event: 20,
        hap_prior,
        min_read_mapq,
        mismap,
        read_threads: !no_read_threads,
    };
    let mut indexed = bam::io::indexed_reader::Builder::default().build_from_path(&bam_path)?;
    let sam_header = indexed.read_header()?;
    let names: Vec<String> = sam_header.reference_sequences().keys().map(|k| k.to_string()).collect();
    let mut calls = Vec::new();
    let mut breakends: Vec<call::Breakend> = Vec::new();
    let mut evidence_counts = (0usize, 0usize, 0usize, 0usize);
    let mut asm_counts = AsmCounts::default();
    let mut skipped = 0u64;
    let mut asm_seconds = 0.0;
    let mut failure: Option<std::io::Error> = None;
    let (header, counts) = scan::scan(
        BufReader::with_capacity(1 << 20, File::open(&bam_path)?),
        &scan_params,
        |mut ev| {
            evidence_counts.0 += ev.gaps.len();
            evidence_counts.1 += ev.splits.len();
            evidence_counts.2 += ev.pairs.len();
            evidence_counts.3 += ev.signals.len();
            let name = &names[ev.tid];
            let mut direct = call::candidates(&ev, &call_params);
            if let Some(lib) = &library {
                direct.extend(mei::calls(ev.tid, name, &ev, lib, &fasta, mei_symbolic, mei_debug));
            }
            let t = Instant::now();
            let assembled = if no_assembly {
                Vec::new()
            } else {
                match assemble_contig(
                    &mut ev, name, &fasta, &mut indexed, &sam_header, &asm_params, &mut asm_counts,
                    &mut skipped, &direct,
                ) {
                    Ok(a) => a,
                    Err(e) => {
                        failure.get_or_insert(e);
                        Vec::new()
                    }
                }
            };
            asm_seconds += t.elapsed().as_secs_f64();
            let (mut direct, mut assembled) = (direct, assembled);
            call::finish(&mut direct, &ev, name, &fasta, &call_params);
            call::finish(&mut assembled, &ev, name, &fasta, &call_params);
            let mut merged = merge(direct, assembled, &call_params);
            merged.sort_by_key(|c| (c.start, c.end, c.svlen));
            breakends.extend(call::breakends(&ev, &merged, call::min_support(&ev, &call_params), 150));
            calls.extend(merged);
        },
    )?;
    if let Some(e) = failure {
        return Err(e);
    }
    eprintln!(
        "[{:>7.1}s] scanned {} records ({} used, {} decoded): {} gaps, {} splits, {} long pairs, {} signals",
        started.elapsed().as_secs_f64(),
        counts.records,
        counts.used,
        counts.decoded,
        evidence_counts.0,
        evidence_counts.1,
        evidence_counts.2,
        evidence_counts.3,
    );
    eprintln!(
        "[{:>7.1}s] assembly {asm_seconds:.1}s: {} loci, {} assembled, {} without unique k, {} windows too long, {} paths, {} junction joins, {} events",
        started.elapsed().as_secs_f64(),
        asm_counts.loci,
        asm_counts.assembled,
        asm_counts.no_unique_k,
        skipped,
        asm_counts.paths,
        asm_counts.joins,
        asm_counts.events,
    );
    if asm_params.read_threads {
        eprintln!("read threading: {} coherent entry/exit checks, {} extensions pruned",
                  asm_counts.thread_checks, asm_counts.thread_pruned);
    }
    calls.sort_by_key(|c| (c.tid, c.start, c.end));
    breakends.sort_by_key(|b| (b.tid, b.pos));
    let mut w = BufWriter::new(File::create(&out)?);
    vcf::header(&mut w, &header.contigs, &sample)?;
    // Calls and unexplained breakpoints, merged in coordinate order.
    let mut next = breakends.iter().peekable();
    for (i, c) in calls.iter().enumerate() {
        while let Some(b) = next.next_if(|b| (b.tid, b.pos) < (c.tid, c.start)) {
            vcf::breakend(&mut w, b, &header.contigs[b.tid].0, &fasta)?;
        }
        vcf::record(&mut w, c, &header.contigs[c.tid].0, &fasta, i)?;
    }
    for b in next {
        vcf::breakend(&mut w, b, &header.contigs[b.tid].0, &fasta)?;
    }
    let pass = calls.iter().filter(|c| c.filters.is_empty()).count();
    eprintln!(
        "[{:>7.1}s] wrote {} calls, {pass} PASS, and {} unexplained breakpoints",
        started.elapsed().as_secs_f64(),
        calls.len(),
        breakends.len()
    );
    Ok(())
}
