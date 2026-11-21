//! svx: an evidence-first short-read SV caller. See docs/svx-design.md.

mod asm;
mod call;
mod early;
mod fasta;
mod mei;
mod novel;
mod scan;
mod vcf;
mod window_rescue;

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
        /// Disable rescue of original seed windows lost to an oversized merged component.
        #[arg(long)]
        no_merged_window_rescue: bool,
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
        /// Set aside assembled calls in a tandem repeat whose unexplained solid novel 31-mers
        /// reach --unx-min and outnumber the explained ones (FILTER Unexplained).
        #[arg(long)]
        unx_filter: bool,
        /// Unexplained solid novel 31-mers needed for --unx-filter.
        #[arg(long, default_value_t = 20)]
        unx_min: u32,
        /// Fragments carrying an unexplained 31-mer needed for --unx-filter.
        #[arg(long, default_value_t = 0)]
        unx_min_frag: u32,
        /// Apply --unx-filter to insertions only.
        #[arg(long)]
        unx_ins_only: bool,
        /// Write the novel 31-mer accounting of each call (INFO UNX, EXP, UFRAG). Builds the
        /// contig's 31-mer set, about 0.5 GB for a human chromosome. Implied by --unx-filter.
        #[arg(long)]
        unx_info: bool,
        /// Do not recruit into local assembly the mates of confident reads near a window whose
        /// own placement is low-MAPQ (see `recruit_mates`). Recruited reads inform the
        /// likelihood only.
        #[arg(long)]
        no_recruit_mates: bool,
        /// Highest MAPQ credited to a recruited mate (its mapping chance is 10^(-MAPQ/10)).
        #[arg(long, default_value_t = RECRUIT_MAPQ)]
        recruit_mapq: u8,
    },
    /// Assemble reads early in overlapping tiles (merging overlapping pairs + iterative
    /// multi-k DBG), align contigs back to reference, and call/genotype SVs.
    Early {
        #[arg(long)]
        bam: PathBuf,
        #[arg(long)]
        reference: PathBuf,
        #[arg(long)]
        out: PathBuf,
        /// Target contig or region (e.g. chr20 or chr20:1-5000000).
        #[arg(long)]
        region: String,
        #[arg(long, default_value = "HG002")]
        sample: String,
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
        #[arg(long, default_value_t = 10.0)]
        hap_prior: f64,
        #[arg(long, default_value_t = 0.000001)]
        mismap: f64,
        /// Somatic / low-VAF calling mode (mixture-VAF likelihood, GLRT genotyping, no diploid depth-drop filter).
        #[arg(long)]
        somatic: bool,
        /// Optional matched normal BAM for tumor-normal somatic filtering (implies --somatic).
        #[arg(long)]
        normal_bam: Option<PathBuf>,
        /// Assemble every tile unconditionally, skipping the activity pre-check.
        #[arg(long)]
        all_tiles: bool,
        /// Disable unknown-length <INS> calls from verified opposing assembled overhangs.
        #[arg(long)]
        no_unknown_ins: bool,
    },
}

/// Shortest soft clip that is aligned to the mobile-element library.
const MEI_MIN_CLIP: u32 = 20;

/// Bases of a read kept beyond its locus window.
const TRIM_MARGIN: i64 = 30;
/// Shortest soft clip at a locus end that is kept as a junction sequence.
const MIN_CLIP: usize = 10;

type Indexed = bam::io::IndexedReader<noodles_bgzf::io::Reader<File>>;

/// Mapping quality an anchor needs for its mate to be recruited, and the default cap on the
/// mapping quality a recruited mate is credited with (see `recruit_mates`).
const RECRUIT_MAPQ: u8 = 20;
/// Recruited mates sorted by position are fetched together when this close.
const FETCH_GAP: i64 = 500;

/// A confidently placed read whose mate is to be recruited, with the mate's position.
struct Anchor {
    name: Vec<u8>,
    flags: u16,
    mate_pos: i64,
    mapq: u8,
}

/// Reads over `[start, end)`, in reference orientation. Unmapped mates placed here are
/// turned to face the way an inward pair would. With `reach`, the query also covers `reach`
/// bases either side, and the mates of confident anchors there are recruited (see
/// `recruit_mates`). Returns the reads and the number recruited.
#[allow(clippy::too_many_arguments)]
fn locus_reads(
    reader: &mut Indexed,
    header: &noodles_sam::Header,
    contig: &str,
    start: i64,
    end: i64,
    min_mapq: u8,
    mismap_floor: f64,
    reach: Option<i64>,
    cap: u8,
) -> std::io::Result<(Vec<LocusRead>, u64)> {
    let pad = reach.unwrap_or(0);
    let region: noodles_core::Region = format!("{contig}:{}-{}", (start - pad).max(0) + 1, end + pad)
        .parse()
        .map_err(|e| std::io::Error::other(format!("{e:?}")))?;
    let mut out = Vec::new();
    let mut anchors: Vec<Anchor> = Vec::new();
    // Reads already taken, by fragment, mate and position, so that none is added twice.
    let mut taken: FxHashSet<(u64, u16, i64)> = FxHashSet::default();
    for record in reader.query(header, &region)?.records() {
        let record = record?;
        let flags = u16::from(record.flags());
        if flags & (scan::SECONDARY | scan::SUPPLEMENTARY | scan::DUPLICATE | scan::QC_FAIL) != 0 {
            continue;
        }
        if reach.is_some()
            && let Some(anchor) = anchor_of(&record, flags, start, end, min_mapq)?
        {
            anchors.push(anchor);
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
        let mut ref_pos: Vec<i64> = Vec::new();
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
            // Reference position of each base, where aligned without a gap, for k-mer novelty.
            let mut aligned = vec![-1i64; seq.len()];
            for (i, &(op, len)) in ops.iter().enumerate() {
                match op {
                    b'M' | b'=' | b'X' => {
                        let (a, b) = (r.max(lo), (r + len as i64).min(hi));
                        if a < b {
                            q_lo = q_lo.min(q + (a - r) as usize);
                            q_hi = q_hi.max(q + (b - r) as usize);
                        }
                        for t in 0..len {
                            if let Some(slot) = aligned.get_mut(q + t) {
                                *slot = r + t as i64;
                            }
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
            ref_pos = aligned[q_lo.min(aligned.len())..q_hi.min(aligned.len())].to_vec();
            seq = seq[q_lo..q_hi.min(seq.len())].to_vec();
        } else {
            if flags & scan::MATE_REVERSE == 0 {
                seq = revcomp(&seq);
                qual.reverse();
            }
        }
        let name = record.name().map_or(&b""[..], |n| n.as_ref());
        let pos = record.alignment_start().transpose()?.map_or(start, |p| usize::from(p) as i64 - 1);
        if taken.insert((scan::frag_id(name), flags & 0xC0, pos)) {
            out.push(LocusRead {
                seq,
                qual,
                mismap: read_mismap(mapq, mismap_floor),
                frag: scan::frag_id(name),
                pos,
                clip,
                ref_pos,
                recruited: false,
            });
        }
    }
    let recruited = recruit_mates(reader, header, contig, &mut anchors, &mut taken, &mut out, mismap_floor, cap)?;
    Ok((out, recruited))
}

/// The anchor a read makes, if its mate should be recruited: a read with MAPQ at least
/// `RECRUIT_MAPQ` in an inward pair, facing the window when it lies beside it, whose mate is
/// on the same contig and has MAPQ below `min_mapq` (the MQ tag). Unmapped mates are not
/// anchors here: they are placed at their anchor and come in with the window's reads.
fn anchor_of(record: &bam::Record, flags: u16, start: i64, end: i64, min_mapq: u8) -> std::io::Result<Option<Anchor>> {
    let paired_mapped = flags & (scan::PAIRED | scan::UNMAPPED | scan::MATE_UNMAPPED) == scan::PAIRED;
    if !paired_mapped || record.mapping_quality().map_or(0, u8::from) < RECRUIT_MAPQ {
        return Ok(None);
    }
    let reverse = flags & scan::REVERSE != 0;
    let inward = reverse != (flags & scan::MATE_REVERSE != 0);
    let Some(pos) = record.alignment_start().transpose()? else { return Ok(None) };
    let pos = usize::from(pos) as i64 - 1;
    // A read left of the window must face right, and one right of it must face left.
    if !inward || (pos < start && reverse) || (pos >= end && !reverse) {
        return Ok(None);
    }
    if record.mate_reference_sequence_id().transpose()? != record.reference_sequence_id().transpose()? {
        return Ok(None);
    }
    let Some(mate_pos) = record.mate_alignment_start().transpose()? else { return Ok(None) };
    let mate_pos = usize::from(mate_pos) as i64 - 1;
    let mate_mapq = match record
        .data()
        .get(&noodles_sam::alignment::record::data::field::Tag::MATE_MAPPING_QUALITY)
        .transpose()?
    {
        Some(v) => v.as_int(),
        None => None,
    };
    // Only a low-MAPQ mate is recruited. A distant mate that the mapper places with MAPQ
    // 10 or more is confidently at its own locus, so its sequence is not this window's.
    if !mate_mapq.is_some_and(|q| q < i64::from(min_mapq)) {
        return Ok(None);
    }
    let name: Vec<u8> = record.name().map_or(Vec::new(), |n| AsRef::<[u8]>::as_ref(n).to_vec());
    Ok(Some(Anchor { name, flags, mate_pos, mapq: record.mapping_quality().map_or(0, u8::from) }))
}

/// Fetches the recruited mates of `anchors` by position through the index, batched where
/// they lie close together, and adds each with its sequence oriented as its pair implies.
/// A recruited mate may lie at another copy of a repeat, so its own placement is not used:
/// it is taken whole, with a mapping chance from its anchor's MAPQ capped at `RECRUIT_MAPQ`.
#[allow(clippy::too_many_arguments)]
fn recruit_mates(
    reader: &mut Indexed,
    header: &noodles_sam::Header,
    contig: &str,
    anchors: &mut [Anchor],
    taken: &mut FxHashSet<(u64, u16, i64)>,
    out: &mut Vec<LocusRead>,
    mismap_floor: f64,
    cap: u8,
) -> std::io::Result<u64> {
    anchors.sort_by_key(|a| a.mate_pos);
    let mut recruited = 0u64;
    let mut i = 0;
    while i < anchors.len() {
        let mut j = i;
        while j + 1 < anchors.len() && anchors[j + 1].mate_pos - anchors[j].mate_pos <= FETCH_GAP {
            j += 1;
        }
        let region: noodles_core::Region = format!("{contig}:{}-{}", anchors[i].mate_pos + 1, anchors[j].mate_pos + 1)
            .parse()
            .map_err(|e| std::io::Error::other(format!("{e:?}")))?;
        for record in reader.query(header, &region)?.records() {
            let record = record?;
            let flags = u16::from(record.flags());
            if flags & (scan::SECONDARY | scan::SUPPLEMENTARY | scan::DUPLICATE | scan::QC_FAIL | scan::UNMAPPED) != 0 {
                continue;
            }
            let Some(pos) = record.alignment_start().transpose()? else { continue };
            let pos = usize::from(pos) as i64 - 1;
            let name = record.name().map_or(&b""[..], |n| n.as_ref());
            // The mate carries the other read-of-pair bits, at the position the anchor names.
            let Some(anchor) = anchors[i..=j].iter().find(|a| {
                a.mate_pos == pos && a.name == name && (flags & 0xC0) == (a.flags & 0xC0) ^ 0xC0
            }) else {
                continue;
            };
            let key = (scan::frag_id(name), flags & 0xC0, pos);
            if taken.contains(&key) {
                continue;
            }
            taken.insert(key);
            let mut seq: Vec<u8> = record.sequence().iter().collect();
            let mut qual: Vec<u8> = record
                .quality_scores()
                .iter()
                .map(|q| if q == 0xff { DEFAULT_QUAL } else { q })
                .collect();
            if qual.len() != seq.len() {
                qual = vec![DEFAULT_QUAL; seq.len()];
            }
            // An inward pair keeps its stored sequence, which is in reference orientation.
            // One that is not is reverse-complemented to the orientation its pair implies.
            let inward = (flags & scan::REVERSE != 0) != (flags & scan::MATE_REVERSE != 0);
            if !inward {
                seq = revcomp(&seq);
                qual.reverse();
            }
            let mismap = read_mismap(anchor.mapq.min(cap), mismap_floor);
            out.push(LocusRead { seq, qual, mismap, frag: scan::frag_id(name), pos, clip: None, ref_pos: Vec::new(), recruited: true });
            recruited += 1;
        }
        i = j + 1;
    }
    Ok(recruited)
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
    refk: Option<&novel::ContigKmers>,
    reader: &mut Indexed,
    header: &noodles_sam::Header,
    ap: &AsmParams,
    counts: &mut AsmCounts,
    skipped: &mut u64,
    direct: &[Call],
    rescue_merged: bool,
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
    for &(from, to) in &spans {
        match windows.last_mut() {
            Some(w) if from <= w.1 => w.1 = w.1.max(to),
            _ => windows.push((from, to)),
        }
    }
    if rescue_merged {
        let extra = window_rescue::windows(&spans, &windows, ap.max_window);
        if !extra.is_empty() {
            eprintln!("merged-window rescue {contig}: {} original seed windows", extra.len());
        }
        windows.extend(extra);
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
        let (reads, recruited) = locus_reads(
            reader,
            header,
            contig,
            from,
            to,
            ap.min_read_mapq,
            ap.mismap,
            ap.recruit_reach,
            ap.recruit_cap,
        )?;
        counts.recruited += recruited;
        let pad = 200;
        let left = fasta.fetch(contig, from - pad, from);
        let right = fasta.fetch(contig, to, to + pad);
        for f in asm::assemble(&reads, &window, from, &left, &right, refk, ap, counts) {
            let net = f.alt.len() as i64 - (f.end - f.start);
            let mut c = Call::new(ev.tid, f.start, f.end, Some(f.alt), net);
            c.assembled = true;
            c.frags = f.alt_frags.iter().copied().collect::<FxHashSet<u64>>();
            c.ref_reads = f.ref_reads;
            c.span = Some(f.span);
            c.unexplained = Some(f.unexplained);
            c.bridge = Some(f.bridge);
            c.joined = f.joined;
            c.novelty = f.novelty;
            // The haplotype pair says the event exists; its own reads say how many copies.
            let (gt, gq, _) = call::genotype(c.frags.len() as u32, c.ref_reads);
            (c.gt, c.gq, c.qual) = (if gt == (0, 0) { f.gt } else { gt }, gq, f.qual);
            out.push(c);
        }
    }
    Ok(out)
}

/// Event span beyond which a direct call's novelty is not measured.
const DIRECT_MAX_SPAN: i64 = 10_000;
/// Reads over a direct call's event are taken this far beyond each end of it.
const DIRECT_FLANK: i64 = 150;

/// Novelty of a direct call: reads over its event and `DIRECT_FLANK` beyond each end, against
/// the reference with the event applied. None when the event is long or an imprecise
/// insertion, which has no sequence.
fn direct_novelty(
    reader: &mut Indexed,
    header: &noodles_sam::Header,
    contig: &str,
    refk: &novel::ContigKmers,
    c: &Call,
    ap: &AsmParams,
) -> std::io::Result<Option<novel::Novelty>> {
    if c.end - c.start > DIRECT_MAX_SPAN {
        return Ok(None);
    }
    let alt: &[u8] = match &c.alt {
        Some(alt) => alt,
        None if c.kind == call::Kind::Del => &[],
        None => return Ok(None),
    };
    let (reads, _) = locus_reads(
        reader,
        header,
        contig,
        (c.start - DIRECT_FLANK).max(0),
        c.end + DIRECT_FLANK,
        ap.min_read_mapq,
        ap.mismap,
        None,
        RECRUIT_MAPQ,
    )?;
    let seq = &refk.seq;
    let (s, e) = (c.start as usize, c.end as usize);
    let lo = (c.start - 2 * DIRECT_FLANK).max(0) as usize;
    let hi = (c.end + 2 * DIRECT_FLANK).max(0) as usize;
    if e > seq.len() || lo > s || hi > seq.len() || hi < e {
        return Ok(None);
    }
    let mut hap = seq[lo..s].to_vec();
    hap.extend_from_slice(alt);
    hap.extend_from_slice(&seq[e..hi]);
    Ok(Some(novel::novelty(&reads, refk, &[&hap])))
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
    match Cli::parse().command {
        Command::Early {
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
            all_tiles,
            no_unknown_ins,
        } => {
            let somatic = somatic || normal_bam.is_some();
            return early::run(early::EarlyConfig {
                bam,
                normal_bam,
                reference,
                out,
                region,
                sample,
                threads,
                insert_median,
                insert_sigma,
                read_length,
                min_len,
                min_support: min_support.unwrap_or(if somatic { 4 } else { 3 }),
                min_allele_fraction: min_allele_fraction.unwrap_or(if somatic { 0.03 } else { 0.25 }),
                min_support_fraction: min_support_fraction.unwrap_or(if somatic { 0.0 } else { 0.15 }),
                min_bridge_fraction: min_bridge_fraction.unwrap_or(if somatic { 0.0 } else { 0.10 }),
                hap_prior,
                mismap,
                somatic,
                all_tiles,
                emit_unknown_ins: !no_unknown_ins,
            });
        }
        Command::Call {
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
            no_merged_window_rescue,
            min_read_mapq,
            mismap,
            min_allele_fraction,
            min_support_fraction,
            min_bridge_fraction,
            hap_prior,
            mei_library,
            no_mei,
            mei_symbolic,
            unx_filter,
            unx_min,
            unx_min_frag,
            unx_ins_only,
            unx_info,
            no_recruit_mates,
            recruit_mapq,
        } => {
            run_call(
                bam_path,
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
                no_merged_window_rescue,
                min_read_mapq,
                mismap,
                min_allele_fraction,
                min_support_fraction,
                min_bridge_fraction,
                hap_prior,
                mei_library,
                no_mei,
                mei_symbolic,
                unx_filter,
                unx_min,
                unx_min_frag,
                unx_ins_only,
                unx_info,
                no_recruit_mates,
                recruit_mapq,
            )
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn run_call(
    bam_path: PathBuf,
    reference: PathBuf,
    out: PathBuf,
    insert_median: f64,
    insert_sigma: f64,
    read_length: i64,
    sample: String,
    min_support: usize,
    min_len: i64,
    min_gap: u32,
    no_assembly: bool,
    no_read_threads: bool,
    no_merged_window_rescue: bool,
    min_read_mapq: u8,
    mismap: f64,
    min_allele_fraction: f64,
    min_support_fraction: f64,
    min_bridge_fraction: f64,
    hap_prior: f64,
    mei_library: Option<PathBuf>,
    no_mei: bool,
    mei_symbolic: bool,
    unx_filter: bool,
    unx_min: u32,
    unx_min_frag: u32,
    unx_ins_only: bool,
    unx_info: bool,
    no_recruit_mates: bool,
    recruit_mapq: u8,
) -> std::io::Result<()> {
    let unx_info = unx_info || unx_filter;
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
        unx_rule: unx_filter.then_some(call::UnxRule {
            min_unx: unx_min,
            min_ufrag: unx_min_frag,
            insertions_only: unx_ins_only,
        }),
        somatic: false,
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
        // Anchors within the insert's median plus two sigmas of a window are read, and the
        // mates of confident ones recruited (about 710 bp for the default library).
        recruit_reach: (!no_recruit_mates).then(|| (insert_median + 2.0 * insert_sigma).round() as i64),
        recruit_cap: recruit_mapq,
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
    // The current contig's k-mers, for novelty, and the time spent on novelty.
    let mut kmers_of: Option<(usize, novel::ContigKmers)> = None;
    let mut nov_seconds = 0.0;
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
            let t_kmers = Instant::now();
            if unx_info && kmers_of.as_ref().is_none_or(|(tid, _)| *tid != ev.tid) {
                kmers_of = None;
                kmers_of = Some((ev.tid, novel::ContigKmers::new(fasta.fetch(name, 0, i64::MAX))));
            }
            let refk = kmers_of.as_ref().map(|k| &k.1);
            nov_seconds += t_kmers.elapsed().as_secs_f64();
            let mut direct = call::candidates(&ev, &call_params);
            if let Some(lib) = &library {
                direct.extend(mei::calls(ev.tid, name, &ev, lib, &fasta, mei_symbolic, mei_debug));
            }
            let t_nov = Instant::now();
            if let Some(refk) = refk {
                for c in direct.iter_mut() {
                    match direct_novelty(&mut indexed, &sam_header, name, refk, c, &asm_params) {
                        Ok(n) => c.novelty = n,
                        Err(e) => {
                            failure.get_or_insert(e);
                        }
                    }
                }
            }
            nov_seconds += t_nov.elapsed().as_secs_f64();
            let t = Instant::now();
            let assembled = if no_assembly {
                Vec::new()
            } else {
                match assemble_contig(
                    &mut ev, name, &fasta, refk, &mut indexed, &sam_header, &asm_params, &mut asm_counts,
                    &mut skipped, &direct, !no_merged_window_rescue,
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
    if asm_params.recruit_reach.is_some() {
        eprintln!("recruitment: {} mates recruited into windows", asm_counts.recruited);
    }
    eprintln!(
        "[{:>7.1}s] novelty {nov_seconds:.1}s (contig k-mers and direct calls)",
        started.elapsed().as_secs_f64(),
    );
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
