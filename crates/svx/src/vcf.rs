//! VCF output.

use std::io::Write;

use crate::call::{Call, Kind};
use crate::fasta::Fasta;

pub fn header(out: &mut impl Write, contigs: &[(String, u64)], sample: &str) -> std::io::Result<()> {
    writeln!(out, "##fileformat=VCFv4.2")?;
    writeln!(out, "##source=svx")?;
    for (name, len) in contigs {
        writeln!(out, "##contig=<ID={name},length={len}>")?;
    }
    for line in [
        "##ALT=<ID=DEL,Description=\"Deletion\">",
        "##ALT=<ID=INS,Description=\"Insertion\">",
        "##ALT=<ID=DUP,Description=\"Tandem duplication\">",
        "##ALT=<ID=INV,Description=\"Inversion\">",
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">",
        "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Net change in length\">",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Last reference base\">",
        "##INFO=<ID=MATEID,Number=1,Type=String,Description=\"ID of mate breakend\">",
        "##INFO=<ID=EVENT,Number=1,Type=String,Description=\"ID of event associated to breakend\">",
        "##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description=\"Breakpoints from pairs only\">",
        "##INFO=<ID=SUPPORT,Number=1,Type=Integer,Description=\"Supporting fragments\">",
        "##INFO=<ID=GAPR,Number=1,Type=Integer,Description=\"Fragments supporting a local haplotype or clip-assembled allele\">",
        "##INFO=<ID=SR,Number=1,Type=Integer,Description=\"Split-read fragments\">",
        "##INFO=<ID=PE,Number=1,Type=Integer,Description=\"Discordant pairs\">",
        "##INFO=<ID=REFR,Number=1,Type=Integer,Description=\"Reads spanning the locus unchanged\">",
        "##INFO=<ID=BRIDGE,Number=1,Type=Integer,Description=\"Fewest closely fitting reads over any base of an assembled event\">",
        "##INFO=<ID=DEPTHR,Number=1,Type=Float,Description=\"Depth inside over flanking the event\">",
        "##INFO=<ID=TR,Number=0,Type=Flag,Description=\"A breakpoint lies in a tandem repeat of at least two copies\">",
        "##INFO=<ID=MEI,Number=1,Type=String,Description=\"Mobile-element family of an insertion\">",
        "##INFO=<ID=NAD,Number=2,Type=Integer,Description=\"Matched normal reference and alternate supporting fragments\">",
        "##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description=\"Passed matched-normal somatic check\">",
        "##FILTER=<ID=LowSupport,Description=\"Too few supporting fragments\">",
        "##FILTER=<ID=LowBwaSupport,Description=\"Too few BWA-divergent supporting fragments for assembled call\">",
        "##FILTER=<ID=LowMeiPe,Description=\"Too few inward discordant or unmapped mate anchors supporting MEI\">",
        "##FILTER=<ID=Small,Description=\"Net change below the minimum size\">",
        "##FILTER=<ID=RefGenotype,Description=\"Reads favor the reference genotype\">",
        "##FILTER=<ID=LowQual,Description=\"Alternate allele not established\">",
        "##FILTER=<ID=LowGq,Description=\"Both genotype quality and call quality below minimum\">",
        "##FILTER=<ID=LowAlleleFraction,Description=\"Too few discriminating reads carry the alternate allele\">",
        "##FILTER=<ID=LowOhAf,Description=\"Somatic overhang-pair insertion allele fraction below minimum\">",
        "##FILTER=<ID=Unbridged,Description=\"Some base of the assembled allele lies in too few closely fitting reads\">",
        "##FILTER=<ID=FlatDepth,Description=\"Deletion depth ratio contradicts expected copy-number loss\">",
        "##FILTER=<ID=BaseFlatDepth,Description=\"Short deletion base-resolution depth ratio contradicts heterozygous loss\">",
        "##FILTER=<ID=PairDelNoLoss,Description=\"Pair-only deletion lacks depth loss or spans an assembly N-gap\">",
        "##FILTER=<ID=SaDelNoLoss,Description=\"SA-only large deletion lacks depth loss\">",
        "##FILTER=<ID=DupFlatDepth,Description=\"Duplication depth ratio contradicts copy-number gain\">",
        "##FILTER=<ID=DupParalog,Description=\"Pair-only duplication between paralogous direct repeats lacks depth gain\">",
        "##FILTER=<ID=InvParalog,Description=\"Pair-only inversion between paralogous repeats\">",
        "##FILTER=<ID=PairDelParalog,Description=\"Pair-only large deletion between paralogous direct repeats lacks depth loss\">",
        "##FILTER=<ID=PairDelHighMm,Description=\"At least two-thirds of pair-only deletion pairs carry excessive substitution divergence\">",
        "##FILTER=<ID=PairsOnly,Description=\"Imprecise deletion without sufficient pair or depth evidence\">",
        "##FILTER=<ID=MaxDepth,Description=\"Breakend MAPQ>=20 depth exceeds the maximum multiple of contig median depth\">",
        "##FILTER=<ID=LowMqMaxDepth,Description=\"Excessive total or low-MAPQ depth or pair pileup at breakend\">",
        "##FILTER=<ID=RepeatShift,Description=\"Cancelling opposite-sign tandem-repeat pair\">",
        "##FILTER=<ID=HapDeltaConflict,Description=\"Assembled deletion haplotype carries conflicting unlabeled or opposite-sign delta\">",
        "##FILTER=<ID=FlankHomology,Description=\"Deletion with one-sided HQ support and flanking homology\">",
        "##FILTER=<ID=OverBridgedDel,Description=\"Assembled deletion without strong pair or depth support whose bridge coverage exceeds 1.5x gap-read support\">",
        "##FILTER=<ID=UnpairedTrSv,Description=\"Large deletion (>=500 bp) or tandem-repeat duplication without discordant-pair or depth confirmation\">",
        "##FILTER=<ID=TrComplexSub,Description=\"Tandem-repeat substitution with both ref and alt at least 40 bp\">",
        "##FILTER=<ID=DelCollapse,Description=\"Somatic deletion flagged as repeat/homology collapse without pair or depth confirmation\">",
        "##FILTER=<ID=DelPhysLen,Description=\"Assembled deletion violates paired-end physical fragment-length conservation\">",
        "##FILTER=<ID=LowReadQual,Description=\"Unpaired assembled deletion has insufficient per-read likelihood advantage over reference\">",
        "##FILTER=<ID=InsNoContract,Description=\"Overhang-pair insertion lacks paired-end insert-size contraction or crossing-survival evidence\">",
        "##FILTER=<ID=SpanUnconfirmed,Description=\"Speculative overhang-pair insertion lacks paired-end spanning-fragment contraction or depletion confirmation\">",
        "##FILTER=<ID=Transitive,Description=\"Pair-only shadow call transitively explained by two adjacent primary junctions\">",
        "##FILTER=<ID=Germline,Description=\"Alternate allele supported in matched normal BAM\">",
        "##FILTER=<ID=LowNormalDepth,Description=\"Too few matched-normal reads spanning the locus to confirm somatic status\">",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">",
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Reference and alternate support\">",
    ] {
        writeln!(out, "{line}")?;
    }
    writeln!(out, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}")
}

/// Longest REF or ALT written as sequence.
pub const MAX_SEQUENCE: i64 = 10_000;

/// Exact 1-based VCF POS that `record` will emit for `c` (accounting for common-suffix and
/// common-prefix trimming of sequence-resolved DEL/INS alleles).
pub fn emitted_pos(c: &Call, contig: &str, fasta: &Fasta) -> i64 {
    if matches!(c.kind, Kind::Del | Kind::Ins)
        && let Some(alt) = c
            .alt
            .as_ref()
            .filter(|a| c.end - c.start <= MAX_SEQUENCE && a.len() as i64 <= MAX_SEQUENCE)
    {
        let mut ref_seq = fasta.fetch(contig, c.start, c.end);
        let mut a = alt.as_slice();
        while !ref_seq.is_empty() && !a.is_empty() && ref_seq.last() == a.last() {
            ref_seq.pop();
            a = &a[..a.len() - 1];
        }
        let common = ref_seq.iter().zip(a).take_while(|(x, y)| x == y).count();
        c.start + common as i64
    } else {
        c.start.max(1)
    }
}

pub fn record(
    out: &mut impl Write,
    c: &Call,
    contig: &str,
    fasta: &Fasta,
    id: usize,
) -> std::io::Result<()> {
    let svtype = match c.kind {
        Kind::Del => "DEL",
        Kind::Ins => "INS",
        Kind::Dup => "DUP",
        Kind::Inv => "INV",
        Kind::Bnd => "BND",
    };
    let rec_id = match &c.bnd {
        Some(b) if !b.id.is_empty() => b.id.clone(),
        _ => format!("svx{id}"),
    };
    // Long replaced stretches are written symbolically: their sequence is no use to a reader
    // and would make the file enormous.
    let precise = c
        .alt
        .as_ref()
        .filter(|a| matches!(c.kind, Kind::Del | Kind::Ins) && c.end - c.start <= MAX_SEQUENCE && a.len() as i64 <= MAX_SEQUENCE);
    let (pos, end, reference, alt) = if let Some(bnd) = &c.bnd {
        let p = c.start.max(1);
        let anchor = fasta.fetch(contig, p - 1, p);
        let ref_base = String::from_utf8_lossy(if anchor.is_empty() { b"N" } else { &anchor }).into_owned();
        let br = if bnd.mate_left { ']' } else { '[' };
        let ins = String::from_utf8_lossy(&bnd.inserted);
        let alt = if bnd.left_side {
            format!("{ref_base}{ins}{br}{}:{}{br}", bnd.mate_chrom, bnd.mate_pos.max(1))
        } else {
            format!("{br}{}:{}{br}{ins}{ref_base}", bnd.mate_chrom, bnd.mate_pos.max(1))
        };
        (p, p, ref_base, alt)
    } else {
        match precise {
            Some(alt) => {
                let mut start = c.start;
                let mut ref_seq = fasta.fetch(contig, c.start, c.end);
                let mut alt = alt.clone();
                while !ref_seq.is_empty() && !alt.is_empty() && ref_seq.last() == alt.last() {
                    ref_seq.pop();
                    alt.pop();
                }
                let common = ref_seq.iter().zip(&alt).take_while(|(a, b)| a == b).count();
                ref_seq.drain(..common);
                alt.drain(..common);
                start += common as i64;
                let anchor = fasta.fetch(contig, start - 1, start);
                let anchor = anchor.first().copied().unwrap_or(b'N');
                let mut r = vec![anchor];
                r.extend_from_slice(&ref_seq);
                let mut a = vec![anchor];
                a.extend_from_slice(&alt);
                let end = start + ref_seq.len() as i64;
                (start, end, String::from_utf8_lossy(&r).into_owned(), String::from_utf8_lossy(&a).into_owned())
            }
            None => {
                let p = c.start.max(1);
                let anchor = fasta.fetch(contig, p - 1, p);
                let anchor = String::from_utf8_lossy(if anchor.is_empty() { b"N" } else { &anchor }).into_owned();
                (p, c.end.max(p), anchor, format!("<{svtype}>"))
            }
        }
    };
    let filter = if c.filters.is_empty() { "PASS".to_owned() } else { c.filters.join(";") };
    let mut info = if let Some(bnd) = &c.bnd {
        format!("SVTYPE=BND;MATEID={};EVENT={}", bnd.mate_id, bnd.event_id)
    } else if c.kind == Kind::Ins && c.alt.is_none() && c.svlen == 0 {
        format!("SVTYPE={svtype};END={end}")
    } else {
        format!("SVTYPE={svtype};SVLEN={};END={end}", c.svlen)
    };
    if !c.precise() {
        info.push_str(";IMPRECISE");
    }
    info.push_str(&format!(
        ";SUPPORT={};GAPR={};SR={};PE={};REFR={}",
        c.support(),
        c.gap_reads,
        c.split_reads,
        c.pairs,
        c.ref_reads
    ));
    if let Some(b) = c.bridge {
        info.push_str(&format!(";BRIDGE={b}"));
    }
    if let Some(r) = c.depth_ratio {
        info.push_str(&format!(";DEPTHR={r:.2}"));
    }
    if c.tr {
        info.push_str(";TR");
    }
    if let Some(f) = &c.family {
        info.push_str(&format!(";MEI={f}"));
    }
    if let Some((nref, nalt)) = c.normal_ad {
        info.push_str(&format!(";NAD={nref},{nalt}"));
        if c.filters.is_empty() {
            info.push_str(";SOMATIC");
        }
    }
    writeln!(
        out,
        "{contig}\t{pos}\t{rec_id}\t{reference}\t{alt}\t{:.1}\t{filter}\t{info}\tGT:GQ:AD\t{}/{}:{:.0}:{},{}",
        c.qual,
        c.gt.0,
        c.gt.1,
        c.gq,
        c.ref_reads,
        c.support()
    )
}
