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
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">",
        "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Net change in length\">",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Last reference base\">",
        "##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description=\"Breakpoints from pairs only\">",
        "##INFO=<ID=SUPPORT,Number=1,Type=Integer,Description=\"Supporting fragments\">",
        "##INFO=<ID=GAPR,Number=1,Type=Integer,Description=\"Fragments with the event as a CIGAR gap\">",
        "##INFO=<ID=SR,Number=1,Type=Integer,Description=\"Split-read fragments\">",
        "##INFO=<ID=PE,Number=1,Type=Integer,Description=\"Discordant pairs\">",
        "##INFO=<ID=REFR,Number=1,Type=Integer,Description=\"Reads spanning the locus unchanged\">",
        "##INFO=<ID=SPAN,Number=2,Type=Integer,Description=\"Alternate and reference reads spanning an assembled event and its repeat\">",
        "##INFO=<ID=UNEXP,Number=1,Type=Integer,Description=\"Reads near an assembled event that fit no haplotype\">",
        "##INFO=<ID=BRIDGE,Number=1,Type=Integer,Description=\"Fewest closely fitting reads over any base of an assembled event\">",
        "##INFO=<ID=DEPTHR,Number=1,Type=Float,Description=\"Depth inside over beside a deletion\">",
        "##INFO=<ID=UNX,Number=1,Type=Integer,Description=\"Solid novel read 31-mers at the locus that no chosen haplotype holds\">",
        "##INFO=<ID=EXP,Number=1,Type=Integer,Description=\"Solid novel read 31-mers at the locus that a chosen haplotype holds\">",
        "##INFO=<ID=UFRAG,Number=1,Type=Integer,Description=\"Fragments carrying an unexplained solid novel 31-mer\">",
        "##INFO=<ID=TR,Number=0,Type=Flag,Description=\"A breakpoint lies in a tandem repeat of at least two copies\">",
        "##INFO=<ID=MEI,Number=1,Type=String,Description=\"Mobile-element family of an insertion called from clips\">",
        "##INFO=<ID=NAD,Number=2,Type=Integer,Description=\"Matched normal reference and alternate supporting fragments\">",
        "##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description=\"Passed matched-normal somatic check\">",
        "##ALT=<ID=BRK,Description=\"Clipped breakpoint evidence that no call explains\">",
        "##INFO=<ID=LEFT,Number=1,Type=Integer,Description=\"Fragments clipped before the breakpoint\">",
        "##INFO=<ID=RIGHT,Number=1,Type=Integer,Description=\"Fragments clipped after the breakpoint\">",
        "##FILTER=<ID=OneEnd,Description=\"Breakpoint evidence at one end only, no call\">",
        "##FILTER=<ID=NoAllele,Description=\"Clips at both ends, but no allele was assembled\">",
        "##FILTER=<ID=LowSupport,Description=\"Too few supporting fragments\">",
        "##FILTER=<ID=Unexplained,Description=\"Assembled in a tandem repeat, with more unexplained than explained solid novel 31-mers\">",
        "##FILTER=<ID=Small,Description=\"Net change below the minimum size\">",
        "##FILTER=<ID=RefGenotype,Description=\"Reads favor the reference genotype\">",
        "##FILTER=<ID=LowQual,Description=\"Alternate allele not established\">",
        "##FILTER=<ID=LowAlleleFraction,Description=\"Too few discriminating reads carry the alternate allele\">",
        "##FILTER=<ID=Unbridged,Description=\"Some base of the assembled allele lies in too few closely fitting reads\">",
        "##FILTER=<ID=FlatDepth,Description=\"Deletion whose depth ratio is above the heterozygous expectation\">",
        "##FILTER=<ID=PairsOnly,Description=\"Imprecise deletion without depth evidence\">",
        "##FILTER=<ID=MaxDepth,Description=\"Depth at a breakend is above 3 times the contig median depth\">",
        "##FILTER=<ID=RepeatShift,Description=\"Cancelling opposite-sign tandem-repeat pair\">",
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
const MAX_SEQUENCE: i64 = 10_000;

/// A breakpoint no call explains: `OneEnd` if clips face one way only, `NoAllele` otherwise.
pub fn breakend(out: &mut impl Write, b: &crate::call::Breakend, contig: &str, fasta: &Fasta) -> std::io::Result<()> {
    let base = fasta.fetch(contig, b.pos - 1, b.pos);
    let base = String::from_utf8_lossy(&base).into_owned();
    let filter = if b.left.min(b.right) < 2 { "OneEnd" } else { "NoAllele" };
    writeln!(
        out,
        "{contig}\t{}\t.\t{base}\t<BRK>\t.\t{filter}\tSVTYPE=BRK;END={};LEFT={};RIGHT={};SUPPORT={}\tGT\t./.",
        b.pos,
        b.pos,
        b.left,
        b.right,
        b.left + b.right
    )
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
    };
    // Long replaced stretches are written symbolically: their sequence is no use to a reader
    // and would make the file enormous.
    let precise = c.alt.as_ref().filter(|a| c.end - c.start <= MAX_SEQUENCE && a.len() as i64 <= MAX_SEQUENCE);
    let (pos, end, reference, alt) = match precise {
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
            let anchor = fasta.fetch(contig, c.start - 1, c.start);
            let anchor = String::from_utf8_lossy(&anchor).into_owned();
            (c.start, c.end, anchor, format!("<{svtype}>"))
        }
    };
    let filter = if c.filters.is_empty() { "PASS".to_owned() } else { c.filters.join(";") };
    let mut info = if c.kind == Kind::Ins && c.alt.is_none() && c.svlen == 0 {
        format!("SVTYPE={svtype};END={end}")
    } else {
        format!("SVTYPE={svtype};SVLEN={};END={end}", c.svlen)
    };
    if !c.precise() {
        info.push_str(";IMPRECISE");
    }
    info.push_str(&format!(
        ";SUPPORT={};GAPR={};SR={};PE={};REFR={}",
        c.frags.len(),
        c.gap_reads,
        c.split_reads,
        c.pairs,
        c.ref_reads
    ));
    if let Some((a, r)) = c.span {
        info.push_str(&format!(";SPAN={a},{r}"));
    }
    if let Some(u) = c.unexplained {
        info.push_str(&format!(";UNEXP={u}"));
    }
    if let Some(b) = c.bridge {
        info.push_str(&format!(";BRIDGE={b}"));
    }
    if let Some(r) = c.depth_ratio {
        info.push_str(&format!(";DEPTHR={r:.2}"));
    }
    if let Some(n) = c.novelty {
        info.push_str(&format!(";UNX={};EXP={};UFRAG={}", n.unx, n.exp, n.ufrag));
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
        "{contig}\t{pos}\tsvx{id}\t{reference}\t{alt}\t{:.1}\t{filter}\t{info}\tGT:GQ:AD\t{}/{}:{:.0}:{},{}",
        c.qual,
        c.gt.0,
        c.gt.1,
        c.gq,
        c.ref_reads,
        c.frags.len()
    )
}
