//! VCF output. All coordinate conversion to VCF happens here.

use std::fmt::Write as _;
use std::io::Write;

use crate::bam::Contigs;
use crate::calling::{CallSet, Kind, SvCall};
use crate::error::Result;
use crate::reference::RefSource;

const HEADER: &str = "\
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End of the variant on the reference\">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Change in length\">
##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description=\"Breakpoints are uncertain\">
##INFO=<ID=DV,Number=1,Type=Integer,Description=\"Unique supporting fragments\">
##INFO=<ID=SR,Number=1,Type=Integer,Description=\"Split-read observations\">
##INFO=<ID=PE,Number=1,Type=Integer,Description=\"Discordant-pair observations\">
##INFO=<ID=INDEL,Number=1,Type=Integer,Description=\"CIGAR indel observations\">
##INFO=<ID=CL,Number=1,Type=Integer,Description=\"Clip observations\">
##FILTER=<ID=LowSupport,Description=\"Too few unique supporting fragments\">
##FILTER=<ID=NoAltSupport,Description=\"Too few reads prefer this allele to the reference\">
##FILTER=<ID=TooLong,Description=\"Duplicated sequence is too long to treat as an insertion\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype, not yet inferred\">
##ALT=<ID=DEL,Description=\"Deletion\">
##ALT=<ID=INS,Description=\"Insertion\">
";

/// Write calls, which must be sorted by contig and position.
pub fn write_vcf(
    mut out: impl Write,
    contigs: &Contigs,
    calls: &[SvCall],
    reference: &dyn RefSource,
    sample: &str,
) -> Result<()> {
    let io = |e| crate::Error::Io("VCF".to_owned(), e);
    let mut head = String::from("##fileformat=VCFv4.2\n##source=sv-caller\n");
    for (name, len) in contigs {
        let _ = writeln!(head, "##contig=<ID={name},length={len}>");
    }
    head += HEADER;
    let _ = writeln!(
        head,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}"
    );
    out.write_all(head.as_bytes()).map_err(io)?;
    for (i, c) in calls.iter().enumerate() {
        if c.kind == Kind::Unresolved {
            continue;
        }
        out.write_all(record(i, c, reference)?.as_bytes())
            .map_err(io)?;
    }
    Ok(())
}

/// Write every candidate, including those that produced no call, for inspection.
pub fn write_candidates(mut out: impl Write, set: &CallSet, contigs: &Contigs) -> Result<()> {
    let io = |e| crate::Error::Io("candidate table".to_owned(), e);
    writeln!(
        out,
        "contig\tstart\tend\tkind\tprecise\tinserted\tseq_len\tfragments\talt_support\talt_mismatches\tsources\tfilters"
    )
    .map_err(io)?;
    for c in &set.candidates {
        let contig = usize::try_from(c.tid)
            .ok()
            .and_then(|t| contigs.get(t))
            .map_or("?", |x| x.0.as_str());
        let sources: Vec<String> = c
            .sources
            .iter()
            .map(|(s, n)| format!("{}={n}", s.as_str()))
            .collect();
        let missing = || ".".to_owned();
        writeln!(
            out,
            "{contig}\t{}\t{}\t{:?}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.start,
            c.end,
            c.kind,
            c.precise,
            c.inserted.map_or_else(missing, |v| v.to_string()),
            c.seq.as_ref().map_or_else(missing, |s| s.len().to_string()),
            c.fragments.len(),
            c.alt_support.map_or_else(missing, |v| v.to_string()),
            c.alt_mismatches,
            sources.join(","),
            c.filters.join(","),
        )
        .map_err(io)?;
    }
    Ok(())
}

fn record(i: usize, c: &SvCall, reference: &dyn RefSource) -> Result<String> {
    // VCF POS is the 1-based anchor base just before the change. An event at the
    // start of a contig anchors on its first base instead.
    let anchor0 = c.start.saturating_sub(1);
    let anchor =
        String::from_utf8_lossy(&reference.fetch(&c.contig, anchor0, anchor0 + 1)?).into_owned();
    let anchor = if anchor.is_empty() {
        "N".to_owned()
    } else {
        anchor
    };
    let (svtype, alt, svlen) = match c.kind {
        Kind::Del => ("DEL", "<DEL>".to_owned(), Some(-((c.end - c.start) as i64))),
        Kind::Ins => match &c.seq {
            Some(s) => (
                "INS",
                format!("{anchor}{}", String::from_utf8_lossy(s)),
                Some(s.len() as i64),
            ),
            None => ("INS", "<INS>".to_owned(), c.inserted.map(i64::from)),
        },
        Kind::Unresolved => unreachable!("skipped by the caller"),
    };
    let filter = if c.filters.is_empty() {
        "PASS".to_owned()
    } else {
        c.filters.join(";")
    };
    let mut info = format!(
        "SVTYPE={svtype};END={};DV={}",
        c.end.max(c.start).max(anchor0 + 1),
        c.support
    );
    if let Some(l) = svlen {
        let _ = write!(info, ";SVLEN={l}");
    }
    if !c.precise {
        info += ";IMPRECISE";
    }
    for (source, n) in &c.sources {
        let key = match source.as_str() {
            "sr" => "SR",
            "pe" => "PE",
            "indel" => "INDEL",
            _ => "CL",
        };
        let _ = write!(info, ";{key}={n}");
    }
    Ok(format!(
        "{}\t{}\tsv{i}\t{anchor}\t{alt}\t.\t{filter}\t{info}\tGT\t./.\n",
        c.contig,
        anchor0 + 1
    ))
}
