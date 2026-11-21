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
##INFO=<ID=RSPAN_LLR,Number=1,Type=Float,Description=\"Repeat fragment-span ALT versus REF log likelihood ratio; not a calibrated probability\">\n\
##INFO=<ID=AFIT_N,Number=1,Type=Integer,Description=\"Unique fragments credited by the chosen allele fit; advisory and method-dependent\">
##INFO=<ID=AFIT_PEN,Number=1,Type=Integer,Description=\"Raw allele-fit penalty sum; mismatch counts for ANCHORED, integer WFA score divided by four per supporting read for WFA methods\">
##INFO=<ID=AFIT_METHOD,Number=1,Type=String,Description=\"Allele-fit method: ANCHORED, ALLELE_WFA, or REPEAT_WFA; penalties may include both reads of a fragment\">
##INFO=<ID=DUPEND,Number=1,Type=Integer,Description=\"Tandem duplication: the reference from POS+1 to this position is present twice in a row\">
##INFO=<ID=DEPTH_RATIO,Number=1,Type=Float,Description=\"Depth across an event relative to its flanks\">
##INFO=<ID=CIPOS,Number=2,Type=Integer,Description=\"Position confidence offsets for a symbolic insertion\">
##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description=\"Breakpoints are uncertain\">
##INFO=<ID=DV,Number=1,Type=Integer,Description=\"Unique supporting fragments\">
##INFO=<ID=SR,Number=1,Type=Integer,Description=\"Split-read observations\">
##INFO=<ID=PE,Number=1,Type=Integer,Description=\"Discordant-pair observations\">
##INFO=<ID=INDEL,Number=1,Type=Integer,Description=\"CIGAR indel observations\">
##INFO=<ID=CL,Number=1,Type=Integer,Description=\"Clip observations\">
##INFO=<ID=AS,Number=1,Type=Integer,Description=\"Assembly supporting fragments\">
##FILTER=<ID=SmallEvent,Description=\"Net size is below the configured SV minimum\">
##FILTER=<ID=UnresolvedJunction,Description=\"Pair-span candidate lacks a sequence-supported junction\">
##FILTER=<ID=LowSupport,Description=\"Too few unique supporting fragments\">
##FILTER=<ID=NoAltSupport,Description=\"Too few reads prefer this allele to the reference\">
##FILTER=<ID=NoAltPreference,Description=\"Too few local fragments prefer the alternate haplotype to reference\">\n\
##FILTER=<ID=UnexplainedReads,Description=\"Nearby reads fit neither this allele, reference, nor supported local alternate hypotheses\">\n\
##FILTER=<ID=LowRepeatSpanEvidence,Description=\"Repeat candidate lacks the selected fragment-span evidence threshold\">\n\
##FILTER=<ID=TooLong,Description=\"Duplicated sequence is too long to treat as an insertion\">
##FILTER=<ID=NoOutwardPairs,Description=\"A long tandem duplication has neither outward-facing pairs nor a gain in depth\">
##FILTER=<ID=NoDeletionSupport,Description=\"Large deletion contradicted by depth and fragment evidence\">
##FILTER=<ID=FlatDepth,Description=\"Depth across a long tandem duplication is no higher than beside it\">
##FILTER=<ID=GenotypeRef,Description=\"The likeliest diploid genotype at this locus is homozygous reference\">
##FILTER=<ID=LowAlleleGQ,Description=\"Too little posterior support for the reported allele\">
##FILTER=<ID=LowGQ,Description=\"Too little confidence that this locus differs from the reference\">
##INFO=<ID=ALLELE_GQ,Number=1,Type=Float,Description=\"Phred probability that no haplotype carries this allele\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype; a missing allele means another alternate allele, reported on its own line\">
##FORMAT=<ID=GQ,Number=1,Type=Float,Description=\"Phred probability that the likeliest diploid genotype at this locus is wrong\">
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
        "contig\tstart\tend\tkind\tprecise\tinserted\tseq_len\tfragments\talt_support\talt_mismatches\trepeat_span_llr\tsources\tfilters"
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
            "{contig}\t{}\t{}\t{:?}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.start,
            c.end,
            c.kind,
            c.precise,
            c.inserted.map_or_else(missing, |v| v.to_string()),
            c.seq.as_ref().map_or_else(missing, |s| s.len().to_string()),
            c.fragments.len(),
            c.alt_support.map_or_else(missing, |v| v.to_string()),
            c.alt_mismatches,
            c.repeat_span_log_likelihood
                .map_or_else(missing, |v| v.to_string()),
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
    // A resolved replacement must keep both alleles, including reference bases
    // removed between the two anchors. SVLEN is the net length change.
    let mut ref_allele = anchor.clone();
    let (svtype, alt, svlen) = match c.kind {
        Kind::Del => {
            if let Some(s) = &c.seq
                && !s.is_empty()
            {
                ref_allele.push_str(&String::from_utf8_lossy(
                    &reference.fetch(&c.contig, c.start, c.end)?,
                ));
                (
                    "DEL",
                    format!("{anchor}{}", String::from_utf8_lossy(s)),
                    Some(s.len() as i64 - (c.end - c.start) as i64),
                )
            } else {
                ("DEL", "<DEL>".to_owned(), Some(-((c.end - c.start) as i64)))
            }
        }
        Kind::Ins => match &c.seq {
            Some(s) => {
                ref_allele.push_str(&String::from_utf8_lossy(
                    &reference.fetch(&c.contig, c.start, c.end)?,
                ));
                (
                    "INS",
                    format!("{anchor}{}", String::from_utf8_lossy(s)),
                    Some(s.len() as i64 - (c.end - c.start) as i64),
                )
            }
            None => ("INS", "<INS>".to_owned(), c.inserted.map(i64::from)),
        },
        Kind::Unresolved => unreachable!("skipped by the caller"),
    };
    let filter = if c.filters.is_empty() {
        "PASS".to_owned()
    } else {
        c.filters.join(";")
    };
    // Symbolic INS occupies its REF anchor, not the span between competing
    // placements. Keep that uncertainty in CIPOS without inventing inserted size.
    let interval_end = c.end.max(c.start).max(anchor0 + 1);
    let symbolic_ins = c.kind == Kind::Ins && c.seq.is_none();
    let end = if symbolic_ins {
        anchor0 + 1
    } else {
        interval_end
    };
    let uncertain_ins = symbolic_ins && interval_end > end;
    let mut info = format!("SVTYPE={svtype};END={};DV={}", end, c.support);
    if uncertain_ins {
        let _ = write!(info, ";CIPOS=0,{}", interval_end - end);
    }
    if let Some(fit) = c.alt_fit {
        let _ = write!(
            info,
            ";AFIT_N={};AFIT_PEN={};AFIT_METHOD={}",
            fit.fragments,
            fit.penalty,
            fit.method.as_str()
        );
    }
    if let Some(score) = c.repeat_span_log_likelihood {
        let _ = write!(info, ";RSPAN_LLR={score}");
    }
    if let Some(l) = svlen {
        let _ = write!(info, ";SVLEN={l}");
    }
    if let Some((_, to)) = c.duplicated {
        let _ = write!(info, ";DUPEND={to}");
    }
    if let Some(ratio) = c.depth_ratio {
        let _ = write!(info, ";DEPTH_RATIO={ratio:.3}");
    }
    if !c.precise || uncertain_ins {
        info += ";IMPRECISE";
    }
    let mut counts = std::collections::BTreeMap::<&str, u32>::new();
    for (source, n) in &c.sources {
        let key = match source.as_str() {
            "sr" => "SR",
            "pe" => "PE",
            "indel" => "INDEL",
            "asm" => "AS",
            _ => "CL",
        };
        *counts.entry(key).or_default() += n;
    }
    for (key, n) in counts {
        let _ = write!(info, ";{key}={n}");
    }
    if let Some(g) = &c.genotype {
        let _ = write!(info, ";ALLELE_GQ={:.1}", g.allele_gq);
    }
    let (qual, sample) = match &c.genotype {
        Some(g) => {
            let gt = match (g.copies, g.compound) {
                (2, _) => "1/1",
                (1, true) => "./1",
                (1, false) => "0/1",
                _ => "0/0",
            };
            (format!("{:.1}", g.qual), format!("GT:GQ\t{gt}:{:.1}", g.gq))
        }
        None => (".".to_owned(), "GT\t./.".to_owned()),
    };
    Ok(format!(
        "{}\t{}\tsv{i}\t{ref_allele}\t{alt}\t{qual}\t{filter}\t{info}\t{sample}\n",
        c.contig,
        anchor0 + 1
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::MemoryRef;
    use std::collections::{BTreeMap, HashMap};

    #[test]
    fn symbolic_insertions_preserve_position_uncertainty_without_a_reference_span() {
        let reference = MemoryRef(HashMap::from([("c".to_owned(), b"ACGTACGTACGT".to_vec())]));
        let mut c = SvCall {
            contig: "c".into(),
            start: 4,
            end: 10,
            kind: Kind::Ins,
            seq: None,
            inserted: None,
            support: 3,
            sources: BTreeMap::new(),
            precise: true,
            repeat_span_log_likelihood: None,
            alt_fit: None,
            genotype: None,
            duplicated: None,
            depth_ratio: None,
            filters: Vec::new(),
        };
        let text = record(0, &c, &reference).unwrap();
        let fields: Vec<_> = text.split('\t').collect();
        assert_eq!((fields[1], fields[3], fields[4]), ("4", "T", "<INS>"));
        assert!(fields[7].contains("END=4;"));
        assert!(fields[7].contains("CIPOS=0,6"));
        assert!(fields[7].contains("IMPRECISE"));
        assert!(!fields[7].contains("SVLEN"));
        c.inserted = Some(150);
        let text = record(0, &c, &reference).unwrap();
        assert!(text.contains("END=4;") && text.contains("SVLEN=150"));
        c.start = 0;
        let text = record(0, &c, &reference).unwrap();
        assert!(text.contains("END=1;") && text.contains("CIPOS=0,9"));
    }

    #[test]
    fn deletion_replacement_preserves_inserted_bases_and_net_size() {
        let reference = MemoryRef(HashMap::from([("c".to_owned(), b"ACGTACGTACGT".to_vec())]));
        let mut call = SvCall {
            contig: "c".to_owned(),
            start: 4,
            end: 10,
            kind: Kind::Del,
            seq: Some(b"TT".to_vec()),
            inserted: None,
            support: 3,
            sources: BTreeMap::new(),
            precise: true,
            repeat_span_log_likelihood: None,
            alt_fit: None,
            genotype: None,
            duplicated: None,
            depth_ratio: None,
            filters: Vec::new(),
        };
        call.alt_fit = Some(crate::calling::AltFit {
            fragments: 3,
            penalty: 2,
            method: crate::calling::AltFitMethod::Anchored,
        });
        let text = record(0, &call, &reference).unwrap();
        let fields: Vec<_> = text.split('\t').collect();
        assert_eq!((fields[1], fields[3], fields[4]), ("4", "TACGTAC", "TTT"));
        assert!(fields[7].contains("SVLEN=-4"));
        assert!(fields[7].contains("AFIT_N=3;AFIT_PEN=2;AFIT_METHOD=ANCHORED"));
        assert!(fields[7].contains("END=10"));
        // Applying the VCF alleles produces exactly the caller's replacement haplotype.
        let result = format!("{}{}{}", "ACG", fields[4], "GT");
        assert_eq!(result, "ACGTTTGT");
        call.seq = None;
        call.repeat_span_log_likelihood = Some(4.5);
        call.filters.push("LowRepeatSpanEvidence");
        let pure = record(0, &call, &reference).unwrap();
        assert!(pure.contains("\tT\t<DEL>\t"));
        assert!(pure.contains("SVLEN=-6"));
        assert!(pure.contains("LowRepeatSpanEvidence"));
        assert!(pure.contains("RSPAN_LLR=4.5"));
    }

    #[test]
    fn a_genotyped_call_reports_its_genotype_and_qualities() {
        let reference = MemoryRef(HashMap::from([("c".to_owned(), b"ACGTACGTACGT".to_vec())]));
        let mut call = SvCall {
            contig: "c".to_owned(),
            start: 4,
            end: 10,
            kind: Kind::Del,
            seq: None,
            inserted: None,
            support: 3,
            sources: BTreeMap::new(),
            precise: true,
            repeat_span_log_likelihood: None,
            alt_fit: None,
            genotype: None,
            duplicated: None,
            depth_ratio: None,
            filters: Vec::new(),
        };
        let fields = |c: &SvCall| {
            let text = record(0, c, &reference).unwrap();
            let f: Vec<String> = text.trim_end().split('\t').map(str::to_owned).collect();
            (f[5].clone(), f[7].clone(), f[8].clone(), f[9].clone())
        };
        let (qual, _, format, sample) = fields(&call);
        assert_eq!(
            (qual.as_str(), format.as_str(), sample.as_str()),
            (".", "GT", "./.")
        );
        for (copies, compound, gt) in [(1, false, "0/1"), (2, false, "1/1"), (1, true, "./1")] {
            call.genotype = Some(crate::calling::CallGenotype {
                copies,
                compound,
                qual: 123.44,
                gq: 45.66,
                allele_gq: 40.0,
            });
            let (qual, info, format, sample) = fields(&call);
            assert_eq!(qual, "123.4");
            assert!(info.contains("ALLELE_GQ=40.0"), "{info}");
            assert_eq!(format, "GT:GQ");
            assert_eq!(sample, format!("{gt}:45.7"));
        }
    }

    #[test]
    fn resolved_insertion_replacing_reference_writes_both_alleles_and_net_size() {
        let reference = MemoryRef(HashMap::from([("c".to_owned(), b"ACGTACGTACGT".to_vec())]));
        let call = SvCall {
            contig: "c".to_owned(),
            start: 4,
            end: 6,
            kind: Kind::Ins,
            seq: Some(b"TTTTTT".to_vec()),
            inserted: Some(4),
            support: 3,
            sources: BTreeMap::from([
                (crate::evidence::Source::Clip, 2),
                (crate::evidence::Source::Realigned, 3),
                (crate::evidence::Source::Assembly, 4),
            ]),
            precise: true,
            repeat_span_log_likelihood: None,
            alt_fit: None,
            genotype: None,
            duplicated: None,
            depth_ratio: None,
            filters: Vec::new(),
        };
        let text = record(0, &call, &reference).unwrap();
        let fields: Vec<_> = text.split('\t').collect();
        assert_eq!((fields[1], fields[3], fields[4]), ("4", "TAC", "TTTTTTT"));
        assert!(!fields[7].contains("AFIT_"));
        assert!(HEADER.contains("##INFO=<ID=AFIT_METHOD,"));
        assert!(fields[7].contains("SVLEN=4"));
        assert!(fields[7].contains("AS=4"));
        assert!(fields[7].contains("CL=5"));
        assert_eq!(fields[7].matches("CL=").count(), 1);
    }
}
