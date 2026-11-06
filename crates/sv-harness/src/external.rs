//! Score another caller on exactly the reads the panel gives ours.
//!
//! A tool like Manta needs more reads than one case holds to estimate its library,
//! and starts slowly, so it cannot run per case. Instead [`assign_batches`] groups
//! cases whose contexts do not overlap, each group is merged into one BAM and called
//! once, and [`VcfCaller`] hands each case the calls inside its own context.
//!
//! Each case's reads carry a name tag unique to the case, which is how a
//! [`VcfCaller`] finds the batch without knowing anything about the case.

use std::collections::BTreeMap;
use std::io::{BufRead, BufReader};
use std::path::Path;

use sha2::{Digest, Sha256};

use crate::bam::AlignedSample;
use crate::caller::{Call, CallKind, Caller, CallerError, CallerInput, CallerOutput};
use crate::error::{Error, Result};
use crate::reference::Reference;
use crate::sim::Region;

/// The manifest an export writes beside its case BAMs.
pub const BATCH_MANIFEST: &str = "batches.tsv";

/// One exported case: which batch it joined, and the tag on its reads.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BatchEntry {
    pub batch: usize,
    pub tag: String,
    pub case_id: String,
    pub bam: String,
    /// SHA-256 of the BAM exported for this case. Prevents scoring stale VCFs
    /// after changing the simulation profile or aligner.
    pub sha256: String,
}

/// Assign regions to batches so that no batch holds two regions within `gap` of each
/// other. Each goes to the least-loaded batch that can take it, so batches come out
/// about equal: a very small one would have too few reads for a library estimate.
pub fn assign_batches(regions: &[Region], gap: u64) -> Vec<usize> {
    let mut order: Vec<usize> = (0..regions.len()).collect();
    order.sort_by_key(|&i| (&regions[i].contig, regions[i].start));
    // Per batch: how many regions, and the furthest end reached on each contig.
    let mut batches: Vec<(usize, BTreeMap<&str, u64>)> = Vec::new();
    let mut assigned = vec![0; regions.len()];
    for i in order {
        let r = &regions[i];
        let free = |b: &(usize, BTreeMap<&str, u64>)| {
            b.1.get(r.contig.as_str())
                .is_none_or(|&end| end.saturating_add(gap) <= r.start)
        };
        let chosen = batches
            .iter()
            .enumerate()
            .filter(|(_, b)| free(b))
            .min_by_key(|(n, b)| (b.0, *n))
            .map(|(n, _)| n)
            .unwrap_or_else(|| {
                batches.push((0, BTreeMap::new()));
                batches.len() - 1
            });
        let batch = &mut batches[chosen];
        batch.0 += 1;
        batch.1.insert(r.contig.as_str(), r.end);
        assigned[i] = chosen;
    }
    assigned
}

/// The tag shared by a case's read names.
pub fn name_tag_of(qname: &[u8]) -> Option<&[u8]> {
    let colon = qname.iter().rposition(|&b| b == b':')?;
    Some(&qname[..colon])
}

pub fn write_manifest(path: impl AsRef<Path>, entries: &[BatchEntry]) -> Result<()> {
    let path = path.as_ref();
    let mut text = String::from("#batch\ttag\tcase_id\tbam\tsha256\n");
    for e in entries {
        text += &format!(
            "{}\t{}\t{}\t{}\t{}\n",
            e.batch, e.tag, e.case_id, e.bam, e.sha256
        );
    }
    std::fs::write(path, text).map_err(|e| invalid(path, e))
}

/// Identity of the exact reads and alignment records supplied to a caller.
pub fn alignment_digest(sample: &AlignedSample) -> String {
    format!("{:x}", Sha256::digest(sample.to_bam_bytes()))
}

fn invalid(path: &Path, e: impl std::fmt::Display) -> Error {
    crate::error::invalid("external calls", format!("{}: {e}", path.display()))
}

/// One VCF record, before anything that needs the reference.
#[derive(Debug, Clone, PartialEq, Eq)]
struct VcfRecord {
    contig: String,
    start: u64,
    end: u64,
    kind: RecordKind,
    alt: Option<Vec<u8>>,
    inserted_len: Option<u64>,
    support: Option<u32>,
    filters: Vec<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RecordKind {
    Del,
    Ins,
    /// A tandem duplication, which is an insertion of the reference span.
    Dup,
    Other,
}

fn info<'a>(field: &'a str, key: &str) -> Option<&'a str> {
    field.split(';').find_map(|kv| {
        let (k, v) = kv.split_once('=')?;
        (k == key).then_some(v)
    })
}

/// Parse one VCF data line. Each breakend pair yields a single record.
fn parse_record(line: &str) -> Option<VcfRecord> {
    let f: Vec<&str> = line.split('\t').collect();
    if f.len() < 8 {
        return None;
    }
    // Manta names breakend mates `...:0` and `...:1`.
    if f[4].contains(['[', ']']) && !f[2].ends_with(":0") {
        return None;
    }
    let pos: u64 = f[1].parse().ok()?;
    let (contig, reference, alt, field) = (f[0].to_owned(), f[3], f[4], f[7]);
    let svtype = info(field, "SVTYPE").unwrap_or("");
    let end_info = info(field, "END").and_then(|v| v.parse::<u64>().ok());
    let svlen = info(field, "SVLEN")
        .and_then(|v| v.split(',').next())
        .and_then(|v| v.parse::<i64>().ok());
    let filters = match f[6] {
        "PASS" | "." => Vec::new(),
        other => other.split(';').map(str::to_owned).collect(),
    };
    // Spanning pairs and split reads for the alternate allele, from the sample.
    let support = (f.len() > 9).then(|| alt_support(f[8], f[9])).flatten();
    // VCF's POS is the base before the event, which makes it the 0-based start.
    let mut record = VcfRecord {
        contig,
        start: pos,
        end: pos,
        kind: RecordKind::Other,
        alt: None,
        inserted_len: None,
        support,
        filters,
    };
    if alt.starts_with('<') {
        record.end = end_info.unwrap_or(pos).max(pos);
        match svtype {
            "DEL" => record.kind = RecordKind::Del,
            "INS" => {
                record.kind = RecordKind::Ins;
                record.end = pos;
                record.inserted_len = svlen.map(i64::unsigned_abs);
            }
            "DUP" => record.kind = RecordKind::Dup,
            _ => {}
        }
    } else if !alt.contains(['[', ']']) {
        // Sequence-resolved: both alleles start with the anchor base.
        let inserted = alt.as_bytes().get(1..)?.to_vec();
        let ref_span = reference.len().checked_sub(1)? as u64;
        record.end = pos + ref_span;
        record.kind = if ref_span > inserted.len() as u64 {
            RecordKind::Del
        } else {
            RecordKind::Ins
        };
        record.alt = Some(inserted);
    }
    Some(record)
}

fn alt_support(format: &str, sample: &str) -> Option<u32> {
    let keys: Vec<&str> = format.split(':').collect();
    let values: Vec<&str> = sample.split(':').collect();
    let mut any = false;
    let mut total = 0;
    for key in ["PR", "SR"] {
        if let Some(i) = keys.iter().position(|k| *k == key)
            && let Some(alt) = values.get(i).and_then(|v| v.split(',').nth(1))
            && let Ok(n) = alt.parse::<u32>()
        {
            total += n;
            any = true;
        }
    }
    any.then_some(total)
}

fn read_vcf(path: &Path) -> Result<Vec<VcfRecord>> {
    let file = std::fs::File::open(path).map_err(|e| invalid(path, e))?;
    let reader = BufReader::new(flate2::read::MultiGzDecoder::new(file));
    let mut out = Vec::new();
    for line in reader.lines() {
        let line = line.map_err(|e| invalid(path, e))?;
        if !line.starts_with('#') {
            out.extend(parse_record(&line));
        }
    }
    Ok(out)
}

/// Hands each case the calls another tool made inside its context.
pub struct VcfCaller {
    name: String,
    batch_of_tag: BTreeMap<Vec<u8>, (usize, String)>,
    calls: Vec<Vec<VcfRecord>>,
}

impl VcfCaller {
    /// Load from an export directory: `batches.tsv`, and for each batch N the VCF at
    /// `batch-N/<vcf>` under `dir`.
    pub fn load(dir: impl AsRef<Path>, name: &str, vcf: &str) -> Result<Self> {
        let dir = dir.as_ref();
        let manifest = dir.join(BATCH_MANIFEST);
        let text = std::fs::read_to_string(&manifest).map_err(|e| invalid(&manifest, e))?;
        let mut batch_of_tag = BTreeMap::new();
        let mut last = 0;
        let mut batch_hashes: BTreeMap<usize, Sha256> = BTreeMap::new();
        for line in text.lines().filter(|l| !l.starts_with('#')) {
            let mut f = line.split('\t');
            let (Some(batch), Some(tag)) = (f.next(), f.next()) else {
                return Err(invalid(&manifest, format!("bad line: {line}")));
            };
            let batch: usize = batch.parse().map_err(|e| invalid(&manifest, e))?;
            let digest = f
                .nth(2)
                .filter(|s| s.len() == 64 && s.bytes().all(|b| b.is_ascii_hexdigit()))
                .ok_or_else(|| {
                    invalid(
                        &manifest,
                        "missing BAM digest; regenerate with --export-batches",
                    )
                })?;
            if batch_of_tag
                .insert(tag.as_bytes().to_vec(), (batch, digest.to_owned()))
                .is_some()
            {
                return Err(invalid(&manifest, format!("duplicate read tag: {tag}")));
            }
            let hash = batch_hashes.entry(batch).or_default();
            hash.update(line.as_bytes());
            hash.update(b"\n");
            last = last.max(batch);
        }
        for (batch, hash) in batch_hashes {
            let stamp = dir.join(format!("batch-{batch}/input.sha256"));
            let recorded = std::fs::read_to_string(&stamp).map_err(|e| invalid(&stamp, e))?;
            if recorded.trim() != format!("{:x}", hash.finalize()) {
                return Err(invalid(
                    &stamp,
                    "VCF inputs differ from the manifest; rerun the external caller",
                ));
            }
        }
        if batch_of_tag.is_empty() {
            return Err(invalid(&manifest, "no exported cases"));
        }
        let calls = (0..=last)
            .map(|n| read_vcf(&dir.join(format!("batch-{n}")).join(vcf)))
            .collect::<Result<Vec<_>>>()?;
        Ok(Self {
            name: name.to_owned(),
            batch_of_tag,
            calls,
        })
    }

    fn to_call(r: &VcfRecord, reference: &Reference) -> std::result::Result<Call, CallerError> {
        let mut call = Call {
            contig: r.contig.clone(),
            start: r.start,
            end: r.end,
            kind: match r.kind {
                RecordKind::Del => CallKind::Del,
                RecordKind::Ins | RecordKind::Dup => CallKind::Ins,
                RecordKind::Other => CallKind::Other,
            },
            alt: r.alt.clone(),
            inserted_len: r.inserted_len,
            support: r.support,
            repeat_span_log_likelihood: None,
            alt_fit: None,
            filters: r.filters.clone(),
        };
        if r.kind == RecordKind::Dup {
            let seq = reference.fetch(&r.contig, r.start, r.end)?;
            call.end = r.start;
            call.inserted_len = Some(seq.len() as u64);
            call.alt = Some(seq);
        }
        Ok(call)
    }
}

impl Caller for VcfCaller {
    fn name(&self) -> &str {
        &self.name
    }

    fn call(&self, input: &CallerInput<'_>) -> std::result::Result<CallerOutput, CallerError> {
        let Some(first) = input.alignments.records().next() else {
            return Ok(CallerOutput::default());
        };
        let tag = name_tag_of(first.qname()).ok_or("a read name has no case tag")?;
        let (batch, digest) = self
            .batch_of_tag
            .get(tag)
            .ok_or("this case is not in the exported manifest")?;
        if alignment_digest(input.alignments) != *digest {
            return Err(
                "alignments differ from the exported BAM; regenerate batches and external calls"
                    .into(),
            );
        }
        let region = input.region;
        let calls = self.calls[*batch]
            .iter()
            .filter(|r| {
                // At an end of the call, so a long one is not extra in every case it spans.
                let inside = |p: u64| (region.start..=region.end).contains(&p);
                r.contig == region.contig && (inside(r.start) || inside(r.end))
            })
            .map(|r| Self::to_call(r, input.reference))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        Ok(CallerOutput { calls, trace: None })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn region(contig: &str, start: u64, end: u64) -> Region {
        Region {
            contig: contig.to_owned(),
            start,
            end,
        }
    }

    #[test]
    fn external_calls_are_bound_to_the_manifest_and_exact_bam() {
        use crate::bam::{BamHeader, HeaderContig, RecordBuilder};
        use crate::profile::MateTags;
        use std::io::Write;
        let dir = tempfile::tempdir().unwrap();
        let header = BamHeader::for_simulation(
            vec![HeaderContig {
                name: "c".into(),
                len: 1000,
            }],
            "test",
        );
        let make_sample = |base| {
            let mut r = RecordBuilder::new("tag:0", 0, 0, 100, &[(b'M', 50)]);
            r.seq = vec![base; 50];
            AlignedSample::prepare(header.clone(), vec![r.build()], MateTags::Absent).unwrap()
        };
        let sample = make_sample(b'A');
        let manifest = dir.path().join(BATCH_MANIFEST);
        write_manifest(
            &manifest,
            &[BatchEntry {
                batch: 0,
                tag: "tag".into(),
                case_id: "test".into(),
                bam: "case.bam".into(),
                sha256: alignment_digest(&sample),
            }],
        )
        .unwrap();
        let batch = dir.path().join("batch-0");
        std::fs::create_dir(&batch).unwrap();
        let mut gz = flate2::write::GzEncoder::new(
            std::fs::File::create(batch.join("calls.vcf.gz")).unwrap(),
            flate2::Compression::default(),
        );
        writeln!(gz, "c\t400\tx\tA\t<INS>\t50\tPASS\tSVTYPE=INS;SVLEN=100").unwrap();
        gz.finish().unwrap();
        let text = std::fs::read_to_string(&manifest).unwrap();
        let row = text.lines().find(|l| !l.starts_with('#')).unwrap();
        std::fs::write(
            batch.join("input.sha256"),
            format!("{:x}", Sha256::digest(format!("{row}\n"))),
        )
        .unwrap();
        let caller = VcfCaller::load(dir.path(), "test", "calls.vcf.gz").unwrap();
        let fasta = dir.path().join("ref.fa");
        std::fs::write(&fasta, format!(">c\n{}\n", "A".repeat(1000))).unwrap();
        std::fs::write(dir.path().join("ref.fa.fai"), "c\t1000\t3\t1000\t1001\n").unwrap();
        let reference = Reference::open(fasta).unwrap();
        let region = region("c", 0, 1000);
        let input = CallerInput {
            alignments: &sample,
            reference: &reference,
            region: &region,
            library: None,
        };
        assert_eq!(caller.call(&input).unwrap().calls.len(), 1);
        let changed = make_sample(b'C');
        let changed_input = CallerInput {
            alignments: &changed,
            ..input
        };
        assert!(
            caller
                .call(&changed_input)
                .unwrap_err()
                .to_string()
                .contains("alignments differ")
        );
        std::fs::write(batch.join("input.sha256"), "stale").unwrap();
        assert!(VcfCaller::load(dir.path(), "test", "calls.vcf.gz").is_err());
        // A legacy export has no checksum and must be regenerated.
        std::fs::write(manifest, "0\ttag\ttest\tcase.bam\n").unwrap();
        assert!(VcfCaller::load(dir.path(), "test", "calls.vcf.gz").is_err());
    }

    #[test]
    fn batches_never_hold_nearby_regions() {
        let regions = vec![
            region("a", 0, 100),
            region("a", 50, 150),
            region("a", 150, 200),
            region("a", 400, 500),
            region("b", 0, 100),
        ];
        let b = assign_batches(&regions, 10);
        for i in 0..regions.len() {
            for j in 0..i {
                if b[i] == b[j] && regions[i].contig == regions[j].contig {
                    let (x, y) = (&regions[i], &regions[j]);
                    assert!(x.start >= y.end + 10 || y.start >= x.end + 10, "{i} {j}");
                }
            }
        }
        assert_ne!(b[0], b[1]);
    }

    #[test]
    fn batches_come_out_balanced() {
        let regions: Vec<Region> = (0..10).map(|i| region("a", i * 10, i * 10 + 15)).collect();
        let b = assign_batches(&regions, 0);
        let count = |n: usize| b.iter().filter(|&&x| x == n).count();
        assert_eq!(count(0), 5);
        assert_eq!(count(1), 5);
    }

    #[test]
    fn tag_is_everything_before_the_last_colon() {
        assert_eq!(name_tag_of(b"abc:12"), Some(&b"abc"[..]));
        assert_eq!(name_tag_of(b"abc"), None);
    }

    const FORMAT: &str = "PR:SR\t10,3:12,4";

    #[test]
    fn symbolic_deletion_uses_the_base_before_as_start() {
        let line = format!(
            "chr1\t100\tMantaDEL:1\tA\t<DEL>\t50\tPASS\tEND=300;SVTYPE=DEL;SVLEN=-200\t{FORMAT}"
        );
        let r = parse_record(&line).unwrap();
        assert_eq!((r.start, r.end, r.kind), (100, 300, RecordKind::Del));
        assert_eq!(r.support, Some(7));
        assert!(r.filters.is_empty());
    }

    #[test]
    fn sequence_resolved_alleles_drop_the_anchor() {
        let r = parse_record("chr1\t100\tx\tA\tACGT\t50\tPASS\tSVTYPE=INS\n".trim()).unwrap();
        assert_eq!((r.start, r.end, r.kind), (100, 100, RecordKind::Ins));
        assert_eq!(r.alt.as_deref(), Some(&b"CGT"[..]));

        let r = parse_record("chr1\t100\tx\tACGTA\tA\t50\tMinQUAL\tSVTYPE=DEL").unwrap();
        assert_eq!((r.start, r.end, r.kind), (100, 104, RecordKind::Del));
        assert_eq!(r.alt.as_deref(), Some(&b""[..]));
        assert_eq!(r.filters, vec!["MinQUAL"]);
    }

    #[test]
    fn an_insertion_with_no_length_stays_unknown() {
        let r =
            parse_record("chr1\t100\tx\tA\t<INS>\t50\tPASS\tEND=100;SVTYPE=INS;LEFT_SVINSSEQ=AC")
                .unwrap();
        assert_eq!((r.start, r.end, r.kind), (100, 100, RecordKind::Ins));
        assert_eq!(r.inserted_len, None);
    }

    #[test]
    fn breakend_pairs_yield_one_record() {
        let keep = "chr1\t100\tMantaBND:1:0:1:0:0:0:0\tA\t]chr2:5]A\t50\tPASS\tSVTYPE=BND";
        let drop = "chr1\t100\tMantaBND:1:0:1:0:0:0:1\tA\t]chr2:5]A\t50\tPASS\tSVTYPE=BND";
        assert_eq!(parse_record(keep).unwrap().kind, RecordKind::Other);
        assert!(parse_record(drop).is_none());
    }
}
