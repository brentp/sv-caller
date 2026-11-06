//! Known sites from a VCF, treated as an allele catalog.
//!
//! Each site is simulated as `0/1` for its alternate allele, whatever the input
//! sample's genotype was. Records that cannot become an explicit allele are kept
//! as reported skips, and selection is deterministic for a given seed.

use std::collections::{BTreeMap, HashMap};
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use sha2::{Digest, Sha256};

use crate::case::{Allele, Case, CaseSource, SvKind, size_bin};
use crate::error::{Result, SkipReason, invalid, io_err};
use crate::gnomad::{Resolver, STRATUM_KEY, Symbolic, Tally, parse_symbolic};
use crate::reference::{Reference, hex};

/// One usable record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Site {
    pub id: String,
    pub allele: Allele,
    /// The reference bases the record claims for the allele's interval.
    pub ref_claim: Vec<u8>,
    pub genotype: String,
    pub annotations: BTreeMap<String, String>,
    /// For a symbolic record (`<DEL>`, `<DUP>`, `<INS:ME:ALU>`, ...): what to
    /// generate. `allele` is then a placeholder until [`SiteCatalog::to_cases`]
    /// builds the sequence against the reference.
    pub symbolic: Option<Symbolic>,
}

impl Site {
    /// The simulated kind: a duplication is an insertion of the reference span.
    pub fn kind(&self) -> SvKind {
        self.symbolic
            .as_ref()
            .map_or_else(|| self.allele.kind(), Symbolic::kind)
    }

    /// Absolute size in bases.
    pub fn size(&self) -> u64 {
        self.symbolic
            .as_ref()
            .map_or_else(|| self.allele.size(), |s| s.size)
    }

    /// The symbolic type, such as `DUP` or `INS:ME:ALU`; empty for explicit alleles.
    pub fn class(&self) -> &str {
        self.symbolic.as_ref().map_or("", |s| &s.class)
    }
}

/// Which records to load.
#[derive(Debug, Clone)]
pub struct CatalogFilter {
    /// Keep only these contigs. `None` keeps all.
    pub contigs: Option<Vec<String>>,
    /// Smallest absolute size. Smaller records are ignored, not reported as skips,
    /// since a benchmark VCF holds millions of small variants.
    pub min_size: u64,
    /// Accept records whose FILTER is not PASS.
    pub allow_filtered: bool,
    /// Read symbolic `<DEL>`, `<DUP>` and `<INS>` records, as in gnomAD-SV, as
    /// generated alleles. Off, they are reported as unsupported alleles.
    pub symbolic: bool,
}

impl Default for CatalogFilter {
    fn default() -> Self {
        Self {
            contigs: None,
            min_size: 50,
            allow_filtered: false,
            symbolic: false,
        }
    }
}

/// A parsed VCF: the usable sites, and why the others were skipped.
#[derive(Debug, Clone, Default)]
pub struct SiteCatalog {
    pub name: String,
    pub sites: Vec<Site>,
    pub skips: Vec<(String, SkipReason)>,
    /// With `symbolic`: how many records of each type were usable, unsupported,
    /// below the size floor, or filtered. Filtered records are counted here and
    /// not listed in `skips`, since a gnomAD chromosome has tens of thousands.
    pub tally: Tally,
}

impl SiteCatalog {
    /// Load a plain or gzipped VCF.
    pub fn load(path: impl AsRef<Path>, filter: &CatalogFilter) -> Result<Self> {
        let path = path.as_ref();
        let file = std::fs::File::open(path).map_err(io_err(path))?;
        let mut head = BufReader::new(file);
        let gz = head
            .fill_buf()
            .map_err(io_err(path))?
            .starts_with(&[0x1f, 0x8b]);
        let reader: Box<dyn Read> = if gz {
            Box::new(flate2::read::MultiGzDecoder::new(head))
        } else {
            Box::new(head)
        };
        let name = path
            .file_name()
            .map_or_else(String::new, |n| n.to_string_lossy().into_owned());
        let mut catalog = Self::parse(BufReader::with_capacity(1 << 20, reader), filter)
            .map_err(|e| invalid("VCF", format!("{}: {e}", path.display())))?;
        catalog.name = name;
        Ok(catalog)
    }

    /// Parse VCF text.
    pub fn parse(reader: impl BufRead, filter: &CatalogFilter) -> Result<Self> {
        let mut catalog = Self::default();
        let mut seen: HashMap<String, u32> = HashMap::new();
        for line in reader.lines() {
            let line = line.map_err(|e| invalid("VCF", e.to_string()))?;
            if line.starts_with('#') || line.is_empty() {
                continue;
            }
            let mut f = line.splitn(11, '\t');
            let (Some(contig), Some(pos), Some(vcf_id), Some(reference), Some(alt)) =
                (f.next(), f.next(), f.next(), f.next(), f.next())
            else {
                return Err(invalid(
                    "VCF record",
                    line.chars().take(80).collect::<String>(),
                ));
            };
            if let Some(allowed) = &filter.contigs
                && !allowed.iter().any(|c| c == contig)
            {
                continue;
            }
            // Fast path past the many small variants in a benchmark VCF.
            let longest = reference.len().max(alt.len()) as u64;
            if longest < filter.min_size && !alt.starts_with('<') {
                continue;
            }
            let (_qual, record_filter, info) = (f.next(), f.next().unwrap_or("."), f.next());
            let (format, sample) = (f.next(), f.next());
            let genotype = genotype_of(format, sample);
            let pos: u64 = pos
                .parse()
                .map_err(|_| invalid("VCF POS", pos.to_owned()))?;

            if filter.symbolic && alt.starts_with('<') {
                catalog.add_symbolic(
                    &mut seen,
                    filter,
                    Record {
                        contig,
                        pos,
                        vcf_id,
                        alt,
                        filter: record_filter,
                        info: info.unwrap_or("."),
                        genotype,
                    },
                );
                continue;
            }
            let label = format!("{contig}:{pos}");
            if alt.contains(',') {
                catalog.skips.push((label, SkipReason::Multiallelic));
                continue;
            }
            if !filter.allow_filtered && !matches!(record_filter, "PASS" | ".") {
                catalog.skips.push((
                    label,
                    SkipReason::FilteredRecord {
                        filter: record_filter.to_owned(),
                    },
                ));
                continue;
            }
            let allele = match Allele::from_vcf(contig, pos, reference.as_bytes(), alt.as_bytes()) {
                Ok(a) => a,
                Err(reason) => {
                    catalog.skips.push((label, reason));
                    continue;
                }
            };
            if allele.size() < filter.min_size {
                continue;
            }
            if allele.kind() == SvKind::Complex {
                catalog.skips.push((label, SkipReason::ComplexAllele));
                continue;
            }

            // Stable ID: a dipcall VCF has no IDs, and two haplotypes can hold
            // different alleles at one position.
            let mut h = Sha256::new();
            h.update(reference);
            h.update([0]);
            h.update(alt);
            let digest = hex(&h.finalize());
            let base = format!(
                "{contig}-{pos}-{}-{}-{}",
                allele.kind().as_str(),
                allele.size(),
                &digest[..6]
            );
            let n = seen.entry(base.clone()).or_default();
            *n += 1;
            let id = if *n == 1 { base } else { format!("{base}.{n}") };

            let prefix_trim = allele.start - (pos - 1);
            let ref_upper = reference.to_ascii_uppercase();
            let ref_claim = ref_upper.as_bytes()
                [prefix_trim as usize..(prefix_trim + allele.ref_len()) as usize]
                .to_vec();
            catalog.sites.push(Site {
                id,
                allele,
                ref_claim,
                genotype,
                annotations: parse_annotations(info.unwrap_or(".")),
                symbolic: None,
            });
        }
        Ok(catalog)
    }

    /// Add one symbolic record. Only PASS records are used; the others are counted.
    fn add_symbolic(
        &mut self,
        seen: &mut HashMap<String, u32>,
        filter: &CatalogFilter,
        r: Record<'_>,
    ) {
        let class = r.alt.trim_matches(['<', '>']);
        let mut count = |what: &str| {
            *self.tally.entry(format!("{what} {class}")).or_default() += 1;
        };
        if !filter.allow_filtered && !matches!(r.filter, "PASS" | ".") {
            count("not-pass");
            return;
        }
        let parsed = match parse_symbolic(r.contig, r.pos, r.alt, r.info) {
            Ok(Some(p)) => p,
            Ok(None) => return,
            Err(reason) => {
                count("unsupported");
                self.skips.push((format!("{}:{}", r.contig, r.pos), reason));
                return;
            }
        };
        let (allele, symbolic) = parsed;
        if symbolic.size < filter.min_size {
            count("below-size-floor");
            return;
        }
        // The VCF ID is unique per record in gnomAD-SV; it keeps the stable ID
        // distinct for two records of the same type and size at one position.
        let mut h = Sha256::new();
        h.update(r.vcf_id);
        h.update([0]);
        h.update(r.alt);
        let digest = hex(&h.finalize());
        let base = format!(
            "{}-{}-{}-{}-{}",
            r.contig,
            r.pos,
            symbolic.class.replace(':', "_"),
            symbolic.size,
            &digest[..6]
        );
        let n = seen.entry(base.clone()).or_default();
        *n += 1;
        let id = if *n == 1 { base } else { format!("{base}.{n}") };
        count("usable");
        let mut annotations = parse_annotations(r.info);
        annotations.insert(STRATUM_KEY.to_owned(), symbolic.class.clone());
        self.sites.push(Site {
            id,
            allele,
            ref_claim: Vec::new(),
            genotype: r.genotype,
            annotations,
            symbolic: Some(symbolic),
        });
    }

    /// Turn sites into cases, reporting those outside the scope or disagreeing
    /// with the reference. Sites are validated here so a REF mismatch is a skip
    /// before any simulation is done.
    ///
    /// A symbolic site's sequence is generated here from `seed`, the site and the
    /// reference alone. `to_cases` of the same sites with the same seed gives the
    /// same cases, and one site's payload does not depend on the others.
    pub fn to_cases(&self, sites: &[&Site], reference: &Reference, seed: u64) -> Result<Resolved> {
        let mut out = Resolved::default();
        let mut resolver = Resolver::new(reference, seed);
        for site in sites {
            if let Some(symbolic) = &site.symbolic {
                match resolver.resolve(&site.id, &site.allele, symbolic)? {
                    Ok(g) => {
                        let mut annotations = site.annotations.clone();
                        annotations.insert(STRATUM_KEY.to_owned(), g.stratum);
                        if g.fallback {
                            annotations.insert("mei_fallback".to_owned(), "true".to_owned());
                        }
                        out.cases.push(Case::new(
                            site.id.clone(),
                            g.allele,
                            CaseSource::KnownSite {
                                catalog: self.name.clone(),
                                site_id: site.id.clone(),
                                input_genotype: site.genotype.clone(),
                                annotations,
                                insert: g.insert,
                            },
                        ));
                    }
                    Err(reason) => out.skips.push((site.id.clone(), reason)),
                }
                continue;
            }
            let a = &site.allele;
            let Some(len) = reference.contig_len(&a.contig) else {
                out.skips.push((
                    site.id.clone(),
                    SkipReason::ContigOutOfScope {
                        contig: a.contig.clone(),
                    },
                ));
                continue;
            };
            if a.end > len || reference.fetch(&a.contig, a.start, a.end)? != site.ref_claim {
                out.skips.push((
                    site.id.clone(),
                    SkipReason::RefMismatch {
                        contig: a.contig.clone(),
                        pos: a.start,
                    },
                ));
                continue;
            }
            out.cases.push(Case::new(
                site.id.clone(),
                a.clone(),
                CaseSource::KnownSite {
                    catalog: self.name.clone(),
                    site_id: site.id.clone(),
                    input_genotype: site.genotype.clone(),
                    annotations: site.annotations.clone(),
                    insert: None,
                },
            ));
        }
        Ok(out)
    }
}

/// The fields of a VCF record that `add_symbolic` reads.
struct Record<'a> {
    contig: &'a str,
    pos: u64,
    vcf_id: &'a str,
    alt: &'a str,
    filter: &'a str,
    info: &'a str,
    genotype: String,
}

/// Cases resolved against a reference.
#[derive(Debug, Default)]
pub struct Resolved {
    pub cases: Vec<Case>,
    pub skips: Vec<(String, SkipReason)>,
}

fn genotype_of(format: Option<&str>, sample: Option<&str>) -> String {
    let index = format.and_then(|f| f.split(':').position(|k| k == "GT"));
    match (index, sample) {
        (Some(i), Some(s)) => s.trim_end().split(':').nth(i).unwrap_or(".").to_owned(),
        _ => ".".to_owned(),
    }
}

/// Keep only the INFO fields useful for stratifying results.
fn parse_annotations(info: &str) -> BTreeMap<String, String> {
    const KEEP: &[&str] = &[
        "TRF",
        "TRFperiod",
        "RM_clsfam",
        "RM_repeat",
        "REMAP",
        "SVTYPE",
    ];
    info.split(';')
        .filter_map(|kv| {
            let (k, v) = kv.split_once('=').unwrap_or((kv, ""));
            KEEP.contains(&k).then(|| (k.to_owned(), v.to_owned()))
        })
        .collect()
}

/// Half-open intervals by contig, such as benchmark regions.
#[derive(Debug, Clone, Default)]
pub struct Regions {
    by_contig: HashMap<String, Vec<(u64, u64)>>,
}

impl Regions {
    pub fn load_bed(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        let text = std::fs::read_to_string(path).map_err(io_err(path))?;
        Self::parse_bed(&text).map_err(|e| invalid("BED", format!("{}: {e}", path.display())))
    }

    pub fn parse_bed(text: &str) -> Result<Self> {
        let mut by_contig: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
        for line in text.lines() {
            if line.is_empty() || line.starts_with('#') || line.starts_with("track") {
                continue;
            }
            let mut f = line.split('\t');
            let parsed = (|| {
                let contig = f.next()?;
                let start: u64 = f.next()?.parse().ok()?;
                let end: u64 = f.next()?.parse().ok()?;
                Some((contig, start, end))
            })();
            let Some((contig, start, end)) = parsed else {
                return Err(invalid("BED line", line.to_owned()));
            };
            by_contig
                .entry(contig.to_owned())
                .or_default()
                .push((start, end));
        }
        for v in by_contig.values_mut() {
            v.sort_unstable();
            let mut merged: Vec<(u64, u64)> = Vec::with_capacity(v.len());
            for &(s, e) in v.iter() {
                match merged.last_mut() {
                    Some(last) if s <= last.1 => last.1 = last.1.max(e),
                    _ => merged.push((s, e)),
                }
            }
            *v = merged;
        }
        Ok(Self { by_contig })
    }

    /// True if `[start, end)` lies inside one region. A zero-length insertion
    /// point counts if it is strictly inside or on the edge of a region.
    pub fn contains(&self, contig: &str, start: u64, end: u64) -> bool {
        let Some(v) = self.by_contig.get(contig) else {
            return false;
        };
        let i = v.partition_point(|&(s, _)| s <= start);
        i > 0 && v[i - 1].1 >= end
    }
}

/// Symbolic class (empty for explicit alleles), kind, size-bin lower bound and
/// size-bin label. Explicit alleles order as (kind, size bin), as always.
type Stratum = (SvKind, String, u64, &'static str);

/// How a limited selection shares its picks among the strata.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Allocation {
    /// Proportional for symbolic catalogs, balanced otherwise.
    #[default]
    Auto,
    /// One pick per stratum in turn, so every type and size is equally represented.
    Balanced,
    /// Every stratum first gets `floor` picks, then further picks follow the strata's
    /// populations by the D'Hondt rule. The panel then resembles the catalog (mostly
    /// deletions, for gnomAD) while keeping every rare type visible.
    Proportional { floor: usize },
}

/// How to choose sites deterministically.
#[derive(Debug, Clone, Default)]
pub struct Selection {
    pub kinds: Option<Vec<SvKind>>,
    /// Keep only these symbolic classes, such as `DUP` or `INS:ME:ALU`.
    pub classes: Option<Vec<String>>,
    pub min_size: Option<u64>,
    pub max_size: Option<u64>,
    /// Keep the event inside these regions.
    pub regions: Option<Regions>,
    /// Take at most this many, balanced across type and size bins.
    pub limit: Option<usize>,
    pub allocation: Allocation,
    pub seed: u64,
}

impl Selection {
    /// Apply this selection. The result is stable for a given catalog and seed, and
    /// taking more sites only adds to the sites already chosen.
    pub fn apply<'a>(&self, catalog: &'a SiteCatalog) -> Selected<'a> {
        let mut outside = Vec::new();
        let mut strata: BTreeMap<Stratum, Vec<(String, &'a Site)>> = BTreeMap::new();
        for site in &catalog.sites {
            let a = &site.allele;
            if self
                .kinds
                .as_ref()
                .is_some_and(|k| !k.contains(&site.kind()))
                || self
                    .classes
                    .as_ref()
                    .is_some_and(|c| !c.iter().any(|c| c == site.class()))
                || self.min_size.is_some_and(|m| site.size() < m)
                || self.max_size.is_some_and(|m| site.size() > m)
            {
                continue;
            }
            if let Some(r) = &self.regions
                && !r.contains(&a.contig, a.start, a.end)
            {
                outside.push((site.id.clone(), SkipReason::OutsideRegions));
                continue;
            }
            let mut h = Sha256::new();
            h.update(site.id.as_bytes());
            h.update(self.seed.to_le_bytes());
            let order = hex(&h.finalize());
            // The bin's lower bound orders strata by size within a type.
            let bin = size_bin(site.size());
            let lower = bin_lower(site.size());
            strata
                .entry((site.kind(), site.class().to_owned(), lower, bin))
                .or_default()
                .push((order, site));
        }
        for v in strata.values_mut() {
            v.sort_by(|a, b| a.0.cmp(&b.0));
        }

        let symbolic = catalog.sites.iter().any(|s| s.symbolic.is_some());
        let allocation = match self.allocation {
            Allocation::Auto if symbolic => Allocation::Proportional { floor: 2 },
            Allocation::Auto => Allocation::Balanced,
            other => other,
        };
        let weights: Vec<usize> = strata.values().map(Vec::len).collect();
        let mut lists: Vec<_> = strata.into_values().map(Vec::into_iter).collect();
        let mut sites = Vec::new();
        let limit = self.limit.unwrap_or(usize::MAX);
        let mut taken = vec![0usize; lists.len()];
        let floor = match allocation {
            Allocation::Proportional { floor } => floor,
            _ => usize::MAX,
        };
        // Round-robin: all rounds when balanced, `floor` rounds when proportional.
        'rounds: for _ in 0..floor {
            let mut any = false;
            for (i, list) in lists.iter_mut().enumerate() {
                if sites.len() >= limit {
                    break 'rounds;
                }
                if let Some((_, s)) = list.next() {
                    sites.push(s);
                    taken[i] += 1;
                    any = true;
                }
            }
            if !any {
                break;
            }
        }
        if matches!(allocation, Allocation::Proportional { .. }) {
            // D'Hondt: the next pick goes to the stratum with the largest
            // population per pick already taken. It is house-monotone, so a larger
            // limit only extends the earlier selection.
            while sites.len() < limit {
                let next = (0..lists.len())
                    .filter(|&i| taken[i] < weights[i])
                    .max_by(|&a, &b| {
                        let (qa, qb) = (
                            weights[a] as u128 * (taken[b] as u128 + 1),
                            weights[b] as u128 * (taken[a] as u128 + 1),
                        );
                        // Ties go to the earlier stratum.
                        qa.cmp(&qb).then(b.cmp(&a))
                    });
                let Some(i) = next else { break };
                let (_, s) = lists[i].next().expect("stratum has sites left");
                sites.push(s);
                taken[i] += 1;
            }
        }
        Selected { sites, outside }
    }
}

fn bin_lower(size: u64) -> u64 {
    match size {
        0..=19 => 0,
        20..=29 => 20,
        30..=39 => 30,
        40..=49 => 40,
        50..=99 => 50,
        100..=299 => 100,
        300..=999 => 300,
        1_000..=4_999 => 1_000,
        5_000..=49_999 => 5_000,
        _ => 50_000,
    }
}

/// The result of a [`Selection`].
#[derive(Debug)]
pub struct Selected<'a> {
    pub sites: Vec<&'a Site>,
    pub outside: Vec<(String, SkipReason)>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::testing::write_fasta;

    const LONG_A: &str = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";

    fn vcf() -> String {
        let del_ref = format!("G{LONG_A}");
        let ins_alt = format!("C{}", "T".repeat(60));
        let header =
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n";
        [
            header.to_owned(),
            format!("c\t101\t.\t{del_ref}\tG\t30\t.\tTRF;SVTYPE=DEL\tGT:AD\t1|0:3,1\n"),
            format!("c\t201\t.\tC\t{ins_alt}\t30\tPASS\tRM_clsfam=SINE/Alu\tGT\t1|1\n"),
            format!("c\t301\t.\tC\t{ins_alt}\t30\tHET1;HET2\t.\tGT\t.|.\n"),
            "c\t401\t.\tA\t*\t30\t.\t.\tGT\t0|1\n".to_owned(),
            format!("c\t501\t.\tC\t{ins_alt},CG\t30\t.\t.\tGT\t1|2\n"),
            "c\t601\t.\tA\tG\t30\t.\t.\tGT\t0|1\n".to_owned(),
            format!("d\t101\t.\t{del_ref}\tG\t30\t.\t.\tGT\t0|1\n"),
            format!(
                "c\t701\t.\tG{}\tT{}\t30\t.\t.\tGT\t0|1\n",
                "C".repeat(60),
                "G".repeat(150)
            ),
        ]
        .concat()
    }

    fn catalog() -> SiteCatalog {
        SiteCatalog::parse(vcf().as_bytes(), &CatalogFilter::default()).unwrap()
    }

    #[test]
    fn explicit_alleles_are_parsed_and_others_reported() {
        let c = catalog();
        // DEL and INS on c, plus the DEL on d. The SNP is below the size floor and
        // is ignored rather than reported.
        assert_eq!(c.sites.len(), 3);
        let del = &c.sites[0];
        assert_eq!(del.allele.kind(), SvKind::Del);
        assert_eq!((del.allele.start, del.allele.end), (101, 161));
        assert_eq!(del.genotype, "1|0");
        assert!(del.annotations.contains_key("TRF"));
        assert_eq!(c.sites[1].allele.kind(), SvKind::Ins);
        assert_eq!(c.sites[1].allele.alt.len(), 60);

        let labels: Vec<_> = c.skips.iter().map(|(_, r)| r.label()).collect();
        assert!(labels.contains(&"filtered_record"), "{labels:?}");
        assert!(labels.contains(&"multiallelic"), "{labels:?}");
        assert!(labels.contains(&"complex_allele"), "{labels:?}");
        // `*` is shorter than the size floor, so like any small record it is ignored.
    }

    #[test]
    fn small_symbolic_records_are_reported_not_ignored() {
        let text = "c\t10\t.\tA\t<DEL>\t.\t.\tEND=500\tGT\t0/1\n";
        let c = SiteCatalog::parse(text.as_bytes(), &CatalogFilter::default()).unwrap();
        assert!(c.sites.is_empty());
        assert_eq!(c.skips[0].1.label(), "unsupported_allele");
    }

    #[test]
    fn contig_filter_applies() {
        let filter = CatalogFilter {
            contigs: Some(vec!["d".into()]),
            ..CatalogFilter::default()
        };
        let c = SiteCatalog::parse(vcf().as_bytes(), &filter).unwrap();
        assert_eq!(c.sites.len(), 1);
        assert_eq!(c.sites[0].allele.contig, "d");
    }

    #[test]
    fn genotype_does_not_change_the_simulated_experiment() {
        let c = catalog();
        // 1|1 in the input is still simulated as one carrying haplotype.
        let hom = &c.sites[1];
        assert_eq!(hom.genotype, "1|1");
        let r = {
            let dir = tempfile::tempdir().unwrap();
            let mut seq = vec![b'A'; 1000];
            seq[100] = b'G';
            seq[200] = b'C';
            let p = write_fasta(dir.path(), "r.fa", &[("c", &seq), ("d", &seq)], 60);
            let r = Reference::open(p).unwrap();
            let sites: Vec<&Site> = c.sites.iter().collect();
            let resolved = c.to_cases(&sites, &r, 1).unwrap();
            assert_eq!(resolved.cases.len(), 3, "{:?}", resolved.skips);
            resolved
        };
        assert!(matches!(
            r.cases[1].source,
            CaseSource::KnownSite { ref input_genotype, .. } if input_genotype == "1|1"
        ));
    }

    #[test]
    fn ref_mismatch_and_out_of_scope_are_skips() {
        let c = catalog();
        let dir = tempfile::tempdir().unwrap();
        // All C: the deletion's claimed run of A does not match.
        let seq = vec![b'C'; 1000];
        let r = Reference::open(write_fasta(dir.path(), "r.fa", &[("c", &seq)], 60)).unwrap();
        let sites: Vec<&Site> = c.sites.iter().collect();
        let resolved = c.to_cases(&sites, &r, 1).unwrap();
        let labels: Vec<_> = resolved.skips.iter().map(|(_, s)| s.label()).collect();
        assert!(labels.contains(&"ref_mismatch"), "{labels:?}");
        assert!(labels.contains(&"contig_out_of_scope"), "{labels:?}");
    }

    #[test]
    fn selection_is_stable_balanced_and_grows_monotonically() {
        let mut text = String::new();
        for i in 0..200u64 {
            let (size, pos) = (if i % 2 == 0 { 60 } else { 2_000 }, 10_000 * (i + 1));
            text += &format!("c\t{pos}\t.\tA{}\tA\t.\t.\t.\tGT\t0|1\n", "C".repeat(size));
        }
        let c = SiteCatalog::parse(text.as_bytes(), &CatalogFilter::default()).unwrap();
        let pick = |limit, seed| {
            let s = Selection {
                limit: Some(limit),
                seed,
                ..Selection::default()
            };
            s.apply(&c)
                .sites
                .iter()
                .map(|s| s.id.clone())
                .collect::<Vec<_>>()
        };
        assert_eq!(pick(10, 1), pick(10, 1));
        assert_ne!(pick(10, 1), pick(10, 2));
        assert_eq!(pick(10, 1), pick(30, 1)[..10]);
        let small = pick(10, 1).iter().filter(|i| i.contains("-60-")).count();
        assert_eq!(small, 5, "balanced across size bins");
    }

    fn gnomad_filter() -> CatalogFilter {
        CatalogFilter {
            symbolic: true,
            ..CatalogFilter::default()
        }
    }

    /// One gnomAD-style record: REF is `N`, the ALT is symbolic.
    fn gnomad_line(id: &str, pos: u64, alt: &str, filter: &str, info: &str) -> String {
        format!("c\t{pos}\t{id}\tN\t{alt}\t999\t{filter}\t{info}\n")
    }

    fn gnomad_vcf() -> String {
        [
            gnomad_line(
                "d1",
                5_000,
                "<DEL>",
                "PASS",
                "END=5300;SVLEN=300;SVTYPE=DEL",
            ),
            gnomad_line(
                "d2",
                6_000,
                "<DEL>",
                "LOWQUAL_WHAM_SR_DEL",
                "END=6300;SVLEN=300",
            ),
            gnomad_line("d3", 7_000, "<DEL>", "PASS", "END=7030;SVLEN=30;SVTYPE=DEL"),
            gnomad_line(
                "u1",
                8_000,
                "<DUP>",
                "PASS",
                "END=8200;SVLEN=200;SVTYPE=DUP",
            ),
            gnomad_line(
                "i1",
                9_000,
                "<INS:ME:ALU>",
                "PASS",
                "END=9050;SVLEN=281;SVTYPE=INS",
            ),
            gnomad_line(
                "i2",
                10_000,
                "<INS>",
                "PASS",
                "END=10002;SVLEN=90;SVTYPE=INS",
            ),
            gnomad_line("b1", 11_000, "<BND>", "PASS", "CHR2=d;END=5;SVTYPE=BND"),
            gnomad_line(
                "x1",
                12_000,
                "<CPX>",
                "PASS",
                "END=12900;SVLEN=900;SVTYPE=CPX",
            ),
            gnomad_line(
                "v1",
                13_000,
                "<INV>",
                "PASS",
                "END=13500;SVLEN=500;SVTYPE=INV",
            ),
            gnomad_line(
                "n1",
                14_000,
                "<CNV>",
                "PASS",
                "END=14500;SVLEN=500;SVTYPE=CNV",
            ),
        ]
        .concat()
    }

    #[test]
    fn symbolic_records_are_off_unless_asked_for() {
        let c = SiteCatalog::parse(gnomad_vcf().as_bytes(), &CatalogFilter::default()).unwrap();
        assert!(c.sites.is_empty());
    }

    #[test]
    fn gnomad_records_become_sites_and_the_rest_are_counted() {
        let c = SiteCatalog::parse(gnomad_vcf().as_bytes(), &gnomad_filter()).unwrap();
        let classes: Vec<_> = c
            .sites
            .iter()
            .map(|s| (s.class(), s.kind(), s.size()))
            .collect();
        assert_eq!(
            classes,
            [
                ("DEL", SvKind::Del, 300),
                ("DUP", SvKind::Ins, 200),
                ("INS:ME:ALU", SvKind::Ins, 281),
                ("INS", SvKind::Ins, 90),
            ]
        );
        assert!(c.sites[0].id.contains("-DEL-300-") && c.sites[2].id.contains("-INS_ME_ALU-281-"));
        // Unsupported PASS types are reported skips; non-PASS and tiny records
        // are only counted.
        let skips: Vec<_> = c.skips.iter().map(|(_, r)| r.label()).collect();
        assert_eq!(skips, ["unsupported_allele"; 4]);
        assert_eq!(c.tally["not-pass DEL"], 1);
        assert_eq!(c.tally["below-size-floor DEL"], 1);
        for t in ["BND", "CPX", "INV", "CNV"] {
            assert_eq!(c.tally[&format!("unsupported {t}")], 1, "{t}");
        }
        assert_eq!(c.tally["usable INS:ME:ALU"], 1);
    }

    #[test]
    fn gnomad_sites_become_cases_with_payload_sources() {
        let c = SiteCatalog::parse(gnomad_vcf().as_bytes(), &gnomad_filter()).unwrap();
        let seq = crate::sim::testing::random_seq(20_000, "gn");
        let dir = tempfile::tempdir().unwrap();
        let r = Reference::open(write_fasta(dir.path(), "r.fa", &[("c", &seq)], 60)).unwrap();
        let sites: Vec<&Site> = c.sites.iter().collect();
        let a = c.to_cases(&sites, &r, 7).unwrap();
        assert_eq!(a.cases.len(), 4, "{:?}", a.skips);
        let b = c.to_cases(&sites, &r, 7).unwrap();
        assert_eq!(a.cases, b.cases, "same seed, same alleles");
        assert_ne!(a.cases, c.to_cases(&sites, &r, 8).unwrap().cases);

        let alleles: Vec<_> = a.cases.iter().map(|k| k.allele().unwrap()).collect();
        assert_eq!((alleles[0].start, alleles[0].end), (5_000, 5_300));
        // The duplication repeats [POS, END) at POS.
        assert_eq!((alleles[1].start, alleles[1].end), (8_000, 8_000));
        assert_eq!(alleles[1].alt, r.fetch("c", 8_000, 8_200).unwrap());
        assert_eq!(alleles[2].alt.len(), 281);
        assert_eq!(alleles[3].alt.len(), 90);
        let strata: Vec<_> = a.cases.iter().map(Case::context_class).collect();
        assert_eq!(strata[0], "DEL");
        assert_eq!(strata[1], "DUP");
        assert!(strata[2].starts_with("INS:ME:ALU/"), "{strata:?}");
        assert!(strata[3].starts_with("INS/"), "{strata:?}");
        let CaseSource::KnownSite { insert, .. } = &a.cases[1].source else {
            panic!()
        };
        assert!(matches!(
            insert,
            Some(crate::case::InsertSource::TandemDuplication { .. })
        ));
        // A payload depends on its own site only, not on which others are present.
        let alone = c.to_cases(&sites[2..3], &r, 7).unwrap();
        assert_eq!(alone.cases[0], a.cases[2]);
    }

    #[test]
    fn gnomad_case_ids_and_catalog_text_do_not_reach_read_names() {
        let c = SiteCatalog::parse(gnomad_vcf().as_bytes(), &gnomad_filter()).unwrap();
        let seq = crate::sim::testing::random_seq(30_000, "gn");
        let dir = tempfile::tempdir().unwrap();
        let r = Reference::open(write_fasta(dir.path(), "r.fa", &[("c", &seq)], 60)).unwrap();
        let sites: Vec<&Site> = c.sites.iter().collect();
        let profile = crate::sim::testing::small_profile();
        for case in c.to_cases(&sites, &r, 7).unwrap().cases {
            let sim = crate::sim::simulate(&case, &r, &profile, 7)
                .unwrap()
                .unwrap();
            for o in sim.origins.iter().take(50) {
                for needle in [case.id.as_str(), "DUP", "DEL", "INS", "ALU", "gnomAD"] {
                    assert!(!o.qname.contains(needle), "{} has {needle}", o.qname);
                }
            }
        }
    }

    #[test]
    fn proportional_selection_follows_the_catalog_but_keeps_rare_strata() {
        let mut text = String::new();
        // 120 deletions, 20 duplications, 6 Alu insertions, all of one size bin.
        for i in 0..146u64 {
            let (alt, info) = match i {
                0..=119 => ("<DEL>", "END=%END%;SVLEN=120"),
                120..=139 => ("<DUP>", "END=%END%;SVLEN=120"),
                _ => ("<INS:ME:ALU>", "SVLEN=290"),
            };
            let pos = 3_000 * (i + 1);
            let info = info.replace("%END%", &(pos + 120).to_string());
            text += &gnomad_line(&format!("r{i}"), pos, alt, "PASS", &info);
        }
        let c = SiteCatalog::parse(text.as_bytes(), &gnomad_filter()).unwrap();
        let pick = |limit, allocation| {
            Selection {
                limit: Some(limit),
                allocation,
                seed: 4,
                ..Selection::default()
            }
            .apply(&c)
            .sites
            .iter()
            .map(|s| s.id.clone())
            .collect::<Vec<_>>()
        };
        let count = |ids: &[String], tag: &str| ids.iter().filter(|i| i.contains(tag)).count();
        let auto = pick(40, Allocation::Auto);
        assert_eq!(auto, pick(40, Allocation::Proportional { floor: 2 }));
        let (del, dup, alu) = (
            count(&auto, "-DEL-"),
            count(&auto, "-DUP-"),
            count(&auto, "-INS_ME_ALU-"),
        );
        assert_eq!(del + dup + alu, 40);
        assert!(alu >= 2 && dup >= 2, "floor keeps rare strata: {alu} {dup}");
        assert!(del > dup && dup > alu, "{del} {dup} {alu}");
        // Balanced is flat; larger limits extend smaller ones.
        let flat = pick(18, Allocation::Balanced);
        assert_eq!(
            [
                count(&flat, "-DEL-"),
                count(&flat, "-DUP-"),
                count(&flat, "-INS_ME_ALU-")
            ],
            [6; 3]
        );
        assert_eq!(pick(25, Allocation::Auto), auto[..25]);
        // Classes filter before allocation.
        let only = Selection {
            classes: Some(vec!["DUP".into()]),
            ..Selection::default()
        }
        .apply(&c);
        assert_eq!(only.sites.len(), 20);
    }

    #[test]
    fn regions_require_full_containment_and_merge_overlaps() {
        let r = Regions::parse_bed("c\t10\t20\nc\t15\t30\nc\t50\t60\n").unwrap();
        assert!(r.contains("c", 10, 30));
        assert!(!r.contains("c", 25, 55));
        assert!(!r.contains("c", 5, 12));
        assert!(r.contains("c", 55, 55), "insertion point");
        assert!(!r.contains("other", 10, 20));
        assert!(Regions::parse_bed("c\tx\t2\n").is_err());
    }
}
