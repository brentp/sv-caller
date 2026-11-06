//! Local diploid read simulation.
//!
//! Builds reference and alternate haplotypes around a case, samples fragments
//! from them, and keeps the origin of every fragment in a side table. Read names
//! are opaque, so production code has no route to truth through a QNAME.
//!
//! [`HapMap`] converts haplotype to reference coordinates. It is deliberately
//! independent of the caller, so the two cannot agree on the same bug.

use std::borrow::Cow;
use std::collections::HashMap;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::case::{Allele, Case, CaseKind};
use crate::error::{Result, SkipReason};
use crate::profile::SimProfile;
use crate::reference::{Reference, hex};
use crate::rng::Stream;

/// A half-open reference interval.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Region {
    pub contig: String,
    pub start: u64,
    pub end: u64,
}

impl Region {
    pub fn len(&self) -> u64 {
        self.end - self.start
    }
    pub fn is_empty(&self) -> bool {
        self.start == self.end
    }
}

/// The two simulated haplotypes. `B` carries the event if there is one.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Hap {
    A,
    B,
}

/// What a fragment can say about the event, from simulation alone.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Relation {
    /// From the alternate haplotype, with a read crossing or inside the change.
    AltRead,
    /// From the alternate haplotype, spanning the change between its reads.
    AltSpan,
    /// From the reference haplotype, crossing where the change would be.
    RefSpanning,
    /// No relationship to the event. Everything in a null is background.
    Background,
}

/// A contiguous reference interval, half-open, that a read was sampled from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct RefSegment {
    pub start: u64,
    pub end: u64,
}

/// Where one read came from.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ReadOrigin {
    /// Reference intervals in haplotype order. Empty if entirely inserted.
    pub segments: Vec<RefSegment>,
    /// Bases from inserted sequence, which have no reference position.
    pub inserted_bases: u32,
    /// Bases on the shorter side of the junction, for reads that cross one; or
    /// the bases inside an insertion. Zero otherwise.
    pub junction_overhang: u32,
    pub reverse: bool,
}

/// Side-table entry for one fragment, keyed by opaque QNAME.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FragmentOrigin {
    pub qname: String,
    pub hap: Hap,
    pub hap_start: u64,
    pub hap_end: u64,
    pub relation: Relation,
    /// For a fragment from the event's haplotype that spans the whole change: bases
    /// of fragment beyond the change on its shorter side. Zero otherwise.
    pub span_anchor: u32,
    pub r1: ReadOrigin,
    pub r2: ReadOrigin,
}

/// One simulated read pair.
#[derive(Debug, Clone)]
pub struct SimFragment {
    pub qname: String,
    pub seq1: Vec<u8>,
    pub seq2: Vec<u8>,
    pub qual1: Vec<u8>,
    pub qual2: Vec<u8>,
}

/// The simulation of one case, before alignment.
#[derive(Debug, Clone)]
pub struct SimulatedCase {
    pub case: Case,
    pub seed: u64,
    /// The whole context handed to the aligner and caller.
    pub context: Region,
    /// True if the context was clipped by a contig end. A miss in such a case
    /// may be truncation, not caller failure.
    pub truncated: bool,
    pub fragments: Vec<SimFragment>,
    pub origins: Vec<FragmentOrigin>,
    /// Fragments discarded because they touched an `N`.
    pub discarded_n: u64,
}

impl SimulatedCase {
    pub fn origin_by_qname(&self) -> HashMap<&str, &FragmentOrigin> {
        self.origins.iter().map(|o| (o.qname.as_str(), o)).collect()
    }
}

/// Haplotype-to-reference coordinates for a context with at most one change.
///
/// Haplotype `[0, left)` maps to the reference from `ctx_start`. The next
/// `alt_len` bases are inserted. The rest resumes at reference `resume`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HapMap {
    pub ctx_start: u64,
    pub left: u64,
    pub alt_len: u64,
    pub resume: u64,
}

impl HapMap {
    /// A haplotype with no change.
    pub fn identity(ctx_start: u64, len: u64) -> Self {
        Self {
            ctx_start,
            left: len,
            alt_len: 0,
            resume: ctx_start + len,
        }
    }

    /// A haplotype carrying `allele`.
    pub fn with_allele(ctx_start: u64, allele: &Allele) -> Self {
        Self {
            ctx_start,
            left: allele.start - ctx_start,
            alt_len: allele.alt.len() as u64,
            resume: allele.end,
        }
    }

    /// Reference segments and inserted-base count for haplotype `[a, b)`.
    pub fn map(&self, a: u64, b: u64) -> (Vec<RefSegment>, u32) {
        let (ins_start, ins_end) = (self.left, self.left + self.alt_len);
        let mut segments = Vec::with_capacity(2);
        if a < ins_start {
            segments.push(RefSegment {
                start: self.ctx_start + a,
                end: self.ctx_start + b.min(ins_start),
            });
        }
        if b > ins_end {
            let from = a.max(ins_end);
            segments.push(RefSegment {
                start: self.resume + (from - ins_end),
                end: self.resume + (b - ins_end),
            });
        }
        let inserted = b.min(ins_end).saturating_sub(a.max(ins_start));
        (segments, inserted as u32)
    }

    /// Junction overhang of haplotype `[a, b)` against the change at this map's
    /// breakpoint: bases on the short side, or bases inside an insertion.
    fn overhang(&self, a: u64, b: u64) -> u32 {
        let (l, r) = (self.left, self.left + self.alt_len);
        if self.alt_len == 0 {
            if a < l && b > l {
                return (l - a).min(b - l) as u32;
            }
            return 0;
        }
        b.min(r).saturating_sub(a.max(l)) as u32
    }
}

/// Piecewise origins for a haplotype with background indels. Inserted bases have
/// no reference coordinate. The event map is separate so background junctions
/// never count as informative support for the target SV.
#[derive(Clone)]
struct OriginMap {
    event: HapMap,
    pieces: Vec<(u64, u64, Option<u64>)>,
}
impl OriginMap {
    fn map(&self, a: u64, b: u64) -> (Vec<RefSegment>, u32) {
        if self.pieces.is_empty() {
            return self.event.map(a, b);
        }
        let mut segments = Vec::new();
        let mut inserted = 0;
        let first = self.pieces.partition_point(|&(h, n, _)| h + n <= a);
        for &(h, len, reference) in &self.pieces[first..] {
            if h >= b {
                break;
            }
            let lo = a.max(h);
            let hi = b.min(h + len);
            if lo >= hi {
                continue;
            }
            if let Some(r) = reference {
                segments.push(RefSegment {
                    start: r + lo - h,
                    end: r + hi - h,
                });
            } else {
                inserted += (hi - lo) as u32;
            }
        }
        (segments, inserted)
    }
}
impl From<HapMap> for OriginMap {
    fn from(event: HapMap) -> Self {
        Self {
            event,
            pieces: Vec::new(),
        }
    }
}

/// Generate shared, randomly phased short indels outside the target footprint.
/// Draw sites in reference coordinates on independent streams. Indels overlapping
/// the target footprint are omitted in both event and null to avoid ambiguous
/// composition of overlapping alleles; immediately adjacent indels are allowed.
#[allow(clippy::too_many_arguments)]
fn with_background_indels(
    reference: &[u8],
    snps: &[u8],
    ctx: u64,
    core: (u64, u64),
    key: &str,
    seed: u64,
    rate: f64,
    hap_b: bool,
    event: Option<&Allele>,
) -> (Vec<u8>, OriginMap, (u64, u64)) {
    let mut sites = Stream::new(key, seed, "background-indel-sites-v1");
    let mut alleles = Stream::new(key, seed, "background-indel-alleles-v1");
    let mut edits: Vec<(usize, usize, Vec<u8>)> = Vec::new();
    let mut next = 0;
    for p in 0..reference.len() {
        let hit = sites.unit() < rate;
        let n = 1 + alleles.below(5) as usize;
        let insertion = alleles.coin();
        let phase = alleles.coin();
        let payload: Vec<u8> = (0..n).map(|_| alleles.base()).collect();
        let end = if insertion {
            p
        } else {
            (p + n).min(reference.len())
        };
        let absolute = ctx + p as u64;
        if !hit || p < next || phase != hap_b || reference[p] == b'N' {
            continue;
        }
        // Include the breakpoint itself in the protected footprint.
        if absolute <= core.1 && ctx + end as u64 >= core.0 {
            continue;
        }
        edits.push((p, end, if insertion { payload } else { Vec::new() }));
        next = end.max(p + 1);
    }
    if let Some(a) = event {
        edits.push((
            (a.start - ctx) as usize,
            (a.end - ctx) as usize,
            a.alt.clone(),
        ));
    }
    edits.sort_by_key(|e| e.0);
    let mut seq = Vec::new();
    let mut pieces = Vec::new();
    let mut cursor = 0;
    let mut target = (0, 0);
    for (l, r, alt) in edits {
        if l > cursor {
            pieces.push((
                seq.len() as u64,
                (l - cursor) as u64,
                Some(ctx + cursor as u64),
            ));
            seq.extend_from_slice(&snps[cursor..l]);
        }
        if ctx + l as u64 == core.0 && event.is_some() {
            target = (seq.len() as u64, seq.len() as u64 + alt.len() as u64);
        }
        if !alt.is_empty() {
            pieces.push((seq.len() as u64, alt.len() as u64, None));
            seq.extend_from_slice(&alt);
        }
        cursor = r;
    }
    if cursor < snps.len() {
        pieces.push((
            seq.len() as u64,
            (snps.len() - cursor) as u64,
            Some(ctx + cursor as u64),
        ));
        seq.extend_from_slice(&snps[cursor..]);
    }
    let boundary = |r: u64| -> u64 {
        for &(h, n, origin) in &pieces {
            if let Some(o) = origin
                && r >= o
                && r <= o + n
            {
                return h + r - o;
            }
        }
        seq.len() as u64
    };
    if event.is_none() {
        target = (boundary(core.0), boundary(core.1));
    }
    let event_map = if event.is_some() {
        HapMap {
            ctx_start: ctx,
            left: target.0,
            alt_len: target.1 - target.0,
            resume: core.1,
        }
    } else {
        HapMap::identity(ctx, seq.len() as u64)
    };
    let map = OriginMap {
        event: event_map,
        pieces,
    };
    (seq, map, target)
}

/// Which haplotype interval crosses the event: `[l, r)` on the event haplotype;
/// on the reference haplotype, `[start, end)` in context coordinates.
fn crosses(a: u64, b: u64, l: u64, r: u64) -> bool {
    if l == r {
        a < l && b > l
    } else {
        a < r && b > l
    }
}

/// Simulate one case. `Ok(Err(reason))` means it cannot be represented and must
/// be reported as a skip; `Err` is a harness failure.
pub fn simulate(
    case: &Case,
    reference: &Reference,
    profile: &SimProfile,
    seed: u64,
) -> Result<std::result::Result<SimulatedCase, SkipReason>> {
    let contig = case.contig();
    let Some(contig_len) = reference.contig_len(contig) else {
        return Ok(Err(SkipReason::ContigOutOfScope {
            contig: contig.to_owned(),
        }));
    };
    let (core_start, core_end) = case.core();
    if core_end > contig_len || core_start > core_end {
        return Ok(Err(SkipReason::UnsupportedAllele {
            detail: format!("{contig}:{core_start}-{core_end} is outside the contig"),
        }));
    }

    let flank = u64::from(profile.flank);
    let ctx_start = core_start.saturating_sub(flank);
    let ctx_end = (core_end + flank).min(contig_len);
    let alt_len = case.allele().map_or(0, |a| a.alt.len() as u64);
    let length = ctx_end - ctx_start + alt_len;
    if length > profile.max_context {
        return Ok(Err(SkipReason::ContextTooLarge {
            length,
            max: profile.max_context,
        }));
    }
    let truncated = ctx_start + flank > core_start || ctx_end < core_end + flank;

    let ref_seq = reference.fetch(contig, ctx_start, ctx_end)?;

    // Background SNPs are coordinate-preserving and phase-consistent between the
    // event and its null: the two cases have the same key, context and seed. A
    // dedicated stream does not alter fragment placement or sequencing errors.
    let (hap_a, hap_b_ref) =
        background_haplotypes(&ref_seq, &case.key, seed, profile.background_snp_rate);
    // Hap B carries the event, if any; event payload overrides any background
    // base within the replaced reference span. Flanks retain their SNP phase.
    let hap_b;
    let (seq_b, map_b): (&[u8], HapMap) = match &case.kind {
        CaseKind::Event(allele) => {
            let (l, r) = (
                (allele.start - ctx_start) as usize,
                (allele.end - ctx_start) as usize,
            );
            let mut s = Vec::with_capacity(ref_seq.len() + allele.alt.len());
            s.extend_from_slice(&hap_b_ref[..l]);
            s.extend_from_slice(&allele.alt);
            s.extend_from_slice(&hap_b_ref[r..]);
            hap_b = s;
            (&hap_b, HapMap::with_allele(ctx_start, allele))
        }
        CaseKind::Null { .. } => (
            &hap_b_ref,
            HapMap::identity(ctx_start, ref_seq.len() as u64),
        ),
    };
    let map_a = HapMap::identity(ctx_start, ref_seq.len() as u64);

    // The event's footprint on each haplotype, in haplotype coordinates.
    let footprint = case.allele().map(|allele| HapFootprint {
        ref_hap: (allele.start - ctx_start, allele.end - ctx_start),
        alt_hap: (map_b.left, map_b.left + map_b.alt_len),
    });

    let (bg_a, bg_b);
    let (seq_a, seq_b, map_a, map_b, footprint) = if profile.background_indel_rate > 0.0 {
        let (a, ma, fa) = with_background_indels(
            &ref_seq,
            &hap_a,
            ctx_start,
            (core_start, core_end),
            &case.key,
            seed,
            profile.background_indel_rate,
            false,
            None,
        );
        let (b, mb, fb) = with_background_indels(
            &ref_seq,
            &hap_b_ref,
            ctx_start,
            (core_start, core_end),
            &case.key,
            seed,
            profile.background_indel_rate,
            true,
            case.allele(),
        );
        bg_a = a;
        bg_b = b;
        (
            &bg_a[..],
            &bg_b[..],
            ma,
            mb,
            case.allele().map(|_| HapFootprint {
                ref_hap: fa,
                alt_hap: fb,
            }),
        )
    } else {
        (
            &hap_a[..],
            seq_b,
            OriginMap::from(map_a),
            OriginMap::from(map_b),
            footprint,
        )
    };
    let mut sampler = Sampler {
        profile,
        key: &case.key,
        seed,
        footprint,
        discarded_n: 0,
        requested: 0,
    };
    let mut drawn = sampler.sample(Hap::A, seq_a, map_a);
    drawn.extend(sampler.sample(Hap::B, seq_b, map_b));

    // Shuffle so read order and names say nothing about the haplotype.
    Stream::new(&case.key, seed, "order").shuffle(&mut drawn);

    let tag = name_tag(&case.id, seed);
    let mut fragments = Vec::with_capacity(drawn.len());
    let mut origins = Vec::with_capacity(drawn.len());
    for (i, mut d) in drawn.into_iter().enumerate() {
        let qname = format!("{tag}:{i}");
        d.origin.qname.clone_from(&qname);
        d.fragment.qname = qname;
        fragments.push(d.fragment);
        origins.push(d.origin);
    }

    let (placed, requested) = (fragments.len() as u64, sampler.requested);
    if requested > 0 && placed * 2 < requested {
        return Ok(Err(SkipReason::UnplaceableContext { placed, requested }));
    }
    Ok(Ok(SimulatedCase {
        case: case.clone(),
        seed,
        context: Region {
            contig: contig.to_owned(),
            start: ctx_start,
            end: ctx_end,
        },
        truncated,
        fragments,
        origins,
        discarded_n: sampler.discarded_n,
    }))
}

/// Generate independent-site, biallelic heterozygous SNPs, with random phase.
/// This deliberately simple per-case model does not represent ancestry, LD,
/// small indels, multi-allelic sites or a genome-wide coherent sample.
fn background_haplotypes<'a>(
    reference: &'a [u8],
    key: &str,
    seed: u64,
    rate: f64,
) -> (Cow<'a, [u8]>, Cow<'a, [u8]>) {
    if rate == 0.0 {
        return (Cow::Borrowed(reference), Cow::Borrowed(reference));
    }
    let (mut a, mut b) = (reference.to_vec(), reference.to_vec());
    // Independent, fixed-draw streams keep lower-rate SNPs and their phase
    // unchanged when the rate increases, for paired stress comparisons.
    let mut sites = Stream::new(key, seed, "background-snp-sites-v1");
    let mut alleles = Stream::new(key, seed, "background-snp-alleles-v1");
    let mut phases = Stream::new(key, seed, "background-snp-phases-v1");
    for (i, &base) in reference.iter().enumerate() {
        let Some(index) = b"ACGT".iter().position(|&v| v == base) else {
            continue;
        };
        let selected = sites.unit() < rate;
        let alt = b"ACGT"[(index + 1 + alleles.below(3) as usize) % 4];
        let on_a = phases.coin();
        if selected {
            // Skip the reference base so every chosen site is non-reference.
            if on_a {
                a[i] = alt;
            } else {
                b[i] = alt;
            }
        }
    }
    (Cow::Owned(a), Cow::Owned(b))
}

/// Short per-case prefix: unique across a panel but carrying no information.
fn name_tag(id: &str, seed: u64) -> String {
    let mut h = Sha256::new();
    h.update(id);
    h.update(seed.to_le_bytes());
    format!("s{}", &hex(&h.finalize())[..10])
}

#[derive(Clone, Copy)]
struct HapFootprint {
    ref_hap: (u64, u64),
    alt_hap: (u64, u64),
}

struct Drawn {
    fragment: SimFragment,
    origin: FragmentOrigin,
}

struct Sampler<'a> {
    profile: &'a SimProfile,
    key: &'a str,
    seed: u64,
    footprint: Option<HapFootprint>,
    discarded_n: u64,
    requested: u64,
}

impl Sampler<'_> {
    /// Sample at equal per-base intensity, so a nominal 30x gives about 15x from
    /// each haplotype in unchanged flanks, whatever their lengths.
    fn sample(&mut self, hap: Hap, seq: &[u8], map: OriginMap) -> Vec<Drawn> {
        let p = self.profile;
        let read_len = u64::from(p.read_len);
        let len = seq.len() as u64;
        let hap_name = match hap {
            Hap::A => "A",
            Hap::B => "B",
        };
        let mut place = Stream::new(self.key, self.seed, &format!("fragments-{hap_name}"));
        let mut errors = Stream::new(self.key, self.seed, &format!("errors-{hap_name}"));
        let qual = vec![p.base_quality() + 33; p.read_len as usize];

        let mu = f64::from(p.fragment.median).ln();
        let s = p.fragment.sigma / f64::from(p.fragment.median);
        let n = ((p.depth / 2.0) * len as f64 / (2.0 * read_len as f64)).round() as u64;
        self.requested += n;

        let mut out = Vec::with_capacity(n as usize);
        if len < read_len {
            return out;
        }
        for _ in 0..n {
            // The draw count per fragment is fixed so a change elsewhere in the
            // profile cannot shift later fragments off their positions.
            let draw = (mu + s * place.normal()).exp().round() as u64;
            let start_unit = place.unit();
            let top = place.coin();
            let frag_len = draw.clamp(read_len, len);
            let start = (start_unit * (len - frag_len + 1) as f64) as u64;
            let end = start + frag_len;

            let left = &seq[start as usize..(start + read_len) as usize];
            let right = &seq[(end - read_len) as usize..end as usize];
            // Errors are drawn even for a discarded fragment, which keeps the
            // stream aligned with the placement stream.
            let left_read = with_errors(left, p.base_error, &mut errors);
            let right_read = with_errors(&revcomp(right), p.base_error, &mut errors);
            if left.contains(&b'N') || right.contains(&b'N') {
                self.discarded_n += 1;
                continue;
            }

            let origin_read = |a: u64, b: u64, reverse: bool| {
                let (segments, inserted_bases) = map.map(a, b);
                ReadOrigin {
                    segments,
                    inserted_bases,
                    junction_overhang: map.event.overhang(a, b),
                    reverse,
                }
            };
            let left_origin = origin_read(start, start + read_len, false);
            let right_origin = origin_read(end - read_len, end, true);

            let relation = self.relation(hap, start, end, read_len);
            let span_anchor = self.span_anchor(hap, start, end);
            let (seq1, seq2, r1, r2) = if top {
                (left_read, right_read, left_origin, right_origin)
            } else {
                (right_read, left_read, right_origin, left_origin)
            };
            out.push(Drawn {
                fragment: SimFragment {
                    qname: String::new(),
                    seq1,
                    seq2,
                    qual1: qual.clone(),
                    qual2: qual.clone(),
                },
                origin: FragmentOrigin {
                    qname: String::new(),
                    hap,
                    hap_start: start,
                    hap_end: end,
                    relation,
                    span_anchor,
                    r1,
                    r2,
                },
            });
        }
        out
    }

    fn span_anchor(&self, hap: Hap, start: u64, end: u64) -> u32 {
        match (hap, self.footprint) {
            (Hap::B, Some(fp)) => {
                let (l, r) = fp.alt_hap;
                l.saturating_sub(start).min(end.saturating_sub(r)) as u32
            }
            _ => 0,
        }
    }

    fn relation(&self, hap: Hap, start: u64, end: u64, read_len: u64) -> Relation {
        let Some(fp) = self.footprint else {
            return Relation::Background;
        };
        let (l, r) = match hap {
            Hap::A => fp.ref_hap,
            Hap::B => fp.alt_hap,
        };
        if !crosses(start, end, l, r) {
            return Relation::Background;
        }
        match hap {
            Hap::A => Relation::RefSpanning,
            Hap::B => {
                let read_hit =
                    crosses(start, start + read_len, l, r) || crosses(end - read_len, end, l, r);
                if read_hit {
                    Relation::AltRead
                } else {
                    Relation::AltSpan
                }
            }
        }
    }
}

fn with_errors(read: &[u8], rate: f64, rng: &mut Stream) -> Vec<u8> {
    read.iter()
        .map(|&b| {
            let u = rng.unit();
            let offset = rng.below(3) as usize;
            if u < rate && b != b'N' {
                let others: [u8; 3] = match b {
                    b'A' => *b"CGT",
                    b'C' => *b"AGT",
                    b'G' => *b"ACT",
                    _ => *b"ACG",
                };
                others[offset]
            } else {
                b
            }
        })
        .collect()
}

pub(crate) fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => *other,
        })
        .collect()
}

#[cfg(test)]
pub(crate) mod testing {
    use super::*;
    use crate::reference::testing::write_fasta;

    /// A non-repetitive reference for tests.
    pub fn random_seq(len: usize, key: &str) -> Vec<u8> {
        let mut s = Stream::new(key, 0, "seq");
        (0..len).map(|_| s.base()).collect()
    }

    pub fn reference(dir: &std::path::Path, len: usize) -> Reference {
        let seq = random_seq(len, "ref");
        Reference::open(write_fasta(dir, "r.fa", &[("c", &seq)], 60)).unwrap()
    }

    pub fn small_profile() -> SimProfile {
        SimProfile {
            depth: 30.0,
            flank: 2_000,
            ..SimProfile::default()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::testing::*;
    use super::*;
    use crate::case::Allele;

    #[test]
    fn background_indel_map_preserves_origins_and_event_coordinates() {
        let reference = vec![b'A'; 200];
        let allele = Allele::insertion("c", 1100, vec![b'C'; 50]);
        let (null, nm, nf) = with_background_indels(
            &reference,
            &reference,
            1000,
            (1100, 1100),
            "key",
            7,
            0.15,
            true,
            None,
        );
        let (event, em, ef) = with_background_indels(
            &reference,
            &reference,
            1000,
            (1100, 1100),
            "key",
            7,
            0.15,
            true,
            Some(&allele),
        );
        let (again, _, _) = with_background_indels(
            &reference,
            &reference,
            1000,
            (1100, 1100),
            "key",
            7,
            0.15,
            true,
            None,
        );
        assert_eq!(null, again);
        assert_eq!(event.len(), null.len() + 50);
        assert_eq!(ef, (nf.0, nf.0 + 50));
        assert_eq!(&event[..ef.0 as usize], &null[..nf.0 as usize]);
        assert_eq!(&event[ef.1 as usize..], &null[nf.0 as usize..]);
        for (seq, map) in [(&null, &nm), (&event, &em)] {
            for a in 0..seq.len() - 10 {
                let (segments, inserted) = map.map(a as u64, (a + 10) as u64);
                assert_eq!(
                    segments.iter().map(|s| s.end - s.start).sum::<u64>() + u64::from(inserted),
                    10
                );
                assert!(segments.windows(2).all(|w| w[0].end <= w[1].start));
            }
        }
        assert_eq!(em.map(ef.0, ef.1), (Vec::new(), 50));
        assert_eq!(em.event.overhang(ef.0, ef.1), 50);
        assert_eq!(nm.event.overhang(0, null.len() as u64), 0);
    }

    #[test]
    fn background_indels_compose_with_a_deletion_and_shift_both_footprints() {
        let reference = vec![b'A'; 400];
        let allele = Allele::deletion("c", 1150, 80);
        let (null, nm, nf) = with_background_indels(
            &reference,
            &reference,
            1000,
            (1150, 1230),
            "del",
            9,
            0.1,
            true,
            None,
        );
        let (event, em, ef) = with_background_indels(
            &reference,
            &reference,
            1000,
            (1150, 1230),
            "del",
            9,
            0.1,
            true,
            Some(&allele),
        );
        assert_eq!(nf.1 - nf.0, 80);
        assert_eq!(ef, (nf.0, nf.0));
        assert_eq!(event.len() + 80, null.len());
        assert_eq!(&event[..ef.0 as usize], &null[..nf.0 as usize]);
        assert_eq!(&event[ef.0 as usize..], &null[nf.1 as usize..]);
        let (origins, inserted) = em.map(ef.0 - 1, ef.0 + 1);
        assert_eq!(inserted, 0);
        assert_eq!(
            origins,
            vec![
                RefSegment {
                    start: 1149,
                    end: 1150
                },
                RefSegment {
                    start: 1230,
                    end: 1231
                }
            ]
        );
        assert_eq!(em.event.overhang(ef.0 - 1, ef.0 + 1), 1);
        assert_eq!(nm.event.overhang(nf.0 - 1, nf.1 + 1), 0);
    }

    #[test]
    fn hapmap_hand_checked_deletion() {
        // Context starts at 1000. Reference [1100, 1150) is deleted.
        let m = HapMap::with_allele(1000, &Allele::deletion("c", 1100, 50));
        // Entirely before the junction.
        assert_eq!(
            m.map(10, 20),
            (
                vec![RefSegment {
                    start: 1010,
                    end: 1020
                }],
                0
            )
        );
        // Entirely after: hap 120 is reference 1170, skipping 50 deleted bases.
        assert_eq!(
            m.map(120, 130),
            (
                vec![RefSegment {
                    start: 1170,
                    end: 1180
                }],
                0
            )
        );
        // Crossing gives two segments around the deleted interval.
        assert_eq!(
            m.map(90, 110),
            (
                vec![
                    RefSegment {
                        start: 1090,
                        end: 1100
                    },
                    RefSegment {
                        start: 1150,
                        end: 1160
                    }
                ],
                0
            )
        );
        assert_eq!(m.overhang(90, 110), 10);
        assert_eq!(m.overhang(97, 110), 3);
        assert_eq!(m.overhang(100, 110), 0);
    }

    #[test]
    fn hapmap_hand_checked_insertion() {
        // 20 bases inserted at reference 1100, hap [100, 120).
        let m = HapMap::with_allele(1000, &Allele::insertion("c", 1100, vec![b'A'; 20]));
        assert_eq!(
            m.map(105, 110),
            (vec![], 5),
            "entirely inside the insertion has no reference position"
        );
        assert_eq!(
            m.map(95, 105),
            (
                vec![RefSegment {
                    start: 1095,
                    end: 1100
                }],
                5
            )
        );
        assert_eq!(
            m.map(115, 125),
            (
                vec![RefSegment {
                    start: 1100,
                    end: 1105
                }],
                5
            )
        );
        // Spanning the whole insertion: flanks are contiguous on the reference.
        assert_eq!(
            m.map(95, 125),
            (
                vec![
                    RefSegment {
                        start: 1095,
                        end: 1100
                    },
                    RefSegment {
                        start: 1100,
                        end: 1105
                    }
                ],
                20
            )
        );
    }

    #[test]
    fn reads_match_the_coordinates_their_origin_claims() {
        let dir = tempfile::tempdir().unwrap();
        let r = reference(dir.path(), 20_000);
        let mut profile = small_profile();
        profile.base_error = 0.0;
        let case = Case::inline(Allele::deletion("c", 10_000, 500));
        let sim = simulate(&case, &r, &profile, 7).unwrap().unwrap();

        for (f, o) in sim.fragments.iter().zip(&sim.origins) {
            for (read, origin) in [(&f.seq1, &o.r1), (&f.seq2, &o.r2)] {
                let mut from_ref = Vec::new();
                for s in &origin.segments {
                    from_ref.extend(r.fetch("c", s.start, s.end).unwrap());
                }
                let oriented = if origin.reverse {
                    revcomp(read)
                } else {
                    read.clone()
                };
                assert_eq!(oriented, from_ref, "{}", o.qname);
                if o.hap == Hap::B {
                    for s in &origin.segments {
                        assert!(s.end <= 10_000 || s.start >= 10_500, "in deleted interval");
                    }
                }
            }
        }
    }

    #[test]
    fn coverage_is_near_nominal_and_split_between_haplotypes() {
        let dir = tempfile::tempdir().unwrap();
        let r = reference(dir.path(), 50_000);
        let profile = SimProfile {
            flank: 15_000,
            ..small_profile()
        };
        let case = Case::inline(Allele::deletion("c", 25_000, 100));
        let sim = simulate(&case, &r, &profile, 1).unwrap().unwrap();

        let hap_a = sim.origins.iter().filter(|o| o.hap == Hap::A).count();
        let hap_b = sim.origins.len() - hap_a;
        // 15x * 30,100 bp / 300 bp per pair = about 1505 pairs on A.
        assert_eq!(hap_a, 1505);
        assert_eq!(hap_b, 1500);
    }

    #[test]
    fn insert_sizes_have_the_requested_center_and_a_long_tail() {
        let dir = tempfile::tempdir().unwrap();
        let r = reference(dir.path(), 200_000);
        let profile = SimProfile {
            flank: 90_000,
            ..small_profile()
        };
        let case = Case::null_region("c", 100_000, 100_000);
        let sim = simulate(&case, &r, &profile, 1).unwrap().unwrap();
        let mut sizes: Vec<u64> = sim
            .origins
            .iter()
            .map(|o| o.hap_end - o.hap_start)
            .collect();
        sizes.sort_unstable();
        let median = sizes[sizes.len() / 2];
        assert!((340..=360).contains(&median), "{median}");
        let hi = sizes[sizes.len() * 999 / 1000] - median;
        let lo = median - sizes[sizes.len() / 1000];
        assert!(hi > lo, "right tail {hi} should exceed left tail {lo}");
    }

    #[test]
    fn base_errors_occur_at_the_requested_rate_on_the_same_fragments() {
        let dir = tempfile::tempdir().unwrap();
        let r = reference(dir.path(), 100_000);
        let clean = SimProfile {
            base_error: 0.0,
            flank: 40_000,
            ..small_profile()
        };
        let noisy = SimProfile {
            base_error: 1.0 / 500.0,
            ..clean.clone()
        };
        let case = Case::null_region("c", 50_000, 50_000);
        let a = simulate(&case, &r, &clean, 3).unwrap().unwrap();
        let b = simulate(&case, &r, &noisy, 3).unwrap().unwrap();
        assert_eq!(a.origins, b.origins, "error rate must not move fragments");
        let (mut diff, mut total) = (0usize, 0usize);
        for (x, y) in a.fragments.iter().zip(&b.fragments) {
            for (p, q) in [(&x.seq1, &y.seq1), (&x.seq2, &y.seq2)] {
                diff += p.iter().zip(q.iter()).filter(|(u, v)| u != v).count();
                total += p.len();
            }
        }
        let rate = diff as f64 / total as f64;
        assert!((rate - 0.002).abs() < 0.0003, "{rate}");
        assert_eq!(b.fragments[0].qual1[0], 27 + 33);
    }

    #[test]
    fn null_shares_reference_fragments_with_its_event() {
        let dir = tempfile::tempdir().unwrap();
        let r = reference(dir.path(), 20_000);
        let p = small_profile();
        let event = Case::inline(Allele::deletion("c", 10_000, 500));
        let null = event.matching_null().unwrap();
        let e = simulate(&event, &r, &p, 7).unwrap().unwrap();
        let n = simulate(&null, &r, &p, 7).unwrap().unwrap();
        assert_eq!(e.context, n.context);
        let spans = |s: &SimulatedCase| {
            let mut v: Vec<_> = s
                .origins
                .iter()
                .filter(|o| o.hap == Hap::A)
                .map(|o| (o.hap_start, o.hap_end))
                .collect();
            v.sort_unstable();
            v
        };
        assert_eq!(spans(&e), spans(&n));
        assert!(n.origins.iter().all(|o| o.relation == Relation::Background));
        assert!(e.origins.iter().any(|o| o.relation == Relation::AltRead));
        assert!(e.origins.iter().any(|o| o.relation == Relation::AltSpan));
        assert!(
            e.origins
                .iter()
                .any(|o| o.relation == Relation::RefSpanning)
        );
    }

    #[test]
    fn background_snps_are_heterozygous_phased_and_reproducible() {
        let reference = b"ACGTN".repeat(1000);
        let (a, b) = background_haplotypes(&reference, "case", 7, 0.1);
        let (same_a, same_b) = background_haplotypes(&reference, "case", 7, 0.1);
        assert_eq!(a, same_a);
        assert_eq!(b, same_b);
        let (lower_a, lower_b) = background_haplotypes(&reference, "case", 7, 0.05);
        for i in 0..reference.len() {
            if lower_a[i] != reference[i] {
                assert_eq!(a[i], lower_a[i]);
            }
            if lower_b[i] != reference[i] {
                assert_eq!(b[i], lower_b[i]);
            }
        }
        let (next_a, next_b) = background_haplotypes(&reference, "case", 8, 0.1);
        assert!(a != next_a || b != next_b);
        let mut count = 0;
        for ((&r, &x), &y) in reference.iter().zip(a.iter()).zip(b.iter()) {
            assert!(x == r || y == r, "both haplotypes mutated");
            if x != r || y != r {
                count += 1;
                assert_ne!(r, b'N');
            }
        }
        assert!(count > 200 && count < 600, "{count}");
        let (zero_a, zero_b) = background_haplotypes(&reference, "case", 7, 0.0);
        assert!(matches!(zero_a, Cow::Borrowed(_)));
        assert!(matches!(zero_b, Cow::Borrowed(_)));
        assert_eq!(zero_a.as_ref(), reference.as_slice());
        assert_eq!(zero_b.as_ref(), reference.as_slice());
    }

    #[test]
    fn background_snps_preserve_fragment_placement_and_match_event_null() {
        let dir = tempfile::tempdir().unwrap();
        let r = reference(dir.path(), 20_000);
        let clean = SimProfile {
            base_error: 0.0,
            ..small_profile()
        };
        let noisy = SimProfile {
            background_snp_rate: 0.05,
            ..clean.clone()
        };
        let event = Case::inline(Allele::deletion("c", 10_000, 500));
        let null = event.matching_null().unwrap();
        let baseline = simulate(&event, &r, &clean, 7).unwrap().unwrap();
        let e = simulate(&event, &r, &noisy, 7).unwrap().unwrap();
        let n = simulate(&null, &r, &noisy, 7).unwrap().unwrap();
        assert_eq!(
            baseline.origins, e.origins,
            "SNP rate must not move fragments"
        );
        assert_eq!(e.context, n.context);
        let a_reads = |s: &SimulatedCase| {
            let mut v: Vec<_> = s
                .origins
                .iter()
                .zip(&s.fragments)
                .filter(|(o, _)| o.hap == Hap::A)
                .map(|(o, f)| (o.hap_start, o.hap_end, f.seq1.clone(), f.seq2.clone()))
                .collect();
            v.sort();
            v
        };
        assert_eq!(a_reads(&e), a_reads(&n));
        assert_ne!(a_reads(&baseline), a_reads(&e));
    }

    #[test]
    fn adding_nothing_changes_results_between_runs() {
        let dir = tempfile::tempdir().unwrap();
        let r = reference(dir.path(), 20_000);
        let p = small_profile();
        let case = Case::inline(Allele::insertion("c", 10_000, random_seq(200, "ins")));
        let a = simulate(&case, &r, &p, 7).unwrap().unwrap();
        let b = simulate(&case, &r, &p, 7).unwrap().unwrap();
        assert_eq!(a.origins, b.origins);
        assert_eq!(a.fragments[5].seq1, b.fragments[5].seq1);
        let c = simulate(&case, &r, &p, 8).unwrap().unwrap();
        assert_ne!(a.origins, c.origins);
    }

    #[test]
    fn names_do_not_reveal_the_haplotype() {
        let dir = tempfile::tempdir().unwrap();
        let r = reference(dir.path(), 20_000);
        let case = Case::inline(Allele::deletion("c", 10_000, 500));
        let sim = simulate(&case, &r, &small_profile(), 7).unwrap().unwrap();
        // Order is shuffled: both haplotypes appear early in the list.
        let first: Vec<Hap> = sim.origins.iter().take(30).map(|o| o.hap).collect();
        assert!(first.contains(&Hap::A) && first.contains(&Hap::B));
        assert!(!sim.origins[0].qname.contains("DEL"));
        assert!(!sim.origins[0].qname.contains("10000"));
    }

    #[test]
    fn skips_are_reported_not_truncated() {
        let dir = tempfile::tempdir().unwrap();
        let r = reference(dir.path(), 20_000);
        let mut p = small_profile();
        p.max_context = 5_000;
        let big = Case::inline(Allele::deletion("c", 5_000, 4_000));
        assert!(matches!(
            simulate(&big, &r, &p, 1).unwrap(),
            Err(SkipReason::ContextTooLarge { .. })
        ));
        let other = Case::inline(Allele::deletion("z", 5_000, 100));
        assert!(matches!(
            simulate(&other, &r, &small_profile(), 1).unwrap(),
            Err(SkipReason::ContigOutOfScope { .. })
        ));
    }

    #[test]
    fn context_clipped_by_a_contig_end_is_flagged() {
        let dir = tempfile::tempdir().unwrap();
        let r = reference(dir.path(), 20_000);
        let p = small_profile();
        let near_start = Case::inline(Allele::deletion("c", 100, 50));
        let s = simulate(&near_start, &r, &p, 1).unwrap().unwrap();
        assert!(s.truncated);
        assert_eq!(s.context.start, 0);
        let middle = Case::inline(Allele::deletion("c", 10_000, 50));
        assert!(!simulate(&middle, &r, &p, 1).unwrap().unwrap().truncated);
    }

    #[test]
    fn n_rich_context_is_skipped() {
        let dir = tempfile::tempdir().unwrap();
        let seq = vec![b'N'; 20_000];
        let r = Reference::open(crate::reference::testing::write_fasta(
            dir.path(),
            "n.fa",
            &[("c", &seq)],
            60,
        ))
        .unwrap();
        let case = Case::null_region("c", 10_000, 10_000);
        assert!(matches!(
            simulate(&case, &r, &small_profile(), 1).unwrap(),
            Err(SkipReason::UnplaceableContext { .. })
        ));
    }
}
