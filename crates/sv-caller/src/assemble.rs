//! Local assembly: building alleles from reads that disagree with the reference.
//!
//! In a repeat, an aligner rarely reports a long gap for a read crossing an event. It
//! writes short clips, small wrong gaps and mismatches instead, each too weak to place
//! the event, but the reads' bases still spell the allele. So reads with any such
//! signal are assembled locus by locus, and each contig is aligned back to the local
//! reference to read off the differences. A contig's allele is only a hypothesis until
//! whole reads fit it, in the same test as every other candidate.

use std::borrow::Cow;
use std::collections::{BTreeSet, HashMap, HashSet};

use wfa2lib_rs::aligner::{Affine2pAligner, AlignStatus, AlignmentScope};
use wfa2lib_rs::penalties::{Affine2pPenalties, WavefrontPenalties};

use crate::clips::{assemble_insertion, place};
use crate::config::{Config, Library};
use crate::error::Result;
use crate::evidence::{Evidence, FragId, Side};
use crate::pool::{PoolIndex, anchored_allele, bridging_fragments};
use crate::reference::RefSource;

/// A locus with enough disagreeing reads to be worth assembling.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Region {
    pub tid: i32,
    pub start: i64,
    pub end: i64,
    /// Indexes into `Evidence::reads`.
    pub reads: Vec<usize>,
    /// Indexes into `Evidence::rescued`.
    pub rescued: Vec<usize>,
    /// Indexes into `Evidence::context`.
    pub context: Vec<usize>,
    /// Placements in `Evidence::alternatives.hits` overlapping this assembly window.
    pub alternatives: Vec<usize>,
}

impl Region {
    /// How many of [`Self::seqs`], which come last, were recruited from alternatives.
    pub fn seqs_from_alternatives(&self, evidence: &Evidence) -> usize {
        self.seqs(evidence).len() - self.reads.len() - self.rescued.len() - self.context.len()
    }

    /// The reads placed at this locus, with their fragments.
    pub fn fragments<'a>(&self, evidence: &'a Evidence) -> Vec<(FragId, &'a [u8])> {
        let reads = self
            .reads
            .iter()
            .map(|&i| (evidence.reads[i].frag, evidence.reads[i].seq.as_slice()));
        let rescued = self
            .rescued
            .iter()
            .map(|&i| (evidence.rescued[i].frag, evidence.rescued[i].seq.as_slice()));
        let context = self
            .context
            .iter()
            .map(|&i| (evidence.context[i].frag, evidence.context[i].seq.as_slice()));
        reads.chain(rescued).chain(context).collect()
    }

    /// Every sequence to assemble here: local reads first, then recruited ones.
    pub fn seqs<'a>(&self, evidence: &'a Evidence) -> Vec<Cow<'a, [u8]>> {
        let reads = self
            .reads
            .iter()
            .map(|&i| (evidence.reads[i].frag, evidence.reads[i].seq.as_slice()));
        let rescued = self
            .rescued
            .iter()
            .map(|&i| (evidence.rescued[i].frag, evidence.rescued[i].seq.as_slice()));
        let context = self
            .context
            .iter()
            .map(|&i| (evidence.context[i].frag, evidence.context[i].seq.as_slice()));
        let mut existing: HashMap<FragId, Vec<&[u8]>> = HashMap::new();
        let mut seqs = Vec::new();
        for (frag, seq) in reads.chain(rescued).chain(context) {
            if !self.alternatives.is_empty() {
                existing.entry(frag).or_default().push(seq);
            }
            seqs.push(Cow::Borrowed(seq));
        }
        let mut seen = HashSet::new();
        for &i in &self.alternatives {
            let hit = &evidence.alternatives.hits[i];
            let read = &evidence.alternatives.reads[hit.read];
            let seq = if hit.flip {
                Cow::Owned(reverse_complement(&read.seq))
            } else {
                Cow::Borrowed(read.seq.as_slice())
            };
            let distinct_orientation = hit.flip && seq.as_ref() != read.seq;
            if !seen.insert((hit.read, distinct_orientation)) {
                continue;
            }
            // XA can point back to the same locus as an existing primary/rescued
            // read. Repeated placements must not multiply its graph support.
            if existing
                .get(&read.frag)
                .is_some_and(|ss| ss.iter().any(|s| *s == seq.as_ref()))
            {
                continue;
            }
            seqs.push(seq);
        }
        seqs
    }
}

/// Group reads with signal into loci, keeping those with enough distinct fragments.
/// Reads must be in coordinate order, as extraction leaves them.
pub fn active_regions(evidence: &Evidence, config: &Config, library: &Library) -> Vec<Region> {
    // Signal within a fragment of other signal is one locus: the two sides of a deletion.
    let gap = library.median as i64;
    let mut regions: Vec<Region> = Vec::new();
    // Unmapped mates mark a locus too: a long insertion leaves little else.
    let unplaced: Vec<usize> = (0..evidence.rescued.len())
        .filter(|&i| evidence.rescued[i].unmapped)
        .collect();
    type RegionSignal = (i32, i64, i64, Option<usize>, Option<FragId>);
    let mut events: Vec<RegionSignal> = evidence
        .reads
        .iter()
        .enumerate()
        .map(|(i, r)| (r.tid, r.start, r.end, Some(i), Some(r.frag)))
        .collect();
    events.extend(unplaced.iter().map(|&i| {
        let r = &evidence.rescued[i];
        (r.tid, r.pos, r.pos + 1, None, None)
    }));
    // Discordant inward-facing pairs connect the two sides of a deletion, even
    // when the flanks would otherwise be assembled in different reference windows.
    let read_len = i64::from(library.read_len);
    events.extend(evidence.pairs.iter().filter_map(|p| {
        let start = (p.left - read_len).max(0);
        let end = p.right + read_len;
        (end - start <= config.asm_max_region).then_some((p.tid, start, end, None, Some(p.frag)))
    }));
    events.sort_by_key(|e| (e.0, e.1, e.2));
    let mut frags: Vec<BTreeSet<FragId>> = Vec::new();
    for (tid, start, end, read, frag) in events {
        let extend = regions.last().is_some_and(|r| {
            r.tid == tid
                && start <= r.end + gap
                && end.max(r.end) - r.start <= config.asm_max_region
        });
        if !extend {
            regions.push(Region {
                tid,
                start,
                end,
                reads: Vec::new(),
                rescued: Vec::new(),
                context: Vec::new(),
                alternatives: Vec::new(),
            });
            frags.push(BTreeSet::new());
        }
        let region = regions.last_mut().expect("just ensured");
        region.end = region.end.max(end);
        if let Some(i) = read {
            region.reads.push(i);
        }
        if let Some(frag) = frag {
            frags.last_mut().expect("parallel to regions").insert(frag);
        }
    }
    // Count unmapped mates by the fragment they belong to, within mate distance.
    let reach = (library.median + config.pe_z * library.sigma) as i64;
    let mut order: Vec<usize> = (0..evidence.rescued.len()).collect();
    order.sort_by_key(|&i| (evidence.rescued[i].tid, evidence.rescued[i].pos));
    for &i in &order {
        let r = &evidence.rescued[i];
        let first = regions.partition_point(|g| (g.tid, g.end + reach) < (r.tid, r.pos));
        for (g, f) in regions.iter_mut().zip(frags.iter_mut()).skip(first) {
            if g.tid != r.tid || g.start - reach > r.pos {
                break;
            }
            g.rescued.push(i);
            if r.unmapped {
                f.insert(r.frag);
            }
        }
    }
    let mut regions: Vec<Region> = regions
        .into_iter()
        .zip(frags)
        .filter(|(_, f)| f.len() as u32 >= config.asm_min_reads)
        .map(|(g, _)| g)
        .collect();
    // Ordinary reads are kept in coordinate order, around all signal.
    let context = &evidence.context;
    for g in &mut regions {
        g.alternatives = evidence.alternatives.overlapping(
            g.tid,
            g.start - config.asm_context,
            g.end + config.asm_context,
        );
        let first =
            context.partition_point(|r| (r.tid, r.start) < (g.tid, g.start - config.asm_context));
        g.context = (first..context.len())
            .take_while(|&i| {
                context[i].tid == g.tid && context[i].start <= g.end + config.asm_context
            })
            .collect();
    }
    regions
}

/// One assembled sequence.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Contig {
    pub seq: Vec<u8>,
    /// The walk met a k-mer twice, so `k` is too short to resolve a repeat here and the
    /// sequence may have lost copies.
    pub looped: bool,
}

/// Walk the de Bruijn graph of `reads`: from the best-supported unused k-mer, follow the
/// best-supported extension each way until support ends or a k-mer repeats.
pub fn assemble(
    reads: &[&[u8]],
    k: usize,
    min_count: u32,
    max_contigs: usize,
    max_len: usize,
) -> Vec<Contig> {
    let mut counts: HashMap<&[u8], u32> = HashMap::new();
    for r in reads {
        if r.len() < k {
            continue;
        }
        for w in r.windows(k) {
            if !w.contains(&b'N') {
                *counts.entry(w).or_default() += 1;
            }
        }
    }
    counts.retain(|_, n| *n >= min_count);
    let mut seeds: Vec<(&[u8], u32)> = counts.iter().map(|(w, n)| (*w, *n)).collect();
    seeds.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));

    let mut used: HashSet<Vec<u8>> = HashSet::new();
    let mut contigs = Vec::new();
    for (seed, _) in seeds {
        if contigs.len() >= max_contigs {
            break;
        }
        if used.contains(seed) {
            continue;
        }
        let mut seen: HashSet<Vec<u8>> = HashSet::from([seed.to_vec()]);
        let mut looped = false;
        let right = extend(seed, &counts, &mut seen, &mut looped, max_len, true);
        let left = extend(seed, &counts, &mut seen, &mut looped, max_len, false);
        let mut seq = Vec::with_capacity(left.len() + seed.len() + right.len());
        seq.extend(left.iter().rev());
        seq.extend_from_slice(seed);
        seq.extend_from_slice(&right);
        used.extend(seen);
        contigs.push(Contig { seq, looped });
    }
    contigs
}

/// Walk with the longest context that reads support at each step, rather than one k-mer
/// size. Short k-mers survive thin coverage but cannot tell near-identical copies apart;
/// long ones can, wherever a read reaches that far. Given `ks`, a step uses the longest
/// size with any supported extension, so a walk only falls back on a short context
/// where no read holds a longer one. It stops when the longest context repeats.
pub fn assemble_longest_context(
    reads: &[&[u8]],
    ks: &[usize],
    min_count: u32,
    max_contigs: usize,
    max_len: usize,
) -> Vec<Contig> {
    assemble_longest_context_within(reads, ks, min_count, max_contigs, max_len, 2_000_000)
}

/// [`assemble_longest_context`] with its own limit on k-mer observations.
pub fn assemble_longest_context_within(
    reads: &[&[u8]],
    ks: &[usize],
    min_count: u32,
    max_contigs: usize,
    max_len: usize,
    max_observations: usize,
) -> Vec<Contig> {
    let mut ks: Vec<usize> = ks
        .iter()
        .copied()
        .filter(|&k| k > 0 && k <= max_len)
        .collect();
    ks.sort_unstable_by(|a, b| b.cmp(a));
    ks.dedup();
    let (Some(&longest), Some(&shortest)) = (ks.first(), ks.last()) else {
        return Vec::new();
    };
    // The ordinary fixed-k pass remains available if this extra graph would be
    // too large. Bound all count maps before allocating any of them, including
    // repeated observations; distinct keys cannot exceed this total.
    let mut observations = 0usize;
    for &k in &ks {
        for read in reads.iter().filter(|read| read.len() >= k) {
            let Some(total) = observations.checked_add(read.len() - k + 1) else {
                return Vec::new();
            };
            if total > max_observations {
                return Vec::new();
            }
            observations = total;
        }
    }
    let counts: Vec<HashMap<&[u8], u32>> = ks
        .iter()
        .map(|&k| {
            let mut c: HashMap<&[u8], u32> = HashMap::new();
            for r in reads.iter().filter(|r| r.len() >= k) {
                for w in r.windows(k) {
                    if !w.contains(&b'N') {
                        *c.entry(w).or_default() += 1;
                    }
                }
            }
            c.retain(|_, n| *n >= min_count);
            c
        })
        .collect();
    let lowest = counts.last().expect("ks is not empty");
    let mut seeds: Vec<(&[u8], u32)> = lowest.iter().map(|(w, n)| (*w, *n)).collect();
    seeds.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));

    let walk = |mut seq: Vec<u8>| -> Contig {
        let mut looped = false;
        for rightward in [true, false] {
            let mut seen: HashSet<Vec<u8>> = HashSet::new();
            while seq.len() < max_len {
                let Some(b) = next_base(&seq, &ks, &counts, rightward) else {
                    break;
                };
                if rightward {
                    seq.push(b);
                } else {
                    seq.insert(0, b);
                }
                // A context shorter than the longest can recur without a loop.
                if seq.len() >= longest {
                    let key = if rightward {
                        seq[seq.len() - longest..].to_vec()
                    } else {
                        seq[..longest].to_vec()
                    };
                    if !seen.insert(key) {
                        looped = true;
                        break;
                    }
                }
            }
        }
        Contig { seq, looped }
    };
    let mut used: HashSet<Vec<u8>> = HashSet::new();
    let mut contigs = Vec::new();
    for (seed, _) in seeds {
        if contigs.len() >= max_contigs {
            break;
        }
        if used.contains(seed) {
            continue;
        }
        let contig = walk(seed.to_vec());
        used.extend(contig.seq.windows(shortest).map(<[u8]>::to_vec));
        contigs.push(contig);
    }
    contigs
}

/// The best-supported next base under the longest context with any support.
fn next_base(
    seq: &[u8],
    ks: &[usize],
    counts: &[HashMap<&[u8], u32>],
    rightward: bool,
) -> Option<u8> {
    for (&k, table) in ks.iter().zip(counts) {
        if seq.len() + 1 < k {
            continue;
        }
        let mut trial = vec![0; k];
        let mut best: Option<(u32, u8)> = None;
        for b in *b"ACGT" {
            if rightward {
                trial[..k - 1].copy_from_slice(&seq[seq.len() - (k - 1)..]);
                trial[k - 1] = b;
            } else {
                trial[1..].copy_from_slice(&seq[..k - 1]);
                trial[0] = b;
            }
            if let Some(&n) = table.get(trial.as_slice())
                && best.is_none_or(|(m, _)| n > m)
            {
                best = Some((n, b));
            }
        }
        if let Some((_, b)) = best {
            return Some(b);
        }
    }
    None
}

fn extend(
    seed: &[u8],
    counts: &HashMap<&[u8], u32>,
    seen: &mut HashSet<Vec<u8>>,
    looped: &mut bool,
    max_len: usize,
    rightward: bool,
) -> Vec<u8> {
    let k = seed.len();
    let mut window = seed.to_vec();
    let mut trial = vec![0; k];
    let mut added = Vec::new();
    while added.len() < max_len {
        let mut best: Option<(u32, u8)> = None;
        // A fixed base order keeps ties deterministic.
        for b in *b"ACGT" {
            step(&window, b, rightward, &mut trial);
            if let Some(&n) = counts.get(trial.as_slice())
                && best.is_none_or(|(m, _)| n > m)
            {
                best = Some((n, b));
            }
        }
        let Some((_, b)) = best else {
            break;
        };
        step(&window, b, rightward, &mut trial);
        std::mem::swap(&mut window, &mut trial);
        if !seen.insert(window.clone()) {
            *looped = true;
            break;
        }
        added.push(b);
    }
    added
}

/// The k-mer one base along from `window`, in the direction of travel.
fn step(window: &[u8], b: u8, rightward: bool, out: &mut [u8]) {
    let k = window.len();
    if rightward {
        out[..k - 1].copy_from_slice(&window[1..]);
        out[k - 1] = b;
    } else {
        out[1..].copy_from_slice(&window[..k - 1]);
        out[0] = b;
    }
}

/// A difference between a contig and the reference: `[start, end)` becomes `alt`.
/// Coordinates are relative to the reference window given to [`ContigAligner::variants`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContigVariant {
    pub start: i64,
    pub end: i64,
    pub alt: Vec<u8>,
}

/// Bases at the end of a contig that do not follow the reference window: the contig leaves
/// the reference at `pos`, in window coordinates.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContigTail {
    pub pos: i64,
    pub side: Side,
    pub seq: Vec<u8>,
}

/// What aligning one contig found.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ContigDifferences {
    pub variants: Vec<ContigVariant>,
    pub tails: Vec<ContigTail>,
}

/// Aligns contigs to a reference window. The contig must align in full, and the window
/// may overhang at both ends. Two-piece gap costs let one long gap beat many short ones.
pub struct ContigAligner {
    aligner: Affine2pAligner,
}

impl ContigAligner {
    pub fn new(max_score: i32) -> Self {
        let mut aligner =
            Affine2pAligner::new(WavefrontPenalties::new_affine2p(Affine2pPenalties {
                match_: 0,
                mismatch: 4,
                gap_opening1: 6,
                gap_extension1: 2,
                gap_opening2: 24,
                gap_extension2: 1,
            }));
        aligner.set_alignment_scope(AlignmentScope::ComputeAlignment);
        aligner.set_max_alignment_steps(max_score);
        Self { aligner }
    }

    /// The differences of at least `min_change` bases with at least `min_anchor` aligned
    /// contig bases beyond them.
    pub fn variants(
        &mut self,
        contig: &[u8],
        window: &[u8],
        min_change: i64,
        min_anchor: usize,
        merge_gap: usize,
    ) -> Vec<ContigVariant> {
        self.differences(contig, window, min_change, min_anchor, merge_gap)
            .variants
    }

    /// The differences, as for [`Self::variants`], and any ends with no home in the window.
    pub fn differences(
        &mut self,
        contig: &[u8],
        window: &[u8],
        min_change: i64,
        min_anchor: usize,
        merge_gap: usize,
    ) -> ContigDifferences {
        if contig.is_empty() || window.is_empty() {
            return ContigDifferences::default();
        }
        let free = window.len() as i32;
        self.aligner.set_alignment_free_ends(0, 0, free, free);
        self.aligner.align_endsfree(contig, window);
        if !matches!(self.aligner.status(), AlignStatus::Completed) {
            return ContigDifferences::default();
        }
        let ops = self.aligner.cigar().operations_slice();
        differences_of(ops, contig, window, min_change, min_anchor, merge_gap)
    }
}

/// Read differences from alignment operations: `M`/`X` consume both, `I` consumes the
/// reference only and `D` the contig only. Nearby differences join into one, since a
/// repeat's event is often written as several gaps.
fn differences_of(
    ops: &[u8],
    contig: &[u8],
    window: &[u8],
    min_change: i64,
    min_anchor: usize,
    merge_gap: usize,
) -> ContigDifferences {
    // Leading and trailing window bases consumed as free ends are not differences.
    let first = ops.iter().position(|&o| o != b'I').unwrap_or(ops.len());
    let last = ops.iter().rposition(|&o| o != b'I').map_or(0, |i| i + 1);
    let (mut r, mut q) = (first, 0);

    let mut groups: Vec<(usize, usize, usize, usize)> = Vec::new();
    let mut run = usize::MAX;
    for &op in &ops[first..last.max(first)] {
        match op {
            b'M' => {
                r += 1;
                q += 1;
                run = run.saturating_add(1);
            }
            b'X' | b'I' | b'D' => {
                let (r0, q0) = (r, q);
                match op {
                    b'X' => {
                        r += 1;
                        q += 1;
                    }
                    b'I' => r += 1,
                    _ => q += 1,
                }
                if run <= merge_gap
                    && let Some(g) = groups.last_mut()
                {
                    g.1 = r;
                    g.3 = q;
                } else {
                    groups.push((r0, r, q0, q));
                }
                run = 0;
            }
            _ => {}
        }
    }

    let mut out = ContigDifferences::default();
    for (mut r0, mut r1, mut q0, mut q1) in groups {
        let change = (q1 - q0) as i64 - (r1 - r0) as i64;
        // Ends first: a gain at an end means bases with nowhere to go. It takes many
        // bases to make a gap cheaper than mismatches, so any such gain is a real tail.
        if q0 < min_anchor && q1 < contig.len() && change >= min_anchor as i64 {
            out.tails.push(ContigTail {
                pos: r1 as i64,
                side: Side::Right,
                seq: contig[..q1].to_vec(),
            });
            continue;
        }
        if contig.len() - q1 < min_anchor && q0 > 0 && change >= min_anchor as i64 {
            out.tails.push(ContigTail {
                pos: r0 as i64,
                side: Side::Left,
                seq: contig[q0..].to_vec(),
            });
            continue;
        }
        if change.abs() < min_change || q0 < min_anchor || contig.len() - q1 < min_anchor {
            continue;
        }
        // Mismatches at a group's edges are not part of the change.
        while r1 > r0 && q1 > q0 && window[r1 - 1] == contig[q1 - 1] {
            r1 -= 1;
            q1 -= 1;
        }
        while r1 > r0 && q1 > q0 && window[r0] == contig[q0] {
            r0 += 1;
            q0 += 1;
        }
        out.variants.push(ContigVariant {
            start: r0 as i64,
            end: r1 as i64,
            alt: contig[q0..q1].to_vec(),
        });
    }
    out
}

/// One allele assembled at a locus. Coordinates are on the contig.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct AssembledAllele {
    pub tid: i32,
    pub start: i64,
    pub end: i64,
    /// `None` is an insertion whose two sides were found, but not its middle.
    pub alt: Option<Vec<u8>>,
    /// Ordinary-length fragments crossing its weakest base, when that was measured.
    pub bridging: u32,
}

/// A looped walk may have lost repeat copies. When the precision profile is
/// enabled, exclude it before deduplication so an identical non-looped walk
/// can still be tested.
fn eligible_contig_differences(
    aligner: &mut ContigAligner,
    contig: &Contig,
    window: &[u8],
    config: &Config,
    tried: &mut HashSet<Vec<u8>>,
) -> Option<ContigDifferences> {
    if (config.asm_reject_looped && contig.looped) || !tried.insert(contig.seq.clone()) {
        return None;
    }
    Some(aligner.differences(
        &contig.seq,
        window,
        i64::from(config.min_sv_len),
        config.asm_min_anchor,
        config.asm_merge_gap,
    ))
}

/// Assemble every active region at each k-mer size, and collect the alleles found.
pub fn assembled_alleles(
    evidence: &Evidence,
    name_of: &dyn Fn(i32) -> Option<String>,
    reference: &dyn RefSource,
    config: &Config,
    library: &Library,
) -> Result<Vec<AssembledAllele>> {
    let regions = active_regions(evidence, config, library);
    if regions.is_empty() {
        return Ok(Vec::new());
    }
    let mut aligner = ContigAligner::new(config.asm_max_score);
    let mut alleles = BTreeSet::new();
    let pool_index = PoolIndex::new(&evidence.pool, config.asm_pool_max_kmer_reads);
    for region in &regions {
        let Some(contig_name) = name_of(region.tid) else {
            continue;
        };
        let sequence_storage = region.seqs(evidence);
        let seqs: Vec<&[u8]> = sequence_storage.iter().map(|s| s.as_ref()).collect();
        let lo = (region.start - config.asm_pad).max(0);
        let window = reference.fetch(
            &contig_name,
            lo as u64,
            (region.end + config.asm_pad) as u64,
        )?;
        let mut tried = HashSet::new();
        let mut tails: BTreeSet<(i64, Side, Vec<u8>)> = BTreeSet::new();
        // Ambiguous reads can complete a repeat, but they can also add copies from elsewhere
        // that steer a walk off the path local reads spell. So assemble with and without
        // them, and let reads and the allele choice decide between the results.
        let local = seqs.len() - region.seqs_from_alternatives(evidence);
        let mut inputs: Vec<&[&[u8]]> = vec![&seqs[..local]];
        if local < seqs.len() {
            inputs.push(&seqs);
        }
        for (&k, input) in config
            .asm_kmers
            .iter()
            .flat_map(|k| inputs.iter().map(move |input| (k, input)))
        {
            let contigs = assemble(
                input,
                k,
                config.asm_min_kmer_count,
                config.asm_max_contigs,
                config.asm_max_contig,
            );
            for contig in contigs {
                let Some(found) =
                    eligible_contig_differences(&mut aligner, &contig, &window, config, &mut tried)
                else {
                    continue;
                };
                for v in found.variants {
                    alleles.insert(AssembledAllele {
                        tid: region.tid,
                        start: lo + v.start,
                        end: lo + v.end,
                        alt: Some(v.alt),
                        bridging: 0,
                    });
                }
                tails.extend(found.tails.into_iter().map(|t| (lo + t.pos, t.side, t.seq)));
            }
        }
        // A read may support a long context through a repeat and a short context
        // beyond it where coverage thins. Keep each walk on this region's retained
        // reads, in the same local/ambiguous tiers used by fixed-k assembly.
        if config.asm_multi_context {
            for input in &inputs {
                for contig in assemble_longest_context(
                    input,
                    &config.asm_kmers,
                    config.asm_min_kmer_count,
                    config.asm_max_contigs,
                    config.asm_max_contig,
                ) {
                    let Some(found) = eligible_contig_differences(
                        &mut aligner,
                        &contig,
                        &window,
                        config,
                        &mut tried,
                    ) else {
                        continue;
                    };
                    for v in found.variants {
                        alleles.insert(AssembledAllele {
                            tid: region.tid,
                            start: lo + v.start,
                            end: lo + v.end,
                            alt: Some(v.alt),
                            bridging: 0,
                        });
                    }
                    tails.extend(found.tails.into_iter().map(|t| (lo + t.pos, t.side, t.seq)));
                }
            }
        }
        if config.asm_pool {
            // In a fixed order: which read is reached first must not vary between runs.
            let seeds: BTreeSet<&Vec<u8>> = tried.iter().collect();
            let recruited = pool_index.recruit(
                seeds.iter().map(|s| s.as_slice()),
                &window,
                config.asm_pool_max_reads,
            );
            if !recruited.is_empty() {
                let have: HashSet<&[u8]> = seqs.iter().copied().collect();
                let mut input = seqs.clone();
                input.extend(
                    recruited
                        .iter()
                        .map(|(_, s)| s.as_slice())
                        .filter(|s| !have.contains(s)),
                );
                let mut placed = region.fragments(evidence);
                placed.extend(recruited.iter().map(|(f, s)| (*f, s.as_slice())));
                let reach = config.pe_z * library.sigma;
                let spans = (
                    (library.median - reach) as i64,
                    (library.median + reach) as i64,
                );
                let contigs = assemble_longest_context_within(
                    &input,
                    &config.asm_kmers,
                    config.asm_min_kmer_count,
                    config.asm_pool_max_contigs,
                    config.asm_pool_max_contig,
                    config.asm_pool_max_observations,
                );
                for contig in contigs {
                    if !tried.insert(contig.seq.clone()) {
                        continue;
                    }
                    let Some(a) = anchored_allele(
                        &contig.seq,
                        &window,
                        i64::from(config.min_sv_len),
                        library.read_len as usize,
                    ) else {
                        continue;
                    };
                    // A junction is crossed as well as the bases between them.
                    let from = a.on_contig.0.saturating_sub(1);
                    let to = (a.on_contig.1 + 1).min(contig.seq.len());
                    let bridging = bridging_fragments(
                        &contig.seq,
                        &placed,
                        (from, to),
                        spans,
                        config.fit_max_mismatch,
                    );
                    if bridging >= config.asm_pool_min_bridging {
                        alleles.insert(AssembledAllele {
                            tid: region.tid,
                            start: lo + a.start,
                            end: lo + a.end,
                            alt: Some(a.alt),
                            bridging,
                        });
                    }
                }
            }
        }
        if config.asm_hidden_split_frags > 0 {
            for (start, end, alt) in hidden_split_alleles(region, evidence, &window, lo, config) {
                alleles.insert(AssembledAllele {
                    tid: region.tid,
                    start,
                    end,
                    alt: Some(alt),
                    bridging: 0,
                });
            }
        }
        alleles_from_tails(
            region.tid,
            &contig_name,
            &tails,
            reference,
            config,
            library,
            &mut alleles,
        )?;
    }
    Ok(alleles.into_iter().collect())
}

/// Alleles from reads that fit the reference better in two parts than in one.
///
/// In a repeat, a read crossing a copy-number change often aligns whole with a few
/// mismatches, because the copies are alike. Its two parts then lie on two diagonals of
/// the reference, a whole number of copies apart when the repeat is regular. Trying the
/// diagonals seeded by the read's own k-mers tests each copy count the read could show,
/// with no list of repeats and no enumeration of alleles.
///
/// A read inside bases the reference lacks also splits this way: the part in those bases
/// lands on a similar copy nearby, while the rest stays on the flank the aligner chose.
/// Such reads scatter over several jump sizes, and all keep one flank. So an allele needs
/// the reads of a real junction: placed from both flanks, or, because an aligner can
/// favor one flank throughout, the only proposal here, from clearly different split
/// positions.
fn hidden_split_alleles(
    region: &Region,
    evidence: &Evidence,
    window: &[u8],
    lo: i64,
    config: &Config,
) -> Vec<(i64, i64, Vec<u8>)> {
    const SEED: usize = 14;
    #[derive(Default)]
    struct Vote {
        frags: BTreeSet<FragId>,
        from_left: bool,
        from_right: bool,
        splits: BTreeSet<usize>,
    }
    if window.len() < SEED {
        return Vec::new();
    }
    let mut seeds: HashMap<&[u8], Vec<i64>> = HashMap::new();
    for (i, w) in window.windows(SEED).enumerate() {
        seeds.entry(w).or_default().push(i as i64);
    }
    let min_change = i64::from(config.min_sv_len);
    let overhang = config.fit_min_overhang as usize;
    let mut votes: HashMap<(i64, i64), Vote> = HashMap::new();
    for &i in &region.reads {
        let r = &evidence.reads[i];
        let len = r.seq.len();
        if len < 2 * overhang + SEED {
            continue;
        }
        let left = r.start - i64::from(r.lead_clip) - lo;
        let right = r.end + i64::from(r.trail_clip) - len as i64 - lo;
        let mut pairs: BTreeSet<(i64, i64)> = BTreeSet::new();
        for (q, w) in r.seq.windows(SEED).enumerate() {
            let Some(hits) = seeds.get(w) else { continue };
            for &p in hits {
                let d = p - q as i64;
                pairs.insert((left, d));
                pairs.insert((d, right));
            }
        }
        let on = |d: i64, q: usize| -> bool {
            usize::try_from(d + q as i64)
                .ok()
                .and_then(|p| window.get(p))
                .is_some_and(|&b| b == r.seq[q])
        };
        let whole = (0..len).filter(|&q| !on(left, q)).count();
        let whole = whole.min((0..len).filter(|&q| !on(right, q)).count());
        let allowed = (len as f64 * config.fit_max_mismatch).floor() as usize;
        let mut best: Option<(usize, i64, i64, i64, usize)> = None;
        for &(da, db) in &pairs {
            if (db - da).abs() < min_change {
                continue;
            }
            // Mismatches with the first `q` bases on `da` and the rest on `db`.
            let mut cost = (0..len).filter(|&q| !on(db, q)).count();
            for q in 0..len - overhang {
                if !on(da, q) {
                    cost += 1;
                }
                if !on(db, q) {
                    cost -= 1;
                }
                let split = q + 1;
                if split < overhang {
                    continue;
                }
                let at = da + split as i64;
                let rank = (cost, at, db - da, da, split);
                if best.is_none_or(|b| rank < b) {
                    best = Some(rank);
                }
            }
        }
        let Some((cost, at, change, first, split)) = best else {
            continue;
        };
        if cost > allowed || whole < cost + config.asm_hidden_split_margin {
            continue;
        }
        // Left-normalize, so reads that split at different points in a repeat agree.
        let (mut s, mut e) = if change > 0 {
            (at, at + change)
        } else {
            (at, at)
        };
        let mut copy_from = at + change;
        let usable = |p: i64| usize::try_from(p).ok().and_then(|p| window.get(p)).copied();
        if change > 0 {
            while s > 0 && usable(s - 1).is_some() && usable(s - 1) == usable(e - 1) {
                s -= 1;
                e -= 1;
            }
        } else {
            while copy_from > 0
                && usable(copy_from - 1).is_some()
                && usable(copy_from - 1) == usable(s - 1)
            {
                copy_from -= 1;
                s -= 1;
            }
            e = s;
        }
        let key = if change > 0 { (s, e) } else { (s, -change) };
        let vote = votes.entry(key).or_default();
        vote.frags.insert(r.frag);
        if first == left {
            vote.from_left = true;
        } else {
            vote.from_right = true;
        }
        vote.splits.insert(split);
    }
    let sole = votes.len() == 1;
    let independent = |v: &Vote| match (v.splits.first(), v.splits.last()) {
        (Some(a), Some(b)) => b - a >= SEED,
        _ => false,
    };
    votes
        .into_iter()
        .filter(|(_, v)| v.frags.len() >= config.asm_hidden_split_frags)
        .filter(|(_, v)| (v.from_left && v.from_right) || (sole && independent(v)))
        .filter_map(|((s, x), _)| {
            if x > s {
                return Some((lo + s, lo + x, Vec::new()));
            }
            // `x` is the copied length of an insertion at `s`.
            let from = usize::try_from(s - x).ok()?;
            let to = usize::try_from(s).ok()?;
            let alt = window.get(from..to)?.to_vec();
            Some((lo + s, lo + s, alt))
        })
        .collect()
}

/// A tail found elsewhere on the reference is the far side of a junction. The rest are
/// bases the reference lacks: opposing tails at one place are the two ends of an insertion.
fn alleles_from_tails(
    tid: i32,
    contig: &str,
    tails: &BTreeSet<(i64, Side, Vec<u8>)>,
    reference: &dyn RefSource,
    config: &Config,
    library: &Library,
    alleles: &mut BTreeSet<AssembledAllele>,
) -> Result<()> {
    let mut novel: Vec<&(i64, Side, Vec<u8>)> = Vec::new();
    for tail in tails {
        let (pos, side, seq) = tail;
        match place(*pos, *side, seq, contig, reference, config)? {
            Some(p) if p.start <= p.end => {
                alleles.insert(AssembledAllele {
                    tid,
                    start: p.start,
                    end: p.end,
                    alt: Some(Vec::new()),
                    bridging: 0,
                });
            }
            Some(p) => {
                // Overlapping flanks: the bases between them are present twice.
                let copy = reference.fetch(contig, p.end.max(0) as u64, p.start.max(0) as u64)?;
                alleles.insert(AssembledAllele {
                    tid,
                    start: p.start,
                    end: p.start,
                    alt: Some(copy),
                    bridging: 0,
                });
            }
            None => novel.push(tail),
        }
    }
    let reach = i64::from(library.read_len);
    for (left_pos, _, left_seq) in novel.iter().copied().filter(|t| t.1 == Side::Left) {
        for (right_pos, _, right_seq) in novel.iter().copied().filter(|t| t.1 == Side::Right) {
            if (left_pos - right_pos).abs() > reach {
                continue;
            }
            let at = (*left_pos).min(*right_pos);
            let joined =
                assemble_insertion(left_seq, right_seq, config.insertion_min_overlap as usize);
            let allele = match joined {
                // The sample has the left flank up to `left_pos`, the joined bases, then
                // the right flank from `right_pos`.
                Some(seq) if left_pos <= right_pos => AssembledAllele {
                    tid,
                    start: *left_pos,
                    end: *right_pos,
                    alt: Some(seq),
                    bridging: 0,
                },
                Some(seq) => {
                    let mut alt = reference.fetch(
                        contig,
                        (*right_pos).max(0) as u64,
                        (*left_pos).max(0) as u64,
                    )?;
                    alt.extend_from_slice(&seq);
                    AssembledAllele {
                        tid,
                        start: at,
                        end: at,
                        alt: Some(alt),
                        bridging: 0,
                    }
                }
                None => AssembledAllele {
                    tid,
                    start: at,
                    end: at,
                    alt: None,
                    bridging: 0,
                },
            };
            alleles.insert(allele);
        }
    }
    Ok(())
}

/// Reverse complement, in place of a read's stored orientation.
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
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
mod tests {
    use super::*;
    use crate::evidence::RetainedRead;

    /// A read of `window` lacking `[del, del + 100)`, with `split` bases before the gap.
    /// The aligner placed it whole on the flank that `from_left` names.
    fn split_read(
        window: &[u8],
        del: usize,
        split: usize,
        from_left: bool,
        frag: u32,
    ) -> RetainedRead {
        let first = del - split;
        let mut seq = window[first..del].to_vec();
        seq.extend_from_slice(&window[del + 100..del + 100 + (100 - split)]);
        let start = if from_left { first } else { first + 100 } as i64;
        RetainedRead {
            tid: 0,
            start,
            end: start + 100,
            lead_clip: 0,
            trail_clip: 0,
            seq,
            frag,
        }
    }

    fn proposals(window: &[u8], reads: Vec<RetainedRead>) -> Vec<(i64, i64)> {
        let region = Region {
            tid: 0,
            start: 0,
            end: window.len() as i64,
            reads: (0..reads.len()).collect(),
            rescued: Vec::new(),
            context: Vec::new(),
            alternatives: Vec::new(),
        };
        let evidence = Evidence {
            reads,
            ..Default::default()
        };
        let config = Config {
            asm_hidden_split_frags: 2,
            ..Config::default()
        };
        let mut out: Vec<_> = hidden_split_alleles(&region, &evidence, window, 0, &config)
            .into_iter()
            .map(|(s, e, _)| (s, e))
            .collect();
        out.sort_unstable();
        out
    }

    /// A deletion of `[800, 900)` whose first bases are unlike the bases after it, so
    /// that left-normalizing leaves it in place.
    fn window_with_fixed_deletion() -> Vec<u8> {
        let mut w = random(2_000, 11);
        w[799] = b'A';
        w[899] = b'C';
        w
    }

    #[test]
    fn hidden_split_reads_from_both_flanks_propose_an_allele() {
        let w = window_with_fixed_deletion();
        let reads = vec![
            split_read(&w, 800, 60, true, 1),
            split_read(&w, 800, 40, false, 2),
        ];
        assert_eq!(proposals(&w, reads), [(800, 900)]);
    }

    #[test]
    fn hidden_split_reads_from_one_flank_need_independent_splits() {
        let w = window_with_fixed_deletion();
        let spread = vec![
            split_read(&w, 800, 70, true, 1),
            split_read(&w, 800, 40, true, 2),
        ];
        assert_eq!(proposals(&w, spread), [(800, 900)]);
        let same_place = vec![
            split_read(&w, 800, 40, true, 1),
            split_read(&w, 800, 45, true, 2),
        ];
        assert!(proposals(&w, same_place).is_empty());
    }

    #[test]
    fn a_one_sided_hidden_split_competing_with_another_proposal_is_dropped() {
        let w = window_with_fixed_deletion();
        let other = split_read(&w, 1_300, 50, true, 3);
        let one_sided = vec![
            split_read(&w, 800, 70, true, 1),
            split_read(&w, 800, 40, true, 2),
            other.clone(),
        ];
        assert!(proposals(&w, one_sided).is_empty());
        let two_sided = vec![
            split_read(&w, 800, 70, true, 1),
            split_read(&w, 800, 40, false, 2),
            other,
        ];
        assert_eq!(proposals(&w, two_sided), [(800, 900)]);
    }

    fn random(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 60) as usize & 3]
            })
            .collect()
    }

    /// Whether `inner` occurs in `seq`, spanning all but its unsupported ends.
    fn covers(contig: &[u8], truth: &[u8], ends: usize) -> bool {
        contig.len() + 2 * ends >= truth.len() && truth.windows(contig.len()).any(|w| w == contig)
    }

    /// A window with one variant applied.
    fn apply(window: &[u8], v: &ContigVariant) -> Vec<u8> {
        let mut out = window[..v.start as usize].to_vec();
        out.extend_from_slice(&v.alt);
        out.extend_from_slice(&window[v.end as usize..]);
        out
    }

    /// Tiled reads over `seq`, at several offsets so each k-mer has support.
    fn tiled(seq: &[u8], len: usize, step: usize) -> Vec<&[u8]> {
        (0..seq.len().saturating_sub(len) + 1)
            .step_by(step)
            .map(|i| &seq[i..i + len])
            .collect()
    }

    #[test]
    fn discordant_pairs_connect_flanks_and_respect_size_and_fragment_budgets() {
        use crate::evidence::{Pair, RetainedRead};
        let read = |start, frag| RetainedRead {
            tid: 0,
            start,
            end: start + 150,
            lead_clip: 0,
            trail_clip: 20,
            seq: vec![b'A'; 150],
            frag,
        };
        let mut e = Evidence {
            reads: vec![read(1000, 1), read(3000, 2)],
            ..Evidence::default()
        };
        let config = Config {
            asm_min_reads: 1,
            ..Config::default()
        };
        let library = Library {
            median: 350.0,
            sigma: 50.0,
            read_len: 150,
        };
        assert_eq!(active_regions(&e, &config, &library).len(), 2);
        e.pairs.push(Pair {
            tid: 0,
            left: 1150,
            right: 3000,
            span: 2150,
            frag: 1,
        });
        let regions = active_regions(&e, &config, &library);
        assert_eq!(regions.len(), 1);
        assert_eq!(regions[0].reads, vec![0, 1]);
        assert_eq!((regions[0].start, regions[0].end), (1000, 3150));
        e.pairs[0].right = 10_000;
        assert_eq!(active_regions(&e, &config, &library).len(), 2);
        e.reads.clear();
        e.pairs = vec![
            Pair {
                tid: 0,
                left: 1150,
                right: 3000,
                span: 2150,
                frag: 1
            };
            3
        ];
        assert!(active_regions(&e, &Config::default(), &library).is_empty());
    }

    #[test]
    fn looped_walk_emits_neither_variants_nor_tails_and_does_not_shadow_valid_walk() {
        let (window, seq) = edited(700, 900, b"");
        let mut contig = Contig { seq, looped: true };
        let mut aligner = ContigAligner::new(Config::default().asm_max_score);
        let mut tried = HashSet::new();
        let strict = Config {
            asm_reject_looped: true,
            ..Config::default()
        };
        assert!(
            eligible_contig_differences(&mut aligner, &contig, &window, &strict, &mut tried)
                .is_none()
        );
        assert!(tried.is_empty());
        assert!(
            eligible_contig_differences(
                &mut aligner,
                &contig,
                &window,
                &Config::default(),
                &mut HashSet::new()
            )
            .is_some()
        );
        contig.looped = false;
        let found = eligible_contig_differences(
            &mut aligner,
            &contig,
            &window,
            &Config::default(),
            &mut tried,
        )
        .expect("a non-looped walk with the same bases remains eligible");
        assert_eq!(found.variants.len(), 1);
        assert_eq!((found.variants[0].start, found.variants[0].end), (700, 900));
        assert!(found.variants[0].alt.is_empty());
        assert!(
            eligible_contig_differences(
                &mut aligner,
                &contig,
                &window,
                &Config::default(),
                &mut tried
            )
            .is_none()
        );
    }

    #[test]
    fn assembly_recovers_a_sequence_longer_than_any_read() {
        let truth = random(600, 1);
        let contigs = assemble(&tiled(&truth, 100, 10), 31, 2, 3, 5000);
        assert!(covers(&contigs[0].seq, &truth, 10));
        assert!(!contigs[0].looped);
    }

    #[test]
    fn assembly_reports_a_k_too_short_for_a_repeat() {
        // A 20 bp unit repeated: a 15-mer recurs, so a walk must stop and say so.
        let unit = random(20, 2);
        let mut truth = random(100, 3);
        for _ in 0..3 {
            truth.extend_from_slice(&unit);
        }
        truth.extend(random(100, 4));
        let short = assemble(&tiled(&truth, 100, 5), 15, 2, 1, 5000);
        assert!(short[0].looped);
        let long = assemble(&tiled(&truth, 100, 5), 61, 2, 1, 5000);
        assert!(!long[0].looped);
        assert!(covers(&long[0].seq, &truth, 5));
    }

    #[test]
    fn longer_kmers_resolve_a_repeat_the_previous_sizes_collapse() {
        let unit = random(100, 21);
        let mut truth = random(120, 22);
        truth.extend_from_slice(&unit);
        truth.extend_from_slice(&unit);
        truth.extend(random(120, 23));
        let reads = tiled(&truth, 150, 5);
        let short = assemble(&reads, 91, 2, 1, 5000);
        assert!(short[0].looped);
        let long = assemble(&reads, 111, 2, 1, 5000);
        assert!(!long[0].looped);
        assert!(covers(&long[0].seq, &truth, 5));
    }

    #[test]
    fn longest_supported_context_resolves_repeats_and_falls_back_to_short_reads() {
        let unit = random(20, 2);
        let mut truth = random(100, 3);
        for _ in 0..3 {
            truth.extend_from_slice(&unit);
        }
        truth.extend(random(100, 4));
        let reads = tiled(&truth, 100, 5);
        let short = assemble(&reads, 15, 2, 1, 5000);
        assert!(short[0].looped);
        let mixed = assemble_longest_context(&reads, &[0, 61, 31, 15, 31], 2, 1, 5000);
        assert!(!mixed[0].looped);
        assert!(covers(&mixed[0].seq, &truth, 5));
        assert!(mixed[0].seq.len() <= 5000);
        assert!(assemble_longest_context(&reads, &[61, 31], 2, 1, 30).is_empty());

        // Reads shorter than the longest k still assemble a nonrepetitive path
        // by falling back to the shorter supported contexts.
        let plain = random(300, 55);
        let short_reads = tiled(&plain, 50, 5);
        let fallback = assemble_longest_context(&short_reads, &[61, 31, 15], 2, 1, 5000);
        assert!(fallback.iter().any(|c| covers(&c.seq, &plain, 5)));
    }

    #[test]
    fn multi_context_graph_budget_fails_closed_before_allocating_maps() {
        let oversized = vec![b'A'; 2_000_032];
        assert!(assemble_longest_context(&[&oversized], &[31], 2, 3, 3_000).is_empty());
        assert!(!assemble_longest_context(&[b"ACGTACGT", b"ACGTACGT"], &[3], 2, 3, 100).is_empty());
    }

    #[test]
    fn the_longest_context_walks_through_a_repeat_short_kmers_collapse() {
        let unit = random(100, 31);
        let mut truth = random(200, 32);
        truth.extend_from_slice(&unit);
        truth.extend_from_slice(&random(40, 33));
        truth.extend_from_slice(&unit);
        truth.extend(random(200, 34));
        let reads = tiled(&truth, 150, 3);
        let contigs = assemble_longest_context(&reads, &[31, 61, 131], 2, 1, 5000);
        assert!(!contigs[0].looped);
        assert!(
            covers(&contigs[0].seq, &truth, 5),
            "{}",
            contigs[0].seq.len()
        );
    }

    #[test]
    fn the_longest_context_falls_back_where_coverage_is_thin() {
        // Reads overlap by 60 bases: too little for 131-mers, enough for 31-mers.
        let truth = random(500, 35);
        let mut reads = Vec::new();
        for at in (0..truth.len() - 150).step_by(90) {
            reads.push(&truth[at..at + 150]);
            reads.push(&truth[at..at + 150]);
        }
        let contigs = assemble_longest_context(&reads, &[31, 131], 2, 1, 5000);
        assert!(contigs[0].seq.len() >= 400, "{}", contigs[0].seq.len());
    }

    #[test]
    fn single_read_kmers_do_not_extend_a_contig() {
        let truth = random(300, 5);
        let mut reads = tiled(&truth, 100, 10);
        let noise = random(100, 6);
        reads.push(&noise);
        let contigs = assemble(&reads, 31, 2, 3, 5000);
        assert_eq!(contigs.len(), 1);
        assert!(covers(&contigs[0].seq, &truth, 10));
    }

    /// A reference, and that reference with `[start, end)` replaced by `alt`.
    fn edited(start: usize, end: usize, alt: &[u8]) -> (Vec<u8>, Vec<u8>) {
        let reference = random(1500, 7);
        let mut contig = reference[300..start].to_vec();
        contig.extend_from_slice(alt);
        contig.extend_from_slice(&reference[end..1200]);
        (reference, contig)
    }

    #[test]
    fn deletion_is_read_from_a_contig() {
        let (window, contig) = edited(700, 900, b"");
        let v = ContigAligner::new(4000).variants(&contig, &window, 50, 20, 30);
        assert_eq!(
            v,
            vec![ContigVariant {
                start: 700,
                end: 900,
                alt: Vec::new(),
            }]
        );
    }

    #[test]
    fn insertion_is_read_from_a_contig() {
        let inserted = random(120, 8);
        let (window, contig) = edited(700, 700, &inserted);
        let v = ContigAligner::new(4000).variants(&contig, &window, 50, 20, 30);
        // A gap can land anywhere its bases allow, so compare the resulting haplotype.
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].start, v[0].end);
        assert_eq!(v[0].alt.len(), inserted.len());
        let applied = apply(&window, &v[0]);
        assert!(applied.windows(contig.len()).any(|w| w == contig));
    }

    #[test]
    fn small_differences_are_not_events() {
        let (window, contig) = edited(700, 720, b"");
        let v = ContigAligner::new(4000).variants(&contig, &window, 50, 20, 30);
        assert!(v.is_empty());
    }

    #[test]
    fn a_tail_with_no_anchor_is_not_an_event() {
        let window = random(1000, 9);
        // The contig runs off into bases the window does not have.
        let mut contig = window[300..500].to_vec();
        contig.extend(random(100, 10));
        let v = ContigAligner::new(4000).differences(&contig, &window, 50, 20, 30);
        assert!(v.variants.is_empty(), "{v:?}");
        assert_eq!(v.tails.len(), 1);
        assert_eq!(v.tails[0].side, Side::Left);
        assert_eq!(v.tails[0].pos, 500);
    }

    #[test]
    fn nearby_gaps_join_into_one_event() {
        // Written directly: 30D, 10 matches, 30D is one 60 bp gain.
        let contig = random(190, 11);
        let window: Vec<u8> = contig[..50]
            .iter()
            .chain(&contig[80..90])
            .chain(&contig[120..])
            .copied()
            .collect();
        let mut ops = vec![b'M'; 50];
        ops.extend(vec![b'D'; 30]);
        ops.extend(vec![b'M'; 10]);
        ops.extend(vec![b'D'; 30]);
        ops.extend(vec![b'M'; 70]);
        let v = differences_of(&ops, &contig, &window, 50, 20, 30).variants;
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].alt.len() as i64 - (v[0].end - v[0].start), 60);
        assert_eq!(apply(&window, &v[0]), contig);
    }

    #[test]
    fn reverse_complement_is_its_own_inverse() {
        let s = b"ACGTTGCAN".to_vec();
        assert_eq!(reverse_complement(&s), b"NTGCAACGT");
        assert_eq!(reverse_complement(&reverse_complement(&s)), s);
    }
}
