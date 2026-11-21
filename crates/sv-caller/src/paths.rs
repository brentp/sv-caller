//! Whole haplotypes between two reference anchors, rather than walks that end anywhere.
//!
//! A greedy walk starts at the most-supported k-mer and takes the best neighbour, so it can
//! leave the true sequence at any branch, and its ends fall wherever support runs out. Here
//! the search starts on a k-mer the window holds once, left of the signal, and a path counts
//! only when it reaches such a k-mer to the right. Each path then has both flanks fixed, and
//! its difference from the reference between them is the allele.
//!
//! Each step looks at the longest context that reads support, and also at shorter ones until
//! enough reads have been seen that a second haplotype would have shown up: long contexts
//! tell copies of a repeat apart, but only a few reads hold one at any branch. Paths come out
//! cheapest first, where a step costs the share of reads that took it, so a path through a
//! cycle pays again for each lap. Its copy number is then a number of laps, which reads
//! alone may not settle, so [`HaplotypeFit`] compares haplotypes by whole fragments.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use crate::fasthash::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, DefaultHasher, Hash, Hasher};

use crate::config::Library;
use crate::evidence::FragId;

/// A fast hash for long k-mers from one locus, which an attacker has no say over.
#[derive(Default, Clone, Copy)]
pub(crate) struct KmerHasher(u64);

impl Hasher for KmerHasher {
    fn write(&mut self, bytes: &[u8]) {
        const M: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut h = self.0;
        let mut chunks = bytes.chunks_exact(8);
        for c in &mut chunks {
            let w = u64::from_le_bytes(c.try_into().expect("exact chunks"));
            h = (h.rotate_left(23) ^ w).wrapping_mul(M);
        }
        for &b in chunks.remainder() {
            h = (h.rotate_left(7) ^ u64::from(b)).wrapping_mul(M);
        }
        self.0 = h;
    }

    fn finish(&self) -> u64 {
        self.0 ^ (self.0 >> 29)
    }
}

type KmerMap<K, V> = std::collections::HashMap<K, V, BuildHasherDefault<KmerHasher>>;

/// Limits on one search.
#[derive(Debug, Clone, PartialEq)]
pub struct PathParams {
    /// Context lengths, in any order. The shortest also defines the anchors.
    pub ks: Vec<usize>,
    /// Fewest reads with a k-mer for a step to use it.
    pub min_count: u32,
    /// Reads seen at a branch beyond which an unseen base is taken to be absent. A haplotype
    /// as deep as this leaves fewer than 2 reads about 2% of the time.
    pub thin: u32,
    /// Smallest share of reads for a branch to be followed.
    pub min_share: f64,
    /// Bases kept outside the signal before anchoring, usually a read length.
    pub margin: usize,
    /// Distinct alleles returned.
    pub max_paths: usize,
    /// Partial paths expanded, which bounds time.
    pub max_steps: usize,
    /// Longest path.
    pub max_len: usize,
    /// Laps through one context.
    pub max_laps: u32,
    /// Smallest size change returned.
    pub min_change: i64,
    /// Most k-mer observations, which bounds memory.
    pub max_observations: usize,
}

/// One haplotype through the locus. Coordinates are on the window.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AnchoredPath {
    pub start: usize,
    pub end: usize,
    pub alt: Vec<u8>,
    /// Summed `-ln(share)` of its steps, in thousandths.
    pub cost: u32,
}

impl AnchoredPath {
    pub fn change(&self) -> i64 {
        self.alt.len() as i64 - (self.end - self.start) as i64
    }

    /// The window with this allele applied.
    pub fn haplotype(&self, window: &[u8]) -> Vec<u8> {
        let mut h = Vec::with_capacity(window.len() + self.alt.len());
        h.extend_from_slice(&window[..self.start]);
        h.extend_from_slice(&self.alt);
        h.extend_from_slice(&window[self.end..]);
        h
    }
}

/// Fixed-point cost of a step along a reference stretch no read covers, per base.
const GAP_COST: u32 = 50;

/// Alleles of one size returned.
const MAX_PER_SIZE: u32 = 2;
/// Paths with small differences returned.
const MAX_SMALL: usize = 8;
/// Largest size change of the variants a sample with no event is taken to have. A larger one
/// could be a smaller reading of the event itself, and fit its reads nearly as well.
pub(crate) const MAX_BACKGROUND_CHANGE: i64 = 10;

const BASES: [u8; 4] = *b"ACGT";

/// Positions in `window` of the k-mers it holds exactly once.
fn unique_kmers(window: &[u8], k: usize) -> HashMap<&[u8], usize> {
    let mut seen: HashMap<&[u8], Option<usize>> = HashMap::default();
    if window.len() < k {
        return HashMap::default();
    }
    for (p, w) in window.windows(k).enumerate() {
        seen.entry(w).and_modify(|e| *e = None).or_insert(Some(p));
    }
    seen.into_iter()
        .filter_map(|(w, p)| p.map(|p| (w, p)))
        .filter(|(w, _)| !w.contains(&b'N'))
        .collect()
}

/// A partial path. `base` joins it to `parent`.
struct Node {
    parent: u32,
    base: u8,
    len: u32,
}

/// k-mer support at several context lengths, longest first.
pub(crate) struct Tables<'a> {
    ks: Vec<usize>,
    counts: Vec<KmerMap<&'a [u8], u32>>,
}

impl<'a> Tables<'a> {
    pub(crate) fn new(reads: &[&'a [u8]], params: &PathParams) -> Option<Self> {
        let mut ks: Vec<usize> = params.ks.iter().copied().filter(|&k| k > 0).collect();
        ks.sort_unstable_by(|a, b| b.cmp(a));
        ks.dedup();
        let mut observations = 0usize;
        for &k in &ks {
            for r in reads.iter().filter(|r| r.len() >= k) {
                observations = observations.saturating_add(r.len() - k + 1);
            }
        }
        if ks.is_empty() || observations > params.max_observations {
            return None;
        }
        let counts = ks
            .iter()
            .map(|&k| {
                let mut c: KmerMap<&[u8], u32> = KmerMap::default();
                for r in reads.iter().filter(|r| r.len() >= k) {
                    for w in r.windows(k) {
                        if !w.contains(&b'N') {
                            *c.entry(w).or_default() += 1;
                        }
                    }
                }
                c.retain(|_, n| *n >= params.min_count);
                c
            })
            .collect();
        Some(Self { ks, counts })
    }

    /// The bases to follow from the context in `buf`, with their fixed-point costs. The
    /// last byte of `buf` is scratch. A path shorter than a k-mer is padded with bytes that
    /// no table holds.
    fn steps(&self, buf: &mut [u8], params: &PathParams) -> Vec<(u8, u32)> {
        let filled = buf.len() - 1;
        let mut admitted = [false; 4];
        let mut shares = [0u32; 4];
        let mut any = false;
        for (&k, table) in self.ks.iter().zip(&self.counts) {
            let mut counts = [0u32; 4];
            for (i, &b) in BASES.iter().enumerate() {
                buf[filled] = b;
                counts[i] = table
                    .get(&buf[filled + 1 - k..=filled])
                    .copied()
                    .unwrap_or(0);
            }
            if counts.iter().all(|&n| n == 0) {
                continue;
            }
            let new = (0..4).any(|i| counts[i] > 0 && !admitted[i]);
            if new {
                for i in 0..4 {
                    admitted[i] |= counts[i] > 0;
                }
                shares = counts;
                any = true;
            }
            // Shares are read where every admitted base is visible. Once enough reads have
            // been seen with this much context, a base they lack is really absent.
            let seen: u32 = (0..4).filter(|&i| admitted[i]).map(|i| counts[i]).sum();
            if seen >= params.thin {
                break;
            }
        }
        if !any {
            return Vec::new();
        }
        let total: u32 = shares.iter().sum();
        (0..4)
            .filter(|&i| admitted[i] && shares[i] > 0)
            .filter_map(|i| {
                let share = f64::from(shares[i]) / f64::from(total);
                (share >= params.min_share).then(|| (BASES[i], (-share.ln() * 1000.0) as u32))
            })
            .collect()
    }
}

/// The path's bases from its first to its last.
fn spell(nodes: &[Node], mut at: u32, first: &[u8]) -> Vec<u8> {
    let mut rev = Vec::new();
    while nodes[at as usize].parent != u32::MAX {
        rev.push(nodes[at as usize].base);
        at = nodes[at as usize].parent;
    }
    let mut out = first.to_vec();
    out.extend(rev.iter().rev());
    out
}

/// The path's last `n` bases, or all it has.
fn spell_tail(nodes: &[Node], mut at: u32, first: &[u8], n: usize) -> Vec<u8> {
    let mut rev = Vec::with_capacity(n);
    while rev.len() < n && nodes[at as usize].parent != u32::MAX {
        rev.push(nodes[at as usize].base);
        at = nodes[at as usize].parent;
    }
    if rev.len() < n {
        let more = (n - rev.len()).min(first.len());
        rev.extend(first[first.len() - more..].iter().rev());
    }
    rev.reverse();
    rev
}

/// Read pairs, to choose at a branch that k-mers cannot settle. Near-identical copies of a
/// repeat look alike for longer than a read, but a fragment reaches further: a read taking
/// one branch whose mate lies on this path, about a fragment length back, says this path
/// continues that way. Paths through copies its fragments never joined pay for it.
pub struct Mates {
    /// The k-mer after a context, to reads holding it: its end on the read, and the read.
    steps: KmerMap<Vec<u8>, Vec<(u32, u32)>>,
    /// For each read, seeds of its mate, with their offsets from the start of the mate.
    mates: Vec<Vec<(Vec<u8>, u32)>>,
    /// Bases past the k-mer on each read.
    lengths: Vec<u32>,
    span: (i64, i64),
}

/// Context length, plus the step, for finding reads that take a step.
const MATE_STEP: usize = 32;
/// Most reads indexed, which bounds memory.
const MAX_MATE_READS: usize = 8_000;
/// Added to each branch's count of pairs, so an unseen branch costs a lot but stays open.
const MATE_PSEUDOCOUNT: f64 = 0.1;

impl Mates {
    pub fn new(
        placed: &[(FragId, &[u8])],
        library: &Library,
        config: &crate::config::Config,
    ) -> Option<Self> {
        let mut by_frag: HashMap<FragId, Vec<&[u8]>> = HashMap::default();
        for &(f, s) in placed {
            let v = by_frag.entry(f).or_default();
            if !v.contains(&s) {
                v.push(s);
            }
        }
        let mut pairs: Vec<(FragId, Vec<&[u8]>)> = by_frag
            .into_iter()
            .filter(|(_, reads)| reads.len() == 2)
            .collect();
        pairs.sort_unstable();
        pairs.truncate(MAX_MATE_READS / 2);
        let reach = config.pe_z * library.sigma;
        let mut out = Self {
            steps: KmerMap::default(),
            mates: Vec::with_capacity(pairs.len() * 2),
            lengths: Vec::with_capacity(pairs.len() * 2),
            span: (
                (library.median - reach) as i64,
                (library.median + reach) as i64,
            ),
        };
        for (_, reads) in &pairs {
            for (read, mate) in [(reads[0], reads[1]), (reads[1], reads[0])] {
                if read.len() < MATE_STEP || mate.len() < SEED {
                    continue;
                }
                let id = out.mates.len() as u32;
                let middle = (mate.len() - SEED) / 2;
                out.mates.push(
                    [0, middle, mate.len() - SEED]
                        .into_iter()
                        .map(|q| (mate[q..q + SEED].to_vec(), q as u32))
                        .collect(),
                );
                out.lengths.push(read.len() as u32);
                for (q, w) in read.windows(MATE_STEP).enumerate() {
                    out.steps
                        .entry(w.to_vec())
                        .or_default()
                        .push(((q + MATE_STEP) as u32, id));
                }
            }
        }
        (!out.mates.is_empty()).then_some(out)
    }

    /// Bases of a path worth looking back through.
    fn reach(&self) -> usize {
        self.span.1.max(0) as usize
    }

    /// Reprice the steps offered after `tail` by the fragments that take each and have a mate
    /// on it at the right distance. Fragments that can say nothing change nothing.
    fn reprice(&self, tail: &[u8], next: &mut [(u8, u32)]) {
        if tail.len() < MATE_STEP {
            return;
        }
        let seeds = seed_index(tail);
        let mut key = tail[tail.len() - (MATE_STEP - 1)..].to_vec();
        key.push(0);
        let mut counts = [0u32; 4];
        for (slot, step) in counts.iter_mut().zip(next.iter()) {
            key[MATE_STEP - 1] = step.0;
            let Some(reads) = self.steps.get(&key) else {
                continue;
            };
            for &(end_on_read, read) in reads {
                let beyond = i64::from(self.lengths[read as usize]) - i64::from(end_on_read);
                // The path's end, plus the step, plus what is left of the read.
                let far_end = tail.len() as i64 + 1 + beyond;
                let fits = self.mates[read as usize].iter().any(|(seed, q)| {
                    seeds.get(seed.as_slice()).is_some_and(|hits| {
                        hits.iter().any(|&p| {
                            let span = far_end - (i64::from(p) - i64::from(*q));
                            span >= self.span.0 && span <= self.span.1
                        })
                    })
                });
                if fits {
                    *slot += 1;
                }
            }
        }
        let total: u32 = counts.iter().sum();
        if total == 0 {
            return;
        }
        let denominator = f64::from(total) + MATE_PSEUDOCOUNT * next.len() as f64;
        for (step, &n) in next.iter_mut().zip(&counts) {
            let share = (f64::from(n) + MATE_PSEUDOCOUNT) / denominator;
            step.1 = (-share.ln() * 1000.0) as u32;
        }
    }
}

/// The difference between a path and the reference between the same two anchors.
fn difference(path: &[u8], reference: &[u8]) -> (usize, usize) {
    let prefix = path
        .iter()
        .zip(reference)
        .take_while(|(a, b)| a == b)
        .count();
    let room = path.len().min(reference.len()) - prefix;
    let suffix = path
        .iter()
        .rev()
        .zip(reference.iter().rev())
        .take(room)
        .take_while(|(a, b)| a == b)
        .count();
    (prefix, suffix)
}

/// Bases that must agree beyond a lone mismatch for it to be set aside.
const BACKGROUND_MATCH: usize = 20;

/// A path also carries whatever small variants its haplotype has, and those would turn a
/// plain gain or loss into an allele that replaces all the bases between them. So if lone
/// mismatches at the edges of the difference hide a plain gain or loss, return that.
fn set_aside_background(path: &[u8], reference: &[u8], exact: (usize, usize)) -> (usize, usize) {
    let (mut prefix, mut suffix) = exact;
    let room = |p: usize, s: usize| path.len().min(reference.len()).saturating_sub(p + s);
    while room(prefix, suffix) > BACKGROUND_MATCH {
        let at = prefix + 1;
        if path[at..at + BACKGROUND_MATCH] != reference[at..at + BACKGROUND_MATCH] {
            break;
        }
        prefix = at + BACKGROUND_MATCH;
        while room(prefix, suffix) > 0 && path[prefix] == reference[prefix] {
            prefix += 1;
        }
    }
    while room(prefix, suffix) > BACKGROUND_MATCH {
        let at = suffix + 1;
        let on_path = &path[path.len() - at - BACKGROUND_MATCH..path.len() - at];
        let on_reference =
            &reference[reference.len() - at - BACKGROUND_MATCH..reference.len() - at];
        if on_path != on_reference {
            break;
        }
        suffix = at + BACKGROUND_MATCH;
        while room(prefix, suffix) > 0
            && path[path.len() - suffix - 1] == reference[reference.len() - suffix - 1]
        {
            suffix += 1;
        }
    }
    if room(prefix, suffix) == 0 {
        (prefix, suffix)
    } else {
        exact
    }
}

/// The left anchor at or left of `from`, and the k-mers that end a path, at or right of `to`.
fn anchors<'w>(
    unique: &HashMap<&'w [u8], usize>,
    from: usize,
    to: usize,
) -> Option<(usize, HashMap<&'w [u8], usize>)> {
    let left = unique.values().copied().filter(|&p| p <= from).max()?;
    let ends: HashMap<&[u8], usize> = unique
        .iter()
        .filter(|&(_, &p)| p >= to.max(left + 1))
        .map(|(w, p)| (*w, *p))
        .collect();
    (!ends.is_empty()).then_some((left, ends))
}

/// Reads that fit nowhere on `window`: on a heterozygous sample, those from the other
/// haplotype, wherever it differs.
pub fn unexplained<'a>(reads: &[&'a [u8]], window: &[u8], max_mismatch: f64) -> Vec<&'a [u8]> {
    let seeds = seed_index(window);
    reads
        .iter()
        .copied()
        .filter(|r| fit_places(r, window, &seeds, max_mismatch).is_empty())
        .collect()
}

/// Reads that fit nowhere on `window`, but do fit `nearby` reference.
pub fn fits_only_beyond<'a>(
    reads: &[&'a [u8]],
    window: &[u8],
    nearby: &[u8],
    max_mismatch: f64,
) -> Vec<&'a [u8]> {
    let seeds = seed_index(nearby);
    unexplained(reads, window, max_mismatch)
        .into_iter()
        .filter(|r| !fit_places(r, nearby, &seeds, max_mismatch).is_empty())
        .collect()
}

/// Alleles spelled by the cheapest paths between reference anchors around `active`, a range
/// of `window` that holds the signal. Reads must run along the window. `first`, if given,
/// are reads that can offer a step the others would not, at their own share of support.
pub fn anchored_paths(
    reads: &[&[u8]],
    first: Option<&[&[u8]]>,
    window: &[u8],
    active: (usize, usize),
    params: &PathParams,
) -> Vec<AnchoredPath> {
    let Some(tables) = Tables::new(reads, params) else {
        return Vec::new();
    };
    let priority = first.and_then(|f| Tables::new(f, params));
    search(
        &tables,
        priority.as_ref(),
        None,
        &HashSet::default(),
        window,
        active,
        params,
    )
    .0
}

/// [`anchored_paths`] with its tables already counted. Also returns paths with only small
/// differences from the reference, which are what a sample with no event would spell.
pub(crate) fn search(
    tables: &Tables<'_>,
    priority: Option<&Tables<'_>>,
    mates: Option<&Mates>,
    known: &HashSet<(usize, usize, Vec<u8>)>,
    window: &[u8],
    active: (usize, usize),
    params: &PathParams,
) -> (Vec<AnchoredPath>, Vec<AnchoredPath>) {
    let (Some(&longest), Some(&shortest)) = (tables.ks.first(), tables.ks.last()) else {
        return Default::default();
    };
    let from = active.0.saturating_sub(params.margin);
    let to = active.1 + params.margin;
    let on_reference = unique_kmers(window, shortest);
    let Some((left, ends)) = anchors(&on_reference, from, to) else {
        return Default::default();
    };
    // Reads hold the flank too, so start with as much of it as a context can use.
    let first_at = (left + shortest).saturating_sub(longest);
    let first = &window[first_at..left + shortest];

    let mut nodes = vec![Node {
        parent: u32::MAX,
        base: 0,
        len: first.len() as u32,
    }];
    // The last `longest` bases of each node, right-aligned, zero where the path is shorter.
    let mut tails = vec![0u8; longest];
    tails[longest - first.len()..].copy_from_slice(first);
    let mut heap = BinaryHeap::from([(Reverse(0u32), Reverse(0u32))]);
    let mut seen: HashSet<(u64, u32)> = HashSet::default();
    let mut laps: HashMap<u64, u32> = HashMap::default();
    let mut buf = vec![0u8; longest + 1];
    let mut out: Vec<AnchoredPath> = Vec::new();
    let mut small: Vec<AnchoredPath> = Vec::new();
    let mut alleles: HashSet<(usize, usize, Vec<u8>)> = HashSet::default();
    // Paths of one size mostly differ by a few bases. Keeping too many of them would use up
    // `max_paths` before other sizes were reached, and a size is what is in question.
    let mut per_size: HashMap<i64, u32> = HashMap::default();
    let mut steps = 0usize;

    while let Some((Reverse(cost), Reverse(at))) = heap.pop() {
        steps += 1;
        if steps > params.max_steps || out.len() >= params.max_paths {
            break;
        }
        let i = at as usize;
        let len = nodes[i].len as usize;
        buf[..longest].copy_from_slice(&tails[i * longest..(i + 1) * longest]);
        let last = &buf[longest - shortest..longest];
        if at != 0
            && let Some(&right) = ends.get(last)
        {
            let path = spell(&nodes, at, first);
            let reference = &window[first_at..right + shortest];
            let (prefix, suffix) = difference(&path, reference);
            let (prefix, suffix) = set_aside_background(&path, reference, (prefix, suffix));
            let start = first_at + prefix;
            let end = first_at + reference.len() - suffix;
            let alt = path[prefix..path.len() - suffix].to_vec();
            let change = alt.len() as i64 - (end - start) as i64;
            let differs = end > start || !alt.is_empty();
            // An allele already known uses up none of this search's limits, or a later search
            // would only find the same cheap paths again.
            let key = (start, end, alt);
            if !differs || known.contains(&key) || !alleles.insert(key.clone()) {
                continue;
            }
            let (start, end, alt) = key;
            let found = AnchoredPath {
                start,
                end,
                alt,
                cost,
            };
            if change.abs() <= MAX_BACKGROUND_CHANGE {
                if small.len() < MAX_SMALL {
                    small.push(found);
                }
            } else if change.abs() >= params.min_change {
                let n = per_size.entry(change).or_default();
                *n += 1;
                if *n <= MAX_PER_SIZE {
                    out.push(found);
                }
            }
            continue;
        }
        if len >= params.max_len {
            continue;
        }
        let mut hasher = DefaultHasher::new();
        buf[..longest].hash(&mut hasher);
        let key = hasher.finish();
        if !seen.insert((key, len as u32)) {
            continue;
        }
        let visits = laps.entry(key).or_default();
        if *visits >= params.max_laps {
            continue;
        }
        *visits += 1;

        let mut next = tables.steps(&mut buf, params);
        if let Some(t) = priority {
            for (b, c) in t.steps(&mut buf, params) {
                match next.iter_mut().find(|n| n.0 == b) {
                    Some(n) => n.1 = n.1.min(c),
                    None => next.push((b, c)),
                }
            }
        }
        if next.len() > 1
            && let Some(m) = mates
        {
            let tail = spell_tail(&nodes, at, first, m.reach());
            m.reprice(&tail, &mut next);
        }
        if next.is_empty()
            && let Some(&p) = on_reference.get(&buf[longest - shortest..longest])
            && let Some(&b) = window.get(p + shortest)
        {
            next.push((b, GAP_COST));
        }
        for (b, step) in next {
            let child = nodes.len() as u32;
            nodes.push(Node {
                parent: at,
                base: b,
                len: len as u32 + 1,
            });
            let begin = tails.len();
            tails.extend_from_within(i * longest + 1..(i + 1) * longest);
            tails.push(b);
            debug_assert_eq!(tails.len(), begin + longest);
            heap.push((Reverse(cost + step), Reverse(child)));
        }
    }
    (out, small)
}

/// Follow a known haplotype under the search's rules, and say where the search would lose it.
/// `truth` shares `window`'s bases before `shared`. For analysis.
pub fn trace_known(
    reads: &[&[u8]],
    first: Option<&[&[u8]]>,
    window: &[u8],
    active: (usize, usize),
    truth: &[u8],
    shared: usize,
    params: &PathParams,
) -> String {
    let Some(tables) = Tables::new(reads, params) else {
        return "over_budget".to_owned();
    };
    let priority = first.and_then(|f| Tables::new(f, params));
    let longest = tables.ks[0];
    let shortest = *tables.ks.last().expect("ks is not empty");
    let on_reference = unique_kmers(window, shortest);
    let from = active.0.saturating_sub(params.margin);
    let to = active.1 + params.margin;
    let Some((left, ends)) = anchors(&on_reference, from, to) else {
        return "no_anchor".to_owned();
    };
    if left + shortest > shared {
        return format!("anchor_inside_event:{}", left as i64 - shared as i64);
    }
    let mut buf = vec![0u8; longest + 1];
    let mut cost = 0u32;
    let mut gaps = 0;
    let mut at = left + shortest;
    while at < truth.len() {
        let begin = at.saturating_sub(longest);
        let context = &truth[begin..at];
        buf[longest - context.len()..longest].copy_from_slice(context);
        if let Some(p) = ends.get(&buf[longest - shortest..longest]) {
            return format!("ok:cost={cost}:gaps={gaps}:end={p}");
        }
        let mut next = tables.steps(&mut buf, params);
        if let Some(t) = &priority {
            for (b, c) in t.steps(&mut buf, params) {
                match next.iter_mut().find(|n| n.0 == b) {
                    Some(n) => n.1 = n.1.min(c),
                    None => next.push((b, c)),
                }
            }
        }
        let want = truth[at];
        if let Some(&(_, c)) = next.iter().find(|(b, _)| *b == want) {
            cost += c;
        } else if next.is_empty() && on_reference.contains_key(&buf[longest - shortest..longest]) {
            cost += GAP_COST;
            gaps += 1;
        } else {
            let mut levels = Vec::new();
            for (&k, table) in tables.ks.iter().zip(&tables.counts) {
                buf[longest] = want;
                let want_n = table.get(&buf[longest + 1 - k..]).copied().unwrap_or(0);
                let mut other = 0;
                for b in BASES {
                    if b != want {
                        buf[longest] = b;
                        other += table.get(&buf[longest + 1 - k..]).copied().unwrap_or(0);
                    }
                }
                levels.push(format!("{k}:{want_n}/{other}"));
            }
            return format!(
                "lost@{}of{}:{}:{}",
                at as i64 - shared as i64,
                truth.len() as i64 - window.len() as i64,
                if next.is_empty() {
                    "dead_end"
                } else {
                    "not_admitted"
                },
                levels.join(",")
            );
        }
        at += 1;
    }
    format!("ran_out:cost={cost}")
}

/// Probabilities behind [`HaplotypeFit`], fixed by the model rather than fitted.
/// One mismatch against a haplotype, against a well-placed read.
const MISMATCH: f64 = 0.01;
/// Density of a pair whose distance the library cannot explain: placement errors.
const SPAN_OUTLIER: f64 = 1e-6;
/// A fragment with a read that fits nowhere on a haplotype.
const UNPLACED: f64 = 1e-9;
/// Most places looked at for one read.
const MAX_PLACES: usize = 512;
/// Seed length for placing reads.
const SEED: usize = 31;

/// Where each seed-length k-mer of `seq` lies.
fn seed_index(seq: &[u8]) -> KmerMap<&[u8], Vec<u32>> {
    let mut seeds: KmerMap<&[u8], Vec<u32>> = KmerMap::default();
    if seq.len() >= SEED {
        for (p, w) in seq.windows(SEED).enumerate() {
            seeds.entry(w).or_default().push(p as u32);
        }
    }
    seeds
}

/// Where a read fits on `haplotype`, sorted, each with its weight.
fn fit_places(
    read: &[u8],
    haplotype: &[u8],
    seeds: &KmerMap<&[u8], Vec<u32>>,
    max_mismatch: f64,
) -> Vec<(i64, f64)> {
    if read.len() < SEED || haplotype.len() < read.len() {
        return Vec::new();
    }
    let allowed = (read.len() as f64 * max_mismatch).floor() as usize;
    let mut starts: Vec<i64> = Vec::new();
    for q in [0, (read.len() - SEED) / 2, read.len() - SEED] {
        if let Some(hits) = seeds.get(&read[q..q + SEED]) {
            starts.extend(hits.iter().map(|&p| i64::from(p) - q as i64));
        }
    }
    starts.sort_unstable();
    starts.dedup();
    starts.truncate(MAX_PLACES);
    starts
        .into_iter()
        .filter(|&s| s >= 0 && s as usize + read.len() <= haplotype.len())
        .filter_map(|s| {
            let on = &haplotype[s as usize..s as usize + read.len()];
            let wrong = on.iter().zip(read).filter(|(a, b)| a != b).count();
            (wrong <= allowed).then(|| (s, MISMATCH.powi(wrong as i32)))
        })
        .collect()
}

type ReadPlaces<'a> = KmerMap<&'a [u8], Vec<(i64, f64)>>;

/// Reads placed on a locus's reference window, and the fragment probabilities that follow.
pub struct WindowFit<'a> {
    places: ReadPlaces<'a>,
    pub probabilities: Vec<f64>,
    len: usize,
}

/// Compares haplotypes of one locus by how well they explain its fragments, as a mixture
/// over every place each read fits. A fragment's probability on a haplotype sums over its
/// placements, each at `1 / length`, so a read inside a repeat is more likely on a haplotype
/// with more of that repeat, and a pair whose distance the haplotype cannot give is unlikely.
/// This is how copy number is told when reads fit any number of laps.
pub struct HaplotypeFit<'a> {
    fragments: Vec<Vec<&'a [u8]>>,
    ids: Vec<FragId>,
    library: Library,
    max_mismatch: f64,
}

impl<'a> HaplotypeFit<'a> {
    pub fn new(reads: &[(FragId, &'a [u8])], library: &Library, max_mismatch: f64) -> Self {
        let mut by_frag: HashMap<FragId, Vec<&'a [u8]>> = HashMap::default();
        for &(f, s) in reads {
            let v = by_frag.entry(f).or_default();
            if !v.contains(&s) {
                v.push(s);
            }
        }
        let mut held: Vec<(Vec<&'a [u8]>, FragId)> =
            by_frag.into_iter().map(|(f, reads)| (reads, f)).collect();
        held.sort_unstable();
        let (fragments, ids) = held.into_iter().unzip();
        Self {
            fragments,
            ids,
            library: *library,
            max_mismatch,
        }
    }

    pub fn len(&self) -> usize {
        self.fragments.len()
    }

    /// The fragments, in the order probabilities are given.
    pub fn fragments(&self) -> &[Vec<&'a [u8]>] {
        &self.fragments
    }

    /// Fragments at least `margin` log units likelier on `alt` than on `reference`.
    pub fn preferring(&self, alt: &[f64], reference: &[f64], margin: f64) -> Vec<FragId> {
        let mut out: Vec<FragId> = self
            .ids
            .iter()
            .zip(alt.iter().zip(reference))
            .filter(|(_, (a, r))| a.ln() - r.ln() >= margin)
            .map(|(id, _)| *id)
            .collect();
        out.sort_unstable();
        out
    }

    pub fn is_empty(&self) -> bool {
        self.fragments.is_empty()
    }

    /// Each fragment's probability on `haplotype`, in the order fragments are held.
    pub fn probabilities(&self, haplotype: &[u8]) -> Vec<f64> {
        let seeds = seed_index(haplotype);
        let mut places: ReadPlaces<'_> = KmerMap::default();
        let n = haplotype.len().max(1) as f64;
        self.fragments
            .iter()
            .map(|reads| {
                for r in reads {
                    places
                        .entry(*r)
                        .or_insert_with(|| fit_places(r, haplotype, &seeds, self.max_mismatch));
                }
                self.fragment_probability(reads, &places, n)
            })
            .collect()
    }

    fn fragment_probability(&self, reads: &[&[u8]], places: &ReadPlaces<'_>, n: f64) -> f64 {
        let sum = |r: &[u8]| places[r].iter().map(|p| p.1).sum::<f64>();
        let total = match reads {
            [a] => sum(a),
            [a, b] => self.pair(&places[a], &places[b], a.len() as i64, b.len() as i64),
            // More sequences than a pair: a read recruited on both strands, or a mixed-up
            // fragment. Its distances mean nothing.
            many => many.iter().map(|r| sum(r)).fold(0.0, f64::max) * SPAN_OUTLIER,
        };
        (total / n).max(UNPLACED / n)
    }

    /// Everything [`Self::allele_probabilities`] reuses about the reference.
    pub fn on_window(&self, window: &[u8]) -> WindowFit<'a> {
        let seeds = seed_index(window);
        let mut places: ReadPlaces<'a> = KmerMap::default();
        for r in self.fragments.iter().flatten() {
            places
                .entry(*r)
                .or_insert_with(|| fit_places(r, window, &seeds, self.max_mismatch));
        }
        let n = window.len().max(1) as f64;
        let probabilities = self
            .fragments
            .iter()
            .map(|reads| self.fragment_probability(reads, &places, n))
            .collect();
        WindowFit {
            places,
            probabilities,
            len: window.len(),
        }
    }

    /// [`Self::probabilities`] on `window` with `[start, end)` replaced by `alt`. Most reads
    /// lie beside the change, so their places on the window only move with it, and a fragment
    /// wholly on one side keeps its probability.
    pub fn allele_probabilities(
        &self,
        window: &[u8],
        on_window: &WindowFit<'a>,
        (start, end): (usize, usize),
        alt: &[u8],
    ) -> Vec<f64> {
        let reach = on_window.places.keys().map(|r| r.len()).max().unwrap_or(0);
        let lo = start.saturating_sub(reach);
        let hi = (end + reach).min(window.len());
        let mut segment = Vec::with_capacity(hi - lo + alt.len());
        segment.extend_from_slice(&window[lo..start]);
        segment.extend_from_slice(alt);
        segment.extend_from_slice(&window[end..hi]);
        let seeds = seed_index(&segment);
        let shift = alt.len() as i64 - (end - start) as i64;
        let new_end = (start + alt.len()) as i64;
        let start = start as i64;
        let end = end as i64;

        let mut places: ReadPlaces<'a> = KmerMap::default();
        // Where a read's places lie: bit 0 beside the change on the left, bit 1 on the right,
        // bit 2 anywhere else. A fragment keeps its probability if it has bits 0 or 1 alone.
        let mut sides: KmerMap<&[u8], u8> = KmerMap::default();
        for (&read, old) in &on_window.places {
            let len = read.len() as i64;
            let crossing: Vec<(i64, f64)> = fit_places(read, &segment, &seeds, self.max_mismatch)
                .into_iter()
                .map(|(p, w)| (p + lo as i64, w))
                .filter(|&(p, _)| p + len > start && p < new_end)
                .collect();
            let mut side = if crossing.is_empty() { 0u8 } else { 4 };
            let mut moved = Vec::with_capacity(old.len() + crossing.len());
            for &(p, w) in old.iter().take_while(|&&(p, _)| p + len <= start) {
                moved.push((p, w));
                side |= 1;
            }
            moved.extend_from_slice(&crossing);
            for &(p, w) in old {
                if p >= end {
                    moved.push((p + shift, w));
                    side |= 2;
                } else if p + len > start {
                    // On bases this allele removes or replaces.
                    side |= 4;
                }
            }
            places.insert(read, moved);
            sides.insert(read, side);
        }
        let n = (window.len() as i64 + shift).max(1) as f64;
        let scale = on_window.len.max(1) as f64 / n;
        self.fragments
            .iter()
            .zip(&on_window.probabilities)
            .map(|(reads, &old)| {
                let side = reads.iter().fold(0, |s, r| s | sides[*r]);
                if side == 1 || side == 2 || side == 0 {
                    old * scale
                } else {
                    self.fragment_probability(reads, &places, n)
                }
            })
            .collect()
    }

    fn pair(&self, a: &[(i64, f64)], b: &[(i64, f64)], la: i64, lb: i64) -> f64 {
        let (sum_a, sum_b): (f64, f64) = (a.iter().map(|p| p.1).sum(), b.iter().map(|p| p.1).sum());
        let lone = (sum_a + sum_b) * SPAN_OUTLIER * SPAN_OUTLIER.sqrt();
        let reach = (self.library.median + 6.0 * self.library.sigma) as i64;
        let mut total = 0.0;
        for &(pa, wa) in a {
            let first = b.partition_point(|p| p.0 < pa - reach);
            for &(pb, wb) in &b[first..] {
                if pb > pa + reach {
                    break;
                }
                let span = (pa + la).max(pb + lb) - pa.min(pb);
                let z = (span as f64 - self.library.median) / self.library.sigma;
                let density = (-0.5 * z * z).exp() / (self.library.sigma * 2.506_628_274_631);
                total += wa * wb * density.max(SPAN_OUTLIER);
            }
        }
        total.max(lone)
    }

    /// Log likelihood of the sample being homozygous or heterozygous for `alt`, against
    /// `reference`'s probabilities, whichever is likelier.
    pub fn diploid(&self, alt: &[f64], reference: &[f64]) -> f64 {
        let hom: f64 = alt.iter().map(|p| p.ln()).sum();
        let het: f64 = alt
            .iter()
            .zip(reference)
            .map(|(a, r)| (0.5 * a + 0.5 * r).ln())
            .sum();
        hom.max(het)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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

    fn params() -> PathParams {
        PathParams {
            ks: vec![31, 51, 71, 91, 111, 131],
            min_count: 2,
            thin: 6,
            min_share: 0.05,
            margin: 100,
            max_paths: 16,
            max_steps: 200_000,
            max_len: 20_000,
            max_laps: 32,
            min_change: 50,
            max_observations: 4_000_000,
        }
    }

    fn tiled(seq: &[u8], len: usize, step: usize) -> Vec<&[u8]> {
        (0..seq.len().saturating_sub(len) + 1)
            .step_by(step)
            .map(|i| &seq[i..i + len])
            .collect()
    }

    #[test]
    fn a_heterozygous_insertion_is_read_between_the_anchors() {
        let window = random(2_000, 1);
        let inserted = random(400, 2);
        let mut alt = window[..1_000].to_vec();
        alt.extend_from_slice(&inserted);
        alt.extend_from_slice(&window[1_000..]);
        let mut reads = tiled(&window, 150, 6);
        reads.extend(tiled(&alt, 150, 6));
        let paths = anchored_paths(&reads, None, &window, (900, 1_100), &params());
        assert_eq!(paths.len(), 1, "{paths:?}");
        assert_eq!(paths[0].change(), 400);
        assert_eq!(paths[0].haplotype(&window), alt);
    }

    #[test]
    fn a_branch_only_short_contexts_see_is_still_followed() {
        // Few reads cross the junction with a long context on the shared side, so the
        // longest context sees only the reference and must not end the search there.
        let window = random(2_000, 3);
        let inserted = random(200, 4);
        let mut alt = window[..1_000].to_vec();
        alt.extend_from_slice(&inserted);
        alt.extend_from_slice(&window[1_000..]);
        let mut reads = tiled(&window, 150, 40);
        reads.extend(tiled(&window, 150, 47));
        // Starts chosen so no read holds 131 bases before the junction.
        let thin = tiled(&alt, 150, 25);
        reads.extend(
            thin.iter()
                .copied()
                .filter(|r| !window.windows(131).any(|w| w == &r[..131])),
        );
        let paths = anchored_paths(&reads, None, &window, (900, 1_100), &params());
        assert!(paths.iter().any(|p| p.change() == 200), "{paths:?}");
    }

    #[test]
    fn laps_of_a_cycle_are_separate_paths_with_rising_costs() {
        let unit = random(20, 5);
        let left = random(600, 6);
        let right = random(600, 7);
        let repeat = |n: usize| -> Vec<u8> {
            let mut s = left.clone();
            for _ in 0..n {
                s.extend_from_slice(&unit);
            }
            s.extend_from_slice(&right);
            s
        };
        let window = repeat(15);
        let alt = repeat(20);
        let mut reads = tiled(&window, 150, 4);
        reads.extend(tiled(&alt, 150, 4));
        let mut p = params();
        p.ks = vec![31, 51];
        let paths = anchored_paths(&reads, None, &window, (600, 900), &p);
        let changes: Vec<i64> = paths.iter().map(AnchoredPath::change).collect();
        assert!(changes.contains(&100), "{changes:?}");
        assert!(changes.contains(&-100), "{changes:?}");
        assert!(paths.windows(2).all(|w| w[0].cost <= w[1].cost));
    }

    #[test]
    fn longer_contexts_keep_a_path_on_its_own_copy() {
        // Two copies of a 100 bp unit around unique bases. A short context could jump between
        // copies, dropping the middle; long contexts in thick coverage do not offer that.
        let unit = random(100, 8);
        let mut window = random(500, 9);
        window.extend_from_slice(&unit);
        window.extend(random(40, 10));
        window.extend_from_slice(&unit);
        window.extend(random(500, 11));
        let reads = tiled(&window, 150, 2);
        let paths = anchored_paths(&reads, None, &window, (400, 900), &params());
        assert!(paths.is_empty(), "{paths:?}");
    }

    #[test]
    fn no_anchor_means_no_paths() {
        let unit = random(20, 12);
        let window: Vec<u8> = unit.iter().cycle().take(1_000).copied().collect();
        let reads = tiled(&window, 150, 4);
        assert!(anchored_paths(&reads, None, &window, (400, 500), &params()).is_empty());
    }

    #[test]
    fn a_path_crosses_a_reference_stretch_no_read_covers() {
        let window = random(2_000, 13);
        let inserted = random(100, 14);
        let mut alt = window[..1_000].to_vec();
        alt.extend_from_slice(&inserted);
        alt.extend_from_slice(&window[1_000..1_400]);
        // Reads stop short of the end anchors, which begin past 1,500.
        let reads = tiled(&alt, 150, 5);
        let paths = anchored_paths(&reads, None, &window, (900, 1_400), &params());
        assert!(paths.iter().any(|p| p.change() == 100), "{paths:?}");
    }

    fn library() -> Library {
        Library {
            median: 350.0,
            sigma: 30.0,
            read_len: 100,
        }
    }

    /// Paired reads tiled over `seq`, on one strand, 350 bp apart at their outer ends.
    fn pairs(seq: &[u8], step: usize, frag0: u32) -> Vec<(FragId, Vec<u8>)> {
        let mut out = Vec::new();
        for (i, at) in (0..seq.len() - 350).step_by(step).enumerate() {
            out.push((frag0 + i as FragId, seq[at..at + 100].to_vec()));
            out.push((frag0 + i as FragId, seq[at + 250..at + 350].to_vec()));
        }
        out
    }

    fn likelihood(reads: &[(FragId, Vec<u8>)], haplotype: &[u8], reference: &[u8]) -> f64 {
        let refs: Vec<(FragId, &[u8])> = reads.iter().map(|(f, s)| (*f, s.as_slice())).collect();
        let fit = HaplotypeFit::new(&refs, &library(), 0.01);
        fit.diploid(&fit.probabilities(haplotype), &fit.probabilities(reference))
    }

    /// A haplotype holding `n` copies of a repeat, for a repeat shorter than a fragment.
    fn copies(n: usize) -> Vec<u8> {
        let unit = random(30, 20);
        let mut s = random(800, 21);
        for _ in 0..n {
            s.extend_from_slice(&unit);
        }
        s.extend(random(800, 22));
        s
    }

    #[test]
    fn pair_distances_choose_a_copy_number_reads_cannot() {
        let reference = copies(4);
        let truth = copies(8);
        let reads = pairs(&truth, 3, 0);
        let right = likelihood(&reads, &truth, &reference);
        for wrong in [5, 6, 7, 9, 10, 12] {
            let other = likelihood(&reads, &copies(wrong), &reference);
            assert!(right > other + 5.0, "{wrong}: {right} {other}");
        }
    }

    #[test]
    fn depth_chooses_a_copy_number_longer_than_a_fragment() {
        // No fragment reaches across the repeat, so only how many reads lie in it can say.
        let unit = random(60, 23);
        let flank_l = random(800, 24);
        let flank_r = random(800, 25);
        let hap = |n: usize| -> Vec<u8> {
            let mut s = flank_l.clone();
            for _ in 0..n {
                s.extend_from_slice(&unit);
            }
            s.extend_from_slice(&flank_r);
            s
        };
        let reads = pairs(&hap(30), 3, 0);
        let right = likelihood(&reads, &hap(30), &hap(10));
        for wrong in [15, 20, 45, 60] {
            let other = likelihood(&reads, &hap(wrong), &hap(10));
            assert!(right > other, "{wrong}: {right} {other}");
        }
    }

    #[test]
    fn mates_upstream_choose_between_copies_that_reads_cannot() {
        // A branch inside copies longer than any k-mer here: reads alone give each way half.
        let unit = random(160, 56);
        let mut path = random(400, 57);
        path.extend_from_slice(&unit);
        let branch = path.len();
        let right = random(300, 58);
        let wrong = random(300, 59);
        let mut true_hap = path.clone();
        true_hap.extend_from_slice(&right);
        // The other copy of the unit sits on unrelated sequence, so its mates are elsewhere.
        let mut other = random(400, 60);
        other.extend_from_slice(&unit);
        other.extend_from_slice(&wrong);
        let mut placed: Vec<(FragId, Vec<u8>)> = Vec::new();
        let mut frag = 0;
        for hap in [&true_hap, &other] {
            for at in (branch - 340..branch - 200).step_by(10) {
                placed.push((frag, hap[at..at + 100].to_vec()));
                placed.push((frag, hap[at + 250..at + 350].to_vec()));
                frag += 1;
            }
        }
        let refs: Vec<(FragId, &[u8])> = placed.iter().map(|(f, s)| (*f, s.as_slice())).collect();
        let library = Library {
            median: 350.0,
            sigma: 25.0,
            read_len: 100,
        };
        let mates = Mates::new(&refs, &library, &crate::config::Config::default()).unwrap();
        let (good, bad) = (right[0], wrong[0]);
        assert_ne!(good, bad);
        let mut next = vec![(good, 693), (bad, 693)];
        mates.reprice(&path, &mut next);
        assert!(next[0].1 < 200, "{next:?}");
        assert!(next[1].1 > 2_000, "{next:?}");
        // With nothing upstream to say, the prices stand.
        let mut next = vec![(good, 693), (bad, 693)];
        mates.reprice(&unit, &mut next);
        assert_eq!(next, vec![(good, 693), (bad, 693)]);
    }

    #[test]
    fn reads_from_beyond_a_window_are_told_from_reads_of_a_new_allele() {
        let nearby = random(3_000, 54);
        let window = &nearby[1_000..2_000];
        let inside = &nearby[1_200..1_350];
        let beyond = &nearby[2_500..2_650];
        let novel = random(150, 55);
        let reads: Vec<&[u8]> = vec![inside, beyond, &novel];
        assert_eq!(unexplained(&reads, window, 0.01), vec![beyond, &novel[..]]);
        assert_eq!(
            fits_only_beyond(&reads, window, &nearby, 0.01),
            vec![beyond]
        );
    }

    #[test]
    fn lone_mismatches_beside_a_gain_are_set_aside() {
        let reference = random(600, 50);
        let mut path = reference[..300].to_vec();
        path.extend_from_slice(&random(100, 51));
        path.extend_from_slice(&reference[300..]);
        // Mismatches well clear of the gain on both sides, one at its edge left alone.
        for at in [120, 150, 490, 560] {
            path[at] = if path[at] == b'A' { b'C' } else { b'A' };
        }
        let exact = difference(&path, &reference);
        let (prefix, suffix) = set_aside_background(&path, &reference, exact);
        assert_eq!(prefix + suffix, reference.len());
        assert_eq!(path.len() - prefix - suffix, 100);
    }

    #[test]
    fn differences_too_close_together_stay_whole() {
        let reference = random(600, 52);
        let mut path = reference[..300].to_vec();
        path.extend_from_slice(&random(100, 53));
        path.extend_from_slice(&reference[300..]);
        // Two real replacements of more than a lone base, far apart.
        for at in [100, 101, 110, 111] {
            path[at] = if path[at] == b'G' { b'T' } else { b'G' };
        }
        let exact = difference(&path, &reference);
        assert_eq!(set_aside_background(&path, &reference, exact), exact);
    }

    #[test]
    fn reusing_reference_places_gives_the_same_probabilities() {
        let reference = copies(6);
        let flanked: Vec<(FragId, Vec<u8>)> = pairs(&copies(9), 7, 0);
        let refs: Vec<(FragId, &[u8])> = flanked.iter().map(|(f, s)| (*f, s.as_slice())).collect();
        let fit = HaplotypeFit::new(&refs, &library(), 0.01);
        let on = fit.on_window(&reference);
        assert_eq!(on.probabilities, fit.probabilities(&reference));
        let edits: [(usize, usize, Vec<u8>); 4] = [
            (800, 800, reference[800..890].to_vec()),
            (830, 890, Vec::new()),
            (500, 500, random(120, 40)),
            (400, 450, random(90, 41)),
        ];
        for (start, end, alt) in edits {
            let mut h = reference[..start].to_vec();
            h.extend_from_slice(&alt);
            h.extend_from_slice(&reference[end..]);
            let whole = fit.probabilities(&h);
            let reused = fit.allele_probabilities(&reference, &on, (start, end), &alt);
            for (a, b) in whole.iter().zip(&reused) {
                assert!((a.ln() - b.ln()).abs() < 1e-9, "{start}: {a} {b}");
            }
        }
    }

    #[test]
    fn a_read_fits_nowhere_costs_every_haplotype_the_same() {
        let reference = random(1_000, 26);
        let refs: Vec<(FragId, &[u8])> = vec![];
        let fit = HaplotypeFit::new(&refs, &library(), 0.01);
        assert!(fit.is_empty());
        assert!(fit.probabilities(&reference).is_empty());
    }
}
