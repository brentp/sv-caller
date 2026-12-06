//! Mobile-element insertions from soft-clip piles, placed on a consensus library.
//!
//! A read straddling the left side of an insertion aligns to the reference up to the
//! junction and carries the insert's first bases as a right soft clip; one straddling the
//! right side carries the insert's last bases as a left clip. Each clipped segment is
//! aligned tolerantly, on both strands, to the library of consensus sequences. A pile whose
//! segments agree on one family and strand, with clips on both sides or a poly-A/T run on
//! one side, gives the insertion point, the library interval the insert covers, and the
//! sequence of that interval (reverse complemented for an antisense insert).

use std::path::Path;

use rustc_hash::FxHashMap;

use crate::call::Call;
use crate::fasta::Fasta;
use crate::seq::{encode_kmer_u32 as kmer_key, revcomp};

/// Seed length for placing clipped segments on the library.
const K: usize = 11;
/// Seeds one diagonal needs before its neighborhood is aligned.
const MIN_SEEDS: u32 = 2;
/// Diagonals aligned per strand.
const TOP_DIAGONALS: usize = 3;
/// Library bases searched either side of a seeded diagonal.
const BAND: i64 = 10;
/// Shortest local alignment of a clipped segment to the library.
const MIN_ALIGNED: usize = 20;
/// Lowest identity of a local alignment to the library, for a diverged copy.
const MIN_IDENTITY: f64 = 0.8;
/// Clipped segments whose junctions are this close are one pile.
const CLUSTER_GAP: i64 = 30;
/// Piles do not span more than this.
const CLUSTER_SPAN: i64 = 60;
/// Run of A or T that marks a poly-A tail.
const TAIL_RUN: usize = 10;
/// Shortest insertion called from clips. Mobile elements of interest are about 250 bp and
/// longer; shorter insertions are left to local assembly.
const MIN_LENGTH: i64 = 250;
/// Reference bases either side of a clipped segment searched for its own sequence.
/// Scoped to the clip's own reach plus slack so an unrelated reference Alu 200-600 bp away
/// never suppresses a genuine new insertion.
const REFERENCE_SLACK: i64 = 40;
/// A segment this similar to the reference beside its pile is reference sequence, not an
/// insert: a read that stops short of its true continuation, or one in a repeat.
const REFERENCE_IDENTITY: f64 = 0.9;
/// Share of a segment that such a reference alignment must cover.
const REFERENCE_COVER: f64 = 0.6;

pub struct Library {
    entries: Vec<(String, Vec<u8>)>,
    index: FxHashMap<u32, Vec<(u32, u32)>>,
}

impl Library {
    /// Consensus sequences from a FASTA file, with a `K`-mer index over them.
    pub fn load(path: &Path) -> std::io::Result<Self> {
        Self::parse(&std::fs::read_to_string(path)?, &path.display().to_string())
    }

    /// The human library built into the binary (resources/mei/human_mei.fa, from Dfam).
    pub fn human() -> Self {
        Self::parse(include_str!("../../../resources/mei/human_mei.fa"), "built-in library")
            .expect("the built-in library has sequences")
    }

    fn parse(text: &str, source: &str) -> std::io::Result<Self> {
        let mut entries: Vec<(String, Vec<u8>)> = Vec::new();
        for line in text.lines() {
            if let Some(name) = line.strip_prefix('>') {
                let name = name.split_whitespace().next().unwrap_or("").to_owned();
                entries.push((name, Vec::new()));
            } else if let Some((_, seq)) = entries.last_mut() {
                seq.extend(line.trim().bytes().map(|b| b.to_ascii_uppercase()));
            }
        }
        if entries.is_empty() {
            return Err(std::io::Error::other(format!("no sequences in {source}")));
        }
        let mut index: FxHashMap<u32, Vec<(u32, u32)>> = FxHashMap::default();
        for (e, (_, seq)) in entries.iter().enumerate() {
            for (j, w) in seq.windows(K).enumerate() {
                if let Some(key) = kmer_key(w) {
                    index.entry(key).or_default().push((e as u32, j as u32));
                }
            }
        }
        Ok(Self { entries, index })
    }
}

/// A local alignment of a clipped segment, oriented as the library reads it.
#[derive(Debug, Clone, Copy)]
struct Hit {
    entry: usize,
    /// The segment's reverse complement is the one that aligns.
    rev: bool,
    /// Query position where the alignment starts, in oriented coordinates.
    qa: usize,
    /// Library position aligned to `qa`.
    la: i64,
    aligned: usize,
}

struct Local {
    score: i32,
    qa: usize,
    qb: usize,
    ta: usize,
    matches: usize,
    columns: usize,
}

/// Smith-Waterman with a linear gap, traced back to the start of the best local alignment.
fn local_align(q: &[u8], t: &[u8]) -> Option<Local> {
    const MATCH: i32 = 1;
    const MISMATCH: i32 = -1;
    const GAP: i32 = -2;
    let (n, m) = (q.len(), t.len());
    let w = m + 1;
    let mut h = vec![0i32; (n + 1) * w];
    // 0 stop, 1 diagonal, 2 consumes a query base only, 3 consumes a library base only.
    let mut dir = vec![0u8; (n + 1) * w];
    let (mut best, mut bi, mut bj) = (0i32, 0usize, 0usize);
    for i in 1..=n {
        for j in 1..=m {
            let s = if q[i - 1] == t[j - 1] {
                MATCH
            } else {
                MISMATCH
            };
            let diag = h[(i - 1) * w + j - 1] + s;
            let up = h[(i - 1) * w + j] + GAP;
            let left = h[i * w + j - 1] + GAP;
            let (v, d) = if diag >= up && diag >= left {
                (diag, 1)
            } else if up >= left {
                (up, 2)
            } else {
                (left, 3)
            };
            let (v, d) = if v <= 0 { (0, 0) } else { (v, d) };
            h[i * w + j] = v;
            dir[i * w + j] = d;
            if v > best {
                (best, bi, bj) = (v, i, j);
            }
        }
    }
    if best <= 0 {
        return None;
    }
    let (mut i, mut j) = (bi, bj);
    let (mut matches, mut columns) = (0usize, 0usize);
    while i > 0 && j > 0 {
        match dir[i * w + j] {
            1 => {
                matches += usize::from(q[i - 1] == t[j - 1]);
                columns += 1;
                i -= 1;
                j -= 1;
            }
            2 => {
                columns += 1;
                i -= 1;
            }
            3 => {
                columns += 1;
                j -= 1;
            }
            _ => break,
        }
    }
    Some(Local {
        score: best,
        qa: i,
        qb: bi,
        ta: j,
        matches,
        columns,
    })
}

/// The best library alignment of a clipped segment on either strand, if it is long and
/// similar enough to be a diverged copy of a family.
fn align(seq: &[u8], lib: &Library) -> Option<Hit> {
    let mut best: Option<(i32, Hit)> = None;
    for rev in [false, true] {
        let q = if rev { revcomp(seq) } else { seq.to_vec() };
        if q.len() < K {
            continue;
        }
        let mut votes: FxHashMap<(u32, i64), u32> = FxHashMap::default();
        for (i, w) in q.windows(K).enumerate() {
            if let Some(hits) = kmer_key(w).and_then(|key| lib.index.get(&key)) {
                for &(e, j) in hits {
                    *votes.entry((e, i64::from(j) - i as i64)).or_default() += 1;
                }
            }
        }
        let mut diagonals: Vec<((u32, i64), u32)> =
            votes.into_iter().filter(|&(_, n)| n >= MIN_SEEDS).collect();
        diagonals.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
        for &((e, d), _) in diagonals.iter().take(TOP_DIAGONALS) {
            let target = &lib.entries[e as usize].1;
            let lo = (d - BAND).max(0);
            let hi = (d + q.len() as i64 + BAND).min(target.len() as i64);
            if lo >= hi {
                continue;
            }
            let Some(local) = local_align(&q, &target[lo as usize..hi as usize]) else {
                continue;
            };
            let aligned = local.qb - local.qa;
            let identity = local.matches as f64 / local.columns.max(1) as f64;
            if aligned < MIN_ALIGNED || identity < MIN_IDENTITY {
                continue;
            }
            let hit = Hit {
                entry: e as usize,
                rev,
                qa: local.qa,
                la: lo + local.ta as i64,
                aligned,
            };
            if best.is_none_or(|(s, _)| local.score > s) {
                best = Some((local.score, hit));
            }
        }
    }
    best.map(|(_, h)| h)
}

/// Strand implied by a poly-A/T tail at the junction side of a clip. The insert's end
/// nearest the junction is its tail: poly-T starts a right clip of an antisense insert, and
/// poly-A ends a left clip of a sense insert. Up to a few bases of error are allowed.
fn tail_strand(seq: &[u8], right: bool) -> Option<bool> {
    const WINDOW: usize = TAIL_RUN + 4;
    if right {
        let t = seq.iter().take(WINDOW).filter(|&&b| b == b'T').count();
        (t >= TAIL_RUN).then_some(true)
    } else {
        let a = seq
            .iter()
            .rev()
            .take(WINDOW)
            .filter(|&&b| b == b'A')
            .count();
        (a >= TAIL_RUN).then_some(false)
    }
}

/// Whether a library sequence ends in a poly-A run, as the 3' end of a consensus does.
fn poly_a_end(seq: &[u8]) -> bool {
    const WINDOW: usize = TAIL_RUN + 4;
    seq.iter().rev().take(WINDOW).filter(|&&b| b == b'A').count() >= TAIL_RUN
}

/// A clipped segment placed on the library, or only a poly-A/T tail that does not align.
pub struct Member {
    pos: i64,
    right: bool,
    len: i64,
    seq: Vec<u8>,
    frag: u64,
    tail: bool,
    /// Strand implied by a tail alone: a right clip of poly-T, or a left clip of poly-A, is
    /// the end of an antisense insert.
    tail_rev: Option<bool>,
    hit: Option<Hit>,
}

/// Align one clipped segment against the MEI consensus library (or check for a poly-A/T tail).
/// Returns `None` when the clip matches neither, avoiding retaining non-MEI clip sequences.
pub fn classify_clip(
    pos: i64,
    right: bool,
    seq: &[u8],
    frag: u64,
    lib: &Library,
) -> Option<Member> {
    let hit = align(seq, lib);
    let tail_rev = tail_strand(seq, right);
    let tail = tail_rev.is_some();
    if hit.is_none() && tail_rev.is_none() {
        return None;
    }
    Some(Member {
        pos,
        right,
        len: seq.len() as i64,
        seq: seq.to_vec(),
        frag,
        tail,
        tail_rev,
        hit,
    })
}

fn median(mut v: Vec<i64>) -> Option<i64> {
    if v.is_empty() {
        return None;
    }
    v.sort_unstable();
    Some(v[v.len() / 2])
}

/// Whether a segment aligns closely to the reference sequence `window`, on either strand.
fn in_reference(seq: &[u8], window: &[u8]) -> bool {
    [false, true].iter().any(|&rev| {
        let q = if rev { revcomp(seq) } else { seq.to_vec() };
        local_align(&q, window).is_some_and(|l| {
            let identity = l.matches as f64 / l.columns.max(1) as f64;
            identity >= REFERENCE_IDENTITY
                && (l.qb - l.qa) as f64 >= REFERENCE_COVER * q.len() as f64
        })
    })
}

fn distinct(mut v: Vec<u64>) -> Vec<u64> {
    v.sort_unstable();
    v.dedup();
    v
}

/// Broad MEI family name so closely related subfamilies (e.g. `AluY` vs `AluYa5`, `SVA_D` vs
/// `SVA_F`) pool evidence across the two insertion junctions rather than splitting votes.
fn family_of(name: &str) -> &str {
    if name.starts_with("Alu") {
        "Alu"
    } else if name.starts_with("SVA") {
        "SVA"
    } else if name.starts_with("L1") {
        "L1"
    } else {
        name
    }
}

/// The family and strand that a pile's aligned segments agree on, by aligned length, plus the
/// highest-scoring specific consensus entry within that family.
fn vote(pile: &[Member], lib: &Library) -> Option<(&'static str, usize, bool)> {
    let mut fam_votes: FxHashMap<(&str, bool), usize> = FxHashMap::default();
    let mut entry_votes: FxHashMap<(usize, bool), usize> = FxHashMap::default();
    for m in pile {
        if let Some(h) = m.hit {
            let fam = family_of(&lib.entries[h.entry].0);
            *fam_votes.entry((fam, h.rev)).or_default() += h.aligned;
            *entry_votes.entry((h.entry, h.rev)).or_default() += h.aligned;
        }
    }
    let (best_fam, rev) = fam_votes
        .into_iter()
        .max_by(|a, b| a.1.cmp(&b.1).then(b.0.cmp(&a.0)))
        .map(|(k, _)| k)?;
    let best_entry = entry_votes
        .into_iter()
        .filter(|&((e, r), _)| r == rev && family_of(&lib.entries[e].0) == best_fam)
        .max_by(|a, b| a.1.cmp(&b.1).then(b.0.cmp(&a.0)))
        .map(|((e, _), _)| e)?;
    let fam_static = match best_fam {
        "Alu" => "Alu",
        "SVA" => "SVA",
        "L1" => "L1",
        _ => "",
    };
    Some((fam_static, best_entry, rev))
}

/// Validate the 5'/3' bounds of a placed MEI interval on `lib.entries[entry]` and return the
/// oriented consensus sequence (reverse-complemented when `rev` is true) plus clamped `(a, b)`.
fn extract_consensus(
    lib: &Library,
    entry: usize,
    rev: bool,
    low_opt: Option<i64>,
    high_opt: Option<i64>,
    tail3: bool,
    allow_core_end: bool,
) -> Option<(i64, i64, Vec<u8>)> {
    let lib_seq = &lib.entries[entry].1;
    let lib_len = lib_seq.len() as i64;
    let a = low_opt?.clamp(0, lib_len);
    let b = high_opt.unwrap_or(lib_len).clamp(0, lib_len);
    let consensus_end = poly_a_end(lib_seq);
    let fam = family_of(&lib.entries[entry].0);
    let three_prime = if !consensus_end {
        // Non-poly-A consensus (e.g. HERVK, chrM/NUMT, or custom viral FASTA): require
        // aligned clips on both ends, except for internal L1 pieces which must terminate at
        // a poly-A tail or L1 3' end.
        fam != "L1" && high_opt.is_some()
    } else if high_opt.is_none() {
        tail3
    } else if allow_core_end {
        let core_end = lib_seq
            .iter()
            .rposition(|&x| x != b'A')
            .map_or(0, |i| i as i64 + 1);
        tail3 || b >= lib_len - TAIL_RUN as i64 || b >= core_end - 5
    } else {
        tail3 || b >= lib_len - TAIL_RUN as i64
    };
    if !three_prime || b - a < MIN_LENGTH {
        return None;
    }
    let mut seq = lib_seq[a as usize..b as usize].to_vec();
    if rev {
        seq = revcomp(&seq);
    }
    Some((a, b, seq))
}

/// Insertion calls from pre-classified MEI clip `Member`s (aligned in parallel during chunk scan).
pub fn calls_from_members(
    tid: usize,
    contig: &str,
    mut members: Vec<Member>,
    lib: &Library,
    fasta: &Fasta,
    symbolic: bool,
    debug: Option<i64>,
) -> Vec<Call> {
    let total_members = members.len();
    let aligned = members.iter().filter(|m| m.hit.is_some()).count();
    members.sort_by_key(|m| (m.pos, m.right, m.frag, m.len));
    // Group clips by consecutive proximity (`CLUSTER_GAP`), then if a chain exceeds
    // `CLUSTER_SPAN` keep its densest `CLUSTER_SPAN` window so an upstream stray clip never
    // splits a real two-sided insertion pile in half.
    let mut raw_clusters: Vec<Vec<Member>> = Vec::new();
    for m in members {
        match raw_clusters.last_mut() {
            Some(c) if m.pos - c[c.len() - 1].pos <= CLUSTER_GAP => c.push(m),
            _ => raw_clusters.push(vec![m]),
        }
    }
    let mut clusters: Vec<Vec<Member>> = Vec::with_capacity(raw_clusters.len());
    for c in raw_clusters {
        if c[c.len() - 1].pos - c[0].pos <= CLUSTER_SPAN {
            clusters.push(c);
        } else {
            let mut best = (0usize, 0usize, 0usize); // (count, start_idx, end_idx)
            let mut r = 0usize;
            for l in 0..c.len() {
                while r < c.len() && c[r].pos - c[l].pos <= CLUSTER_SPAN {
                    r += 1;
                }
                if r - l > best.0 {
                    best = (r - l, l, r);
                }
            }
            clusters.push(c.into_iter().skip(best.1).take(best.2 - best.1).collect());
        }
    }
    if debug.is_some() {
        eprintln!(
            "mei: {total_members} members, {aligned} aligned to the library, {} piles",
            clusters.len()
        );
    }
    let log_mei = std::env::var_os("SVX_MEI_LOG").is_some();
    let mut out = Vec::new();
    for mut cluster in clusters {
        // A call needs both junctions, so a pile on one side alone is not worth checking.
        if !(cluster.iter().any(|m| m.right) && cluster.iter().any(|m| !m.right)) {
            continue;
        }
        // Segments that are reference sequence immediately beside their own clip position say
        // nothing about an insert; scope the reference check to each clip's own reach plus slack
        // so an unrelated reference Alu 200-600 bp away does not suppress a new insertion.
        let max_len = cluster.iter().map(|m| m.len).max().unwrap_or(0);
        let pad = max_len + REFERENCE_SLACK;
        let lo = (cluster[0].pos - pad).max(0);
        let window = fasta.fetch(contig, lo, cluster[cluster.len() - 1].pos + pad);
        let (before, first) = (cluster.len(), cluster[0].pos);
        cluster.retain(|m| {
            if m.hit.is_none() {
                return true;
            }
            let w_lo = (m.pos - m.len - REFERENCE_SLACK - lo).max(0) as usize;
            let w_hi = ((m.pos + m.len + REFERENCE_SLACK - lo).max(0) as usize).min(window.len());
            w_lo >= w_hi || !in_reference(&m.seq, &window[w_lo..w_hi])
        });
        if cluster.len() < before && debug.is_some_and(|d| first - 500 <= d && d <= first + 500) {
            eprintln!(
                "mei: {} of {before} segments at {first} match the reference",
                before - cluster.len()
            );
        }
        if cluster.is_empty() {
            continue;
        }
        let Some((win_fam, entry, rev)) = vote(&cluster, lib) else {
            continue;
        };
        // Aligned segments of the winning family (pooling subfamilies like AluY/AluYa5), and
        // tail-only segments whose tail implies its strand.
        let fam: Vec<&Member> = cluster
            .iter()
            .filter(|m| match m.hit {
                Some(h) => {
                    h.rev == rev
                        && (h.entry == entry
                            || (!win_fam.is_empty() && family_of(&lib.entries[h.entry].0) == win_fam))
                }
                None => m.tail_rev == Some(rev),
            })
            .collect();
        let frags_r = distinct(fam.iter().filter(|m| m.right).map(|m| m.frag).collect());
        let frags_l = distinct(fam.iter().filter(|m| !m.right).map(|m| m.frag).collect());
        let frags = distinct(frags_r.iter().chain(&frags_l).copied().collect());
        let two_sided = !frags_r.is_empty() && !frags_l.is_empty();
        let tail = fam.iter().any(|m| m.tail);
        let near = debug.is_some_and(|d| cluster.iter().any(|m| (m.pos - d).abs() <= 500));
        if near {
            eprintln!(
                "mei pile {}..{}: {} segments, family {} rev {rev}, sides {}/{} tail {tail}",
                cluster[0].pos,
                cluster[cluster.len() - 1].pos,
                cluster.len(),
                lib.entries[entry].0,
                frags_r.len(),
                frags_l.len()
            );
        }
        if !two_sided {
            continue;
        }
        let aligned_max = fam
            .iter()
            .filter_map(|m| m.hit.map(|h| h.aligned))
            .max()
            .unwrap_or(0);
        let min_side = frags_r.len().min(frags_l.len());
        // Reject short-clip random hits to consensus repeats (especially SVA hexamer/VNTR
        // and 20-38 bp Alu clip fragments with only 1 stray clip on the opposite side).
        let mei_len_ok = if win_fam == "SVA" {
            aligned_max >= 45 && min_side >= 2
        } else {
            aligned_max >= 40 || (aligned_max >= 32 && min_side >= 2)
        };
        if !mei_len_ok {
            continue;
        }
        // Library coordinate of each aligned segment's insert end, extrapolated from its
        // alignment. On the forward strand the right junction is the low end of the insert
        // and the left junction the high end; on the reverse strand, the other way round.
        let mut lows: Vec<i64> = Vec::new();
        let mut highs: Vec<i64> = Vec::new();
        for m in &fam {
            let Some(h) = m.hit else { continue };
            // For L1 (which is split across 5end / orf2 / 3end entries with distinct coordinate
            // origins), only extrapolate coordinates from hits on the winning entry.
            if win_fam == "L1" && h.entry != entry {
                continue;
            }
            if m.right != rev {
                lows.push(h.la - h.qa as i64);
            } else {
                highs.push(h.la + m.len - h.qa as i64);
            }
        }
        let tail3 = fam.iter().any(|m| m.tail && m.right == rev);
        let Some((a, b, seq)) =
            extract_consensus(lib, entry, rev, median(lows), median(highs), tail3, false)
        else {
            continue;
        };
        let right_pos: Vec<i64> = fam.iter().filter(|m| m.right).map(|m| m.pos).collect();
        let left_pos: Vec<i64> = fam.iter().filter(|m| !m.right).map(|m| m.pos).collect();
        let at = median(right_pos)
            .or_else(|| median(left_pos))
            .unwrap_or(cluster[0].pos);
        // SVA elements contain an internal variable-length VNTR (0.5-4 kb) whose copy number
        // cannot be inferred from flanking short-read clips; emit them as symbolic unknown-length
        // `<INS>` (carrying `MEI=SVA_*`) instead of fabricating the fixed ~1.38 kb consensus size.
        let variable_len = win_fam == "SVA";
        let (alt, len) = if variable_len {
            (None, 0)
        } else {
            // Symbolic calls carry only the length; Truvari then matches them on size and place.
            ((!symbolic).then(|| seq.clone()), seq.len() as i64)
        };
        let mut call = Call::new(tid, at, at, alt, len);
        call.kind = crate::call::Kind::Ins;
        call.origin = crate::call::CallOrigin::Mei;
        call.frags = frags.iter().copied().collect();
        call.gap_reads = call.frags.len() as u32;
        call.family = Some(lib.entries[entry].0.clone());
        if log_mei {
            let ident: Vec<f64> = fam
                .iter()
                .filter_map(|m| m.hit.map(|h| h.aligned as f64))
                .collect();
            eprintln!(
                "meicall {at} len {} family {} rev {rev} sides {}/{} tail {tail} frags {} aligned_max {:.0}",
                seq.len(),
                lib.entries[entry].0,
                frags_r.len(),
                frags_l.len(),
                frags.len(),
                ident.iter().copied().fold(0.0, f64::max)
            );
        }
        if debug.is_some_and(|d| (d - at).abs() <= 500) {
            eprintln!(
                "mei call at {at}: family {} rev {rev} lib {a}-{b} len {} frags {}",
                lib.entries[entry].0,
                seq.len(),
                frags.len()
            );
        }
        out.push(call);
    }
    out
}

/// Place an assembled opposing overhang pair (`r_seq` at the left junction, `l_seq` at the right
/// junction) onto the built-in/custom MEI consensus library to recover the exact mobile-element
/// family and full inserted sequence for fixed-length families (`Alu`, `L1`, `HERVK`, etc.; skips
/// variable-VNTR `SVA`). Returns `(entry_name, oriented_insert_seq)`.
pub fn place_overhang_pair(
    r_seq: &[u8],
    l_seq: &[u8],
    lib: &Library,
) -> Option<(String, Vec<u8>)> {
    let hr = align(r_seq, lib);
    let hl = align(l_seq, lib);
    let tr = tail_strand(r_seq, true);
    let tl = tail_strand(l_seq, false);

    // Choose winning family/entry/strand requiring >= 40 bp aligned on at least one overhang and
    // bilateral agreement (either both align to the same family+strand, or one aligns and the
    // opposite overhang carries the matching 3' poly-A/T tail).
    let (entry, rev, low_opt, high_opt, tail3, two_sided_anchored) = match (hr, hl) {
        (Some(a), Some(b)) => {
            let fam_a = family_of(&lib.entries[a.entry].0);
            let fam_b = family_of(&lib.entries[b.entry].0);
            if a.rev != b.rev
                || fam_a != fam_b
                || fam_a == "SVA"
                || a.aligned.max(b.aligned) < 40
                || (fam_a == "L1" && a.entry != b.entry)
            {
                return None;
            }
            let win_entry = if a.aligned >= b.aligned { a.entry } else { b.entry };
            let r_is_low = !a.rev;
            let (low, high, r_junc_gap, l_junc_gap) = if r_is_low {
                (
                    a.la - a.qa as i64,
                    b.la + l_seq.len() as i64 - b.qa as i64,
                    a.qa,
                    l_seq.len().saturating_sub(b.qa + b.aligned),
                )
            } else {
                (
                    b.la - b.qa as i64,
                    a.la + r_seq.len() as i64 - a.qa as i64,
                    r_seq.len().saturating_sub(a.qa + a.aligned),
                    b.qa,
                )
            };
            let t3 = if a.rev { tr == Some(true) } else { tl == Some(false) };
            let anchored = a.aligned >= 35
                && b.aligned >= 35
                && r_junc_gap <= 15
                && l_junc_gap <= 15;
            (win_entry, a.rev, Some(low), Some(high), t3, anchored)
        }
        (Some(a), None) => {
            let fam_a = family_of(&lib.entries[a.entry].0);
            if fam_a == "SVA" || a.aligned < 40 || tl != Some(a.rev) || a.rev {
                // Only right overhang aligned -> must be sense (`rev == false`) so left overhang
                // carries the 3' poly-A tail (`tl == Some(false)`).
                return None;
            }
            (a.entry, false, Some(a.la - a.qa as i64), None, true, false)
        }
        (None, Some(b)) => {
            let fam_b = family_of(&lib.entries[b.entry].0);
            if fam_b == "SVA" || b.aligned < 40 || tr != Some(b.rev) || !b.rev {
                // Only left overhang aligned -> must be antisense (`rev == true`) so right
                // overhang carries the 3' poly-T tail (`tr == Some(true)`).
                return None;
            }
            (b.entry, true, Some(b.la - b.qa as i64), None, true, false)
        }
        (None, None) => return None,
    };

    if let Some((_, _, seq)) =
        extract_consensus(lib, entry, rev, low_opt, high_opt, tail3, true)
    {
        return Some((lib.entries[entry].0.clone(), seq));
    }
    // Collinear 3'-truncated / internal MEI fragment (e.g. 50-250 bp internal Alu piece) where
    // both assembled overhangs independently anchor right at the insertion breakpoints on the
    // same MEI consensus and strand.
    if two_sided_anchored
        && let (Some(lo), Some(hi)) = (low_opt, high_opt)
    {
        let lib_seq = &lib.entries[entry].1;
        let lib_len = lib_seq.len() as i64;
        let a = lo.clamp(0, lib_len);
        let b = hi.clamp(0, lib_len);
        if b - a >= 50 {
            let mut seq = lib_seq[a as usize..b as usize].to_vec();
            if rev {
                seq = revcomp(&seq);
            }
            return Some((lib.entries[entry].0.clone(), seq));
        }
    }
    None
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

    fn lib_of(seq: &[u8]) -> Library {
        let mut index: FxHashMap<u32, Vec<(u32, u32)>> = FxHashMap::default();
        for (j, w) in seq.windows(K).enumerate() {
            index
                .entry(kmer_key(w).unwrap())
                .or_default()
                .push((0, j as u32));
        }
        Library {
            entries: vec![("test".into(), seq.to_vec())],
            index,
        }
    }

    #[test]
    fn segment_aligns_with_divergence_on_either_strand() {
        let lib = random(300, 7);
        let mut seg = lib[100..180].to_vec();
        seg[10] = if seg[10] == b'A' { b'C' } else { b'A' };
        seg[40] = if seg[40] == b'A' { b'C' } else { b'A' };
        let fwd = align(&seg, &lib_of(&lib)).expect("forward hit");
        assert!(!fwd.rev);
        assert_eq!(fwd.la - fwd.qa as i64, 100);
        let rc = align(&revcomp(&seg), &lib_of(&lib)).expect("reverse hit");
        assert!(rc.rev);
        assert!(align(&random(60, 99), &lib_of(&lib)).is_none());
    }

    #[test]
    fn tail_must_sit_at_the_junction_side() {
        assert_eq!(tail_strand(b"TTTTTTTTTTTTGACGGATC", true), Some(true));
        assert_eq!(tail_strand(b"GACGGATCTTTTTTTTTTTT", true), None);
        assert_eq!(tail_strand(b"GACGGATCTTTTTTTTTTTT", false), None);
        assert_eq!(tail_strand(b"GACGGATCAAAAAAAAAAAA", false), Some(false));
    }

    #[test]
    fn only_a_poly_a_end_is_a_three_prime_end() {
        assert!(poly_a_end(b"GGCCGTGCAAAAAAAAAAAAAAAAAAAAAAAAA"));
        assert!(!poly_a_end(b"AAAAAAAAAAGCGCGCGCGCGTT"));
    }

    #[test]
    fn place_overhang_pair_resolves_sense_and_antisense_mei() {
        let mut cons = random(280, 42);
        cons.extend_from_slice(&[b'A'; 25]);
        let lib = lib_of(&cons);

        // Sense insert of cons[20..]: both overhangs align.
        let ins_fwd = &cons[20..];
        let (fam, seq) =
            place_overhang_pair(&ins_fwd[..80], &ins_fwd[ins_fwd.len() - 80..], &lib)
                .expect("sense two-sided");
        assert_eq!(fam, "test");
        assert_eq!(seq.len(), ins_fwd.len());
        assert_eq!(seq, ins_fwd);

        // Sense insert with poly-A only on left overhang (too short to align directly).
        let (_, seq_tail) =
            place_overhang_pair(&ins_fwd[..80], b"AAAAAAAAAAAAAAAA", &lib)
                .expect("sense tail-only");
        assert_eq!(seq_tail, ins_fwd);

        // Antisense insert of revcomp(cons[20..]): both overhangs align.
        let ins_rc = revcomp(ins_fwd);
        let (_, seq_rc) =
            place_overhang_pair(&ins_rc[..80], &ins_rc[ins_rc.len() - 80..], &lib)
                .expect("antisense two-sided");
        assert_eq!(seq_rc.len(), ins_rc.len());
        assert_eq!(seq_rc, ins_rc);

        // Antisense insert with poly-T only on right overhang (too short to align directly).
        let (_, seq_rc_tail) =
            place_overhang_pair(b"TTTTTTTTTTTTTTTT", &ins_rc[ins_rc.len() - 80..], &lib)
                .expect("antisense tail-only");
        assert_eq!(seq_rc_tail, ins_rc);

        // Internal / 3'-truncated MEI fragment (130 bp, no 3' poly-A tail): both overhangs anchor.
        let internal = &cons[30..160];
        let (_, seq_int) =
            place_overhang_pair(&internal[..60], &internal[internal.len() - 60..], &lib)
                .expect("internal collinear MEI");
        assert_eq!(seq_int, internal);
    }
}
