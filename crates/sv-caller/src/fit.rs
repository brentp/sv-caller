//! Testing a candidate by asking whether whole reads fit the allele it proposes.
//!
//! A clipped read's aligned part fixes its diagonal, so no alignment is needed: on the
//! correct allele the whole read, clip included, matches with only sequencing errors.
//! On a nearby wrong placement it does not. This covers alleles with known sequence,
//! with no gaps inside a read, and needs no alignment-file access.

use std::collections::BTreeSet;

use crate::calling::{Candidate, Kind};
use crate::config::{Config, Library};
use crate::error::Result;
use crate::evidence::{FragId, RetainedRead};
use crate::reference::RefSource;

/// How well reads fit one allele.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Fit {
    pub fragments: BTreeSet<FragId>,
    /// Mismatches summed over fitting reads, to separate placements that fit equally.
    pub mismatches: u32,
}

/// Reads fitting the candidate's allele across a junction. `None` means the candidate
/// has no allele to test, because its sequence is unknown.
pub fn read_fit(
    c: &Candidate,
    contig: &str,
    reads: &[RetainedRead],
    reference: &dyn RefSource,
    config: &Config,
    library: &Library,
) -> Result<Option<Fit>> {
    if let Some((from, to)) = c.tandem() {
        return tandem_fit(c.tid, from, to, contig, reads, reference, config, library).map(Some);
    }
    let inserted: &[u8] = match (c.kind, &c.seq) {
        (Kind::Del, Some(s)) | (Kind::Ins, Some(s)) => s,
        (Kind::Del, None) => &[],
        _ => return Ok(None),
    };
    let flank = i64::from(library.read_len) * 2;
    let lo = (c.start - flank).max(0);
    let mut alt = reference.fetch(contig, lo as u64, c.start.max(0) as u64)?;
    let junction_left = alt.len() as i64;
    alt.extend_from_slice(inserted);
    let junction_right = alt.len() as i64;
    alt.extend(reference.fetch(contig, c.end.max(0) as u64, (c.end + flank) as u64)?);

    let overhang = i64::from(config.fit_min_overhang);
    let crosses =
        |a: i64, b: i64, junction: i64| a + overhang <= junction && b >= junction + overhang;

    let (from, to) = (c.start - flank, c.end + flank);
    let first = reads.partition_point(|r| (r.tid, r.start) < (c.tid, from));
    let mut fit = Fit::default();
    for r in &reads[first..] {
        if r.tid != c.tid || r.start > to {
            break;
        }
        let len = r.seq.len() as i64;
        let allowed = (r.seq.len() as f64 * config.fit_max_mismatch).floor() as u32;
        // Anchored on the left flank, the read starts at its unclipped start. Anchored
        // on the right flank, it ends at its unclipped end.
        let left_anchor = (r.start < c.start).then(|| r.start - i64::from(r.lead_clip) - lo);
        let right_anchor = (r.end > c.end)
            .then(|| junction_right + (r.end - c.end) + i64::from(r.trail_clip) - len);
        let best = [left_anchor, right_anchor]
            .into_iter()
            .flatten()
            .filter(|&begin| begin >= 0 && begin + len <= alt.len() as i64)
            .filter(|&begin| {
                crosses(begin, begin + len, junction_left)
                    || crosses(begin, begin + len, junction_right)
            })
            .map(|begin| {
                let window = &alt[begin as usize..(begin + len) as usize];
                window.iter().zip(&r.seq).filter(|(x, y)| x != y).count() as u32
            })
            .min();
        if let Some(m) = best
            && m <= allowed
        {
            fit.fragments.insert(r.frag);
            fit.mismatches += m;
        }
    }
    Ok(Some(fit))
}

/// Reads fitting a tandem duplication of `[from, to)` across its one new junction, which
/// joins `to` to `from`. Reads crossing the copied interval's outer edges fit the reference
/// as well, so they say nothing. A read crossing the junction aligns at one end or the other,
/// depending on which part of it the aligner kept, and only the bases around the junction
/// matter, whatever the size of the interval.
#[allow(clippy::too_many_arguments)]
fn tandem_fit(
    tid: i32,
    from: i64,
    to: i64,
    contig: &str,
    reads: &[RetainedRead],
    reference: &dyn RefSource,
    config: &Config,
    library: &Library,
) -> Result<Fit> {
    let flank = i64::from(library.read_len) * 2;
    let lo = (to - flank).max(0);
    let mut alt = reference.fetch(contig, lo as u64, to.max(0) as u64)?;
    let junction = alt.len() as i64;
    alt.extend(reference.fetch(contig, from.max(0) as u64, (from + flank).max(0) as u64)?);

    let overhang = i64::from(config.fit_min_overhang);
    let mut fit = Fit::default();
    let first = reads.partition_point(|r| (r.tid, r.start) < (tid, from - flank));
    for r in &reads[first..] {
        if r.tid != tid || r.start > to + flank {
            break;
        }
        let len = r.seq.len() as i64;
        let allowed = (r.seq.len() as f64 * config.fit_max_mismatch).floor() as u32;
        let left_anchor = (r.start < to).then(|| r.start - i64::from(r.lead_clip) - lo);
        let right_anchor =
            (r.end > from).then(|| junction + (r.end - from) + i64::from(r.trail_clip) - len);
        let best = [left_anchor, right_anchor]
            .into_iter()
            .flatten()
            .filter(|&begin| begin >= 0 && begin + len <= alt.len() as i64)
            .filter(|&begin| begin + overhang <= junction && begin + len >= junction + overhang)
            .map(|begin| {
                let window = &alt[begin as usize..(begin + len) as usize];
                window.iter().zip(&r.seq).filter(|(x, y)| x != y).count() as u32
            })
            .min();
        if let Some(m) = best
            && m <= allowed
        {
            fit.fragments.insert(r.frag);
            fit.mismatches += m;
        }
    }
    Ok(fit)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::MemoryRef;
    use std::collections::HashMap;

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

    fn library() -> Library {
        Library {
            median: 350.0,
            sigma: 50.0,
            read_len: 100,
        }
    }

    fn deletion(start: i64, end: i64) -> Candidate {
        Candidate::new(Kind::Del, 0, start, end)
    }

    /// A read crossing the deletion `[1000, 1500)`, clipped where the aligner gave up.
    fn crossing_read(seq: &[u8], frag: u32) -> RetainedRead {
        let mut read = seq[940..1000].to_vec();
        read.extend_from_slice(&seq[1500..1540]);
        RetainedRead {
            tid: 0,
            start: 940,
            end: 1000,
            lead_clip: 0,
            trail_clip: 40,
            seq: read,
            frag,
        }
    }

    #[test]
    fn a_read_fits_the_true_allele_and_not_a_shifted_one() {
        let seq = random(4_000, 1);
        let r = MemoryRef(HashMap::from([("c".to_owned(), seq.clone())]));
        let reads = [crossing_read(&seq, 1), crossing_read(&seq, 2)];
        let config = Config::default();
        let right = read_fit(&deletion(1000, 1500), "c", &reads, &r, &config, &library())
            .unwrap()
            .unwrap();
        assert_eq!(right.fragments.len(), 2);
        assert_eq!(right.mismatches, 0);
        let wrong = read_fit(&deletion(1020, 1520), "c", &reads, &r, &config, &library())
            .unwrap()
            .unwrap();
        assert!(wrong.fragments.is_empty());
    }

    #[test]
    fn a_read_on_the_right_flank_uses_its_end_as_the_anchor() {
        let seq = random(4_000, 2);
        let r = MemoryRef(HashMap::from([("c".to_owned(), seq.clone())]));
        let mut read = seq[960..1000].to_vec();
        read.extend_from_slice(&seq[1500..1560]);
        let reads = [RetainedRead {
            tid: 0,
            start: 1500,
            end: 1560,
            lead_clip: 40,
            trail_clip: 0,
            seq: read,
            frag: 7,
        }];
        let f = read_fit(
            &deletion(1000, 1500),
            "c",
            &reads,
            &r,
            &Config::default(),
            &library(),
        )
        .unwrap()
        .unwrap();
        assert_eq!(f.fragments.len(), 1);
    }

    #[test]
    fn a_read_not_crossing_the_junction_is_not_support() {
        let seq = random(4_000, 3);
        let r = MemoryRef(HashMap::from([("c".to_owned(), seq.clone())]));
        let reads = [RetainedRead {
            tid: 0,
            start: 800,
            end: 900,
            lead_clip: 0,
            trail_clip: 0,
            seq: seq[800..900].to_vec(),
            frag: 3,
        }];
        let f = read_fit(
            &deletion(1000, 1500),
            "c",
            &reads,
            &r,
            &Config::default(),
            &library(),
        )
        .unwrap()
        .unwrap();
        assert!(f.fragments.is_empty());
    }

    fn tandem(from: i64, to: i64) -> Candidate {
        let mut c = Candidate::new(Kind::Ins, 0, from, from);
        c.duplicated = Some((from, to));
        c.gap_seq = Some(Vec::new());
        c.seq = Some(Vec::new());
        c
    }

    #[test]
    fn reads_at_both_ends_of_a_tandem_copy_fit_its_junction() {
        let seq = random(30_000, 5);
        let r = MemoryRef(HashMap::from([("c".to_owned(), seq.clone())]));
        // The sample reads ...seq[..20_000] seq[8_000..]... A read crossing the junction is
        // clipped at whichever end kept its longer part.
        let mut at_end = seq[19_900..20_000].to_vec();
        at_end.extend_from_slice(&seq[8_000..8_050]);
        let mut at_start = seq[19_950..20_000].to_vec();
        at_start.extend_from_slice(&seq[8_000..8_100]);
        let reads = [
            RetainedRead {
                tid: 0,
                start: 8_000,
                end: 8_100,
                lead_clip: 50,
                trail_clip: 0,
                seq: at_start,
                frag: 1,
            },
            RetainedRead {
                tid: 0,
                start: 19_900,
                end: 20_000,
                lead_clip: 0,
                trail_clip: 50,
                seq: at_end,
                frag: 2,
            },
        ];
        let config = Config::default();
        let f = read_fit(&tandem(8_000, 20_000), "c", &reads, &r, &config, &library())
            .unwrap()
            .unwrap();
        assert_eq!(f.fragments.len(), 2);
        // A span shifted by a few bases spells a different junction.
        let wrong = read_fit(&tandem(8_010, 20_000), "c", &reads, &r, &config, &library())
            .unwrap()
            .unwrap();
        assert!(wrong.fragments.is_empty());
    }

    #[test]
    fn a_read_crossing_only_an_outer_edge_does_not_support_a_tandem_copy() {
        let seq = random(30_000, 6);
        let r = MemoryRef(HashMap::from([("c".to_owned(), seq.clone())]));
        // It lies on the reference across the start of the copied interval, and is retained
        // for some other reason.
        let reads = [RetainedRead {
            tid: 0,
            start: 7_950,
            end: 8_100,
            lead_clip: 0,
            trail_clip: 0,
            seq: seq[7_950..8_100].to_vec(),
            frag: 3,
        }];
        let f = read_fit(
            &tandem(8_000, 20_000),
            "c",
            &reads,
            &r,
            &Config::default(),
            &library(),
        )
        .unwrap()
        .unwrap();
        assert!(f.fragments.is_empty());
    }

    #[test]
    fn an_insertion_without_sequence_cannot_be_tested() {
        let r = MemoryRef(HashMap::from([("c".to_owned(), random(4_000, 4))]));
        let c = Candidate::new(Kind::Ins, 0, 1000, 1000);
        let out = read_fit(&c, "c", &[], &r, &Config::default(), &library()).unwrap();
        assert_eq!(out, None);
    }
}
