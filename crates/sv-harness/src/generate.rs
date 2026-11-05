//! Seeded generation of events, with no catalog needed.

use serde::{Deserialize, Serialize};

use crate::case::{Allele, Case, CaseSource, InlineEvent, InsertSource, SvKind};
use crate::error::{Result, invalid};
use crate::profile::SimProfile;
use crate::reference::Reference;
use crate::rng::Stream;

/// How a generated insertion gets its bases.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InsertMode {
    /// Random bases: no mapping target exists in the reference.
    Random,
    /// A copy of a reference interval from elsewhere in the scope, so reads can
    /// produce split or supplementary alignments to a donor.
    ReferenceCopy,
}

/// A request for generated cases.
#[derive(Debug, Clone)]
pub struct GeneratorConfig {
    pub kinds: Vec<SvKind>,
    pub min_size: u64,
    pub max_size: u64,
    pub count: usize,
    pub seed: u64,
    pub insert_mode: InsertMode,
}

impl Default for GeneratorConfig {
    fn default() -> Self {
        Self {
            kinds: vec![SvKind::Del, SvKind::Ins],
            min_size: 50,
            max_size: 5_000,
            count: 100,
            seed: 0,
            insert_mode: InsertMode::Random,
        }
    }
}

/// Generate events placed uniformly over the scope, with log-uniform sizes.
/// Placements whose context has too many `N` bases are redrawn.
pub fn generate_cases(
    config: &GeneratorConfig,
    reference: &Reference,
    profile: &SimProfile,
) -> Result<Vec<Case>> {
    if config.kinds.is_empty()
        || config.kinds.contains(&SvKind::Complex)
        || config.min_size == 0
        || config.min_size > config.max_size
    {
        return Err(invalid(
            "generator",
            "needs DEL and/or INS, and sizes with 0 < min <= max",
        ));
    }
    let contigs: Vec<_> = reference.contigs().cloned().collect();
    let total: u64 = contigs.iter().map(|c| c.len).sum();
    if total == 0 {
        return Err(invalid("generator", "the scope is empty"));
    }

    let mut cases = Vec::with_capacity(config.count);
    for i in 0..config.count {
        let kind = config.kinds[i % config.kinds.len()];
        let id = format!("gen{}-{i}-{}", config.seed, kind.as_str());
        let mut rng = Stream::new(&id, config.seed, "placement");
        let size = log_uniform(&mut rng, config.min_size, config.max_size);
        let allele = place(
            &mut rng, kind, size, config, reference, profile, &contigs, total,
        )?;
        cases.push(match allele {
            Some((allele, insert)) => Case::new(
                id,
                allele,
                CaseSource::Generated {
                    generator_seed: config.seed,
                    insert,
                },
            ),
            None => {
                return Err(invalid(
                    "generator",
                    format!("no usable placement for {kind:?} of size {size}"),
                ));
            }
        });
    }
    Ok(cases)
}

fn log_uniform(rng: &mut Stream, min: u64, max: u64) -> u64 {
    let (lo, hi) = ((min as f64).ln(), (max as f64).ln());
    ((lo + rng.unit() * (hi - lo)).exp().round() as u64).clamp(min, max)
}

#[allow(clippy::too_many_arguments)]
fn place(
    rng: &mut Stream,
    kind: SvKind,
    size: u64,
    config: &GeneratorConfig,
    reference: &Reference,
    profile: &SimProfile,
    contigs: &[crate::reference::ContigInfo],
    total: u64,
) -> Result<Option<(Allele, Option<InsertSource>)>> {
    const ATTEMPTS: usize = 200;
    let flank = u64::from(profile.flank);
    let footprint = if kind == SvKind::Del { size } else { 0 };
    for _ in 0..ATTEMPTS {
        let mut at = rng.below(total);
        let contig = contigs
            .iter()
            .find(|c| {
                if at < c.len {
                    true
                } else {
                    at -= c.len;
                    false
                }
            })
            .expect("offset is below the total");
        if at < flank || at + footprint + flank > contig.len {
            continue;
        }
        if n_fraction(&reference.fetch(&contig.name, at - flank, at + footprint + flank)?) > 0.01 {
            continue;
        }
        let made = match kind {
            SvKind::Del => Some((Allele::deletion(&contig.name, at, size), None)),
            SvKind::Ins => {
                let insert = make_insert(rng, size, config.insert_mode, reference, contigs, total)?;
                insert.map(|(seq, source)| (Allele::insertion(&contig.name, at, seq), Some(source)))
            }
            SvKind::Complex => None,
        };
        if made.is_some() {
            return Ok(made);
        }
    }
    Ok(None)
}

fn n_fraction(seq: &[u8]) -> f64 {
    seq.iter().filter(|&&b| b == b'N').count() as f64 / seq.len().max(1) as f64
}

fn make_insert(
    rng: &mut Stream,
    size: u64,
    mode: InsertMode,
    reference: &Reference,
    contigs: &[crate::reference::ContigInfo],
    total: u64,
) -> Result<Option<(Vec<u8>, InsertSource)>> {
    match mode {
        InsertMode::Random => Ok(Some((
            (0..size).map(|_| rng.base()).collect(),
            InsertSource::Random,
        ))),
        InsertMode::ReferenceCopy => {
            let mut at = rng.below(total);
            let contig = contigs
                .iter()
                .find(|c| {
                    if at < c.len {
                        true
                    } else {
                        at -= c.len;
                        false
                    }
                })
                .expect("offset is below the total");
            if at + size > contig.len {
                return Ok(None);
            }
            let seq = reference.fetch(&contig.name, at, at + size)?;
            if seq.contains(&b'N') {
                return Ok(None);
            }
            Ok(Some((
                seq,
                InsertSource::ReferenceCopy {
                    contig: contig.name.clone(),
                    start: at,
                    end: at + size,
                },
            )))
        }
    }
}

/// Turn a parsed `--event` into a case, filling random insertions from `seed`.
pub fn inline_case(event: InlineEvent, seed: u64) -> Case {
    match event {
        InlineEvent::Allele(a) => Case::inline(a),
        InlineEvent::RandomInsertion { contig, pos, len } => {
            let id = format!("{contig}-{pos}-INS-{len}");
            let mut rng = Stream::new(&id, seed, "inline-insert");
            let seq: Vec<u8> = (0..len).map(|_| rng.base()).collect();
            Case::new(
                id,
                Allele::insertion(contig, pos, seq),
                CaseSource::Inline {
                    insert: Some(InsertSource::Random),
                },
            )
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sim::testing::reference;

    fn profile() -> SimProfile {
        SimProfile {
            flank: 2_000,
            ..SimProfile::default()
        }
    }

    #[test]
    fn generation_is_deterministic_and_independent_of_count() {
        let dir = tempfile::tempdir().unwrap();
        let r = reference(dir.path(), 100_000);
        let config = GeneratorConfig {
            count: 10,
            seed: 3,
            ..GeneratorConfig::default()
        };
        let a = generate_cases(&config, &r, &profile()).unwrap();
        let b = generate_cases(&config, &r, &profile()).unwrap();
        assert_eq!(a, b);
        let more = GeneratorConfig {
            count: 20,
            ..config.clone()
        };
        let c = generate_cases(&more, &r, &profile()).unwrap();
        assert_eq!(a, c[..10], "more cases must not change earlier ones");
        let other = GeneratorConfig {
            seed: 4,
            ..config.clone()
        };
        assert_ne!(a, generate_cases(&other, &r, &profile()).unwrap());
    }

    #[test]
    fn events_honor_kinds_sizes_and_edges() {
        let dir = tempfile::tempdir().unwrap();
        let r = reference(dir.path(), 200_000);
        let config = GeneratorConfig {
            count: 100,
            min_size: 50,
            max_size: 1_000,
            ..GeneratorConfig::default()
        };
        let cases = generate_cases(&config, &r, &profile()).unwrap();
        let mut kinds = [0, 0];
        for c in &cases {
            let a = c.allele().unwrap();
            assert!((50..=1_000).contains(&a.size()));
            assert!(a.start >= 2_000 && a.end + 2_000 <= 200_000);
            kinds[usize::from(a.kind() == SvKind::Ins)] += 1;
        }
        assert_eq!(kinds, [50, 50]);
    }

    #[test]
    fn reference_copy_insertions_record_their_donor() {
        let dir = tempfile::tempdir().unwrap();
        let r = reference(dir.path(), 200_000);
        let config = GeneratorConfig {
            kinds: vec![SvKind::Ins],
            count: 5,
            insert_mode: InsertMode::ReferenceCopy,
            ..GeneratorConfig::default()
        };
        for c in generate_cases(&config, &r, &profile()).unwrap() {
            let CaseSource::Generated {
                insert:
                    Some(InsertSource::ReferenceCopy {
                        ref contig,
                        start,
                        end,
                    }),
                ..
            } = c.source
            else {
                panic!("{:?}", c.source);
            };
            assert_eq!(
                r.fetch(contig, start, end).unwrap(),
                c.allele().unwrap().alt
            );
        }
    }

    #[test]
    fn invalid_requests_are_errors() {
        let dir = tempfile::tempdir().unwrap();
        let r = reference(dir.path(), 100_000);
        let bad = GeneratorConfig {
            min_size: 500,
            max_size: 100,
            ..GeneratorConfig::default()
        };
        assert!(generate_cases(&bad, &r, &profile()).is_err());
        // Nowhere to place a 150 kb deletion in 100 kb.
        let huge = GeneratorConfig {
            kinds: vec![SvKind::Del],
            min_size: 150_000,
            max_size: 150_000,
            count: 1,
            ..GeneratorConfig::default()
        };
        assert!(generate_cases(&huge, &r, &profile()).is_err());
    }

    #[test]
    fn random_inline_insertion_is_seeded() {
        let event = InlineEvent::RandomInsertion {
            contig: "c".into(),
            pos: 100,
            len: 40,
        };
        let a = inline_case(event.clone(), 1);
        assert_eq!(a, inline_case(event.clone(), 1));
        assert_ne!(a, inline_case(event, 2));
        assert_eq!(a.allele().unwrap().alt.len(), 40);
    }
}
