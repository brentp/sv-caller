//! The interface a caller implements to be tested.
//!
//! A [`Caller`] receives alignments, a reference, a broad region and optional
//! library parameters. There is no route to the expected breakpoint, type, allele
//! or evidence: production code must discover the event inside the region.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::bam::{AlignedSample, FLAG_SECONDARY, FLAG_SUPPLEMENTARY};
use crate::case::{SvKind, seq_serde};
use crate::profile::LibraryModel;
use crate::reference::Reference;
use crate::sim::Region;

/// Everything a caller may see.
#[derive(Debug, Clone, Copy)]
pub struct CallerInput<'a> {
    pub alignments: &'a AlignedSample,
    pub reference: &'a Reference,
    /// A broad restriction, never the event's location.
    pub region: &'a Region,
    /// A library model supplied by the harness, in place of in-stream bootstrap.
    pub library: Option<&'a LibraryModel>,
}

/// A caller failure. Reported on the case; it does not stop a panel.
pub type CallerError = Box<dyn std::error::Error + Send + Sync>;

/// A structural-variant caller under test.
pub trait Caller: Send + Sync {
    fn name(&self) -> &str;

    /// Caller settings for audit and replay. This contains no truth or scoring rules.
    fn parameters(&self) -> BTreeMap<String, String> {
        BTreeMap::new()
    }

    /// Run on one sample. `call` is invoked concurrently across cases.
    fn call(&self, input: &CallerInput<'_>) -> Result<CallerOutput, CallerError>;
}

/// What a caller found, with optional internals for miss attribution.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct CallerOutput {
    pub calls: Vec<Call>,
    /// Without a trace, a miss can only be attributed as far as the alignments.
    pub trace: Option<CallerTrace>,
}

/// A called type. BND and other topologies can be added without changing kinds
/// the evaluator already understands.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
pub enum CallKind {
    Del,
    Ins,
    Other,
}

impl CallKind {
    pub fn matches(self, kind: SvKind) -> bool {
        matches!(
            (self, kind),
            (Self::Del, SvKind::Del) | (Self::Ins, SvKind::Ins)
        )
    }
}

/// Uncalibrated evidence from the caller's fit test of its chosen complete allele.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CallAltFit {
    pub fragments: u32,
    pub penalty: u32,
    pub method: String,
}

/// One call. Coordinates are 0-based half-open, like an allele: reference
/// `[start, end)` is replaced. An insertion has `start == end`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Call {
    pub contig: String,
    pub start: u64,
    pub end: u64,
    pub kind: CallKind,
    /// Inserted bases when actually observed. A deletion uses `Some` empty only
    /// if it claims exact sequence; `None` means the sequence is unknown.
    #[serde(default, with = "opt_seq", skip_serializing_if = "Option::is_none")]
    pub alt: Option<Vec<u8>>,
    /// Inserted length when known but the sequence is not.
    pub inserted_len: Option<u64>,
    /// Unique supporting fragments.
    pub support: Option<u32>,
    /// Signed fragment-span evidence for a repeat allele, when available.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub repeat_span_log_likelihood: Option<f64>,
    /// Raw, method-dependent fit evidence; absent for untested/withheld alleles.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alt_fit: Option<CallAltFit>,
    /// Empty means PASS. A filtered call is kept to attribute misses.
    pub filters: Vec<String>,
}

impl Call {
    pub fn is_pass(&self) -> bool {
        self.filters.is_empty()
    }

    /// Change in length if the call determines it.
    pub fn sv_len(&self) -> Option<i64> {
        let ref_len = (self.end - self.start) as i64;
        // A replacement is the difference between what is inserted and removed.
        match self.kind {
            CallKind::Del => Some(self.alt.as_ref().map_or(0, |a| a.len() as i64) - ref_len),
            CallKind::Ins => self
                .alt
                .as_ref()
                .map(|a| a.len() as u64)
                .or(self.inserted_len)
                .map(|l| l as i64 - ref_len),
            CallKind::Other => None,
        }
    }
}

mod opt_seq {
    use serde::{Deserialize, Deserializer, Serializer};

    pub fn serialize<S: Serializer>(v: &Option<Vec<u8>>, s: S) -> Result<S::Ok, S::Error> {
        match v {
            Some(v) => super::seq_serde::serialize(v, s),
            None => s.serialize_none(),
        }
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Option<Vec<u8>>, D::Error> {
        Ok(Option::<String>::deserialize(d)?.map(String::into_bytes))
    }
}

/// A caller's internals, in terms the harness can check against origins.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CallerTrace {
    pub observations: Vec<TracedObservation>,
    pub candidates: Vec<TracedCandidate>,
}

/// One extracted piece of evidence from one fragment.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TracedObservation {
    pub qname: String,
    /// Evidence family, such as `indel`, `sr`, `pe`, `clip` or `oea`.
    pub source: String,
}

/// One candidate and the fragments supporting it.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TracedCandidate {
    pub id: String,
    pub kind: CallKind,
    pub fragments: Vec<String>,
    pub filters: Vec<String>,
    /// Index into [`CallerOutput::calls`], if this candidate was emitted.
    pub call: Option<usize>,
}

/// Emits nothing. Must score zero recall and zero extra calls.
#[derive(Debug, Default)]
pub struct NullCaller;

impl Caller for NullCaller {
    fn name(&self) -> &str {
        "null"
    }
    fn call(&self, _: &CallerInput<'_>) -> Result<CallerOutput, CallerError> {
        Ok(CallerOutput {
            calls: Vec::new(),
            trace: Some(CallerTrace::default()),
        })
    }
}

/// A deliberately simple caller for calibrating the harness: long CIGAR `I`/`D`
/// only, clustered by exact type and a small position window. It is not a
/// production design, and it exists so miss attribution has a real subject and
/// so the harness can show what CIGAR-only evidence recovers.
#[derive(Debug, Clone)]
pub struct NaiveCigarCaller {
    pub min_len: u32,
    pub min_mapq: u8,
    pub min_support: u32,
    pub window: u64,
}

impl Default for NaiveCigarCaller {
    fn default() -> Self {
        Self {
            min_len: 50,
            min_mapq: 20,
            min_support: 2,
            window: 10,
        }
    }
}

impl Caller for NaiveCigarCaller {
    fn name(&self) -> &str {
        "naive-cigar"
    }

    fn call(&self, input: &CallerInput<'_>) -> Result<CallerOutput, CallerError> {
        #[derive(Debug)]
        struct Obs {
            contig: i32,
            pos: u64,
            len: u32,
            is_del: bool,
            qname: String,
            alt: Option<Vec<u8>>,
        }
        let mut obs = Vec::new();
        for r in input.alignments.records() {
            if !r.is_mapped()
                || r.mapq() < self.min_mapq
                || r.has_flag(FLAG_SECONDARY | FLAG_SUPPLEMENTARY)
            {
                continue;
            }
            let (mut ref_pos, mut query) = (r.pos() as u64, 0usize);
            for (op, len) in r.cigar() {
                let long = len >= self.min_len;
                match op {
                    b'D' if long => obs.push(Obs {
                        contig: r.ref_id(),
                        pos: ref_pos,
                        len,
                        is_del: true,
                        qname: String::from_utf8_lossy(r.qname()).into_owned(),
                        alt: None,
                    }),
                    b'I' if long => obs.push(Obs {
                        contig: r.ref_id(),
                        pos: ref_pos,
                        len,
                        is_del: false,
                        qname: String::from_utf8_lossy(r.qname()).into_owned(),
                        alt: Some(r.seq()[query..query + len as usize].to_vec()),
                    }),
                    _ => {}
                }
                if matches!(op, b'M' | b'D' | b'N' | b'=' | b'X') {
                    ref_pos += u64::from(len);
                }
                if matches!(op, b'M' | b'I' | b'S' | b'=' | b'X') {
                    query += len as usize;
                }
            }
        }
        obs.sort_by(|a, b| {
            (a.contig, a.is_del, a.pos, a.len, &a.qname)
                .cmp(&(b.contig, b.is_del, b.pos, b.len, &b.qname))
        });

        let mut output = CallerOutput {
            calls: Vec::new(),
            trace: Some(CallerTrace {
                observations: obs
                    .iter()
                    .map(|o| TracedObservation {
                        qname: o.qname.clone(),
                        source: "indel".into(),
                    })
                    .collect(),
                candidates: Vec::new(),
            }),
        };
        let mut i = 0;
        while i < obs.len() {
            let first = &obs[i];
            let mut j = i + 1;
            while j < obs.len()
                && obs[j].contig == first.contig
                && obs[j].is_del == first.is_del
                && obs[j].pos - first.pos <= self.window
            {
                j += 1;
            }
            let group = &obs[i..j];
            i = j;

            let mut fragments: Vec<String> = group.iter().map(|o| o.qname.clone()).collect();
            fragments.sort();
            fragments.dedup();
            let support = fragments.len() as u32;

            // Modal placement, ties broken by the sort order above.
            let mut votes: BTreeMap<(u64, u32), u32> = BTreeMap::new();
            for o in group {
                *votes.entry((o.pos, o.len)).or_default() += 1;
            }
            let (&(pos, len), _) = votes
                .iter()
                .max_by_key(|(k, v)| (**v, std::cmp::Reverse(**k)))
                .expect("group is not empty");
            let contig = input
                .alignments
                .header()
                .contig_name(first.contig)
                .ok_or("record has no contig")?
                .to_owned();
            let kind = if first.is_del {
                CallKind::Del
            } else {
                CallKind::Ins
            };
            let filters = if support < self.min_support {
                vec!["LowSupport".to_owned()]
            } else {
                Vec::new()
            };
            let alt = group
                .iter()
                .find(|o| o.pos == pos && o.len == len)
                .and_then(|o| o.alt.clone());
            let trace = output.trace.as_mut().expect("set above");
            trace.candidates.push(TracedCandidate {
                id: format!("c{}", trace.candidates.len()),
                kind,
                fragments,
                filters: filters.clone(),
                call: Some(output.calls.len()),
            });
            output.calls.push(Call {
                contig,
                start: pos,
                end: if first.is_del {
                    pos + u64::from(len)
                } else {
                    pos
                },
                kind,
                alt,
                inserted_len: (!first.is_del).then_some(u64::from(len)),
                support: Some(support),
                repeat_span_log_likelihood: None,
                alt_fit: None,
                filters,
            });
        }
        Ok(output)
    }
}

#[cfg(test)]
mod alt_fit_serialization_tests {
    use super::*;

    #[test]
    fn old_calls_load_and_fit_roundtrips_when_present() {
        let legacy = serde_json::json!({
            "contig": "c", "start": 20, "end": 40, "kind": "DEL",
            "inserted_len": null, "support": 3, "filters": []
        });
        let mut call: Call = serde_json::from_value(legacy).unwrap();
        assert!(call.alt_fit.is_none());
        call.alt_fit = Some(CallAltFit {
            fragments: 3,
            penalty: 2,
            method: "ANCHORED".to_owned(),
        });
        let json = serde_json::to_value(&call).unwrap();
        assert_eq!(serde_json::from_value::<Call>(json).unwrap(), call);
    }
}
