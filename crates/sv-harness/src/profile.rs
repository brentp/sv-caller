//! The simulation profile: everything about the library except the event.

use serde::{Deserialize, Serialize};

use crate::error::{Result, invalid};

/// Fragment-length distribution.
///
/// Log-normal, so it has a realistic long right tail. A fixed TLEN could not
/// exercise paired-end boundary behavior. Fragments shorter than a read are
/// resampled because the simulator does not model adapter read-through.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct FragmentModel {
    pub median: u32,
    pub sigma: f64,
}

/// Whether mate tags are present on the records a caller receives.
///
/// The aligner emits `MQ` and `MC`, and callers should use them: they give a mate's
/// MAPQ and alignment without reconciling records. Some real BAMs lack them, so
/// [`MateTags::Absent`] exists to test that path on request.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MateTags {
    /// Keep `MQ` and `MC`, filling in from each read's mate where an aligner did
    /// not. The default.
    Filled,
    /// Remove them, as in a BAM that never had them.
    Absent,
}

/// A library to simulate. [`Default`] is the project's target: 2x150 at 30x with
/// a 1/500 substitution rate.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SimProfile {
    /// Mean coverage of the diploid sample in unchanged flanks.
    pub depth: f64,
    pub read_len: u32,
    pub fragment: FragmentModel,
    /// Per-base probability of a uniform substitution.
    pub base_error: f64,
    /// Per-reference-base probability of a heterozygous background SNP.
    /// The matching event and null share the same phased SNPs.
    #[serde(default)]
    pub background_snp_rate: f64,
    /// Per-reference-base rate of phased heterozygous 1–5 bp indels.
    #[serde(default)]
    pub background_indel_rate: f64,
    /// Bases of reference on each side of the event.
    pub flank: u32,
    /// Largest context to simulate. Larger cases are skipped, never truncated.
    pub max_context: u64,
    pub mate_tags: MateTags,
}

impl Default for SimProfile {
    fn default() -> Self {
        Self {
            depth: 30.0,
            read_len: 150,
            fragment: FragmentModel {
                median: 350,
                sigma: 50.0,
            },
            base_error: 1.0 / 500.0,
            background_snp_rate: 0.0,
            background_indel_rate: 0.0,
            flank: 5_000,
            max_context: 2_000_000,
            mate_tags: MateTags::Filled,
        }
    }
}

impl SimProfile {
    pub fn validate(&self) -> Result<()> {
        let bad = |d: String| Err(invalid("profile", d));
        if !(self.depth > 0.0 && self.depth.is_finite()) {
            return bad(format!("depth {}", self.depth));
        }
        if self.read_len < 30 {
            return bad(format!("read_len {} is below 30", self.read_len));
        }
        if self.fragment.median < self.read_len {
            return bad(format!(
                "fragment median {} is below read length {}",
                self.fragment.median, self.read_len
            ));
        }
        if !(self.fragment.sigma > 0.0 && self.fragment.sigma.is_finite()) {
            return bad(format!("fragment sigma {}", self.fragment.sigma));
        }
        if !(0.0..1.0).contains(&self.base_error) {
            return bad(format!("base_error {}", self.base_error));
        }
        if !(0.0..1.0).contains(&self.background_indel_rate) {
            return bad(format!(
                "background_indel_rate {}",
                self.background_indel_rate
            ));
        }
        if !(0.0..1.0).contains(&self.background_snp_rate) {
            return bad(format!("background_snp_rate {}", self.background_snp_rate));
        }
        if u64::from(self.flank) < self.min_flank() {
            return bad(format!(
                "flank {} is below the fragment tail ({})",
                self.flank,
                self.min_flank()
            ));
        }
        Ok(())
    }

    /// The smallest flank that holds the fragment-size tail.
    pub fn min_flank(&self) -> u64 {
        2 * (f64::from(self.fragment.median) + 6.0 * self.fragment.sigma).ceil() as u64
    }

    /// Phred quality matching the error rate, capped to a sensible range.
    pub fn base_quality(&self) -> u8 {
        if self.base_error <= 0.0 {
            return 40;
        }
        (-10.0 * self.base_error.log10()).round().clamp(2.0, 40.0) as u8
    }

    /// The model handed to the caller as a supplied, known library.
    pub fn library_model(&self) -> LibraryModel {
        LibraryModel {
            median: self.fragment.median,
            sigma: self.fragment.sigma,
            read_len: self.read_len,
            orientation: Orientation::Fr,
        }
    }

    /// One-line description for reports.
    pub fn summary(&self) -> String {
        format!(
            "{}x 2x{} insert {}+/-{} err {:.4} Q{} background-SNP-rate {:.4} background-indel-rate {:.4} mate-tags {:?}",
            self.depth,
            self.read_len,
            self.fragment.median,
            self.fragment.sigma,
            self.base_error,
            self.base_quality(),
            self.background_snp_rate,
            self.background_indel_rate,
            self.mate_tags
        )
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Orientation {
    Fr,
}

/// Library parameters supplied to a caller. Marked as supplied so a small case
/// can exercise size discordance without thousands of calibration pairs.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LibraryModel {
    pub median: u32,
    pub sigma: f64,
    pub read_len: u32,
    pub orientation: Orientation,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_profile_is_the_project_target() {
        let p = SimProfile::default();
        p.validate().unwrap();
        assert_eq!(p.depth, 30.0);
        assert_eq!(p.base_error, 0.002);
        assert_eq!(p.base_quality(), 27); // Q27 is 1/500
    }

    #[test]
    fn old_profiles_default_to_no_background_snps() {
        let mut legacy = serde_json::to_value(SimProfile::default()).unwrap();
        legacy
            .as_object_mut()
            .unwrap()
            .remove("background_snp_rate");
        let profile: SimProfile = serde_json::from_value(legacy).unwrap();
        assert_eq!(profile.background_snp_rate, 0.0);
        let updated = SimProfile {
            background_snp_rate: 0.001,
            ..profile
        };
        let roundtrip: SimProfile =
            serde_json::from_str(&serde_json::to_string(&updated).unwrap()).unwrap();
        assert_eq!(roundtrip, updated);
    }

    #[test]
    fn nonsense_profiles_are_rejected() {
        let p = |f: fn(&mut SimProfile)| {
            let mut p = SimProfile::default();
            f(&mut p);
            p.validate()
        };
        assert!(p(|p| p.depth = 0.0).is_err());
        assert!(p(|p| p.base_error = 1.0).is_err());
        assert!(p(|p| p.background_snp_rate = 1.0).is_err());
        assert!(p(|p| p.background_snp_rate = f64::NAN).is_err());
        assert!(p(|p| p.background_indel_rate = 1.0).is_err());
        assert!(p(|p| p.background_indel_rate = f64::NAN).is_err());
        assert!(p(|p| p.fragment.median = 100).is_err());
        assert!(p(|p| p.flank = 100).is_err());
        assert!(p(|p| p.fragment.sigma = 0.0).is_err());
    }
}
