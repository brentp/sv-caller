//! Named, independent random streams.
//!
//! Each stream is derived from `hash(key, seed, name)`, never from a shared
//! generator, so adding a case cannot change another case, and changing the
//! error rate keeps the same fragments. Draws are implemented here rather than
//! taken from a distribution crate so results do not shift with its version.

use rand_chacha::ChaCha12Rng;
use rand_chacha::rand_core::{RngCore, SeedableRng};
use sha2::{Digest, Sha256};

pub struct Stream(ChaCha12Rng);

impl Stream {
    pub fn new(key: &str, seed: u64, name: &str) -> Self {
        let mut h = Sha256::new();
        for part in [key.as_bytes(), &seed.to_le_bytes(), name.as_bytes()] {
            h.update((part.len() as u64).to_le_bytes());
            h.update(part);
        }
        Self(ChaCha12Rng::from_seed(h.finalize().into()))
    }

    /// Uniform in `[0, 1)`.
    pub fn unit(&mut self) -> f64 {
        (self.0.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Uniform in `[0, n)`, without modulo bias. `n` must be positive.
    pub fn below(&mut self, n: u64) -> u64 {
        assert!(n > 0, "below(0)");
        let zone = u64::MAX - (u64::MAX % n + 1) % n;
        loop {
            let v = self.0.next_u64();
            if v <= zone {
                return v % n;
            }
        }
    }

    pub fn coin(&mut self) -> bool {
        self.0.next_u32() & 1 == 1
    }

    /// Standard normal, by Box-Muller.
    pub fn normal(&mut self) -> f64 {
        let u = 1.0 - self.unit(); // (0, 1], so the log is finite
        let v = self.unit();
        (-2.0 * u.ln()).sqrt() * (std::f64::consts::TAU * v).cos()
    }

    pub fn shuffle<T>(&mut self, items: &mut [T]) {
        for i in (1..items.len()).rev() {
            items.swap(i, self.below(i as u64 + 1) as usize);
        }
    }

    pub fn base(&mut self) -> u8 {
        b"ACGT"[self.below(4) as usize]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn streams_are_reproducible_and_independent() {
        let draw = |key, seed, name| {
            let mut s = Stream::new(key, seed, name);
            (0..4).map(|_| s.below(1_000_000)).collect::<Vec<_>>()
        };
        assert_eq!(draw("a", 1, "x"), draw("a", 1, "x"));
        assert_ne!(draw("a", 1, "x"), draw("b", 1, "x"));
        assert_ne!(draw("a", 1, "x"), draw("a", 2, "x"));
        assert_ne!(draw("a", 1, "x"), draw("a", 1, "y"));
    }

    #[test]
    fn normal_has_expected_moments() {
        let mut s = Stream::new("n", 0, "n");
        let v: Vec<f64> = (0..50_000).map(|_| s.normal()).collect();
        let mean = v.iter().sum::<f64>() / v.len() as f64;
        let var = v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / v.len() as f64;
        assert!(mean.abs() < 0.02, "{mean}");
        assert!((var - 1.0).abs() < 0.03, "{var}");
    }
}
