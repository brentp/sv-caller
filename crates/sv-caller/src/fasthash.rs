//! Hash maps keyed by local sequence and coordinates, which no adversary chooses, so
//! they use a fast non-cryptographic hash instead of SipHash. Nothing may depend on
//! their iteration order.

pub type HashMap<K, V> = std::collections::HashMap<K, V, rustc_hash::FxBuildHasher>;
pub type HashSet<T> = std::collections::HashSet<T, rustc_hash::FxBuildHasher>;
