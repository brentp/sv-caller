#!/usr/bin/env bash
# Restore workspace dependency/lock on exit; use a private, non-symlinked target.
set -euo pipefail
checkout=$(git rev-parse --show-toplevel)
cd "$checkout"
export CARGO_TARGET_DIR="$checkout/target-repeatwindow"
export CXX=clang++-18 CC=clang-18
[[ ! -L "$CARGO_TARGET_DIR" ]] || { echo 'Target is a symlink' >&2; exit 2; }
scratch=$(mktemp -d /tmp/repeatwindow-build-XXXXXX)
cp crates/sv-caller/Cargo.toml "$scratch/manifest"
cp Cargo.lock "$scratch/lock"
restore() {
 cp "$scratch/manifest" crates/sv-caller/Cargo.toml
 cp "$scratch/lock" Cargo.lock
 rm -rf "$scratch"
}
trap restore EXIT
sed -i 's@path = "../../../wfa2lib-rs"@path = "/home/brentp/src/wfa2lib-rs"@' crates/sv-caller/Cargo.toml
cargo test -p svx
cargo build --release -p svx
sha256sum "$CARGO_TARGET_DIR/release/svx"
