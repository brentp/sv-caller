#!/usr/bin/env bash
# Build the two CLI binaries with a target directory private to this checkout.
set -euo pipefail
if (($#)); then
    printf 'Usage: %s\n' "$0" >&2
    exit 2
fi
checkout=$(realpath "$(git rev-parse --show-toplevel)")
target="$checkout/target"
for path in "$target" "$target/debug" "$target/debug/deps" \
    "$target/debug/.fingerprint" "$target/debug/incremental" "$target/debug/build" \
    "$target/debug/sv-caller" "$target/debug/sv-harness"; do
    if [[ $(realpath -m "$path") != "$path" ]]; then
        printf 'Refusing a symlinked Cargo build path: %s\n' "$path" >&2
        exit 1
    fi
done
export CARGO_TARGET_DIR="$target"
export CXX="${CXX:-clang++-18}" CC="${CC:-clang-18}"
cargo build --manifest-path "$checkout/Cargo.toml" -p sv-caller -p sv-harness
sha256sum "$target/debug/sv-caller" "$target/debug/sv-harness"
