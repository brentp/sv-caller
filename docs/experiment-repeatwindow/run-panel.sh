#!/usr/bin/env bash
set -euo pipefail
checkout=$(git rev-parse --show-toplevel)
parent=/home/brentp/src/sv-caller
export UV_CACHE_DIR=/tmp/repeatwindow-uv
export SVX_REPEATWINDOW_AUDIT=1
binary="$checkout/target-repeatwindow/release/svx"
phase=${1:?development, frozen, or parity}
case "$phase" in
 development) scope=(--contigs chr19 --sets 4); label=repeatwindow-v1; flags=();;
 frozen) scope=(--contigs chr20 --wide); label=repeatwindow-v1; flags=();;
 parity) scope=(--contigs chr19 --sets 4); label=repeatwindow-off; flags=(--no-repeat-windows);;
 parity20) scope=(--contigs chr20 --wide); label=repeatwindow-off; flags=(--no-repeat-windows);;
 *) exit 2;;
esac
uv run --no-project "$parent/scripts/real-panel.py" call "$label" "$binary" "${scope[@]}" --workers 2 -- "${flags[@]}"
if [[ "$label" != repeatwindow-off ]]; then
 uv run --no-project "$parent/scripts/real-panel.py" score "$label" "${scope[@]}" --workers 2
 uv run --no-project "$parent/scripts/real-panel.py" funnel "$label" "${scope[@]}" --workers 2
fi
