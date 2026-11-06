#!/usr/bin/env bash
# Usage: eval-robustness.sh BIN OUT CONTIG REFERENCE [CASES=40]
set -euo pipefail
if (( $# < 4 || $# > 5 )); then
    echo 'Usage: eval-robustness.sh BIN OUT CONTIG REFERENCE [CASES=40]' >&2
    exit 2
fi
robust_bin=$(realpath "$1")
robust_out=$(realpath -m "$2")
robust_contig=$3
robust_reference=$(realpath "$4")
robust_cases=${5:-40}
[[ "$robust_cases" =~ ^[1-9][0-9]*$ ]] || exit 2
robust_root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$robust_root"
mkdir -p "$robust_out" .sv-harness
exec 9>.sv-harness/robustness-evaluation.lock
flock 9
if compgen -G "$robust_out/*.report.json" >/dev/null; then
    echo 'Choose a new output directory; this one already contains a report.' >&2
    exit 2
fi
ulimit -v 3000000
"$robust_bin" run --reference "$robust_reference" --contigs "$robust_contig" \
    --sites data/giab/HG002_GRCh38_v5.0q_stvar.ge50.vcf.gz \
    --regions data/giab/HG002_GRCh38_v5.0q_stvar.benchmark.bed \
    --cases "$robust_cases" --seed 7 --threads 2 \
    --base-error 0.005 --background-snp-rate 0.001 --background-indel-rate 0.0002 \
    --out "$robust_out" --artifacts none > "$robust_out/stdout.log" 2> "$robust_out/stderr.log"
