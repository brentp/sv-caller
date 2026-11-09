#!/usr/bin/env bash
# Frozen whole-chromosome validation; no cache deletion or comparator regeneration.
set -euo pipefail
checkout=$(git rev-parse --show-toplevel)
parent=/home/brentp/src/sv-caller
export UV_CACHE_DIR=/tmp/repeatwindow-uv
export SVX_REPEATWINDOW_AUDIT=1
panel="$parent/.sv-harness/realpanel"
ref=/media/brentp/transcend/workspace/hg002-30x/hs38DH.fa
binary="$checkout/target-repeatwindow/release/svx"
label=${1:-repeatwindow-v1}
for contig in chr19 chr20; do
  if [[ -e "$panel/whole/${label}.$contig.vcf" || -e "$panel/whole/eval-${label}-$contig" ]]; then
    echo "Existing artifacts for $label $contig; choose a fresh label." >&2
    exit 2
  fi
done
for contig in chr19 chr20; do
  output="$panel/whole/${label}.$contig.vcf"
  /usr/bin/time -v "$binary" call --bam "$panel/whole/$contig.bam" \
    --reference "$ref" --out "$output" --insert-median 380 \
    --insert-sigma 164.5686 --read-length 151 --sample HG002 \
    > "$panel/whole/${label}.$contig.log" 2>&1
  bcftools sort -Oz -o "$output.gz" "$output"
  bcftools index -ft "$output.gz"
  SKIP_REFINE=1 PATH="$parent/.sv-harness/novaseq/venv/bin:$PATH" \
    bash "$parent/scripts/benchmark-real-svs.sh" "$ref" \
    "$parent/data/giab/HG002_GRCh38_v5.0q_stvar.vcf.gz" \
    "$panel/whole/bench${contig#chr}.bed" "$output.gz" \
    "$panel/whole/eval-${label}-$contig" 1 \
    > "$panel/whole/eval-${label}-$contig.log" 2>&1
  uv run --no-project "$parent/scripts/sv-funnel.py" \
    --bench "$panel/whole/eval-${label}-$contig/bench" \
    --truth "$panel/whole/eval-${label}-$contig/truth.no-star.vcf.gz" \
    --bed "$panel/whole/eval-${label}-$contig/confident.bed" \
    --calls "$output.gz" --json "$panel/whole/${label}.$contig.funnel.json" \
    --rows "$panel/whole/${label}.$contig.funnel.tsv" \
    > "$panel/whole/${label}.$contig.funnel.txt"
  echo "$contig complete"
done
