#!/usr/bin/env bash
set -euo pipefail
root=$(git rev-parse --show-toplevel)
whole="$root/.sv-harness/realpanel/whole"
ref=/media/brentp/transcend/workspace/hg002-30x/hs38DH.fa
contig=${1:?chr19 or chr20}
label=mergedseed-v1
bcftools sort -Oz -o "$whole/$label.$contig.vcf.gz" "$whole/$label.$contig.vcf"
bcftools index -ft "$whole/$label.$contig.vcf.gz"
SKIP_REFINE=1 PATH="$root/.sv-harness/novaseq/venv/bin:$PATH" \
    bash "$root/scripts/benchmark-real-svs.sh" "$ref" \
    "$root/data/giab/HG002_GRCh38_v5.0q_stvar.vcf.gz" "$whole/bench${contig#chr}.bed" \
    "$whole/$label.$contig.vcf.gz" "$whole/eval-$label-$contig" 1
UV_CACHE_DIR=/tmp/svx-panel-uv uv run --no-project "$root/scripts/sv-funnel.py" \
    --bench "$whole/eval-$label-$contig/bench" \
    --truth "$whole/eval-$label-$contig/truth.no-star.vcf.gz" \
    --bed "$whole/eval-$label-$contig/confident.bed" --calls "$whole/$label.$contig.vcf.gz" \
    --json "$whole/$label.$contig.funnel.json" --rows "$whole/$label.$contig.funnel.tsv"
