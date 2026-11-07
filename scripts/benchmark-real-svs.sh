#!/usr/bin/env bash
# Score an independently produced callset with the GIAB v5.0q recommended method.
# The BED defines evaluation scope only; never use it for candidate generation.
set -euo pipefail
if [[ $# -lt 5 || $# -gt 6 ]]; then
    echo "usage: $0 REF.fa TRUTH.vcf.gz CONFIDENT.bed CALLS.vcf.gz OUT [threads=1]" >&2
    exit 2
fi
reference=$(realpath "$1")
truth=$(realpath "$2")
bed=$(realpath "$3")
calls=$(realpath "$4")
out=$(realpath -m "$5")
threads=${6:-1}
[[ ! -e "$out" ]] || { echo "Output already exists: $out" >&2; exit 2; }
mkdir -p "$out"
for program in bcftools truvari; do command -v "$program" >/dev/null; done
bcftools --version > "$out/bcftools.version.txt"
truvari version > "$out/truvari.version.txt"
sha256sum "$truth" "$bed" "$calls" > "$out/inputs.sha256"
cp "$bed" "$out/confident.bed"

# GIAB explicitly recommends removing spanning-deletion stars for raw bench.
# Preserve small variants: refine can use them to reconcile complex alleles.
bcftools view -R "$bed" -e 'ALT="*"' -Oz -o "$out/truth.no-star.vcf.gz" "$truth"
bcftools index -t "$out/truth.no-star.vcf.gz"
bcftools view -R "$bed" -f PASS -Oz -o "$out/calls.pass.vcf.gz" "$calls"
bcftools index -t "$out/calls.pass.vcf.gz"

# Keep an inventory, including unknown-length insertions and BNDs which cannot
# earn a sequence/size match in this primary lane. Do not invent their sequence.
bcftools query -f '%CHROM\t%POS\t%ID\t%INFO/SVTYPE\t%INFO/SVLEN\t%REF\t%ALT\n' \
    "$out/calls.pass.vcf.gz" > "$out/pass.inventory.tsv"

# GIAB's recommended distance/chunk/allele-count settings; default sequence and
# size similarity remain 0.7. DUP-to-INS permits reference-resolved tandem copies
# to match the sequence representation in the assembly truth set, for all callers.
# Standard Truvari size scope is truth >=50 bp / comparison >=30 bp, <=50 kb.
truvari bench -b "$out/truth.no-star.vcf.gz" -c "$out/calls.pass.vcf.gz" \
    -o "$out/bench" -f "$reference" --includebed "$out/confident.bed" \
    --pick ac --passonly -r 2000 -C 5000 --dup-to-ins -B -1 \
    --sizemin 50 --sizefilt 30
# SKIP_REFINE=1 scores the raw bench lane only; refine can stall in multiprocessing.
[[ ${SKIP_REFINE:-0} == 1 ]] || truvari refine "$out/bench" --reference "$reference" --threads "$threads"
