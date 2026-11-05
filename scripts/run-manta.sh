#!/bin/bash
# Run Manta on batches exported by `sv-harness run --export-batches DIR`.
#
# usage: run-manta.sh DIR SCOPE_FASTA [concurrent_batches] [threads_per_batch] [min_variant_size]
#
# Each batch's case BAMs are merged and called once. --exome turns off Manta's depth
# filters, which assume whole-genome coverage. A finished batch is skipped on rerun.
# Its reads and work directory are deleted afterwards, keeping only results.
set -euo pipefail
dir=$(realpath "$1"); fasta=$(realpath "$2"); jobs=${3:-2}; threads=${4:-4}
minsize=${5:-50}
[[ $minsize =~ ^[0-9]+$ && $minsize -ge 1 ]] || { echo "min_variant_size must be positive" >&2; exit 2; }
min_candidate=$((minsize < 8 ? minsize : 8))
image=quay.io/biocontainers/manta:1.6.0--h9ee0642_2
start=$SECONDS
reference_digest=$(sha256sum "$fasta" | cut -d' ' -f1)

one() {
    local n=$1 out="$dir/batch-$1"
    local vcf="$out/manta/results/variants/diploidSV.vcf.gz"
    local input_digest signature
    input_digest=$(awk -F'\t' -v n="$n" '!/^#/ && $1 == n' "$dir/batches.tsv" | sha256sum | cut -d' ' -f1)
    signature="$input_digest $reference_digest $image --exome cache-v2"
    if [[ $minsize != 50 ]]; then
        signature="$signature min-scored=$minsize min-candidate=$min_candidate"
    fi
    if [[ -s $vcf && -f "$out/manta.signature" && -f "$out/input.sha256" ]] \
        && [[ $(cat "$out/manta.signature") == "$signature" && $(cat "$out/input.sha256") == "$input_digest" ]]; then
        return 0
    fi
    # Check the exact BAMs named by the manifest before destroying stale output.
    while IFS=$'\t' read -r batch tag case_id bam digest; do
        [[ $batch == "$n" ]] || continue
        [[ ${#digest} == 64 ]] || { echo "Missing digest: regenerate --export-batches" >&2; return 1; }
        [[ $(sha256sum "$dir/$bam" | cut -d' ' -f1) == "$digest" ]] \
            || { echo "BAM digest mismatch: $bam" >&2; return 1; }
    done < "$dir/batches.tsv"
    rm -rf "$out"; mkdir -p "$out"
    awk -F'\t' -v n="$n" -v d="$dir" '!/^#/ && $1 == n { print d "/" $4 }' "$dir/batches.tsv" > "$out/bams.txt"
    samtools merge -f -b "$out/bams.txt" "$out/reads.bam"
    samtools index "$out/reads.bam"
    printf '[manta]\nminScoredVariantSize = %s\nminCandidateVariantSize = %s\n' "$minsize" "$min_candidate" > "$out/manta.ini"
    docker run --rm -u "$(id -u):$(id -g)" -v "$dir:$dir" -v "$(dirname "$fasta"):$(dirname "$fasta"):ro" "$image" \
        bash -euo pipefail -c 'configManta.py --config "$1/manta.ini" --bam "$1/reads.bam" --referenceFasta "$2" --exome --runDir "$1/manta" > "$1/config.log" 2>&1
                 "$1/manta/runWorkflow.py" -m local -j "$3" -g 4 > "$1/run.log" 2>&1' _ "$out" "$fasta" "$threads"
    rm -rf "$out/reads.bam" "$out/reads.bam.bai" "$out/manta/workspace" "$out/bams.txt"
    printf '%s\n' "$signature" > "$out/manta.signature"
    printf '%s\n' "$input_digest" > "$out/input.sha256"
    echo "[$((SECONDS - start))s] batch $n: $(zcat "$vcf" | grep -vc '^#') records"
}
export -f one
export dir fasta threads image start reference_digest minsize min_candidate

batches=$(awk -F'\t' '!/^#/ { print $1 }' "$dir/batches.tsv" | sort -nu)
echo "$(wc -w <<< "$batches") batches, $(grep -vc '^#' "$dir/batches.tsv") cases, $jobs at a time"
xargs -P "$jobs" -I{} bash -euo pipefail -c 'one "$1"' _ {} <<< "$batches"
echo "[$((SECONDS - start))s] done"
