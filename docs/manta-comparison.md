# Comparing against Manta

Manta runs on the same simulated alignments as the production caller. Each event
and its matching null gets its own BAM. The harness assigns non-overlapping
contexts to batches; Manta calls a merged BAM for each batch, and the VCF adapter
returns calls whose breakpoints fall inside each case's context. Read-name tags
identify batches without exposing truth coordinates to production code.

The runner uses Manta 1.6.0 in a pinned Biocontainers image. `--exome` disables
whole-genome depth assumptions for these isolated windows. This is a comparison on
simulated windows, not a whole-genome Manta benchmark or real-data precision estimate.

## Reproduce

From the repository root, set `REF`, `SITES`, and `BED` to the indexed reference,
HG002 GRCh38 v5.0q stvar VCF, and benchmark BED. Set `CONTIG=chr19` for development
or `CONTIG=chr20` for aggregate-only validation. `SCOPE_FASTA` is the corresponding
FASTA under `.sv-harness/scopes/`, printed in the scope-loading log.

```bash
export CXX=clang++-18 CC=clang-18
export BWA_MEM3_BIN="$PWD/.sv-harness/tools/bin/bwa-mem3"
cargo build -p sv-harness

PANEL=(--reference "$REF" --contigs "$CONTIG" --sites "$SITES"
       --regions "$BED" --seed 7)
EXPORT="$PWD/.sv-harness/manta/$CONTIG"
OUT="$PWD/.sv-harness/reports/$CONTIG"
mkdir -p "$OUT/manta" "$OUT/caller"

target/debug/sv-harness run "${PANEL[@]}" --export-batches "$EXPORT"
scripts/run-manta.sh "$EXPORT" "$SCOPE_FASTA" 3 3

target/debug/sv-harness run "${PANEL[@]}" --caller vcf --vcf-dir "$EXPORT"   --out "$OUT/manta" --artifacts none
target/debug/sv-harness run "${PANEL[@]}" --out "$OUT/caller" --artifacts none

target/debug/sv-harness compare "$OUT/manta/"*.report.json   "$OUT/caller/"*.report.json --show 0 --json "$OUT/manta-comparison.json"
```

`samtools` and Docker are required for the Manta runner. Each output directory above
should contain one scope report. Keep output directories separate across runs.

For a regression gate, append `--require-baseline-recall 0.99` to the comparison.
Exit status 1 means the target was missed; 2 means invalid inputs or an incomparable
panel. The gate rejects changed scope, profile, aligner, case alleles or seeds, missing
cases, duplicate IDs, and a baseline with no matches. Caller failures remain misses
in the baseline denominator. `--json` writes the complete lost-case queue even when
the recall target fails. Use `--show 0` on the held-out contig to avoid inspecting IDs.

## Provenance and cache behavior

Exports record a SHA-256 digest for each BAM. The Manta runner checks those BAMs
before calling and stamps each successful batch with the manifest digest. It reuses
a VCF only when its input manifest, reference content, image and calling options
match. Failed batches do not receive a success stamp. The adapter verifies the stamp
and the exact regenerated alignment bytes before returning calls. Legacy exports
without checksums must be regenerated, then passed through the Manta runner again.

## Reading the scores

The primary matcher is unchanged: breakpoints within 10 bp and size error within max(10 bp, 10% of truth size),
or an equivalent haplotype. Insertion calls with no sequence or length can match by
position and are labeled `length_unknown`. Manta also emits such calls. Therefore
comparison prints both all baseline matches retained and the subset with lengths
retained as length-resolved matches. These are agreements against simulated truth,
not a direct call-to-call overlap or a sequence-concordance score.

The broader benchmark-like comparison uses 500 bp and 30% size. Extra calls in event
windows and null windows remain visible alongside recall. Perfect nulls under this
simulation would not establish precision on real reads.

## Measure caller time without alignment

Use the exported BAMs directly when measuring an implementation change. Preserve
both caller binaries, then run them sequentially with the same worker count:

```bash
python3 scripts/benchmark-cached.py --caller "$CALLER_BEFORE" \
  --export "$EXPORT" --reference "$SCOPE_FASTA" --jobs 4 \
  --out .sv-harness/benchmarks/before/chr19
python3 scripts/benchmark-cached.py --caller "$CALLER_AFTER" \
  --export "$EXPORT" --reference "$SCOPE_FASTA" --jobs 4 \
  --out .sv-harness/benchmarks/after/chr19
```

The JSON includes the input manifest and binary hashes, library parameters,
wall time, total child-process CPU time, and each case's VCF hash and passing-call
count. CPU time includes caller startup, BAM decoding and VCF output, but excludes
simulation, alignment and the parent process's checksum work. Per-case wall time
includes time waiting for CPU. Use an otherwise idle machine and repeated runs for
small effects; these figures are not a statistical confidence interval. Identical
VCF hashes give a stronger optimization check than unchanged aggregate recall.

This is a performance runner, not a replacement for the truth-scored panel. It
must not be used to select region-specific production rules. Library defaults are
350 +/- 50 and 150-base reads; supply the corresponding flags for a different panel.


## Specificity And Small Events

The report and comparison now print scored precision and reference-only window FPR
alongside recall. They also expose event windows with extras and the excluded
edge/outside count. Read these as simulated-window metrics, not real-read precision.
See specificity.md for the before/after Manta comparison and exact denominators.

For the separate 20–49 bp lane, use the full catalog, `--min-sv-len 20`, and
`--breakpoint-tolerance 2`. Pass `20` as the runner's fifth argument so Manta's
minimum is equal. Full evaluation rules are recorded in each report; a primary
rule change cannot pass a recall gate. See small-variants.md for all commands.
