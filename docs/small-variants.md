# The 20–49 bp Indel Lane

This is a separate exploratory lane. The established >=50 bp benchmark, caller
default of 50 bp, and its matching rules remain available unchanged. Use the full
HG002 v5.0q stvar catalog, not the `.ge50.vcf.gz` subset, for this lane.

## Reproduce

Set `REF` to the indexed GRCh38 reference, `SITES` to the full stvar VCF, `BED` to
the benchmark BED, and `CONTIG` to chr19 for development or chr20 for aggregate-only
validation. The pilot selects 240 DEL/INS sites per contig, balanced across type
and the new 20–29, 30–39 and 40–49 bp bins, plus their matching nulls.

```bash
export CXX=clang++-18 CC=clang-18
export BWA_MEM3_BIN="$PWD/.sv-harness/tools/bin/bwa-mem3"
scripts/build-isolated.sh

PANEL=(--reference "$REF" --sites "$SITES" --regions "$BED"
       --contigs "$CONTIG" --sizes 20-49 --cases 240 --kinds DEL,INS
       --seed 7 --breakpoint-tolerance 2)

# Baseline and enabled small-variant caller use the identical selected cases.
target/debug/sv-harness run "${PANEL[@]}" --min-sv-len 50   --out ".sv-harness/small/$CONTIG/default50" --artifacts none
target/debug/sv-harness run "${PANEL[@]}" --min-sv-len 20   --out ".sv-harness/small/$CONTIG/caller20" --artifacts none

EXPORT="$PWD/.sv-harness/manta-small/$CONTIG"
target/debug/sv-harness run "${PANEL[@]}" --min-sv-len 20 --export-batches "$EXPORT"
# SCOPE_FASTA is the matching file under .sv-harness/scopes/.
scripts/run-manta.sh "$EXPORT" "$SCOPE_FASTA" 2 2 20
target/debug/sv-harness run "${PANEL[@]}" --min-sv-len 20   --caller vcf --vcf-dir "$EXPORT"   --out ".sv-harness/small/$CONTIG/manta20" --artifacts none
```

For a standalone BAM, `sv-caller call --min-sv-len 20` exposes the same production
setting. Saved small cases can be rerun with `sv-harness replay --min-sv-len 20`;
replay retains the saved matching rules and updates the diagnostic indel minimum.
The cached-BAM performance runner also accepts `--min-sv-len 20`.

## Matching And Diagnostics

The original matcher accepts non-equivalent calls within the absolute breakpoint
tolerance and size error no greater than **max(absolute tolerance, 10% of truth
size)**. Thus the original 10 bp floor is too forgiving for a 20 bp event. This lane
uses a 2 bp tolerance; every selected event is at least 20 bp, so the 10% size term
is at least that floor. Haplotype-equivalent alleles still match. Exact, equivalent,
tolerance and unknown-length matches remain separate; known-length matches and
extras should be read alongside total matches.

Reports now store their full MatchRules. Comparisons reject changed scoring rules
when enforcing a recall gate, with legacy reports defaulting to the original rules.
A diagnostic CIGAR minimum of 20 bp prevents small events from being incorrectly
labeled as having no aligner signal. That diagnostic setting does not alter primary
matching or informative-fragment definitions; comparisons flag diagnostic differences
without pretending the funnel stages are identical.

## Fair Manta Configuration

Manta 1.6.0 normally scores variants of at least 50 bp. The optional fifth runner
argument sets `minScoredVariantSize` to 20 and keeps `minCandidateVariantSize` at 8.
Its depth mode, quality filters and evidence thresholds are otherwise unchanged.
The setting is part of the cache signature, so a VCF from another minimum cannot be
silently reused. The default 50 bp cache signature remains compatible with existing
large-variant results. Use separate export directories for separate lanes.

As in the large lane, these are isolated simulations with no background variants.
Neither clean nulls nor high scored precision establish real-data specificity.

## Earlier Pilot Results

| Metric | Caller at 20 bp | Manta at 20 bp |
|---|---:|---:|
| Primary matches / 480 events | 420 | 323 |
| Length-resolved matches | 419 | 323 |
| Exact / equivalent / position-only | 412 / 7 / 1 | 323 / 0 / 0 |
| Extra event-window calls | 41 | 13 |
| Scored precision | 91.11% | 96.13% |
| Null windows with calls / 480 | 0 | 0 |
| Excluded edge/outside calls | 5 | 0 |

The caller has 211/240 matches on chr19 and 209/240 on chr20, with 16/25 extras.
Manta has 159/240 and 164/240, with 4/9 extras. In that pilot, the caller was
more sensitive on these simulations while Manta was more specific.

Applying that caller's default 50 bp minimum to these same small cases yields
zero length-resolved matches. Its 69 nominal matches are all unknown-length,
position-only insertions; that is not evidence it describes 20–49 bp alleles.
At 20 bp, 419 cases have a resolved allele (87.29% of events), versus Manta's
323 (67.29%). These are exact or haplotype-equivalent matches, not tolerance-only
rescues. Keep this lane separate when interpreting precision or selecting defaults.

The caller's two minimum-size runs use the same frozen binary; all runs share
input selection, seed and strict matching rules. Manta calls are bound to the exact exported alignments. Complete
reports are under `.sv-harness/reports/small-20-49-strict/`; aggregate measurements
are in sensitivity-specificity-results.json. Individual held-out failures were
not inspected or used to select a calling rule.

## Current default after read-balance filtering

The later read-balance caller was measured on the same panels in
`.sv-harness/reports/recovered-round2-small/{chr19,chr20}/precision/`.
It has 211 and 208 primary matches respectively; all 419 are length-resolved
(412 exact, seven equivalent). It has 17 and 29 non-edge event-window extra
calls and no calls in 480 reference-only windows. The combined scored precision
is 419 / (419 + 46), or 90.11%. Manta's unchanged result is 323 resolved matches,
13 extras, and zero calls in 480 null windows, for 96.13% scored precision.
The table above describes an earlier binary, not this current default.

Of the 29 missed chr19 events, 24 first fail at the aligner-signal stage.
This points to missing or misaligned evidence as a development direction; the
funnel identifies where the current diagnostic loses signal, not necessarily the
underlying biological cause. No individual chr20 outcomes were used for tuning.
The current result remains simulated and does not establish real-data precision.

## Development-only mismatch-cluster audit

`research/small_signal_cluster_audit.py` explores whether subthreshold evidence
might activate assembly for the small-event misses. It uses the known event start
and scans a ±75 bp oracle window in each event BAM and its paired null. At each
aligned base it requires primary, nonduplicate reads with MAPQ and base quality at
least 20, and counts distinct fragment names per non-reference position and base.
It verifies BAM checksums against the export manifest. This diagnostic does not
supply truth or read names to the caller.

Among the 24 chr19 cases whose first loss is `no_aligner_signal`, 14 event windows
and one paired null have a non-reference allele supported by at least two fragments;
11 events and no paired nulls have one supported by at least three. Two distinct
alleles each supported by at least two fragments occur in nine events and no nulls.
Across all 240 chr19 event/null pairs, the respective counts are 144/20, 113/0,
and 98/0. These include the 211 already matched events.
These are truth-localized signal counts, not recovered calls or a
production threshold. The simulated nulls lack background SNPs and small indels,
and an actual genome-wide scan would encounter unrelated variation and mapping
artifacts. Before considering an assembly trigger, it needs bounded, quality-aware
reference comparisons, a study of background-variant and real-read specificity,
and a complete caller benchmark including runtime.

For example, with `pysam` installed, reproduce the selected-case audit from the
repository root; `--all-events` additionally audits all evaluated chr19 events:

```bash
python3 research/small_signal_cluster_audit.py \
  --report .sv-harness/reports/recovered-round2-small/chr19/precision/human_g1k_v38_decoy_phix.chr19.1898700184ed.report.json \
  --export .sv-harness/manta-small/chr19 \
  --reference .sv-harness/scopes/human_g1k_v38_decoy_phix.chr19.1898700184ed.fa
```

The audit prints SHA256 hashes of the report, BAM manifest, and scoped reference.
For the numbers above they are `bb7a4ceb6b5a59b5eeee8eb566d1792b4836a192982f45c7ffaca17dccedd581`,
`c997453e02710162b513f4215637fd3d17d6f49028d002c9a33d465e0e53ef61`, and
`ff5667a2869ae8f7d71e5fb86cff02909aee91b041caab23b42ae62394d53e5c`, respectively.
