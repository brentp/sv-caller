# Indel-aware robustness checkpoint

Goal: at least 74% recall and 87% precision under sequencing errors and background
SNPs/indels. This target is not achieved yet. Preserve partial improvements and
explore their causes rather than discard a useful specificity/recall tradeoff.

All patches apply independently to **f504069** (`git apply --check` verified).
The default caller is unchanged by this checkpoint. The background-indel simulator
is already committed as e0c05cb. Do not apply overlapping patches blindly: 01 and 05
both change assembly; rebase their small integration hunks when combining them.

| Patch | Research path | Evidence and next step |
|---|---|---|
| 01 | No-SV haplotype preserving background variants | Initial chr19 precision 54.05%→67.86%, matches 20→19, nulls 1→0. Retain this specificity gain; investigate the lost true deletion. Capped-resource revalidation pending. |
| 02 | Gapped whole-fragment placement with actual reference spans | Chr19 precision 54.05%→57.14%, matches unchanged; chr20 unchanged. Full recomputation fixes unsafe cache assumptions. Explore interaction and cost. |
| 03 | One-short-indel anchored read fit | Separate substitution/gap treatment, fixed right anchor and overhang checks. Standalone stress20 is unchanged: 8 matches, 1 event extra, 1 null, 80% precision. Preserve for further mechanism tests. |
| 04 | Distinguish reference-compatible clips from unplaced clips | Actual caller-routing regression passes. Chr19 stress40 metrics unchanged, so this alone does not explain the scattered unknown-insertion extras. Preserve for broader validation and ambiguity modeling. |
| 05 | Conservative short-kmer substitution correction for assembly copies | 163 caller unit tests + 4 integration tests pass. No panel evaluation yet. Preserve supported SNP haplotypes; keep original reads for all scoring. |

Combined 01+02+03 (capped, release build): chr19 18/40 matches, 9 event extras,
0 null extras, precision 66.67%, wall 291 s. This is useful interaction evidence:
relaxing read placement can change allele choice and lose recall even when the
specificity gain survives. Follow up on allele ordering and model consistency.

See [the iteration log](../robustness-iterations.md) for assumptions and failure
patterns, and [the generalization study](../generalization-study.md) for fixed
baseline panels, Manta comparisons and simulation limits.

## Reproduce

Apply one patch to the base, build in this checkout's own target directory with
`CXX=clang++-18 CC=clang-18 cargo build --release -p sv-harness --bins`, then run:

```bash
scripts/eval-robustness.sh target/release/sv-harness /tmp/unique-result chr19 /path/to/GRCh38.fasta
```

The script uses the fixed seed-7 40-event GIAB subset plus paired nulls, 0.005 base
substitution error, 0.001 heterozygous SNP rate and 0.0002 background-indel rate.
It serializes runs, uses two threads, caps virtual memory at 3 GB and refuses to
silently reuse a report directory. Chr20 validation is aggregate-only. Reports and
binary hashes should accompany every comparison; count Manta-only matches too.
Use small panels to explore mechanisms, then broaden before claiming the target.


The matched chr20 Manta comparator has 11/40 matches, 1 event extra, no null calls
and 91.67% precision. One event is Manta-only versus our saved baseline. Full
aggregate results, binary hashes, profiles and selected-event checksums are in
[results.json](results.json). The capped background-comparison validations still
running at this checkpoint will be appended to that ledger when complete.
