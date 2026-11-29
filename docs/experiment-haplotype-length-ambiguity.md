# Competing graph haplotypes with different SV lengths

## Hypothesis and prior work

The hypothesis is that a repeat call is unreliable when the local assembly graph
contains a second, distinct haplotype path carrying a different-sized SV at the same
breakpoint. This differs from selected-path complexity, which counts multiple edits on
one carrier haplotype. It also differs from `SIZEQ` (`svx-experiments.md`, 2026-11-07):
SIZEQ synthesizes alleles by adding or removing one to four repeat units and rescoring the
chosen pair against reads. This screen uses only lengths already present on assembled
haplotypes and measures their coexistence; it does not score their read support or
likelihood margin. Earlier multik experiments test stability across k-mer settings, while
this screen is within one cached assembly/run.

The prior exploratory `hap-alternative-sizes` metric counted distinct anchor sizes within
150 bp, but did not require different haplotypes or a biologically meaningful size gap.
Here I froze the equivalence criteria before scoring all chr19 calls:

1. A haplotype in the best-scoring diploid pair carries the target event: same DEL/INS
   type, start within 150 bp, and size ratio at least 0.75.
2. At least one *different haplotype ID* carries a same-type event of at least 50 bp,
   with its start also within 150 bp of the target start.
3. The two path lengths differ by at least 50 bp, the benchmark's SV-size floor. This
   avoids calling one-base assembly jitter a different SV allele.

The 150 bp target-relative window is the existing event-assignment tolerance used in the
prior metric. The 50 bp length difference is fixed by the panel's declared SV cutoff; no
threshold was selected from these results. The test uses no truth labels or truth sizes as
features.

## Chr19 results

I parsed the cached bounded-window logs for all PASS calls from the cached mergedseed
baseline callset. These logs were generated sequentially from indexed 10 kb BAM windows
using the baseline binary with SHA256
`31f7f9a0824f284b711ef16387a3ad1698a8e06166b465b64c0764f116937153`. Parsing all 209
logs took 0.09 seconds and peaked at 30,752 KiB RSS. No caller source was changed.

| Class | Calls | Window with a locus | Selected pair has target-matching hap | Calls with competing length paths |
|---|---:|---:|---:|---:|
| Strict FP | 20 | 19 | 12 | 2 (10.0%) |
| `tp-comp` | 189 | 168 | 107 | 10 (5.3%) |

Among calls with a selected target-matching hap, ambiguity was present in 2/12 FP calls
and 10/107 `tp-comp` calls. Both flagged false calls are repeat deletions with several
alternate graph lengths; however, there are five times as many feature-positive strict
true calls as false calls. The competing paths also appear on true calls, where their
existence alone does not establish that the called length is wrong.

The rate difference is not a useful precision screen: applying the frozen rule as a veto
would remove 2 strict FP calls but also 10 `tp-comp` calls. I therefore did not perform a
truth-level rebench and did not run the chr20 aggregate. No chr20 individual records were
inspected. The evidence does not support developing this feature further without a
separate per-path read-support or likelihood-ratio measure; that would overlap more
directly with the rejected SIZEQ experiment.

## Reproduction and limits

The complete table is `/tmp/hap-length-ambiguity-chr19/rows.tsv`; the parser is
`/tmp/screen-haplotype-length-ambiguity.py`. It reads the existing per-call logs under
`/tmp/hap-complexity-chr19-calls` and pairs call records against cached Truvari
`fp.vcf.gz` and `tp-comp.vcf.gz`. Missing loci, haps, or selected target-matching carrier
paths are recorded as unavailable and retained, not treated as unambiguous evidence.

This is a one-chromosome diagnostic with 20 strict FP calls and limited haplotype
coverage. The observed rates are descriptive; the screen is not an independent
benchmark, a likelihood test, or evidence that an alternate path is supported by
independent molecules. No code change or adoption is recommended.
