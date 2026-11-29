# Exact repeat-copy artifact screen

## Candidate class and prior work

I checked whether false calls are overrepresented among alleles whose size is an exact
multiple of a local tandem-repeat period, with at least two copies removed or inserted.
The idea is motivated by the chr19 296 bp deletion at 410,763, an 8-copy deletion of a
37 bp repeat unit near a 37 bp GIAB deletion (`experiment-repeat-size-rescue.md`). That
report is a single motivating locus. The related SIZEQ work already tested synthetic
neighboring repeat-copy alleles and read likelihoods, while multik tested allele
stability across k-mer settings. This screen instead asks whether *exact copy arithmetic
itself* is enriched in the false-call set. It neither changes a genotype nor measures
read support.

## Frozen definition

For every PASS DEL or INS call, I applied a direct transcription of
`crates/svx/src/call.rs::repeat_extent`: period 1–100, widest tandem-repeat extent of at
least two copies containing the breakpoint, with lower periods winning equal-width ties.
For a deletion, both reference breakpoints must have the same selected period, and the
intersection of their extents must contain the entire deleted span. For an insertion,
the breakpoint must be in a selected repeat extent. The allele is an exact multi-copy
call when its absolute SV length is divisible by that period and the quotient is at
least two.

Period-1 runs are reported separately because every integer length is divisible by one;
they cannot by themselves identify a meaningful multi-copy artifact class. The
nontrivial-period criterion (`period >= 2`) is reported as the primary result. The full
span requirement is conservative: it tests copy removal within one same-period array and
excludes events whose breakpoints fall in different repeat contexts.

## Chr19 result

I scored all 209 calls in the cached mergedseed chr19 PASS VCF against the existing
strict benchmark labels. Reference sequence was fetched by indexed, bounded windows
covering each event span plus 5 kb on either side. The scan took 0.23 seconds wall time
and peaked at 31,096 KiB RSS.

| Group | PASS calls | Existing TR annotation | Same-period full-span coverage | Exact multiunit, any period | Exact multiunit, period ≥2 |
|---|---:|---:|---:|---:|---:|
| Strict FP | 20 | 16 | 7 | 5 (25.0%) | 4 (20.0%) |
| `tp-comp` | 189 | 164 | 67 | 31 (16.4%) | 18 (9.5%) |

The signal is not meaningfully enriched among strict FPs: exact multiunit events occur
more often in absolute count among true calls, and the primary nontrivial-period rate is
only 20% in FPs versus 9.5% in `tp-comp`. The screen would flag 18 true calls to flag four
false calls. Period-1 events add one FP and thirteen TPs. The low same-period span
coverage, particularly 7/20 FPs, also limits this conservative definition's scope.

I did not rebench a filtered callset and did not inspect chr20, since chr19 does not show
a useful precision association. The candidate is not a deployable filter or a general
repeat-copy correction rule.

## Reproduction and limits

The per-call table is `/tmp/exact-repeat-copy-chr19/rows.tsv`; the bounded scanner is
`/tmp/screen-exact-repeat-copy.py`. It compares the current cached mergedseed callset's
`fp.vcf.gz` and `tp-comp.vcf.gz` records. The Python routine mirrors the current widest
extent search and records its selected period; it is an analysis helper, not an
independent implementation of the caller. Exact divisibility does not show that reads
support the length, that the called allele is wrong, or that a nearby integer copy count
would be correct. This screen adds no production code.
