# Fragment start diversity screen: retracted

The fragment-start diversity figures previously recorded here were invalid. The
parser used `q[2:-1]` for the `SVX_DEBUG` `read` lines, which dropped the
reference-haplotype likelihood and shifted every haplotype index. It also read
the first record in each local debug VCF as the target, though these outputs
can contain only `<BRK>` records. The original summary table and its decision
are withdrawn. No PASS filter or score based on those measurements was added.

The underlying 10 kb chr19/chr20 debug windows remain in
`/tmp/startdiv-screen/` and `/tmp/startdiv-screen-chr20/`. Re-running a start
diversity analysis would require matching each locus to the benchmark allele
and mapping repeated debug sequences to all possible fragments; the prior
summary is not reproducible as written. The subsequent likelihood diagnostic
is documented in [experiment-fp-likelihood-debug.md](experiment-fp-likelihood-debug.md).
