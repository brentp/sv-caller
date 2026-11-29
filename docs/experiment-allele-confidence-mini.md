# Separate sv-caller diagnostic: not an svx benchmark

The cached `mergedseed-v1` whole-chromosome calls are from the separate `svx` caller; this diagnostic used `sv-caller` and cannot validate or change svx precision. The cached calls do not contain ALLELE_GQ.
The current VCF writer does. The optional `--require-allele-confidence` filters
otherwise-PASS precise alleles with genotype allele confidence below 20. The diagnostic examined eligible PASS calls with rounded ALLELE_GQ values below 20; none had a value near the rounding boundary. This was an exploratory check, not a newly enabled production filter.

To bound memory and runtime, select the first 12 strict TP-comp and first 12
strict FP positions in the cached chr19 `eval-mergedseed-v1` bench, in VCF
order. Form 4 kb intervals around their positions, fetch reads from the existing
recovered-MQ whole chr19 BAM with `samtools view -b -L`, and index the result.
The selected BED and BAM are `.sv-harness/precision-mini/chr19.bed` and
`chr19.bam`. This is a deliberately balanced diagnostic sample, not a random
sample of all calls. Read and mate availability at the interval edges differs
from whole-contig calling, and the binary under test is the dirty current
checkout, not the cached baseline. Do not extrapolate accuracy from it.

A clean isolated `cargo build --release -p sv-caller --bin sv-caller` with one
build job produced SHA256 `9fec64e803bb84205aceadb5c3a22bed0f33a71742246da81830b376d92b4316`.
The caller used the cached chr19/chr20 reference, library median 380, sigma
164.5686 and read length 151. It emitted 28 PASS calls; the replay changed zero,
with no values rounded to the boundary. Wall time was 170.84 s and peak RSS
656,660 KiB. These are not truth-level precision or recall measurements, and
neither Manta nor the full panel was rebenchmarked. Full-contig testing remains
necessary before considering adoption. Two simultaneous whole-chromosome calls
were terminated by the environment; memory exhaustion was suspected, not
confirmed. A sequential 1 Mb slice was stopped because it was progressing too
slowly for a practical panel, and this smaller diagnostic was used instead.
