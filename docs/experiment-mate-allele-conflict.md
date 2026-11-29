# Opposite mate haplotype preferences at chr19 candidate SVs

## Question

Does a fragment whose two mates prefer opposite allele groups indicate a
misassembled or ambiguous SV allele? This is a read-pair consistency statistic,
distinct from the aggregate mate-summed likelihood screen in
[experiment-fp-likelihood-debug.md](experiment-fp-likelihood-debug.md): here
each mate is assigned separately, and the statistic is whether their best
event-carrying versus noncarrier choices disagree.

## Method

I used cached chr19 10 kb BAM windows and `SVX_DEBUG` logs from
`/tmp/startdiv-screen/`, matching each log's filename coordinate to the nearest
benchmark FP or TP-base allele. The event-carrying haplotype set used the same
fixed event match as the prior diagnostic: same SV type, within 150 bp, and
size ratio at least 0.75.

Each debug read sequence was matched as a substring against the local BAM. I
discarded a sequence if it matched more than one `(QNAME, mate)` pair, to avoid
assigning repeat-identical sequence to unrelated fragments. For each uniquely
mapped mate, its state was ALT if the highest rounded debug score among
event-carrying haps exceeded the best noncarrier score, REF if the reverse was
true, and uninformative on a tie. A fragment was informative only if both
mates mapped and both had non-tied states. A fragment was discordant if its
mates had opposite states. Logs with more than 400 assembly reads were
excluded because the debug output truncates at 400. This is one frozen
diagnostic statistic; no cutoff was selected.

## Results

| Benchmark group | Loci with informative pairs (uncapped logs) | Informative fragments | Discordant fragments | Discordance rate |
|---|---:|---:|---:|---:|
| FP | 8 | 45 | 2 | 4.4% |
| TP-base controls | 8 | 47 | 0 | 0% |

Each discordant FP fragment was the only discordant pair at its locus: one at
chr19:2,939,200 (DEL 70) and one at chr19:56,744,844 (DEL 183). Each locus had
only three informative fragments total. The median per-locus discordance rate
was zero for both groups. Among the 13 FP and 15 TP events with a matching
debug haplotype, the other 5 FPs and 7 TP controls had no informative paired
fragment after excluding truncated logs; two additional FP logs were
truncated. Most potentially observable mates were ties, had no matching local
debug sequence, or were sequence-ambiguous in the repeat window.

## Decision and limits

Mate disagreement is a plausible precision signal, but this sample is too
sparse to justify a filter or a larger evaluation: two FP fragments drive the
entire difference, and both are in loci with only three informative pairs.
The read evidence is not independent of SVX's per-read haplotype likelihood;
the new statistic only preserves which mate supplied each preference before
fragment aggregation. Debug scores are rounded to one decimal, and substring
matching can reject true mates whose trimmed sequence is shared with another
read. Truncated traces reduce coverage further. A reliable implementation
would need explicit QNAME and mate IDs emitted with full precision in the
debug evidence, plus enough independent pairs at each event. No source change,
threshold sweep, chr20 evaluation, or precision/recall claim was made.

The retained logs were processed sequentially in 1.69 seconds with 31,516 KiB
peak RSS. No whole-chromosome index or new assembly run was needed.
