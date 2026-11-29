# Fixed-graph fragment resampling for allele stability

## Prior experiments and distinct question

This checkout already contains several related experiments:

- [experiment-holdout.md](experiment-holdout.md) partitions fragments into two
  reciprocal halves, rebuilds candidates from each training fold, and evaluates the
  selected event on excluded fragments. It measures replication plus candidate
  discovery under half depth.
- [experiment-graphstab.md](experiment-graphstab.md) and
  [experiment-multik.md](experiment-multik.md) perturb graph construction/counting or
  k and compare selected graph events. Their panels show recall costs from graph
  instability.
- [experiment-fragment-start-diversity.md](experiment-fragment-start-diversity.md)
  measures start-position diversity among locally favored reads. Its reported
  chr19/chr20 result is currently under review because a genotype-index parsing issue
  was reported; it is not used as evidence here.

The distinct question tested here is narrower: **conditional on the complete graph
and candidate haplotypes already found from all reads, does resampling whole supporting
fragments change the best diploid pair or remove a called event?** This separates
finite-fragment sensitivity of the likelihood competition from graph disconnection
under half-depth assembly. It is a stability diagnostic, not an independent validation
test: the candidate set was discovered from the same full data, and systematic
alignment or repeat errors can remain stable under resampling.

## Small chr19 pilot

I used the existing release `svx` binary with `SVX_DEBUG` on three 10 kb indexed BAM
slices from `.sv-harness/realpanel/whole/chr19.bam`, with the standard HG002 insert
model and `--no-repeat-event-compose`. No truth was passed to the caller. Two events
are strict false positives in the cached whole-chr19 raw bench; one is a strict
TP-comp control. The false insertion was `Unbridged` in its 10 kb sliced call, but the
existing full-chr19 baseline call is PASS and the local debug graph contained the same
125 bp insertion candidate. The TP deletion remained PASS in its sliced run.

The debug output prints every per-read haplotype likelihood for these three loci
(137, 175 and 156 rows, below the logger's 400-row cap). I recomputed all diploid pair
scores from those rounded likelihood vectors and recovered the caller's best pair at
each locus. The alternative-minus-reference margins differed from the caller's full
precision scores by at most 0.3 log-likelihood units.

For fragment grouping, I matched each logged read sequence (or reverse complement or
substring) to BAM reads only when it mapped to one unique QNAME. Ambiguous rows were
excluded. Then I resampled the mapped QNAME groups with replacement at the mapped
fragment count for 1,000 replicates, kept the complete haplotype set fixed, and
recomputed the diploid likelihood pair using the caller's mixture model and haplotype
prior. I also removed each mapped fragment once in turn. This analysis was run from a
temporary script under `/tmp`; it did not modify caller code or repo files other than
this report.

| Chr19 event | Bench class | Full-data pair | ALT-vs-0/0 margin | Rows mapped to unique QNAMEs | Mapped fragment groups | Bootstrap selects event | Leave-one-fragment-out switches |
|---|---|---:|---:|---:|---:|---:|---:|
| 30462795 DEL 157 bp | strict FP | 0/1 | +135.3 | 101/137 | 74 | 1000/1000 | 0/74 |
| 544912 INS 125 bp | strict FP | 4/4 | +324.8 | 134/175 | 90 | 1000/1000 | 0/90 |
| 1612568 DEL 356 bp | strict TP-comp | 0/1 | +50.1 | 120/156 | 84 | 910/1000 | 0/84 |

The fixed-graph stability signal does not separate these false calls from the true
control. Both FPs are more stable than the TP in this pilot. This is consistent with
their being systematic repeat or mapping errors rather than chance support, and gives
no basis for a stability veto. The exact local debug results and small BAM slices are
under `/tmp/resample19-*`; they are scratch artifacts, not benchmark inputs.

## Limits and decision

This pilot is deliberately small and post-selection. The bootstrap holds the graph,
haplotypes and event definitions fixed; it cannot detect a candidate that would vanish
when its supporting reads are used to assemble the graph. Conversely, an event may
survive because all resamples share the same mapping bias or repetitive sequence. The
bootstrap uses only uniquely mappable debug-sequence-to-QNAME assignments, omitting
about 20–26% of printed likelihood rows as ambiguous. Full-read scoring reproduces
the caller-selected pair, and the mapped subset selects the same pair, but the pilot
does not establish calibration or panel-wide precision.

**Do not adopt as a filter.** A broader evaluation would need more chr19 FPs and
matched TP controls, score-concordance checks for every locus, and a fixed protocol
before any held-out aggregate evaluation. Since the first FP controls are perfectly
stable under both resampling and one-fragment deletion, this method is unlikely to
remove the systematic error class that matters most. No chr20 individual calls were
examined, no chr20 tuning was performed, and no production code or threshold changed.
