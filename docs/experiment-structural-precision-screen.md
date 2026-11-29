# Structural precision screen: deletion depth and assembly consistency

## Scope

Read-only reanalysis of the cached whole-chromosome `unx2-rec` calls and their
GIAB Truvari `tp-comp` / `fp` callsets. This is a screen of an existing caller
version, not a new call run or a production filter. The scored sets contain 189
TP-comp and 20 FP calls on chr19, and 169 TP-comp and 22 FP calls on chr20.
Chr19 was treated as the development slice; chr20 counts below are aggregate
validation. No individual chr20 calls were used to choose the screen.

## Large-deletion depth plus pair support

The earlier real-data notes proposed vetoing deletions of at least 300 bp when
`DEPTHR >= 0.8` and expected-length `PE <= 1`. The cached whole-chromosome
callsets do not reproduce the pilot's chr19 result: this rule vetoes 0/20 chr19
FPs and 0/189 TP-comp calls. On chr20, it vetoes 2/22 FPs and 0/169 TP-comp
calls. That is a possible chr20-specific gain, but no chr19 precision benefit;
therefore it does not validate a portable rule and is not adopted.

## Other evidence-balance screens

For candidates with `SUPPORT + REFR > 0`, I screened low alternate fraction
`SUPPORT / (SUPPORT + REFR)` by variant type. At a development cutoff of 0.30,
the rule removes 3/17 deletion FPs and 7/129 TP-comp deletions on chr19; on
chr20 it removes 1/13 deletion FPs and 8/103 TP-comp deletions. For insertions,
it removes 1/3 chr19 FPs and 0/9 chr20 FPs, while removing 0/60 and 1/66
TP-comp insertions, respectively. The insertion result is too sparse and does
not repeat on chr20. The deletion tradeoff loses true calls on both contigs.

I also screened the ratio of unexplained reads to alternate support and the
ratio of minimum allele bridge support to total support. For example,
`UNEXP/SUPPORT > 1` removes 9 FPs and 37 TP-comp calls among chr19 deletions,
and 7 FPs and 24 TP-comp calls among chr20 deletions. High unexplained support
is therefore enriched among false deletions but is also common in true events.
The bridge ratio similarly fails to provide a stable separation across
contigs. Neither supports a simple hard filter.

## Decision

No production change. The existing pilot result for depth plus pair evidence
does not transfer to the broader chr19 cached slice. Reference balance and
assembly consistency offer precision tradeoffs, but they remove true events on
both slices or rely on too few false insertion calls. A better next step would
measure per-fragment allele compatibility and whether the same fragment is
counted as both alternate and reference evidence; the aggregate VCF fields
cannot establish that distinction.

## Reproduction

Inputs: `.sv-harness/realpanel/whole/eval-unx2-rec-chr19/bench/{tp-comp,fp}.vcf.gz`
and the equivalent chr20 files. `SUPPORT`, `REFR`, `PE`, `DEPTHR`, `UNEXP`,
`BRIDGE`, and `SVLEN` were parsed from the benchmark call records. The rule
counts above are candidate-level TP-comp and FP counts; they are not
location-aware scores, and this screen does not report Manta comparison or
Manta-only truth events.
