# Alignment-product guard audit

## Question

Does the `events()` guard in `crates/svx/src/asm.rs` suppress assembled event
candidates in the current chr19 real-data panel? The guard returns no events when
the product of the trimmed haplotype and reference lengths exceeds 6,000,000.

## Method

Added temporary, environment-gated (`SVX_TRACE_ALIGN_CAP`) diagnostics at the
assembled-haplotype and combined-haplotype `events()` call sites. When the same
common-prefix/common-suffix trimming as `events()` left a product above the cap,
the diagnostic printed the locus window start, haplotype index, trimmed lengths,
and product. Built this diagnostic binary in `/tmp/svx-align-cap-target`; no
production behavior changed. Ran one chr19 1 Mb slice first, then the complete
33-slice chr19 panel sequentially with `scripts/real-panel.py --sets 4`.

The instrumentation found zero over-cap haplotypes in the first slice and zero
in all 33 slices. Thus this guard suppressed no assembled event candidate in
this panel. This is a panel-only result; it does not establish that the guard
never triggers elsewhere in chr19 or in other samples.

## Runtime and parity

The diagnostic panel took 79 seconds summed caller time. Per-slice maximum RSS
was at most 78,336 KiB. The initial 1 Mb slice took 3.62 seconds and peaked at
27,068 KiB. The uninstrumented `target/release/svx` was then run over the same 33
slices. Its VCF records matched the diagnostic build exactly in all 33 files.
The diagnostic build SHA256 was
`ff345ae63ea608224fe1c431eb8c82a29e93aa8501309fe4a39b26f2919d697e`; the
pre-instrumentation binary was `target/release/svx`. No automated test suite was
run; exact VCF record parity verifies that the diagnostics-only build preserved
the calls on this panel.

## Accuracy on the same slices

There are 570 truth events. Scores below use the strict Truvari lane and the
location-aware insertion lane from `real-panel.py funnel`; deletion matching is
strict in both lanes.

| Caller | Strict found | Strict FP | Strict recall | Strict precision | Location-aware found | Location-aware FP | Location-aware recall | Location-aware precision |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| svx (diagnostic build) | 121 | 5 | 21.23% | 95.58% | 130 | 4 | 22.81% | 96.46% |
| Manta | 77 | 8 | 13.51% | 90.00% | 104 | 3 | 18.25% | 96.77% |

Manta found 13 strict events that svx did not. Under location-aware matching,
Manta found 32 events that svx did not; svx found 58 that Manta did not. These
are truth-event differences from the same 33 slices.

The svx funnel for this run was: none 176, filtered LowSupport 163, OneEnd 47,
NoAllele 29, filtered Unbridged 9, insertion location-only 9, wrong type 7,
filtered Small 5, wrong length 3, and filtered LowAlleleFraction 1. None of
these losses came from the alignment-product guard, which did not trigger.

## Artifacts

Calls, per-slice logs, and the funnel are under
`.sv-harness/realpanel/calls/aligncap/` and
`.sv-harness/realpanel/scores/aligncap.chr19.sets4/`. The source instrumentation
was removed after the run; `asm.rs` has no changes from this audit.
