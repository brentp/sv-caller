# Exact-equivalent event-placement audit

## Question and scope

An assembled haplotype can have several exact-equivalent insertion or deletion
representations inside a repeat. `events()` keeps one affine-alignment traceback;
the resulting `Ev.hs/he` coordinates determine which reads cross the event and
which bases are checked for bridge coverage. This audit asked whether another
representation of the *same assembled haplotype* could change read support enough
to clear an existing filter.

The chr19 real-data panel has 570 truth events. From the 33 `--sets 4` slices,
Manta found 13 events that svx missed under strict matching and 32 under
location-aware insertion matching. The location-aware set contains 27 distinct
truth positions. The diagnostic also sampled 10 strict svx TP positions and all
5 available svx FP positions as controls.

## Diagnostic method

Temporary environment-gated instrumentation in `crates/svx/src/asm.rs` enumerated
exact shifts for isolated indels only. Each shift preserves the same spelled
haplotype: a deletion moves across equal reference bases; an insertion moves by
one base while rotating its inserted sequence when the adjacent reference base
matches its terminal base. The diagnostic capped shifts at 200 bases in either
direction and only logged events within 150 bp of a target position. For each
representation it recalculated alternate support, reference support rows,
alternate fraction, and bridge coverage using the caller's existing read
placements and likelihood decisions. Alternate support follows production's
distinct-fragment count; reference support follows production's read-row count.
No thresholds or production selection rules were changed.

Ran one sequential 33-slice chr19 pass for all targets and controls. It logged
544 equivalent placements in 15 slices, took 70 seconds of summed caller time,
and peaked at 78,312 KiB RSS. The diagnostic build's call records matched the
cached baseline exactly in all 33 VCFs. No automated tests were run; exact VCF
parity checked that this instrumentation-only run did not change calls.

## Results

No exact-equivalent placement cleared every existing blocker on the Manta-only
candidate calls. The main examples were:

| Truth position | Assembled event | Existing filter | Equivalent placements | Support / reference rows | Allele fraction | Bridge |
|---:|---|---|---:|---:|---:|---:|
| 3,444,079 | DEL142 at 3,444,109 | LowAlleleFraction | 31, 3,444,079–3,444,109 | ALT 8–9 / REF 29–33 | 0.205–0.237 | 18 |
| 6,987,452 | DEL329 at 6,987,454 | LowAlleleFraction | 3, 6,987,452–6,987,454 | ALT 5 / REF 21 | 0.192 | 3 |
| 33,458,800 | INS158 | Unbridged | 11, 33,458,800–33,458,810 | ALT 36–41 / REF 0 | 1.000 | 2 |
| 41,510,088 | INS455 | LowSupport; Unbridged | 1 | ALT 0 / REF 0 | 0.000 | 2 |
| 43,798,137 | INS100 | LowSupport; LowAlleleFraction | 22, 43,798,137–43,798,158 | ALT 0 / REF 4–5 | 0.000 | 9 |
| 48,342,289 | DEL53 at 48,342,356 | LowSupport | 68, 48,342,289–48,342,356 | ALT 3–4 / REF 6–7 | 0.300–0.364 | 5–6 |
| 50,184,647 | INS74 at 50,184,655 | Unbridged | 9, 50,184,647–50,184,655 | ALT 7–9 / REF 0 | 1.000 | 0 |
| 55,998,708 | INS60 | LowSupport; Unbridged | 2 | ALT 3 / REF 4 | 0.429 | 1 |

The DEL142 example initially looked like a possible rescue when reference reads
were incorrectly deduplicated in the first diagnostic pass. Production counts
reference rows, not distinct fragments. Recomputing that way gives a maximum
allele fraction of 0.237, below the existing 0.25 cutoff, so none of its 31
placements passes. The correction was verified in a targeted rerun and the
whole-panel run.

The DEL53's maximum alternate support remains 4, below its support filter. The
INS74's alternate support rises from 7 to 9 at two left-shifted placements, but
bridge coverage remains zero. Other Unbridged candidates remain below their
bridge requirement, and the remaining LowSupport candidates stay below support.
Some TP and FP controls also changed support or bridge across equivalent
positions; they retained their original call status or unrelated filters.
Fifteen of the 27 unique Manta-only locations had no emitted assembled event
within 150 bp, so a post-assembly equivalent-placement pass would not address
those proposal misses.

For context, the same chr19 panel scores 121 strict / 130 location-aware events
for svx (5 / 4 FP; 95.58% / 96.46% precision), and 77 strict / 104
location-aware events for Manta (8 / 3 FP; 90.00% / 96.77% precision). Manta-only
counts are 13 strict and 32 location-aware. The diagnostic did not change those
scores, as its VCFs were record-identical to baseline.

## Decision and artifacts

Do not adopt an equivalent-placement selection rule from this result: in the
tested Manta-only chr19 calls, shifts changed some support values but cleared no
blocking filter. This was a diagnostic experiment, not a full benchmark of a
production candidate. No chr20 run was needed. The temporary instrumentation
was removed; `crates/svx/src/asm.rs` is unchanged by this audit.

Calls and logs are under `.sv-harness/realpanel/calls/eqdiag4/`; the matching
baseline calls are under `.sv-harness/realpanel/calls/aligncap/`. The earlier
first-pass reference-fragment deduplication traces are in `eqdiag3/` and should
not be used for allele-fraction conclusions.

### Recreating the temporary trace

The diagnostic helper was intentionally not retained in production. Its shift
rules were:

```text
DEL left:  ref[rs-1] == ref[re-1]; move rs,re,hs,he left by one
DEL right: ref[rs]   == ref[re];   move rs,re,hs,he right by one
INS left:  alt[-1] == ref[rs-1]; rotate last ALT base to front, move boundary left
INS right: alt[0]  == ref[re];   rotate first ALT base to back, move boundary right
```

Each direction was capped at 200 shifts. For every placement the trace used the
same `with > without + 1` haplotype preference and junction-crossing predicate
as production, distinct fragment IDs for ALT support, read-row counts for REF
support, and the existing bridge-coverage calculation at the shifted `hs/he`.
