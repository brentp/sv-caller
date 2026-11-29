# Guarded repeat event composition

The experimental `svx` composition rule now has a conservative guard and is opt-in
through `--repeat-event-compose`; the default leaves same-sign events separate. A pair
composes only when both events have the same canonicalized repeat motif and one shared
`repeat_extent` interval contains the full span from the first event start through the
second event end. The motif is sampled at each event start, not at the repeat-extent
start, because the extent detector can bridge nearby arrays with different motifs.
Ambiguous reference bases fail the motif check. Motif extraction uses left context when
the full period would extend beyond the reference window.

Synthetic tests cover a shared repeat allele, adjacent arrays with different motifs, an
event crossing a repeat boundary, a nonrepeat pair, and motif extraction at the right edge
of a sequence. `cargo test -p svx` passed (23 tests).

The chr19 motivating pair at 30,462,795 and 30,462,987 does not pass this guard. With
`max_period=100`, the detected extents are 30,462,656–30,462,912 and
30,462,910–30,463,143, with only a 2 bp shared interval. The first deletion extends to
30,462,952, beyond its detected extent; the anchor motifs also differ. Thus the guard
rejects composing the two calls. This is a deliberate false negative for the one known
diagnostic example, pending stronger evidence that the compound event belongs to one
repeat allele.

## Whole-chr19 evaluation

Built with one job into `/tmp/svx-precision-build` and evaluated once on the cached whole-
chr19 BAM. Binary SHA-256:
`f6c7b5a0316ed0848cde8d29ac3dd5f8608deabde06057d12e6301574937528f`.

The caller took 125.43 s wall time and peaked at 567,264 KiB RSS, with no swaps. It emitted
5,292 calls and 2,263 `<BRK>` records; 231 calls passed. Truvari and the location-aware
funnel matched the cached `mergedseed-v1` baseline exactly:

| Metric | Guarded | Cached baseline |
|---|---:|---:|
| Truvari strict TP-base / eligible truth | 205 / 982 | 205 / 982 |
| Strict FP | 20 | 20 |
| Strict precision / recall | 90.43% / 20.88% | 90.43% / 20.88% |
| Funnel strict found / truth | 205 / 986 | 205 / 986 |
| Location-aware truth found / truth | 216 / 986 | 216 / 986 |
| Location-aware FP | 18 | 18 |
| Location-aware precision / recall | 91.39% / 21.91% | 91.39% / 21.91% |

There were no truth-category changes. One filtered deletion pair changed representation:
`DEL -33` at 48,669,198 and `DEL -216` at 48,669,294 became `DEL -249` at 48,669,206.
The composed call remains `LowSupport;Unbridged`; neither representation passed, and no
GIAB SV truth event is present there. On the same slice, Manta finds 28 strict and 69
location-aware events that svx misses, unchanged from the cached baseline.

Reproduction used `CARGO_TARGET_DIR=/tmp/svx-precision-build cargo build --release -p
svx -j 1`, then `svx call ... --repeat-event-compose` on
`.sv-harness/realpanel/whole/chr19.bam`. The output was bgzip-compressed and indexed, then
scored with `scripts/benchmark-real-svs.sh` against the cached chr19 confident BED and
`scripts/sv-funnel.py`. No chr20 evaluation was run. The opt-in path still performs
repeat-extent scans for candidate event pairs; it is disabled by default, so it adds no
default call-path cost. The source diff used for this evaluation is preserved in
[`experiment-repeat-composition/guarded.patch`](experiment-repeat-composition/guarded.patch).
