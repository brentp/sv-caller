# Assembly with the longest supported context

The additional assembly pass follows the longest k-mer context with supported
extensions at each step, falling back to shorter contexts only when no longer
one has support. Independent fixed-k graphs remain in the candidate set. This
helps a walk cross a repeat using a long context while continuing through thinner
coverage using a shorter one. It uses the existing local and ambiguous-read tiers,
contig budgets and downstream read-to-allele validation; it does not add a global
read store or treat assembly sequence as independent fragment support.

The default enables this pass. `--fixed-k-only` selects the previous behavior;
`--multi-context` explicitly enables it. Both caller and harness expose these
switches. Reports and saved cases record `asm_multi_context`, and replay restores
it. A legacy saved case without that field replays with fixed-k assembly, preserving
its original semantics rather than silently adopting the new default.

## Resource limits and remaining ambiguity

The pass sorts and deduplicates positive k sizes, ignores k exceeding the contig
length limit, and limits total contig length. Before building any of its count
maps, it checks that the sum of all per-k input read windows is at most 2,000,000.
An overflow or exceeded budget skips the additional pass, preserving ordinary
assembly. The cap bounds count-map observations, not total process memory: retained
reads, fixed-k graphs, reference, alignment state and other active loci remain.
The simultaneous maps cost more memory than processing each k independently.

Graph counts remain read-occurrence counts, not independent-fragment counts.
Long contexts do not resolve repeats longer than available reads; a walk can
also encounter an ambiguous branch without a detected loop. The optional
`--reject-looped-contigs` precision profile rejects detected loops at a sensitivity
cost. Exact-sized allele confidence still requires downstream read evidence.

## Simulated accuracy

The development and aggregate-only validation panels contain 988 chr19 and 802
chr20 events of at least 50 bp, each with a paired null. Scoring rules and
informative-fragment definitions remain fixed.

| Setting | chr19 primary / resolved / extras | chr20 primary / resolved / extras |
|---|---:|---:|
| Previous fixed-k default | 580 / 518 / 204 | 481 / 444 / 181 |
| Add longest-context pass | 622 / 564 / 206 | 529 / 497 / 185 |
| Add pass and reject loops | 612 / 548 / 180 | 520 / 487 / 154 |

The additional pass has 49 new resolved chr19 events and loses three old resolved
ones. Of the gains, 34 are annotated tandem repeats; 48 are insertions, mainly
50–999 bp, including two 1–5 kb insertions. The three resolved losses are insertions
with interspersed-repeat annotation. This is an allele-resolution improvement:
combined length-unknown matches decrease from 99 to 90, exact matches increase
from 931 to 1,025, and resolved matches increase from 962 to 1,061. Primary matches
increase from 1,061 to 1,151 and extras from 385 to 391. Scored precision changes
from 73.37% to 74.64%. Loop rejection yields 1,132 primary / 1,035 resolved,
334 extras and 77.22% precision. Manta has 538 primary / 484 resolved, 94 extras
and 85.13% scored precision. Neither profile meets Manta's precision yet. The added-pass default retains
509/538 Manta primary matches and 474/484 with resolved length, compared with
504/538 and 469/484 for the previous caller.

All three caller settings have zero calls in the 1,790 null windows. Excluded
edge/outside calls are 254 for the original, 256 with the added pass, and 260
with loop rejection. These clean simulations do not estimate whole-genome
specificity, and per-case insertions have much less competing repeat evidence
than a real sample.

The 20–49 bp panels gain six chr19 and five chr20 resolved matches while retaining
all 419 previous resolved matches. Combined resolved matches are 430/480 and
extras increase from 46 to 49, with 0/480 null calls and five excluded edge calls.
On chr19 with synthetic heterozygous SNP rate 0.001, resolved matches increase
from 204 to 211, retaining all old matches, while extras increase from 26 to 28;
nulls remain 0/240. Manta on that same SNP profile has 160 resolved and four extras.
The SNP model is independent per case and does not represent background indels,
whole-genome phase or real mapping bias.

## Reproducibility and timing

The initial experimental harness SHA256 was
`b4a638fa8d82cbb654b554d1febfd79029644b8e5a04a5f77da80dff308011da`.
Its reports are under `.sv-harness/reports/20261106/{chr19,chr20}/multik`,
`multik-loops` and `multik-small`, and chr19 `multik-small-snp`.
The bounded final CLI was built as harness SHA256
`f32b5204daba93250e3abff7c8f93b0381f8c3decd9c31c4142867ce42a8dceb` and
caller SHA256 `b06a694015272f5796033f1050cae589ba561b6d634f9d89d0dd3d4c58aae9f9`.
Final direct validation is recorded separately under `final-multik`,
`final-multik-small` and `final-fixed-small`. Both full large-event call lists
are identical to the initial experimental implementation. The fixed-k switch
reproduces the old chr19 small-panel score and every old chr20 large-panel match
and extra-call outcome (`chr20/final-fixed`). Do not substitute an unrelated
seed-enrichment executable. Checksummed aggregate results and inputs are in
[multi-context-results.json](multi-context-results.json).

A sequential two-worker cached-BAM timing sample used the same final caller binary
with fixed-k and multi-context switches. The sample is 190/1,976 chr19 event/null
windows selected by SHA256(case ID) modulo 10 == 0, for timing only; no accuracy
panel was removed or redefined. It verifies every BAM hash. Fixed-k versus added
pass measured 22.57 versus 32.76 child CPU seconds (+45.2%), 11.56 versus 16.65
wall seconds, and maximum child RSS 151,944 versus 236,208 KiB. One machine/sample
is not a whole-genome performance estimate. The source export manifest hash is
`b4aed8d83ee9c78007474a2e65a7fc3ef83f07af40d9f5618c48d733414edb8e`;
the timing subset manifest hash is
`426456555c11b817a09a8949143348094ba03b171434fab931f83f280a2e6d19`.
Benchmark JSONs are under `.sv-harness/benchmarks/20261106/{fixed,multi}`.
