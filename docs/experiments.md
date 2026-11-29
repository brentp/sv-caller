# Experiment Log

Each entry states a hypothesis about a class of errors, a general change, and what
happened, including changes that did not help. See the hill-climbing rules in
`CLAUDE.md`. Individual chr20 failures are not inspected.

## Setup

All runs use HG002 v5.0q GRCh38 `stvar` sites inside its benchmark regions, simulated
at 30x, 2x150, insert 350+/-50, with 1/500 base errors, seed 7, and a single-contig
index. There is no background variation, and a contig-limited index removes most
mapping difficulty, so precision here is optimistic.

**Matched** is the primary score: both breakpoints within 10 bp and size error within max(10 bp, 10% of truth size),
or an equivalent haplotype. **Extra** is passing calls that match nothing in event
cases. **Null** is passing calls in reference-only cases.

## Current Result

The selected caller combines local assembly, ordinary context reads, contig-tail
placement and realignment, fragment-connected regions, independent support on
unresolved clip flanks, and sequence-supported junction confidence. The configured
minimum remains 50 bp by default. A separate, explicitly configured 20–49 bp lane is
now available; its results and stricter matching rules are in small-variants.md.

| Panel | Measure | chr19 (development) | chr20 (held out) |
|---|---|---|---|
| Clean, all events | Recall | 730 of 988 (73.89%) | 615 of 802 (76.68%) |
| | Known length | 705 | 590 |
| | Extra / null calls | 91 / 0 | 76 / 0 |
| | Precision | 88.92% | 89.00% |
| | Manta recall, precision | 29.45%, 83.38% | 30.80%, 87.28% |
| | Manta-only events | 5 | 2 |
| Stress, 120 events | Recall | 77 (64.17%) | 91 (75.83%) |
| | Known length | 71 | 83 |
| | Extra / null calls | 20 / 0 | 13 / 1 |
| | Precision | 79.38% | 86.67% |
| | Manta recall, precision | 29.17%, 81.40% | 30.00%, 90.00% |
| | Manta-only events | 0 | 0 |
| gnomAD locations, 200 events, stress | Recall | 180 (90.00%) | 173 (86.50%) |
| | Known length | 174 | 167 |
| | Extra / null calls | 14 / 0 | 11 / 0 |
| | Precision | 92.78% | 94.02% |
| | Manta recall, precision | 71.50%, 92.86% | 66.00%, 87.42% |
| | Manta-only events | 16 | 13 |

The stress panel adds 0.005 base errors, 0.001 heterozygous SNPs and 0.0002 small indels, and is closer to real
reads. Panels of 120-200 events are noisy, about +/- 4 points on recall. Precision equals or passes Manta on clean and
gnomAD panels, except a 0.08-point gap on gnomAD chr19, and is 2-3 points short on stress, with more than twice Manta's
recall on GIAB panels. Most Manta-only events on gnomAD are large tandem duplications.

Relative to Milestone 1 (13b4b58), clean primary matches rise from 321 to 730 on chr19 and 267 to 615
on chr20. Extra event calls fall from 257 to 91 and from 201 to 76. Similar results across
contigs are encouraging, but do not establish performance on other samples or real reads. Open
problems and research directions are in [recall-research.md](recall-research.md).

In the specificity iteration before that recruitment, event extras fall 444 -> 364 across both
contigs and scored precision rises 69.35% -> 73.18%. Primary matches fall 1,007 ->
993: 13 net position-only matches and one imprecise known-size match are lost; exact
and haplotype-equivalent matches are retained. Manta still has fewer extras (94)
and higher scored precision (85.13%). Both callers have zero observed calls in the
1,790 null windows. A few lost Manta matches are acceptable for better overall
performance; agreement is a diagnostic, not a veto. Full definitions and excluded
edge/outside call counts are in specificity.md.

The larger assembly search costs time. Per-case intervals in reports are summed
elapsed durations across concurrent workers, not process CPU measurements, and can
include scheduling delays. Use `scripts/benchmark-cached.py` for a direct comparison
with alignment excluded and child process CPU time measured explicitly. Across all 1,976 chr19 event/null
BAMs, sequential four-worker runs measure 37.98 -> 46.22 seconds wall and
149.45 -> 183.02 seconds child CPU for a7 -> a8: about 22% more work. Manta's
report timing covers VCF import/checksum verification, not its separate workflow.

See [manta-comparison.md](manta-comparison.md) for reproducible commands and the gate,
and [benchmark-results.json](benchmark-results.json) for the aggregate measurements.
Full reports, exported BAMs, Manta VCFs and lost-case queues are kept locally under
`.sv-harness/manta/` and `.sv-harness/reports/2026-11-05/`.

## Experiments On chr19

| # | Change | Matched | Extra | Null | Verdict |
|---|---|---|---|---|---|
| - | `naive-cigar`, long CIGAR operations only | 11 | 0 | 0 | Baseline |
| v0 | CIGAR, split, clip and discordant-pair evidence | 85 | 252 | 1 | Kept |
| e1 | Clip realignment, two-sided insertions, left-normalization | 244 | 635 | 1 | Kept |
| e2 | Pair attachment allows for overrun; merge PE into precise calls | 245 | 604 | 1 | Kept |
| e3 | Merge same-type candidates at one locus | 231 | 402 | 1 | Kept, later fixed by e6 |
| e4 | WFA scoring, using a free text start | 83 | 186 | 1 | Invalid: library bug |
| e5 | Rank clip placements by mismatches, then distance | 232 | 401 | 1 | Kept |
| e6 | Whole-read ungapped fit to each allele | 230 | 242 | 1 | Kept |
| e7 | Opposing clips within a read length; leftmost placement | 318 | 290 | 1 | Kept |
| e8 | Merge insertions across a repetitive span | 318 | 259 | 1 | Kept |
| e10 | Do not build alleles over 100 kb from duplications | 321 | 257 | 1 | Kept |
| e9 | WFA: alt beats reference by a margin | 288 | 417 | 1 | Rejected |
| e11 | WFA: near-perfect fit and beats reference | 317 | 269 | 1 | Not adopted |

### v0: All Four Evidence Types

CIGAR-only recall was 1.1%, so Milestone 1 starts from all four. Clips reach far more
informative fragments than anything else: 17.3%, against 2.4% for splits, 2.1% for
pairs, and 0.1% for CIGAR indels.

### e1: Interpreting Clips

Most events had clip piles and no call. Clips whose bases match nearby reference
become junctions, and opposing clips with non-reference bases become insertions.
Recall nearly tripled and nothing was lost, but extra calls rose by 383: a VNTR
insertion scatters clip piles across the repeat, and each became a call.

### e2: Pair Attachment

Precise calls often had a duplicate PE-only call beside them. An aligner extends a read
past a junction before clipping, which pushed pairs outside the attachment limit.

### e3: One Event, One Call

Merging removed 202 extra calls but lost 15 matches, because the most-supported
placement was often not the right one. Those losses showed two same-size placements
12-25 bp apart, with no way to choose. That led to e6.

### e4, e9, e11: WFA Allele Scoring

The idea is to align reads to a generated alternate contig and to the reference.

- **e4** collapsed to 83 matches. A hand-worked test found the cause: `wfa2lib-rs` stored
  `text_begin_free` but never applied it. This is not a result about the method.
- **e9**, with the free start fixed, is a worse filter than e6: 288 matches and 417 extra
  calls. "Better than the reference" is too weak, because a shifted wrong allele also
  explains a clip. It did gain 9 events that e6 misses.
- **e11** adds e6's strictness, and nearly ties e6 with 317 matches and 269 extra calls. It
  gains nothing, and costs about 30% more caller time.

The WFA path remains available through `Config::score_alleles`, off by default. It may
still help where gaps matter, such as placing clips in imperfect repeats. It needs a
local `wfa2lib-rs` with the free-start fix.

### e5: Placement Ranking

Barely changed anything. Placement within `realign` is not the main problem.

### e6: Whole-Read Fit

A clipped read's aligned part fixes its diagonal, so no alignment is needed: on the
right allele the whole read, clip included, matches apart from sequencing errors. This
removed 159 extra calls, with recall about flat: it gained 11 events, including some of
e3's losses, and lost 13.

### e7: Opposing Clips

The largest class of misses had opposing clips, but more than 30 bp apart. An aligner
extends each flank into the insert while bases happen to match, so the distance scales
with local homology. A read length bounds it. This gained 106 events and lost 18.

Some of the 18 are placement: leftmost can be too far left when a flank overextended
through a mismatch.

### e8: Repeat-Aware Merging

A first version walked outward from a candidate, and never fired: real VNTRs are too
imperfect, and it broke them into pieces. A test of the whole span between candidates
at an identity of 0.75 also had no effect. The motivating repeat scored 0.60, and
ordinary sequence about 0.3, so 0.5 was used. That removed 31 extra calls with nothing
lost.

### e10: Allele Size Cap

Reads from an insertion can map to a donor elsewhere on the contig, giving "duplications"
of up to 31 Mb. Building those alleles wasted memory and, under WFA, ran the machine out
of memory. They now carry the `TooLong` filter.

## What Limited Recall Before Assembly

From the chr19 report:

| Outcome | Events | Reading |
|---|---|---|
| `no_aligner_signal` | 211 | Fewer than 2 fragments show any signal at diagnostic thresholds; mostly tandem repeats. Probably needs depth or local assembly, not better clip handling |
| `imprecise` | 206 | Mostly a right-type call beyond 10 bp or the wrong size; mostly in repeats, where position has less meaning. 163 events separate primary and benchmark-like scores |
| `candidate_not_called` | 178 | One-sided clip piles in the cases inspected, which do not establish an insertion; not yet counted across all 178 |
| `not_observed` | 45 | Signal exists, but under extraction thresholds |

## Ideas Not Yet Tried

- Estimate insertion length from pairs: fragments spanning an insertion look short, by
  about its length, for insertions below the fragment size.
- Keep unmapped mates and assemble insertion sequence, to give lengths to the 167
  `lengthunknown` matches. This is Extension B in the implementation plan.
- Use WFA to place clips with gaps in imperfect repeats.
- Require pair support for long junctions, including outward-facing pairs for long
  duplications, in place of the size cap.
- Tiled depth for deletions with no alignment signal, which is Extension C.

## Manta Comparison And Assembly Experiments

All entries use the same sites, simulation profile, seed, aligner settings and match
rules. Individual chr20 failures were not inspected. Kept changes were validated on
chr20; rejected changes were removed from production code.

| # | Change relative to preceding experiment | Matched chr19 | Extra | Null | Manta matches missed | Decision |
|---|---|---|---|---|---|---|
| base | Committed caller | 321 | 257 | 1 | — | Baseline |
| a1 | Retain small alignment disagreements; assemble signal and rescued mates | 417 | 245 | 1 | 49 | Kept |
| a2 | Include ordinary reads near signal to reach unique flanks | 507 | 259 | 1 | 29 | Kept |
| a3 | Group nearby signal over a median fragment, rather than half a read | 515 | 259 | 1 | 24 | Kept |
| a4 | Place unanchored contig tails and join opposing insertion tails | 529 | 248 | 1 | 19 | Kept |
| a5 | Extend k-mer range from 31–91 to 31–131 | 543 | 246 | 1 | 19 | Kept |
| a6 | Raise contigs per k-mer size from 3 to 12 (based on a5) | 518 | 321 | 1 | 26 | Rejected |
| a7 | Account for removed/duplicated reference between opposing clips (based on a5) | 544 | 247 | 1 | 19 | Kept |
| a8 | Connect assembly regions with discordant pairs (based on a7) | 551 | 236 | 1 | 20 | Selected |
| a9 | Strict WFA fallback for directly supported candidates with weak ungapped fit (based on a8) | 551 | 238 | 1 | 20 | Rejected |

### Recoverable signal

A common Manta-only deletion class had only short clips, small wrong CIGAR gaps and
several mismatches in ordinary-looking reads. Retaining those reads and locally
assembling their bases recovers an allele even when no read individually describes
the SV. Nearby ordinary reads extend those contigs out of repeats. Every proposed
allele still needs the existing whole-read support test; truth is never passed to
assembly or production calling.

One-sided contigs can run beyond the local reference alignment. Their tails can
place a distant junction, or opposing novel tails can overlap to resolve an insertion.
Larger k-mers resolve repeats that shorter graphs collapse; a deterministic fixture
with a repeated 100-base unit demonstrates that class. At 30x, the largest k-mers
also have less coverage, so shorter sizes remain in the search.

The clip fix treats the joined payload as replacing the interval between its two
anchors. Separated anchors remove reference bases, while overlapping anchors duplicate
them. The previous length calculation ignored that span. Resolved insertion VCF
records now preserve removed reference bases and report the net SVLEN. Assembly
support has its own INFO field, and clip observations are combined into one CL field.

### Additional experiments

More graph paths (a6) produced more short, incorrect insertion sequences. It gained
12 primary matches but lost 37 and added 75 extras relative to a5. More candidates
without better path validation is not a solution to repeat-copy collapse.

Pair-linked regions (a8) gained 9 matches and lost 2 relative to a7 on chr19, removed
11 extras, and lost one Manta match. On chr20 they gained 6 matches with no primary
losses and removed 9 extras. This is retained for better overall performance. The
larger region can displace a good local contig; both the two development losses and
the one lost Manta match remain visible. Runtime is being measured on cached BAMs
because the first a8 run overlapped several other CPU-intensive workflows. The
cached-BAM comparison measures about 22% more CPU time, a tradeoff accepted for
13 net matches gained and 20 extras removed across the two contigs.

The WFA fallback (a9) kept the same strict fit/error budget and reference preference.
A fixture showed it can recover reads with a displaced alignment diagonal, but the
chr19 panel gained no primary or benchmark-like matches and added two extras. It was
removed. The selected a8 configuration does not include that fallback.

### Remaining Manta-only misses

There are 20 on chr19: 18 imprecise calls, one filtered match and one event without a
called candidate. They comprise 16 insertions and four deletions; most inspected
insertion misses are in tandem repeats. Some have accurate breakpoints but a shorter
assembled insertion, consistent with lost repeat copies or a recombinant graph path.
Nine of the 20 are counted by Manta through a position-only, unknown-length match.
That scoring asymmetry is reported, not used as a reason to erase our lengths.

On chr20, aggregate-only comparison finds 13 misses: 11 imprecise, one filtered,
and one wrong-type call. The next justified work is to
validate repeat traversals with read threading and fragment consistency, and expose
length uncertainty when reads truly cannot resolve copy count. Simply increasing
paths or promoting short assemblies to confident lengths has not worked.

### Harness verification

The comparison reports all baseline matches retained, resolved matches retained with
length, benchmark-like retention and missed outcomes. It can write the full lost-case
queue and fail a requested recall threshold. Missing/failed cases cannot disappear
from its denominator, and incompatible panels cannot pass the gate.

Exported BAM digests and successful-batch stamps bind imported calls to the exact
alignments. Both chromosome panels were re-exported and Manta rerun; subsequent runs
reused all 18 chr19 and 30 chr20 batches in about one second per contig. A forced
runner failure produced a nonzero exit and no success stamp. Workspace tests,
no-default-feature harness tests, formatting, clippy and bcftools VCF parsing pass.

## Exact-Reference Contig Shortcut (Not Retained)

An exactly reference-matching contig cannot contain an event or unaligned tail, so
skipping its WFA alignment is semantically safe. All 1,976 chr19 and 1,604 chr20
cached-BAM output VCFs remained byte-identical for both implementations tested.
However, the search itself did not demonstrate a reliable speed improvement:

| Four-worker cached run | chr19 child CPU s | chr20 child CPU s |
|---|---|---|
| a8 baseline | 183.02 | 110.01 |
| a8 baseline repeat | 175.27 | 126.15 |
| Naive byte-window scan | 161.56 | 122.43 |
| Optimized substring search | 190.97 | 135.04 |

These are single runs. The first development-only improvement did not hold on
chr20, and the second implementation was slower on both in this measurement.
Neither shortcut nor the additional direct dependency is retained. A baseline
repeat is recorded in the machine-readable results to expose run-to-run variation.

## a10: Enforce The Configured Minimum On Net Event Size

Assembly tail joining can propose a short replacement even though discovery requires
SVs of at least 50 bases. Apply the same configured minimum after allele selection,
using the net length change: a 100-base reference span replaced by one base is a
99-base deletion, not a 100-base deletion. Unknown insertion lengths remain unknown.
Candidates failing this contract retain a `SmallEvent` filter for inspection.

The default panel loses no primary, length-resolved or benchmark-like matches on
either contig. Extra event calls fall from 236 to 234 on chr19 and 211 to 210 on
chr20; null calls remain 1 and 0. This is a caller-contract fix, not a threshold
chosen to flip those cases. The boundary fixture uses a non-default 100-base minimum
and checks both sides of the boundary, replacement alleles and unknown lengths.
No speed improvement is claimed; this adds no read scan or alignment pass.

## VCF Deletion Replacement Alleles

The internal caller can represent a deletion that also inserts a shorter sequence.
The writer previously emitted every deletion symbolically, dropping that sequence
and reporting the full removed span as SVLEN. Resolved replacements now write the
anchored reference and alternate alleles and report inserted length minus removed
length. Pure deletions keep their compact symbolic representation.

For example, replacing six reference bases with two inserted bases is a net
four-base deletion. Its VCF now reconstructs that same sample haplotype instead of
implying six bases were removed with nothing inserted. The unit fixture verifies
the haplotype and the pure-deletion case.

The truth-scored internal calls and their counts are unchanged. All 43 passing
deletions with nonempty replacement sequence across 39 development/held-out case
VCFs were regenerated; their REF lengths, ALT payloads and net SVLEN values agree
with the internal calls, and every file parses with bcftools. No held-out failure
was used to choose a calling rule. All 139 workspace tests and all-target clippy
checks pass. This corrects exported alleles, not an observed recall increase.

## Independent Support For Unknown-Length Clip Insertions

A position-only insertion had no allele to fit but could pass with one fragment
on each opposing flank. Require the usual fragment minimum independently on each
flank when the sequence is unresolved. A resolvable clip join can still be proposed
from a weaker individual flank because the complete allele must pass whole-read
validation. Skip ineligible opposing clusters before choosing the nearest pair.

Measured against a10: chr19 matches 551 -> 543 and extras 234 -> 215; chr20 matches
456 -> 451 and extras 210 -> 194. All 907 known-length matches across both contigs
are retained. Null calls remain 1/0. Combined scored precision rises from 69.35%
to 70.80%, with 13 fewer net position-only matches and 35 fewer event extras.
The standalone symmetric-support experiment was 543/215 and 450/193; considering
other eligible opposing clusters changes the held-out aggregate by +1 match/+1 extra.

The caller still uses soft clips without SA tags. No match tolerance, null case or
hard event is removed. Details and the Manta comparison are in specificity.md.
Both terminal-seed broadening experiments and an ungapped reference-preference
check were measured and not retained because development results did not improve.

## Keep Pair-Only Hypotheses Without Passing Unresolved Junctions

The remaining null FP was a deletion supported only by a three-fragment discordant
pair cluster. Across the unchanged panels, pair-only imprecise records accounted for
46 scored extras (including that null) and one primary match. Keep these observations
for assembly, attachment and inspection, but require a sequence-supported junction
before assigning PASS. Add an explicit UnresolvedJunction filter rather than erasing
the candidates or requiring a split-read tag.

Against independent clip support, chr19 remains at 543 matches while event extras
fall 215 -> 190 and nulls 1 -> 0. Chr20 changes 451 -> 450 matches and extras
194 -> 174, with nulls still zero. The single lost match was imprecise. Combined
scored precision rises 70.80% -> 73.18%; all exact/equivalent matches are retained.
Against the start of this iteration, event extras fall 444 -> 364 and primary
matches 1,007 -> 993. The tradeoff is 13 net position-only matches and one imprecise
known-size match. This is accepted for improved specificity, not hidden as a gain.

## Explicit Small-Variant And Specificity Reporting Lane

Expose the existing configurable production minimum as --min-sv-len in both CLIs
and replay, retaining the 50 bp default. Load the full catalog down to the selected
minimum instead of silently discarding sub-50 sites before selection. Balance new
20–29/30–39/40–49 bins. Record full MatchRules and reject incompatible scoring when
enforcing a comparison gate; diagnostic indel thresholds can differ without
changing primary matching or informative fragments.

The 20–49 bp pilot uses 240 DEL/INS cases per contig plus nulls, matched at 2 bp
rather than the old 10 bp absolute floor. Manta uses minScoredVariantSize=20 with
its remaining filters unchanged. On the same selected cases, the current caller
with its default 50 bp minimum has no length-resolved matches; setting 20 recovers
419/480 length-resolved events (412 exact, 7 equivalent), plus one position-only
match. Manta recovers 323/480, all exact. Event extras are 41 versus Manta's 13;
scored precision is 91.11% versus 96.13%. Both have zero calls in 480 null windows.
This is a separate exploratory lane, not a change to the established large panel.

Direct fixtures verify 20 bp CIGAR deletions/insertions and a soft-clip-only deletion
without any SA tag, along with zero-minimum rejection and diagnostic/matching
separation. Default callers continue to use 50 bp; replay keeps the saved scoring
rules. Manta cache identity includes the configured reporting minimum, and the
legacy default-50 cache remains reusable. See small-variants.md and the aggregate
sensitivity-specificity-results.json.

## Local Assembly Recruitment, Graph And Read-Validation Experiments

Reread the design/implementation/extraction/classification/support notes and tested
five independent changes with three sub-agents. The current caller already performs
bounded local assembly, contig-to-reference WFA alignment and read-to-allele fits;
corrected stale implementation notes describing assembly as deferred.

From baseline 7e37822 (chr19 543 matches/484 resolved/190 extras), requiring observed
graph edges gave 537/479/197; ranking by edge abundance with node fallback gave
541/482/196; weak-assembly read-placement rescue with a local REF preference check
gave 543/484/198; applying only the reference veto to existing assembled fits gave
543/484/190. None improved development. Context-overlap recruitment gave 544/485/188,
but aggregate-only heldout validation changed chr20 from 450/422/174 to 448/420/175.
Rejected all five patches; production code, thresholds and match rules are unchanged.
All runs retained zero null-window calls. Candidate library tests passed, including
fixtures for low-coverage graph paths, context overlap and ambiguous read support.

See [assembly-iteration.md](assembly-iteration.md) for hypotheses, exact decisions,
validation counts, timing limits and the next proposed branch-selection experiment;
[assembly-iteration-results.json](assembly-iteration-results.json) records report
checksums and aggregate metrics. No production sensitivity/specificity gain is
claimed from this round, and failed development candidates did not drive holdout
failure inspection.

## XA And MAPQ 0 Recruitment, And Choosing Among Alleles

Reads with alternative placements, and MAPQ 0 reads, now join local assembly at loci
they overlap. See [alternative-recruitment.md](alternative-recruitment.md). Recruited
reads never start a locus or count as breakpoint evidence.

From the previous baseline, on chr19 and chr20:

| Configuration | Matched | Length known | Exact | Extra | Out of window |
|---|---|---|---|---|---|
| Previous baseline | 543 / 450 | 484 / 422 | 467 / 407 | 190 / 174 | 225 / 79 |
| Allele choice only | 540 / 441 | 487 / 421 | 470 / 407 | 183 / 171 | 210 / 68 |
| Allele choice, recruitment, both graphs (selected) | 543 / 450 | 496 / 434 | 480 / 418 | 200 / 180 | 198 / 58 |

Null calls stay at 0. Recruitment accounts for the gains in matches, while allele choice
alone costs matches, so neither is justified without the other. Extra calls rise by 16
across both contigs, while out-of-window calls fall by 48. The trade is improved
sequence resolution for lower scored precision (chr19 74.08% to 73.08%, chr20 72.12% to
71.43%); it is not an overall specificity gain.

What was learned on chr19, in order:

- Recruiting into one graph gained 9 exact events but displaced others: 539 matched, 489
  length known, 201 extra. Gains and losses were the same class, the right position with
  the wrong repeat copy count (146 bp called as 50, 461 corrected to 819).
- Reads crossing one junction fit any copy count, so fit alone cannot choose. Assembly errs
  by collapsing copies, so among alleles within 80% of the best support, the one keeping
  the most sequence is now chosen (`allele_support_fraction`).
- Assembling with and without recruited reads keeps both paths, since recruited copies
  from elsewhere can also steer a walk off the local path. That restored 543 matches.
- Rejected: joining insertion tails only when one overlap length fits. It removed the alleles
  behind several exact calls, giving 543 matched and 492 length known against 496.

Some length-unknown matches became known-length alleles of the wrong size, which is the
largest loss remaining from this change. Example classes are insertions of 1,575 bp called
as 707 and of 701 bp called as 276.

### Where misses are

Most misses are in tandem repeats, at 80% on chr19 and 89% on chr20, against 71% and 78% of
events. Recall is about 49% inside repeats on both contigs, against 69% and 79% outside. It
drops with motif size (78% and 70% below 7 bp; 36% and 39% at 20-59 bp) and span (32% and 16%
above 2 kb). Manta shows the same pattern at lower recall.

For the 346 missed repeat events on chr19 with an annotated span:

| Signal | Missed events | Nulls |
|---|---|---|
| At least 2 unclipped reads with 3 or more differences near the event | 77% | 5.7% |
| Depth across the span, z above 3 in the right direction | 30% | 5.0% (INS), 0.6% (DEL) |
| Pair-span shift, z above 3 in the right direction | 22% | 0.0% (INS), 2.9% (DEL) |
| At least 2 XA or MAPQ 0 reads near the event | 96% | 52% |

Null rates use the same thresholds on the matching reference-only windows. Simulated coverage
is uniform, so the depth result is optimistic.

The `no_aligner_signal` label understates what exists: it counts reads with signal at
diagnostic thresholds, while 71% of these events have such unclipped reads.

### Hidden split reads

A read crossing a copy-number change in a repeat often aligns whole with a few mismatches,
because the copies are alike. Following [SurVIndel2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11612505/),
`hidden_split_alleles` asks whether such a read fits better on two reference diagonals than
on one, trying the diagonals its own k-mers seed. This tests each copy count a read could
show, with no repeat list and no enumeration of alleles. The allele still has to pass the
read fit test.

| Configuration (chr19) | Matched | Extra | Verdict |
|---|---|---|---|
| Any 2 fragments agreeing | 573 | 364 | Rejected |
| Also compete against every single diagonal | 573 | 364 | No effect: the aligner already uses the best one |
| Parts of at least 14 bp | 574 | 359 | No effect |
| Reads placed from both flanks only | 559 | 219 | Considered |
| Both flanks, or the only proposal at the locus with split positions 14 bp apart | 567 | 225 | Selected |

Of the extra calls added by the first version, 173 of 179 were in tandem repeats and 126
within 50 bp of the event. Reads inside inserted copies land partly on a similar nearby
copy, scatter over several jump sizes, and all keep the flank the aligner chose.

Against the previous baseline, on chr19 and chr20:

| Measure | chr19 | chr20 |
|---|---|---|
| Matched | 543 to 567 | 450 to 461 |
| Length known | 496 to 520 | 434 to 446 |
| Exact | 480 to 503 | 418 to 431 |
| Extra | 200 to 225 | 180 to 202 |
| Null | 0 to 0 | 0 to 0 |
| Scored precision | 73.08% to 71.59% | 71.43% to 69.53% |
| Gained / lost | 25 / 1 | 12 / 1 |

On chr19, 21 of the 25 gains are deletions, and 20 are in tandem repeats. The loss is a 256 bp
deletion where a 194 bp hidden-split allele with more fitting reads won the merge. The
remaining new extra calls are mostly the right locus with the wrong size.

This is a recall gain paid for in precision, and chr20's trade is worse than chr19's. Simulated
cases hold one event each, so real regions will have more competing proposals and the only-proposal
rule will fire less often, which should cost recall rather than precision.

### Fragment lengths for repeat allele size

Fragments spanning a locus measure net size independently of reads crossing a junction.
Outer spans are kept near signal, and only fragments bracketing the locus and its repeat,
found from reference sequence, count. A mixture likelihood includes a term for fragments
being invisible unless both reads keep a flank anchor; without it, every insertion looks
like the reference.

- **Choosing alleles by likelihood: rejected.** On chr19 it gained 0 and lost 1. Among 21
  contested loci the longest-allele rule was right 16 times and likelihood 17. On 53 more,
  the true allele was not among the candidates, so no selection rule can help. Most wrong
  sizes need better alleles, not better choosing.
- **Kept: withhold a contradicted size.** An insertion reports an unknown length when at
  least 6 fragments bracket it, the best-fitting gain outscores its size by at least 10.8,
  and the locus also proposed a size differing by more than `cluster_radius`.

Against the hidden split read commit, on chr19 and chr20:

| Measure | chr19 | chr20 |
|---|---|---|
| Matched | 567 to 574 | 461 to 471 |
| Length known | 520 to 519 | 446 to 444 |
| Extra | 225 to 218 | 202 to 192 |
| Null | 0 to 0 | 0 to 0 |
| Scored precision | 71.59% to 72.47% | 69.53% to 71.04% |
| Gained / lost | 7 / 0 | 10 / 0 |

**Read these gains carefully.** A length-unknown call scores as a match, so matched rises
because a wrong size is withheld, not because any size was found. Dropping every insertion
size would raise this metric too, which is why length known has to be read beside it. The
value is honesty about the size, and fewer wrong-size calls.

Limits:

- The threshold is not calibrated. It is lambda times -ln(0.001), with lambda 1.56 estimated
  on chr19 without truth; chr20's lambda is 2.64, so p = 0.001 is nominal. A lower threshold
  of 8 scored higher on chr19 and was not chosen, and the threshold was not changed after
  chr20 was seen.
- The competing-size condition came from inspecting 13 chr19 calls.
- chr20 aggregates were seen once for an earlier threshold of 8 before the final run.
- Pairs never supply a size: the best-fitting gain sat near 100-180 whatever the truth.
  Insertions over about 300 bp have almost no spanning signal.

### Allele expansion at tandem repeats: not adopted

At repeats found from the FASTA, every whole-copy change at every placement can be tested
implicitly, because each has one novel junction. A read votes through its best pair of
diagonals a whole number of copies apart, and voted alleles are rescored with WFA. The idea
comes from methods such as [STRetch](https://github.com/Oshlack/STRetch), which is cited
for inspiration only: its internals were not checked. Deletions only; adding gains gave 4
matches for 36 extra calls among 47 emitted on chr19. The code is on `exp/repeat-expansion`.

| chr19 / chr20 | Matched | Length known | Exact | Extra | Null |
|---|---|---|---|---|---|
| On 0a4625d, without hidden splits | 543 to 560 / 450 to 462 | 496 to 513 / 434 to 446 | 480 to 497 / 418 to 430 | 200 to 227 / 180 to 204 | 0 / 0 |
| On 9720aef, with hidden splits | 574 to 582 / 471 to 476 | 519 to 527 / 444 to 449 | 502 to 510 / 430 to 435 | 218 to 239 / 192 to 211 | 0 / 0 |

Hidden split reads already claim about half of its gains, so it is not worth two to four extra
calls per match. Many of those extra calls are low-support deletions at events that are really
insertions.

Scoring was the first limit, not reads: of 345 missed repeat events, 286 have at least 3
fragments preferring the true allele to the reference. A signed log-ratio had counted the
reference haplotype's reads against heterozygous alleles. Null calls came from reference
contigs that omitted the allele's far flank, and from XA and MAPQ 0 reads, which this path must
not use. Remaining limits for those events: region not activated 80, another candidate overlaps
71, gains larger than the repeat 61, repeat not detected 39.

### Dosage in repeats: not adopted

Depth and pair-span shift over FASTA-derived repeats were tested as a way to reach events with
no junction. Of the 190 `no_aligner_signal` and `not_observed` events on chr19, 23 have a
right-direction signal, 8 could reach the benchmark-like score, and none can meet the strict
rule from dosage alone; 72 are under 100 bp, too small for depth to see in most repeats.

Using the signal to seed assembly, against 0a4625d: chr19 543 to 547 matched, chr20 450 to 453,
extra calls 200 to 202 and 180 to 182, nulls 0. Accepting alleles on pair spans alone gained 7 more
on chr19 and none on chr20, which is treated as overfitting. The false-signal rate of 0.57% of
null repeats is optimistic, because simulated coverage is uniform. It keeps every read, and two
large cases reached the 3 GB limit. Not re-measured on 9720aef.

### Running experiments concurrently

Worktrees must not share a Cargo target directory. Fingerprints can collide, so a build reports
success and hands back another worktree's binary: one experiment scored a run this way before
noticing. Each worktree now uses its own. Results in this log were rebuilt and measured in the main
checkout before being committed.

### Recovered precision experiment: keep read evidence, remove blanket suppression

The failed agent left chr19 prototypes at 594/516/168, 593/515/143 and 590/515/146
(primary/resolved/extras). Those included a blanket two-call window limit, missing
mate requirements for unknown insertions, and silent reference-error fallback.
They are not adopted, and their approximately 80.6% precision does not describe the
corrected implementation.

Retain only explicit read-to-haplotype evidence, including supported alternative
haplotypes. ALT/REF/unexplained evidence is orthogonal across mates, with each
fragment counted once in depth and tied reads included in the denominator. Preserve
long CIGAR/split reads bridging opposite deletion flanks. Include replacement bases
in deletion score contigs, propagate reference errors, and declare the new VCF
filters. No blanket call cap, extra mate requirement or automatic allele reselection.

Fresh main-checkout runs versus dbb9c00: chr19 changes 574/519/218 to 580/518/204;
chr20 471/444/192 to 481/444/181. All baseline primary matches survive. The 16 new
primary matches are position-only size-withholding gains; one previously exact
chr19 insertion becomes unresolved. Extras fall by 25, excluded edge/outside calls
by five, and both contigs retain zero null-window calls. Scored precision rises
72.47%→73.98% and 71.04%→72.66%, still below Manta. The fresh 20–49 bp lane is
unchanged at 419 resolved matches and 46 extras. No matching rule or informative
fragment definition changed.

The bounded check costs more WFA work: the two-worker cached chr19 run measured
311.82→343.92 child CPU seconds (10.3% observed; overlapping experiments and CPU
variation prevent a precise speed claim). All 86 caller library tests pass before
combining with other experiments. See [read-balance.md](read-balance.md) and the
checksummed aggregate [results](recovered-precision-results.json).

### Repeat discovery as a filterable, opt-in candidate set

Recover the unfinished repeat expansion, fixing start/end interval indexing and
requiring a full valid read placement across the junction. Retain locally supported
repeat proposals with their fragment-span log likelihood and a LowRepeatSpanEvidence
FILTER, instead of discarding weak-span proposals. Filtered hypotheses remain
inspectable and cannot seed merge groups, lend support to passing alleles, or
explain away reads for another allele. Per-read likelihood sums use deterministic
fragment order; repeat discovery remains off unless explicitly enabled.

On the unchanged 1,790-event panel against 18689ed (962 resolved, 385 extras),
span LLR thresholds of 10.8 / 5.4 / 0 yield 963 / 964 / 967 resolved matches and
385 / 386 / 388 extras. All have zero calls in 1,790 null windows. The permissive
setting gains six resolved loci and loses one old resolved locus: five net gains
for three extras. The strict threshold removes those three extras, retains all
baseline loci, and gains one resolved chr19 event; it recovers no additional chr20
event. On 480 small events the same thresholds keep 419 resolved, with 46 / 47 / 48
extras and zero calls in 480 null windows. These simulations do not calibrate
real-genome specificity, and the score is not a posterior probability.

Both CLIs expose the settings; VCF RSPAN_LLR and FILTER fields and the candidate TSV
carry evidence for downstream use. Reports and saved cases record caller settings,
replay reuses them unless overridden, and legacy metadata defaults remain readable.
Comparisons display differing settings while preserving scoring rules. A stricter
rerun can preserve an earlier passing representative that a permissive merge replaced;
post-filtering alone cannot reconstruct it. See [discovery-filtering.md](discovery-filtering.md)
and its checksummed [results](discovery-filtering-results.json).

A sequential repeat of the checksummed two-worker chr19 timing for the earlier
read-balance change measured 250.35 -> 254.99 child CPU seconds (+1.9%), versus
311.82 -> 343.92 in the first runs that overlapped other experiments. These runs
illustrate machine-load variation and are not a precise runtime regression estimate.
Long-allele recruitment research and the unfinished global-pool resource issues are
recorded separately in [long-allele-recruitment.md](long-allele-recruitment.md).

### Checkout-isolated builds and executable provenance

The historical shared-target failure remains possible when a worktree inherits a
shared CARGO_TARGET_DIR. The earlier build2.sh workaround used each worktree's own
.exp-target and copied the binary only after a successful build. The current main
checkout runs used its own target directory and frozen binary copies; the older
reports do not independently record binary hashes, so that conclusion relies on the
recorded build/run procedure.

Use scripts/build-isolated.sh for a checkout-local debug build. It overrides any
inherited target, rejects symlinks along Cargo's build paths, fails on a build error,
and prints SHA256 values for both binaries. The harness now adds the running
executable SHA256 to caller parameters in reports and saved cases. On Linux this
hashes /proc/self/exe, even if another build replaces the pathname while the run is
active. A hash identifies a binary; compare it to the build output and source state.

Verified that an inherited incorrect target is overridden, a symlinked target is
rejected, and a failing build does not report stale binaries. A real harness run
continued after its executable pathname was replaced and recorded the hash of the
running binary. The safeguard applies when used; arbitrary other build commands can
still share a target, so all worktrees and agents must use an isolated target.

### Require independent preference before accepting competing haplotypes

A proposed read-balance change required a nearby competing ALT to be preferred
over both the selected ALT and reference by at least `min_support` distinct
unexplained fragments before it could explain other contradictory reads. The
rationale was to prevent reference-like reads from certifying a spurious
competitor; a real second allele with too few discriminating fragments could
instead be penalized. A focused test verifies that two reads from one fragment do
not qualify.

Rejected as unhelpful on development panels. A freshly rebuilt default baseline
and the candidate produced identical call lists for all chr19 >=50 bp cases:
580 primary and 518 resolved matches, 204 event-window extras, and 0/988 null
windows with calls. The 20–49 bp panel also kept all 211 resolved matches, 17
extras and 0/240 nulls, with no changed extra-call counts or match status. Thus
the added WFA comparisons and complexity have no demonstrated benefit here. The
held-out contig was not run. These are clean simulations, not evidence that
competing alleles cannot matter on real genomes.

The frozen baseline harness SHA256 was
`9be5748c58c4a290e100c7613fbc21edc5df347133cca3f29d6dc36e52140d16`;
the experimental harness was
`9e8a9e04020f6426cb4bbf5f0472424d4b5408f7c99531466996d42c5d514bbd`.
The main reports are under `.sv-harness/reports/assembly-ideas/chr19/` in
`2026-fresh-baseline` and `competitor`; small reports use
`.sv-harness/reports/recovered-round2-small/chr19/precision` and `competitor`.
Runs overlapped other work, so their wall times are not a controlled runtime
comparison. No matching or informative-fragment definition changed.

### Evaluate repeat expansions despite an overlapping candidate

An opt-in repeat-discovery experiment removed the blanket rule that skips a
repeat whenever a precise, supported candidate overlaps it. That candidate can
have the wrong copy count, so the hypothesis was that independently scoring
repeat alternatives might recover it. Existing junction, read and span filters
were retained; default calling without repeat discovery was unchanged.

Rejected on chr19. At span LLR 10.8, both old and experimental implementations
produced 581 primary / 519 resolved matches, 204 event-window extras and no
calls in 988 null windows. Each lost one previous primary/resolved match and
gained one different match, with one case adding an extra and one removing one.
At LLR 0, both produced 584 / 522, 204 extras and 0/988 nulls, with the same
one-for-one match and extra-count substitutions. No held-out result is claimed
and no production change is kept: the additional search did not improve either
development profile and can change the selected representative. The 71
potentially blocked repeat misses in an older audit were an opportunity estimate,
not a prediction for the current caller.

The experimental harness SHA256 was
`cffbfe472f2829c110ccea669923e5d3d5e11aa2f090e909f415b78fe4a37dfb`.
Reports are under `.sv-harness/reports/repeat-competition/chr19/{strict,recall}`;
their respective reference reports are under
`.sv-harness/reports/discovery-frontier/chr19/{strict,recall}`. The experimental
runs used two threads and overlapped other workloads; the older reference used
three threads, so their elapsed times are not a controlled runtime comparison.

### Optional rejection of looped assembly contigs

Skip a graph walk marked as looped before its variants or tails enter calling,
with a default-off CLI/config option and saved replay settings. The rationale
is that the walk may not establish repeat copy count; it can also discard a true
allele. On chr19/chr20 >=50 bp panels, default 1,061 primary / 962 resolved
matches and 385 extras change to 1,049 / 945 and 345 extras. Null calls remain
0/1,790. Scored precision changes 73.37% -> 75.25%, below Manta's 85.13%.
Both contigs lose and gain individual matches; 503/538 Manta primary matches
remain versus 504/538 in the default. The 20–49 bp panel changes 419 / 419
primary/resolved and 46 extras to 412 / 411 and 39 extras, with 0/480 null
calls in both settings. Leave it opt-in given the sensitivity cost.

The final option and default have identical chr19 small-panel call lists to the
respective frozen unconditional experiment and previous default. Full details,
individual panel totals, limitations, hashes, and report paths are in
[looped-contigs.md](looped-contigs.md). Concurrent runs do not establish a
runtime comparison. No individual held-out outcomes guided the change.

### Count each k-mer once per input read in assembly

A de Bruijn k-mer's minimum count currently counts occurrences, so a repeat
inside one read can contribute more than once. An experiment counted a k-mer at
most once per read; the existing second-read support threshold and graph walking
were unchanged. A focused test verifies that a single repetitive read no longer
meets a two-read threshold. This is still per read, not per fragment, because
the assembly input does not preserve fragment identity.

Rejected as a general change. On the chr19 >=50 bp panel, 580 primary / 518
resolved matches and 204 extras became 576 / 513 and 216 extras; 574/580 old
primary and 512/518 resolved matches were retained, with two primary gains and
six losses. Null calls stayed 0/988. This degraded scored precision from 73.98%
to 72.73%. On the 20–49 bp panels chr19 improved from 211 to 212 resolved with
17 extras, while held-out chr20 retained 208 resolved and decreased extras from
29 to 28; nulls remained 0/480. The mixed results do not justify a size-specific
switch selected to fit these panels, nor do they invalidate independent-fragment
graph support as a separate future hypothesis.

Frozen experimental harness SHA256:
`afbcad60fd7826ba1b61605c2212dd8339ae5ecfa0ce4065b4af2ad575869088`.
Reports are `.sv-harness/reports/assembly-ideas/chr19/unique-read` and
`.sv-harness/reports/recovered-round2-small/{chr19,chr20}/unique-read`.
Runs overlapped other workloads, so timing comparisons are not controlled. No
large chr20 run was used after the chr19 regression, and matching rules and
informative-fragment definitions remained fixed.

### Distinct signal-seeding experiments and reproducibility audit

Two different assembly algorithms were incorrectly treated as the same experiment
in an earlier handoff. The first preserves ordinary graphs and adds a separate
walk per k from signal k-mers absent from local reference (4,096-seed cap); the
second replaces seed ranking within the original contig budget using per-fragment
signal enrichment. A replay of the second does not reproduce the first algorithm.

The first frozen executable, SHA256 prefix `fb7f6ff2`, reports 586 primary
matches and 214 extras on chr19. The second, `5c1b14a6`, reports 566 and 252,
reproduced twice. Their exposed caller parameters, simulation profile, scope and
seed agree, while their executable hashes differ. Their matched sets contain
25 first-only and five second-only cases. This proves that the reported results
came from different executables; it does not prove a shared-target or stale-build
failure. The two source patches are saved in `/tmp/assembly-recall-new.patch`
and `/tmp/sv-enrichment-handoff.patch` during this research session. Rebuild each
exact source separately before attributing a result or adopting a change.

The second algorithm's chr20 aggregate was 479 primary matches and 224 extras;
with loop rejection it was 476 and 185. It remains unadopted. A new isolated
baseline and exact additional-walk implementation are being measured; their
results must be logged separately from either historical executable.

### Advisory allele-fit evidence

The working tree adds the method-labeled raw `AltFit { fragments, penalty, method }`
evidence to VCF and harness reports. A complete chr19 diagnostic run retains
580 primary / 518 resolved matches, 204 extras and 0/988 null windows with calls,
matching the default baseline. All complete-allele evidence in that run is
ANCHORED. Resolved deletion support quartiles are 7/10/13 versus 4/6/9 for extras;
resolved insertion support is 11/14/18 versus 5/7/13 for extras. Raw penalty
medians overlap substantially, so no mismatch cutoff is justified. All 62
unknown-length matched insertions and 40 extra insertions lack complete-allele
fit evidence. Penalties can sum both mates while support counts fragments; the
ratio is not a calibrated per-fragment error rate. This is instrumentation,
not a performance improvement or an adopted filtering threshold.

### Further research directions

[GRIDSS2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8274009/) tracks assembly
support along the contig and requires fragment evidence to extend beyond
breakpoint homology. That suggests a read-backed contig-path check here, provided
it preserves mate identity and does not mistake local repeat placements for
independent bridges. [SvABA](https://pmc.ncbi.nlm.nih.gov/articles/PMC5880247/)
compares reads against both assembled contigs and reference and extends required
overhang through simple repeats. This motivates retesting the existing WFA
ALT-versus-REF scorer and developing repeat-aware junction evidence.
[Manta's methods](https://github.com/Illumina/manta/blob/master/docs/methods/primary/methods.tex)
combine independent fragment evidence in genotype likelihoods after candidate
discovery and assembly. Pair-only hypotheses and depth-assisted localization
remain possible experiments, but earlier tests here lost specificity or lacked
strict breakpoint/allele accuracy; they should not be called successes without
new measurements. Missing RepeatMasker annotation does not imply a nonrepetitive
locus, and an insertion's zero reference span does not imply zero allele size.

### Fresh structural experiments, 2026-11-06

The isolated annotation-only baseline SHA256
`2ce1b8ad066b113c932fad480b1414b8d400682e5af95945a06c61920eb0e8f3`
reproduces every old chr19 primary and resolved match: 580 / 518, 204 extras,
0/988 nulls. Reports for this round are under `.sv-harness/reports/20261106/`.

Rebuilding the exact additional-walk patch as SHA256
`d6c0d08a007fbcd2d557122b111ef574be273ef6da84e4ec608d4193a676b3de`
reproduces the historical 586 primary / 524 resolved matches and 214 extras on
chr19, with zero null calls. It gains eight primary matches and loses two; 517
of 518 old resolved matches survive. Thus the earlier positive result was not
invalidated by replaying a different seed-enrichment implementation. The exact
additional-walk result is reproducible, but its specificity cost remains.

Full WFA ALT-versus-REF scoring in place of the default anchored fit was tested
as one structural change. On chr19 >=50 bp events it changes 580 / 518 primary/
resolved to 579 / 522, with extras 204 -> 216 and 0/988 null calls. Seven old
primary matches are lost and six gained; 516/518 old resolved matches survive.
The small chr19 panel gains one resolved match (211 -> 212) with 17 extras and
0/240 nulls. The WFA-only experimental hash is
`c3240c53b6ff0f39175339b3f3df0d2ac1dd3490c2b867684aae32a48c16dcae`.
A second experiment aggregates signed ALT/REF preference across distinct read
sequences of a fragment so an informative mate can contradict ALT support.
It has exactly the same aggregate large and small scores in this simulation;
its focused test does exercise a contradictory mate and duplicate records.
Its hash is `13813776a590e347424cc0297ea80ec962d80705dcb57acdd730996de2ff30f8`.
Neither is adopted: the large-event precision is 72.83%, versus 73.98% default.
No held-out run was used for these unsuccessful specificity changes.

Reducing opt-in repeat-search activation from three to two signal fragments,
while retaining the three-fragment ALT requirement, independently reproduces
one additional resolved chr19 match at strict span LLR 10.8, without extra calls
or old match losses. Held-out chr20 retains 481 primary / 444 resolved matches
but adds one extra (181 -> 182); both retain zero null calls. The candidate hash
is `a883324fe8ad620ffcc7607abd5513d87609f043cb274e98d2e6229ce04c8d4d`.
This does not establish a general improvement; it remains an experiment rather
than a new default. The small activation change is not being repeatedly tuned.

All scoring/matching rules and informative-fragment definitions stay fixed.
Concurrent runs do not establish controlled runtime comparisons.

### Reference-normalized clip consensus

A structural consensus experiment uses off-modal clips in a breakpoint cluster
only after transforming their bases to the modal coordinate using the intervening
reference tract. Trimming requires exact tract agreement; extending assumes the
aligned read followed that tract. Each fragment votes once, and at least two
distinct off-modal fragments are required; otherwise the old modal-only consensus
remains. Tests cover all four coordinate/clip-side transforms, mismatching tract
rejection, duplicated fragments and fallback. An initial prototype reversed the
Right-side transformations; this was corrected before any panel evaluation.

Not retained: chr19 >=50 bp remains exactly 580 primary / 518 resolved matches,
204 extras and 0/988 null calls, with unchanged matched and extra-call outcomes.
The small panel retains 211 resolved and reduces extras only from 17 to 16, with
0/240 null calls. This is too little evidence to justify the added consensus
complexity; the long-repeat example that motivated the experiment did not prove
that modal-coordinate dispersion was its actual bottleneck. No chr20 tuning was
performed. Frozen harness SHA256:
`29dfee78f218fdc0e30e3bd9150703e61feb0e18fa97bfdc55a91b2b5c67b02b`;
reports are `20261106/chr19/clips` and `clips-small`.

### Longest-supported-context assembly: validated default

The structural additional walk varies context length at each extension while
preserving the independent fixed-k candidates. It gains on both large-event
panels: previous 1,061 primary / 962 resolved matches, 385 extras become 1,151 /
1,061 and 391 extras, with zero calls in 1,790 nulls. Exact matches rise 931 ->
1,025, unknown lengths fall 99 -> 90. Scored precision improves 73.37% -> 74.64%,
still below Manta's 85.13%. The optional existing loop-rejection setting gives
1,132 primary / 1,035 resolved, 334 extras and 77.22% precision. Small panels gain
11 resolved matches without old losses, with three added extras (430/480, 49
extras, zero nulls). Most development gains are repeat-associated insertions.

Adopt with an explicit fixed-k fallback and record replay settings. The bounded
final implementation's full chr19 and chr20 call lists exactly reproduce the
initial experiment. It skips only the new graph when total per-k input windows
exceed 2,000,000; invalid/duplicate k sizes and contig length are tested. Legacy
saved cases without the new setting retain fixed-k assembly. A 190-window
sequential timing sample, with the same binary in each mode and verified BAMs,
measures +45.2% caller CPU and peak child RSS 151,944 -> 236,208 KiB. This is an
accuracy/runtime tradeoff, not a speed improvement. Full settings, hashes,
metrics and limits are in [multi-context-assembly.md](multi-context-assembly.md)
and its checksummed results JSON. Workspace tests, clippy and no-default-feature
harness tests pass. Precision matching Manta remains an open objective.

### Additional specificity checks after assembly improvements

An anchored-junction-plus-reference-preference experiment keeps the existing
ungapped junction placement and mismatch test but also requires the same read to
prefer its local ALT window over REF by the existing WFA margin. It changes no
chr19 large-event scored outcomes (580 / 518, 204 extras, zero nulls) and no
small-event outcomes (211 resolved, 17 extras, zero nulls). It is not retained.
The tested hash is
`42e9b7e59a7802f10b18df7e0374a6b51868e70ecc5cf355b6d4f6c7dee81d7b`;
reports are `20261106/chr19/anchored-pref` and `anchored-pref-small`.

A separate check filters complete selected alleles when ordinary bracketing
fragment spans strongly favor REF over the proposed net size, regardless of
competing size candidates. It preserves allele sizes and existing insertion
withholding logic. At the pre-existing confidence margin, it changes no chr19
multi-context primary/resolved matches, extras or null outcomes (622 / 564,
206 extras, 0/988 nulls). It is not retained, and the threshold is not repeatedly
tuned. Tests verify strong contradictory versus consistent evidence, insufficient
or nonfinite evidence, and that only the left primary of an ordinary FR fragment
emits a span. The first synthetic fixtures were not statistically strong enough
for the specified confidence margin; test sample size was increased instead of
weakening that margin. The experimental hash is
`3f1e9d0f16f068437304de5b237f8bacd029129a0490e15880c17b7615625a1c`;
report: `20261106/chr19/multik-span-filter`. No held-out tuning was performed.

### Recruiting reads from inside long insertions

A trace of the true allele through each stage found that the largest loss for long insertions
comes before assembly: for 1-5 kb insertions on chr19, reads cover the allele in 85 of 86 events,
but 65% of reads from inside the insertion never reach assembly. They map elsewhere or nowhere.

`pool.rs` pools reads the reference does not explain, wherever they mapped, and follows the bases
that leave the local reference through those reads and their mates. A k-mer in over 100 reads
recruits nothing. Contigs walk with the longest supported context, and alleles are read from unique
flank k-mers, because WFA cannot align a gap of many kilobases. At least 2 ordinary-length fragments
must cross every base of an allele. Among close alleles, more such fragments outrank more sequence.

| chr19 / chr20 | Matched | Length known | Exact | Extra | Null | Scored precision |
|---|---|---|---|---|---|---|
| Before | 622 / 529 | 564 / 497 | 552 / 473 | 206 / 185 | 0 / 0 | 75.12% / 74.09% |
| With read pool | 660 / 551 | 641 / 525 | 626 / 500 | 197 / 174 | 0 / 0 | 77.01% / 76.00% |

Gained 43 / 24, lost 5 / 2, of which 1 / 2 lost a known length. This gain does not come from
withholding sizes: unknown-length matches fall from 58 to 19 and from 32 to 26.

**Limits.** The index holds every k-mer of every pooled read, so this cannot run on a whole genome as
written, and the real pool size has not been measured. The simulation flatters it: a pool here holds one
locus's reads, with no other copies of a repeat and no background variation. A stress test adding every
similar read on chr19 halved exact-size calls for 600 bp to 5 kb, from 74 to 39, with little change in
wrong-size calls, so contamination costs recall more than precision. The panel's wall time did not rise,
though it was not a controlled measurement. The 20-49 bp lane has not been re-measured with this change.

Sizes have a hard limit on this library. For chr19 insertions of at least 300 bp, none of the 86 events
with a longest exact repeat of 150 bp or more got an exact size; a read cannot cross such a repeat, and for
350 bp or more neither can an ordinary fragment.

### One diploid likelihood over a locus's alleles

Most extra calls were wrong alleles at real events, chosen by an ordered tuple and then checked by separate
rules. `genotype.rs` follows Manta's published scoring, extended to several alternate alleles: each read is
aligned to each whole haplotype, with no anchoring (Myers's bit-vector search, which gives every placement, where
WFA's free-ended score gives one number), a fragment takes the placements best explaining its bases and implied
length, and every unordered pair of haplotypes is a genotype. A locus keeps the alternate alleles of its likeliest
pair. It spans types, so a deletion competes with an insertion at one place. Manta's values were fixed before any
run: heterozygosity 1e-5, chimera 1e-3, mapping error 1e-6 / 1e-4, MinGQ 20. Ours, also fixed in advance: base error
0.01, and a relative prior of 0.1 on two different alternate alleles.

| chr19 / chr20 | Matched | Length known | Exact | Extra | Null | Scored precision |
|---|---|---|---|---|---|---|
| Before | 660 / 551 | 641 / 525 | 626 / 500 | 197 / 174 | 0 / 0 | 77.01% / 76.00% |
| With genotyper | 676 / 569 | 655 / 544 | 639 / 521 | 128 / 119 | 0 / 0 | 84.08% / 82.70% |

Gained 20 / 19, lost 4 / 1. All 4 chr19 losses and no chr20 loss had a known length. All 4 are in tandem repeats:
in each, another proposal explains the true allele's reads, and in one (a 197 bp deletion) the winner then fails
`NoAltSupport`, so nothing is reported. Extras fall 35% / 32%, so chr20 narrowly misses the
one-third target. On chr19, wrong-type extras fall 58 -> 11, extras at events that also matched fall 63 -> 11,
and deletion calls among extras fall 64 -> 11. Too-short same-type alleles barely change (63 -> 61), nor do extras
at insertions of 1 kb or more (55 -> 53). Chr19 precision now passes Manta's 83.38%; chr20 stays below its 87.28%.

**What it can't do.** Of 91 chr19 cases left imprecise or wrong-type, 67 never had the true size proposed (within
10%, of the right type, within 1 kb), 14 had it proposed and it lost, and 10 had it win but still fail to match. A selector cannot choose an allele nobody proposed,
so most remaining extras are a proposal problem.

**Copy counts.** Reads crossing one junction don't separate copy counts, as expected. Only fragments or reads
reaching past the whole repeat do, so this stops at a tract near a fragment length. Maximizing over placements also
leaves a bias: a too-long repeat allele lets a read slide to the ideal length, gaining about 1 nat per fragment over
the true allele. A Gaussian kernel in place of Manta's tail probability, meant to halve this, changed nothing useful
(675 / 654, 129 extras; rejected).

**Which rules it replaces**, each removal measured on chr19 (chr20 where shown). Removals marked * ran before the
interior-fragment change below, which by itself added 2 extras and no matches.

| Removed | Matched | Length known | Extra | Null | Verdict |
|---|---|---|---|---|---|
| Nothing | 676 / 569 | 655 / 544 | 128 / 119 | 0 / 0 | |
| Tuple's bridging and longest terms, now only tie-breaks | 675 | 654 | 131 | 0 | Nearly redundant |
| Read balance | 674* / 567 | 655* / 544 | 130* / 121 | 0 / 0 | Nearly redundant |
| Span veto | 670* | 660* | 132* | 0 | A trade: +5 length known, -6 matched |
| Read balance and span veto | 668* / 559 | 660* / 552 | 136* / 129 | 0 / 0 | The same trade |
| `NoAltSupport` | 685 | 677 | 217 | 5 | **Not redundant** |
| `NoAltSupport`, using the model's count at a two-edit margin | 675 | 667 | 202 | 5 | **Not redundant** |

So the model chooses between alleles well and decides whether one exists poorly: it passes alleles the anchored fit
rejects, including in null windows. Assembled alleles are built from the reads that then score them, so those reads
aren't independent evidence, which may be why. Removing the minimum does gain 22 known lengths, so anchored fit is
also rejecting real alleles; a test independent of the reads that built the allele might recover them.

Also tested on chr19, and not adopted: withholding an insertion's size or filtering a deletion at allele GQ below 20
(677 / 652, 127 extras); scoring without rescued reads (671 / 649, 127 extras), so they stay in; and letting only alleles
with anchored support compete (676 / 656, 139 extras), which recovers that 197 bp deletion but shows that alleles which
can't be reported usefully mask wrong ones. MinGQ itself rarely fires: 12 calls on chr19.

**Changed after seeing results.** A fragment inside the interval an allele removes now counts wholly for the other
haplotype. Each one otherwise gives any allele keeping that interior a free ln 2. It's a correction for all deletions,
not a threshold, but it recovered none of the lost cases and added 2 extras. It is kept as the correct model and has no
measured benefit here.

**Departures from Manta.** MinGQ applies to `-10 log10 P(reference homozygote)`, because several alleles can share one
site; pair evidence is used at every size rather than ramped out below 500 bp; pairs are unordered, as retained reads
don't hold strand; and a read's likelihood uses edit distance, not base qualities.

**Limits.** The simulation flatters this. With one event per case, the two-allele limit is never tested against real
compound alleles, and with no background variation a read's edits nearly all come from the allele. GQ is not
calibrated: it reached 42 for a lost tandem-repeat deletion. Rescued reads are bounded here to one locus's copies; in a
real genome, mates from other copies of a repeat family could fit an allele by homology. Cost is local to a locus and
bounded (7 alleles, 3,000 fragments, 64 placements per read per haplotype), with no global index, so it can scale, but
this has not been run on a whole genome. On 247 chr19 cases, run twice each under load, caller user CPU rose from
171 / 154 s to 186 / 209 s, about +22%, with peak memory unchanged. That is not a controlled measurement.

### Novel k-mer discovery (proposal-side, re-test of running experiment)

The novel-kmer experiment finished while the parent agent was paused for rate
limits. Against the committed genotyper baseline (`base/main4`, 676/569 matched,
128/119 extras, 84.08%/82.70% precision):

- chr19: 692 matched (+16), 672 resolved (+17), 131 extras (+3), precision 84.08% (unchanged)
- chr20: 576 matched (+7), 552 resolved (+8), 121 extras (+2), precision 82.64% (−0.06)

This recovers the proposal-side deficit (67/91 chr19 misses never proposed) without
losing precision on chr19; chr20 is flat. Wall time rose 512s → 619s on chr19
(+21%, uncontrolled). This should be adopted after review: it increases recall
with no specificity cost on the development contig and is neutral on held-out.

The anchored-paths experiment (m3) is still running at last check (1358/1976
cases) and should be evaluated against the same baseline before adoption.

### Precision versus Manta, overall

With the genotyper, overall scored precision is 83.45% vs Manta's 85.13%. With
novel-kmer discovery included, overall precision is (692+576)/(692+576+131+121)
= 83.5% — still 1.6 points short. The gap is chr20 (82.6% vs 87.28%). Recall is
2.3× Manta's (1,268 vs 538). The remaining precision gap is not from nulls (0)
but from event extras, half at true insertions (too-short alleles).

Next ideas, in order:

1. Adopt novel-kmer discovery (done, pending review) and anchored-paths if it
   also gains matches without extras.
2. Post-genotyper allele refinement: for the ~60 too-short insertion alleles,
   extend the winning allele using clipped reads that fit it better with a longer
   payload (Myers search over length) — targets the dominant remaining extra class.
3. Independent-evidence allele existence test: anchored fit currently rejects
   some real alleles and the genotyper's own test passes nulls (0→5 without
   NoAltSupport). A test using only reads that did not build the allele could
   recover the +22 known lengths lost to anchored fit without letting nulls in.
4. Whole-chr19 sample (multiple events per context, background variation) to
   check that one-event-per-case precision transfers to real conditions before
   claiming parity with Manta.


### Adopt reference-anchored paths with whole-fragment allele comparison (2026-11-06)

Adopted the m3 experiment after static review and held-out validation. Greedy assembly
can leave a repeat on the wrong branch or stop inside an insertion. Search bounded
alternative paths between unique reference anchors, score repeat traversals using
mate distances, and compare assembled haplotypes by whole-fragment likelihood.
Rank competing sizes before the diploid genotyper's allele budget is applied.
This replaces a local greedy decision with a locus-wide allele comparison.

| Panel | Baseline matched | Anchored matched | Recall before → after | Precision before → after | Manta recall / precision | Manta-only events |
|---|---:|---:|---|---|---|---:|
| chr19 (988 events) | 676 | 717 | 68.42% → 72.57% | 84.08% → 87.65% | 29.45% / 83.38% | 6 |
| chr20 (802 events) | 569 | 608 | 70.95% → 75.81% | 82.70% → 86.73% | 30.80% / 87.28% | 3 |
| Combined | 1245 | 1325 | 69.55% → 74.02% | 83.45% → 87.23% | 30.06% / 85.13% | 9 |

Event extras fall 128→101 and 119→93; null extras remain zero. Chr19 gains 61
and loses 20 baseline matches; chr20 gains 55 and loses 16. Resolved chr20
matches rise 544→587, so gains do not come from withholding lengths. Chr19's
remaining outcomes include 121 no-aligner-signal, 64 imprecise, and 37
candidate-not-called cases. Those proposal failures and wrong-size alleles remain
research priorities. Do not tune on individual chr20 failures.

The historical chr19 full run took 680 seconds, exceeding the iteration budget;
the new chr20 full run took 241 seconds. Use seeded subsets for further discovery,
then full panels only to confirm. Reports are retained under
`.sv-harness/reports/anchored-paths/`. Evaluated m3 executable SHA256:
`76f8df3561ff92d9e8669355ec80a44eb3062de28cdd11894435e58f0c852611`.
The adopted source matches m3 except for a test setup correction: the test of
keeping two alleles now explicitly requests two rather than using the one-allele
default. All 159 caller unit tests and four integration tests pass.

Additional smoke coverage samples 40 PASS DEL/INS sites per gnomAD chr19/chr20
catalog, seed 7, sizes 50–5000 bp, using coordinates and lengths with generated
insertion payloads and paired nulls. Results: 40/40 and 39/40, zero event/null
extras, 15/13 seconds. The VCFs contain symbolic alleles, so direct --sites use
selects zero usable sites; these are generated-location tests, not reconstructed
gnomAD alleles. Full-sites catalog sampling remains outstanding.

Limitations: simulation has one event per context and no background variation;
contig-limited mapping flatters assembly. The haplotype comparison deliberately
allows 2% mismatch to accommodate background variants, distinct from stringent
single-read anchored fitting. This likelihood is not calibrated. Search, mate
indexing, and allele counts are bounded. Overall precision exceeds Manta here,
but chr20 precision remains 0.55 points lower and real-genome parity is unproven.
Next: diagnose development-contig proposal failures in repeats, and test compound
alleles/background variation before claiming general precision parity. Novel-kmer
proposal discovery remains a separate unadopted experiment.


### Background-variation validation exposes a precision gap (2026-11-06)

Committed e0c05cb adds a phased 1–5 bp background-indel stress model with correct
piecewise origins and zero-rate compatibility; 100 harness tests pass. No caller
change was adopted. The 240-event chr19 control versus error 0.005 + SNP 0.001
stress changes matches 159→147 and precision 78.33%→76.17% (Manta 83.13%, six
Manta-only events); null calls 0→1. Full stress wall 942 s: subsequent discovery
panels use 40 cases, retaining full evaluations only for confirmation.

On the same 40 chr19 IDs: control 24 matches/72.73% precision; error+SNP 21/70.00%;
adding indels at 0.0002 gives 20/54.05%, with one null false call. Matched Manta
indel stress: 10 matches/76.92%, no nulls, zero Manta-only events. Chr20 aggregate
control→indel stress: 27→24 matches, 77.14%→61.54% precision, nulls 0→1.
The original clean-background Manta precision parity does not establish robustness.

A gap-tolerant placement prototype failed cached/full haplotype probability
consistency and was removed. Priorities are a no-SV haplotype preserving small
background variants, consistent gapped read placements, and avoiding combinatorial
small-variant paths. See `docs/generalization-study.md` for methods, retained reports,
limits and full results; `docs/manta-misses-generalization.md` records original
Manta-only development failures (five candidate-stage deletions, one recruitment miss).


### Checkpoint: preserve indel-aware experimental paths (2026-11-06)

Five independently applicable prototypes, tests, metrics and follow-up hypotheses
are retained under `docs/robustness-checkpoint/`, with detail in
`docs/robustness-iterations.md`. These are research paths, including useful tradeoffs:
the initial background-preserving no-SV model improves chr19 precision from 54.05%
to 67.86% while losing one of twenty matches and eliminating the null false call.
Gapped placement alone retains all matches, modestly helps chr19 specificity and
is neutral on chr20. Their combination with anchored gap rescue loses two matches,
so investigate the interaction rather than treating the components as worthless.
Short-kmer assembly-only error correction is unit-tested but not panel-evaluated.

This checkpoint leaves the default caller unchanged. The 74% recall / 87% precision
target remains open. The background-indel simulator is retained as the validation
foundation. Matched chr20 Manta stress40 comparison: 11/40 matches, one event extra,
zero nulls, 91.67% precision; one Manta-only match versus the baseline caller.

### Read correction for assembly

`correction.rs` corrects isolated substitutions in copies of reads used only for assembly, where a 31-mer seen in
one fragment has a one-base neighbour seen in at least three. Likelihoods, support, placement and allele scoring keep the
original reads. Under errors and background variants, exact k-mer graphs otherwise lose paths.

| | Recall | Known | Extra | Null | Precision | Manta-only |
|---|---|---|---|---|---|---|
| Stress chr19, before | 63 (52.50%) | 54 | 39 | 3 | 60.00% | 4 |
| Stress chr19, after | 65 (54.17%) | 60 | 29 | 2 | 67.71% | 2 |
| Stress chr20, before | 83 (69.17%) | 75 | 22 | 1 | 78.30% | 2 |
| Stress chr20, after | 87 (72.50%) | 79 | 20 | 2 | 79.82% | 2 |
| Clean chr19, before | 717 (72.57%) | 694 | 101 | 0 | 87.65% | 6 |
| Clean chr19, after | 737 (74.60%) | 712 | 99 | 0 | 88.16% | 4 |
| Clean chr20, before | 608 (75.81%) | 587 | 93 | 0 | 86.73% | 3 |
| Clean chr20, after | 618 (77.06%) | 594 | 86 | 0 | 87.78% | 2 |

Manta on stress: 35 (29.17%) and 36 (30.00%), precision 81.40% and 90.00%. Clean: 291 (29.45%) and 247 (30.80%), 83.38% and
87.28%. Stress panels are small, about +/- 4 points on recall. Chr20's null calls rise by one, in the same null window.
Reported clean results come from a build of the same patch before lint-only changes; stress results were rebuilt and rerun.

### Not adopted this round

- **Later anchored-paths version** (`is_background` replaces a size test, and a likeliest-size change): clean reached 735 / 617
  matched at 87.29% / 87.27%, but stress fell to 62 / 80 matched at 54.39% / 70.80% with 6 / 7 null calls. A
  mismatch-tolerant comparison helps on clean reads and hurts with real background variation. Judge on stress first.
- **Discovery from novel long k-mers**: an 81-mer absent from the local reference, in at least 3 fragments, activates loci
  and seeds walks. Against the genotyper baseline: 676 / 569 to 690 / 575 matched, 655 / 544 to 670 / 551 known length, 128 /
  119 to 131 / 121 extra, precision flat. It holds 97% of null-case reads and implies about 800,000 loci genome-wide, so it can't
  run at that scale as designed. It adds one null call under SNP stress. Of 296 misses at that point, 255 never had the true size
  proposed.

### Reducing replacement alleles to their structural edits

A sample has an SV only if some single edit in it is SV-sized. Half of the chr19 stress extras, and all its null calls, both
removed and added bases. A trace of 3,167 such alleles found 3,060 came from anchored paths: a path's allele runs from its first
difference to its last, so a small background difference at each end turned a long span into one replacement. Several misses held
the true edit exactly, such as a 369-base deletion inside a 4,022-base replacement.

`edits.rs` aligns each replacing allele to the span it replaces and reports its SV-sized edits as separate alleles. The allele with
every edit over 10 bases undone competes in the genotyper as a no-SV haplotype, up to 8 per locus, since reads carrying background
variants otherwise favour any allele containing them over a plain reference. Unrelated sequence stays whole. The thresholds 10%, 8
and 4 were set before scoring; the 1,024 alignment budget was set after a memory failure.

Recall, precision, null calls and Manta-only events, against the read correction commit:

| Panel | chr19 | chr20 |
|---|---|---|
| Stress | 54.17% to 64.17%, 67.71% to 79.38%, 2 to 0, 2 to 0 | 72.50% to 75.83%, 79.82% to 86.67%, 2 to 1, 2 to 0 |
| gnomAD | 88.00% to 90.00%, 89.80% to 92.78%, 1 to 0, 16 to 16 | 80.50% to 86.50%, 88.46% to 94.02%, 0 to 0, 18 to 13 |
| Clean | 74.60% to 73.89%, 88.16% to 88.92%, 0 to 0, 4 to 5 | 77.06% to 76.68%, 87.78% to 89.00%, 0 to 0, 2 to 2 |

Gained / lost: stress 12 / 0 and 6 / 2, gnomAD 4 / 0 and 12 / 0, clean 7 / 14 and 5 / 8. The clean losses are not diagnosed; most have no
passing call, and a competitor built from a path that jumped between repeat copies may be absorbing true reads.

**Compound events are unmeasured, because truth holds none.** Unit fixtures show the costs: a 500-to-100 replacement inside a long allele keeps
the right net change but only 80 of its 100 new bases, with one breakpoint 20 bases off; two distant edits become two alleles without phase; and a
30-base change beside a 100-base deletion is not reported. Simulated background indels are also small and clean, which flatters the
no-SV competitor. Of the 23 extras left on chr19 stress before merging read correction, 21 are at insertions of 1 kb or more, which this
does not address.


## Tandem junctions with independent duplication evidence (2026-11-06)

Adopt the recovered tandem-copy prototype after remeasurement on 5e6ce22. Model
long copies by their end-to-start junction, collect outward-facing fragments and
coarse read-start depth, and require corroborating evidence before accepting a
long duplication. Canonicalize equivalent placements and emit the copied interval
through DUPEND on a resolved INS. This avoids requiring a contig spanning the whole copied interval.

On error/SNP/indel gnomad200 chr19/chr20: matches 180→193 and 173→183; extras
14→7 and 11→8, no nulls. Combined recall 88.25%→94.00%, precision
93.39%→96.16%; Manta 68.75%/90.16%, Manta-only 29→7. Both stress120 panels
retain all baseline matches and unchanged metrics. Clean200 loses one
length-unknown match on chr19 and removes one extra on chr20; known-length
baseline matches are retained. Caller tests: 190 unit +4 integration pass;
formatting and diff checks pass. Every evaluation was under 10 minutes.

See [round 8](precision-recall-round8.md) for full per-panel metrics, provenance,
commands and limitations, especially missing/mappability-biased depth, one
repeat-associated insertion loss, and the remaining GIAB stress precision gap.
The matched [Dysgu comparison](dysgu-comparison.md) retains raw outputs and adds
50 bp output harmonization; sparse pooled simulation contexts limit interpretation.

## Reject BAMs without mate tags (2026-11-06)

The first real BAM had `MC` but no `MQ`, and the caller ran to completion with its
discordant-pair, outward-pair and fragment-span evidence silently off. `sv-caller call`
now exits with an error unless `MQ` and `MC` are each on more than half of eligible
reads, checking at 100,000 eligible reads and at the end of the scan. The threshold
reads "most" literally and was not tuned against any result.

This is an input check, not a calling change. Only the CLI path changed, and the
harness calls the library directly, so panels are unaffected by construction and were
not rerun. Caller tests: 193 unit and 4 CLI pass. On real data, the pilot slice without
`MQ` fails in 1.8 s with no VCF, a 20 kb slice without `MQ` fails at the end of its scan,
and the same 20 kb with `MQ` filled in succeeds, with 3 of 8 records carrying `PE`
compared with 0 of 2,398 in the pilot. The effect on recall and precision is still
unmeasured. See [Input requirements](index.md#input-requirements).
