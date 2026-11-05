# Experiment Log

Each entry states a hypothesis about a class of errors, a general change, and what
happened, including changes that did not help. See the hill-climbing rules in
`CLAUDE.md`. Individual chr20 failures are not inspected.

## Setup

All runs use HG002 v5.0q GRCh38 `stvar` sites inside its benchmark regions, simulated
at 30x, 2x150, insert 350+/-50, with 1/500 base errors, seed 7, and a single-contig
index. There is no background variation, and a contig-limited index removes most
mapping difficulty, so precision here is optimistic.

**Matched** is the primary score: both breakpoints within 10 bp and size within 10%,
or an equivalent haplotype. **Extra** is passing calls that match nothing in event
cases. **Null** is passing calls in reference-only cases.

## Current Result

| Measure | chr19 (development) | chr20 (held out) |
|---|---|---|
| Matched | 321 of 988 (32.5%) | 267 of 802 (33.3%) |
| Benchmark-like (500 bp, 30% size) | 484 (49.0%) | 405 (50.5%) |
| Extra calls in events | 257 | 201 |
| Extra calls in nulls | 1 | 0 |

The two contigs agree, so there is no sign of overfitting to chr19.

Of the 321 chr19 matches, 167 are insertions with the right position but no length or
sequence. They find the event without describing it, and are reported as the class
`lengthunknown`. Only 136 are exact.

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

## What Limits Recall Now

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
