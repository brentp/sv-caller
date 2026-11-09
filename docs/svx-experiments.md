# svx iteration log

Each row is a change to `crates/svx`, measured on the real NovaSeq HG002 panel
(`scripts/real-panel.py`): nine fixed 1 Mb chr19 cores at a 7 Mb spacing, sliced with
50 kb padding and recovered `MQ` tags, scored with Truvari 5.5 against GIAB v5.0q
(raw bench lane, GIAB settings, `SKIP_REFINE=1`). Chr19 has 200 truth events in these
cores; chr20 (held out, aggregate only) has 74. Manta 1.6.0 runs on the same slices.
A call-and-score loop over the chr19 panel takes about one minute.

## Comparators

| Caller | chr19 TP | chr19 FP | chr19 precision | chr20 TP | chr20 FP | Time per window |
|---|---:|---:|---:|---:|---:|---:|
| Manta | 31 | 2 | 93.8% | 17 | 0 | about 12 s |
| sv-caller (old, default) | 29 | 73 | 28.4% | not run | | about 17 min |

The old caller also wrote 1,007 PASS insertions without a length, which Truvari cannot
score.

## svx versions (chr19)

| Version | Change | TP | FP | Precision |
|---|---|---:|---:|---:|
| v1 | CIGAR gaps, split reads, discordant pairs; no assembly | 17 | 3 | 85.0% |
| v2 | Local assembly at clip and gap piles, k-mer read scoring | 24 | 35 | 40.7% |
| v3 | Assembly reads need MAPQ at least 10 | 24 | 33 | 42.1% |
| v4 | Score reads on haplotypes padded with flanking reference | 24 | 17 | 58.5% |
| v5 | Trim reads to the window before assembly and scoring | 24 | 9 | 72.7% |
| v6 | Join nearby events on one haplotype; QUAL at least 20 | 25 | 8 | 75.8% |
| v7 | Join only a loss next to a gain | 24 | 7 | 77.4% |
| v8 | Score reads by ungapped placement, not k-mer content | 30 | 15 | 66.7% |
| v9 | Each read may be mismapped (2%), capping its vote | 29 | 8 | 78.4% |
| v10 | Equivalent shifted events share carriers; `SPAN` annotation | 32 | 8 | 80.0% |

| v11 | If no k is unique in the window, the largest k with unique end k-mers; 3 kb windows | 37 | 20 | 63.6% |
| v12 | A read supports an event only where it is placed over it | 36 | 9 | 79.1% |
| v13 | Allele fraction at least 0.25 among discriminating reads (no change) | 36 | 9 | 79.1% |
| v14 | Support at least 0.15 of the contig's median depth | 35 | 3 | 92.1% |

v10 and v14 on held-out chr20: 15 TP, 5 FP (75.0%), against Manta's 17 and 0.

### Larger panels

Three of v14's chr19 false positives left too little to learn from, so the panel gained
sets of cores offset within the 7 Mb spacing (`--wide` is 2 sets, `--sets 4` is 4), still
chosen without truth. Sets 4 on chr19 has 33 windows and 566 truth events; chr20 wide
has 17 windows and 160 truth events, held out.

| Version | Change | chr19 sets 4 TP | FP | Precision | chr20 wide TP | FP | Precision |
|---|---|---:|---:|---:|---:|---:|---:|
| Manta | | 77 | 8 | 90.0% | 35 | 1 | 96.8% |
| v15 | Event-local genotypes; long pair-only deletions need depth | 84 | 14 | 85.7% | 33 | 9 | 77.5% |
| v16, v17 | `UNEXP` and `BRIDGE` annotations | 84 | 14 | 85.7% | | | |
| v18 | `BRIDGE` at least 0.1 of median depth | 81 | 10 | 88.1% | 28 | 3 | 90.3% |

| v19 | `--hap-prior` exposed; 5 and 10 identical on chr19 | 81 | 10 | 88.1% | 28 | 3 | 90.3% |
| v20 | Assemble a window spanning each direct deletion of up to 2.8 kb | 81 | 10 | 88.1% | | | |
| v21 | Merge after filtering: a passing direct call beats a filtered assembled one | 83 | 10 | 88.4% | | | |
| v22 | Visit cap 16 instead of 6 (rejected) | 79 | 8 | 90.0% | | | |
| v23 | SV events also offered on substitution-only backgrounds (no change) | 83 | 10 | 88.4% | 28 | 3 | 90.0% |
| v24 | Mismapping rate 0.005 instead of 0.02 | 89 | 13 | 86.2% | 30 | 2 | 93.3% |
| v25 | No per-step cost in path search (rejected: mixed) | 88 | 14 | 85.1% | 31 | 2 | 93.5% |
| v26 | Support and contradiction counted only across an allele's junctions | 90 | 11 | 88.2% | 30 | 3 | 90.3% |
| v27 | Read start position term in haplotype likelihood (rejected) | 92 | 13 | 86.6% | 29 | 4 | 87.5% |
| v28 | Tandem duplications from split junctions and outward pairs (rejected) | 90 | 15 | 84.5% | 32 | 5 | 85.7% |
| v29 | v28, filtering junctions inside a reference repeat (rejected) | 90 | 15 | 84.5% | 31 | 4 | 87.9% |
| v30 | Join clipped halves on a unique overlap; joined alleles need a bridge at every base, not depth | 91 | 11 | 88.3% | 30 | 3 | 90.3% |
| v31 | v30 plus mobile-element insertions from clip piles (m5, section below) | 104 | 14 | 86.7% | 34 | 4 | 88.9% |
| v32 | Human mobile-element library built in and used by default (`--no-mei` turns it off) | 104 | 14 | 86.7% | 34 | 4 | 88.9% |
| v33 | Deletions from 200 bp get a depth test against heterozygosity, with the spread of the contig's own depth (section below) | 104 | 12 | 88.4% | 34 | 4 | 88.9% |
| t1 | Copy-number variants of the window's tandem array offered as haplotypes (rejected: no change in calls, 2.5 times slower) | 90 | 11 | 88.1% | | | |
| t2 | k-mer visit cap scaled to the array's copies (rejected) | 85 | 10 | 88.5% | | | |
| t3 | Seed hit limit 64 to 4096 in ungapped placement (rejected: identical calls) | 90 | 11 | 88.1% | | | |
| t4 | `--hap-prior 5` (no change to insertions; one more DEL 50-99 TR) | 91 | 11 | 88.3% | | | |
| v34 | v33 plus mobile-element calls needing an aligned 5' end and a poly-A 3' end (mei2) | 104 | 10 | 90.1% | 33 | 3 | 91.2% |
| v35 | v34 plus non-PASS `<BRK>` records for unexplained clip piles (calls identical) | 104 | 10 | 90.1% | | | |
| d1 | Alleles read off reads with unique anchors, offered as haplotypes (rejected: no TP, one FP) | 104 | 15 | 85.8% | | | |
| d2 | Unique-anchor jumps of reads added to direct deletion support (rejected: no TP, 7 FP) | 104 | 21 | 81.3% | | | |
| d3 | Smallest k with unique end k-mers in repeat windows, not the largest (rejected: -6 TP, +6 FP) | 98 | 20 | 81.3% | | | |
| cal1 | Calibrated quality (logistic, 15 features, fitted on chr19) as a final filter (rejected, see below) | 64 | 2 | 96.7% | 18 | 0 | 100% |
| g1 | Read placement by banded gapped alignment (section below; no call changed, rejected) | 104 | 10 | 90.1% | 33 | 3 | 91.2% |
| g2 | g1 with a one-base gap costing one edit (no call changed, rejected) | 104 | 10 | 90.1% | | | |
| size | Read margin of assembled tandem-repeat sizes against their repeat-unit neighbours as a filter (rejected; code not merged, branch worktree-agent-a6f73e11e698288b3) | 97 | 9 | 90.5% | 32 | 2 | 93.8% |
| mdep | `MaxDepth`: a breakend deeper than 3 times the contig median depth (Manta's default; section below, kept) | 104 | 9 | 91.0% | 33 | 3 | 91.2% |
| mq0 | `MaxMQ0Frac`: a small event with over 0.4 of breakend bases from MAPQ 0 reads (Manta's default; rejected, see manta section) | 102 | 9 | 90.8% | not run | | |
| jsup | Per-breakend evidence: each breakend of a deletion needs evidence of its own (rejected, see manta section; whole chr19 only) | | | | | | |
| qll-v1 | Quality-aware mismatch costs with a constant mismap, 1e-6 (rejected; section below) | 107 | 12 | 88.9% | | | |
| qll-v2 | Quality-aware mismatch costs, per-read mismap from MAPQ with floor 1e-6 (adopted; section below) | 106 | 11 | 89.4% | 33 | 3 | 91.2% |
| ph1 | Read-backed phasing: PHASE annotation only, calls identical; the het and hom filters that would use it are rejected (section below) | 106 | 10 | 90.3% | 33 | 3 | 91.2% |

## Deletions in tandem repeats (d1 to d3, 2026-11-07)

Deletions of 50 to 299 bp inside tandem repeats are 128 truth events on chr19 sets 4 (77
at 50 to 99 bp, 51 at 100 to 299 bp). svx at v32 finds 33 (26 and 7). Each of the 101
missed DEL-in-TR positions on sets 4 (95 of them at 50 to 299 bp) was run through
`SVX_DEBUG` and classified by where it is lost, using the final VCF of the same run and
the debug log:

| Where the event is lost | Misses (all DEL TR) |
|---|---:|
| A call of the right size and place exists, filtered (LowSupport in 25, Small alone in 3, Unbridged alone in 1) | 29 |
| No assembled window covers the position (no run of clips with three fragments) | 22 |
| Assembled locus, right-size deletion not among the candidate haplotypes | 27 |
| Right-size haplotype offered, not in the chosen pair | 7 |
| Window longer than 3 kb, so skipped | 7 |
| Window found, no path besides the reference | 4 |
| Paths found, none with an SV-sized event, or no unique k | 4 |
| Right-size call passed, not matched (one) | 1 |

By array length (TRF span of the truth event's repeat), the misses are mostly in long
arrays. For the 95 deletions of 50 to 299 bp: 4 lie in arrays of 151 bp or less, 10 in 152
to 300 bp, 54 in 301 to 1,000 bp, and 27 in more than 1,000 bp. The matched 33 are 7, 14,
7 and 5 in the same classes.

What the debug output shows:

- **Long-array deletions have no read-determined copy number.** A 64 bp deletion at
  3,332,268 lies in an 830 bp CCTT array. A 64 bp jump shows in a 0.9 kb check window
  (11 reads with unique flanks, from variants inside the array), but the 1 kb locus window
  yields no 64 bp read allele. At 2,817,871 (57 bp in a 700 bp array) all six paths found
  are deletions of 658 to 773 bp; raising the expansion limit from 20,000 to 200,000 left
  the same 1,225 paths, so the search is not budget-limited and the right size is absent
  from the graph.
- **At the absent-haplotype loci the only candidates are paths**, which skip copies of
  the array, as in the insertion analysis above.
- **Filtered calls at the right place and size** are mostly LowSupport, with fewer
  fragments than the depth-scaled minimum. Reads that span the junction do not add to
  them (d2).

Rejected:

- **d1, alleles read off reads.** A read with unique 21-mer anchors on two diagonals of the
  window gives its own bases between them as an allele, offered as a haplotype when two or
  more reads carry it. Calls are unchanged except for one FP. At 56,098,636 (77 bp) the
  allele is read from 16 reads, and the pair is chosen, but no read counts as allele
  support: a 124 bp haplotype elsewhere in the same periodic array fits the same reads, so
  the carriers of this event do not beat every non-carrier by one nat.
- **d2, jump support.** The same jumps added to the fragments of direct deletions whose
  left junction lies in the repeat and whose size matches within 2 bp. 95 calls change
  support, mostly by one or two fragments, and none of the truth events converts; seven
  more false positives pass, in a VNTR at 34.39 Mb and elsewhere (for example a 312 bp
  deletion at 18,591,346 and a 540 bp deletion at 1,517,049).
- **d3, smallest k.** Where no k makes all windows' k-mers unique, the smallest k whose
  two end k-mers are unique, instead of the largest. Loses 6 DEL TR truth events (5 at 50
  to 99 bp, 1 at 100 to 299 bp) and adds 6 FP.

Not run: chr20 wide and whole chromosomes. No change was carried forward. The change that
could reach the absent class needs the copy number of a long array, which these reads do
not give (see the rejected VNTR sizing above).

Combined, v24 is 119 TP and 15 FP (87.9%) and v26 is 120 TP and 14 FP (88.7%), against
Manta's 112 and 9 (91.9%).

- **Reads inside a deletion are not evidence against it** (v26). Reference support had
  counted every read overlapping the deleted interval, and those can only come from the
  reference haplotype, so allele fraction was biased low for any deletion longer than a few
  dozen bases: an exact 467 bp deletion with 17 supporting reads was filtered against 66.
  Counting only reads that cross a junction of each allele, with 10 bases each side,
  recovered it and a 142 bp deletion and removed 2 false positives on chr19.
- **A read-position term** (v27), the log of one over each haplotype's length plus the
  trim margin, should offset the half depth inside a heterozygous deletion. It favored
  short haplotypes generally and added false positives on both chromosomes.
- **Tandem duplications** (v28, v29). Manta matches some insertions as `DUP:TANDEM`
  (Truvari's `--dup-to-ins`), such as a 1,092 bp insertion at chr19:37,789,442. Calling
  duplications from split reads whose second part maps before the first, with outward
  pairs, found none of chr19's and added 4 false positives there: undersized copies inside
  VNTR expansions (82 bp where truth has 328, 619 where it has 1,054, and pieces of a
  16.9 kb expansion). Requiring the copied segment to lie outside a reference repeat did
  not catch them, since the reference arrays are shorter than the sample's.

TP counts truth events matched (TP-base); precision is Truvari's, from matched calls
(TP-comp), which can be fewer when one call matches several truth records.

- **The mismapping floor sank real heterozygous deletions** (v24). Under a heterozygous
  model each of about 48 reads inside a 329 bp deleted segment pays ln 2, because they
  can only come from one haplotype, while at 2% each of 11 junction reads could gain at
  most 3.9. At 0.005 (cap 5.3) chr19 gained 6 TP and 3 FP, chr20 2 TP and lost 1 FP;
  0.001 added one more chr19 TP.
- **A larger visit cap** let more repeat paths compete and lost 4 TP for 2 FP (v22).
- **Remaining chr19 false positives** are mostly misrepresented VNTRs: deletions inside a
  16.9 kb homozygous expansion, a deletion beside a real 215 bp insertion, and truncated
  insertions that still pass `BRIDGE`.

- **Truncated insertions** were most remaining false positives: homozygous, no reference
  reads, no spanning reads, at real insertions of 321 to 1,917 bp assembled as 78 to
  158 bp. Reads cannot bridge such an allele, but clipped reads from each side share a
  k-mer of the repeat, so a path closes early. `BRIDGE`, the fewest closely fitting reads
  (at most one mismatch, 10 bases inside the read) over any base of the event's haplotype
  sequence and k beyond, is low for these: 3 of 10 false positives had 0, against 2 of
  51 true events. `UNEXP` (reads near the event that fit no haplotype) did not separate
  them, because ungapped placement leaves reads with small indels unexplained too.
- **Joined clipped halves** (v30). At a two-sided pile, the right-clipped reads carry the
  insertion's start and the left-clipped reads its end. The k-mer graph needs a shared k-mer
  of at least 25 bases, so it cannot connect them when they overlap by less. The join takes
  the longest right clip and longest left clip at their best-supported junctions (two
  fragments each, agreeing with each other), and joins them on the longest exact overlap
  that is unique in the reference around the locus and occurs once in each clip. The minimum
  overlap is the least length whose chance recurrence is under 1% (9 bases here). The
  haplotype is offered to read scoring like any path. The chr19 insertion at 15,630,047
  (119 bp) joins on a 10-base overlap, and its reads choose it. Its `BRIDGE` is 1. The
  overlap is covered by one right-clipped read and two left-clipped reads, and the bases
  just before it are covered with the 10-base margin by one read, so the depth threshold
  (3) cannot be met. Joined alleles are therefore checked for a gap only, meaning no base
  with no closely fitting read, which is the failure a truncated join has. The depth
  threshold stays for all other alleles. Two of 33 chr19 windows formed a join: this one,
  and a 44 bp call that the `Small` filter removes. Joins are limited to about the sum of
  the two longest clips less the overlap, here about 120 bp, since no clip longer than 67
  or 64 bases occurred at this site. Joins recovered nothing in the 300 to 999 class. There
  the middle of the insertion has no read within 1 kb for 8 of 14 truth insertions checked,
  and the reads carrying it elsewhere were not unmapped (one unmapped read at one site).
- **No symbolic call for halves that do not meet.** Where the two clips leave a gap, their
  sum is a lower bound on the size. Of the 19 chr19 100 to 299 bp sites with piles on both
  sides, 14 have a gap, and in 9 of those the sum is below 70% of the truth size (for
  example 167 bp of 295 bp), so Truvari would score the call as a size mismatch. Writing
  that bound as `SVLEN` would present it as a measured length, so such insertions stay
  unreported.
- **Calls under 50 bp.** Passing assembled events from 45 bp gained 3 TP and no FP on wide
  chr19, because GIAB's method neither matches nor penalizes unmatched calls under 50 bp.
  That exploits the scoring rather than improving calls, so the minimum stays at 50, as
  in Manta.

## Whole chromosomes (v26, 2026-11-07)

The full chr19 and chr20 BAMs with `MQ` recovered (`recover-mate-tags.py`, `--mq-only` for
chr20), scored against each chromosome's whole GIAB benchmark BED with the same method.
Manta's numbers reproduce the earlier whole-chromosome comparator in
[hg002-real-data.md](hg002-real-data.md) (chr19 138 / 16, chr20 136 / 9).

| Chromosome | Caller | TP-base | FP | Recall | Precision | Wall time | Peak RSS |
|---|---|---:|---:|---:|---:|---:|---:|
| chr19 (development) | svx | 159 | 29 | 16.2% | 83.7% | 89 s | 0.5 GB |
| chr19 | Manta | 138 | 16 | 14.1% | 89.0% | 49 s, 4 threads | |
| chr20 (held out) | svx | 134 | 20 | 16.7% | 86.6% | 75 s | 0.5 GB |
| chr20 | Manta | 136 | 9 | 17.0% | 93.2% | | |
| chr19 | svx v32 (mobile elements, join) | 175 | 34 | 17.8% | 82.5% | 93 s | 0.5 GB |
| chr20 | svx v32 | 146 | 24 | 18.2% | 85.5% | 76 s | 0.6 GB |
| chr19 | svx v34 (depth test, mobile-element 3' end) | 175 | 29 | 17.8% | 84.7% | 119 s | 0.5 GB |
| chr20 | svx v34 | 145 | 22 | 18.1% | 86.4% | 79 s | 0.6 GB |
| chr19 | svx v36 (quality-aware likelihood, MaxDepth) | 177 | 26 | 17.9% | 86.3% | 92 s | |
| chr20 | svx v36 | 149 | 23 | 18.5% | 86.1% | 75 s | |
| chr19 (development, in-sample) | svx cal1 (calibrated filter, rejected) | 149 | 6 | 15.2% | 95.8% | 152 s | |
| chr20 (held out) | svx cal1 (calibrated filter, rejected) | 103 | 9 | 12.8% | 91.8% | 155 s | |
| chr19 | svx v33 (depth test) | 175 | 32 | 17.8% | 83.3% | 127 s | 0.5 GB |
| chr20 | svx v33 | 146 | 24 | 18.2% | 85.5% | 96 s | 0.6 GB |
| chr19 | svx mdep (MaxDepth, manta section) | 175 | 28 | 17.7% | 85.1% | 106 s | 0.5 GB |
| chr20 | svx mdep | 145 | 22 | 18.0% | 86.4% | 84 s | 0.6 GB |

svx runs on one thread. The old sv-caller took about 17 minutes per Mb, about 16 hours
for chr19.

## What each failure taught

- **Paths can leave the window** (v4, v5). Reads extend past a small window, so a path
  may spell real flanking sequence as an "insertion", and reads favor it for the bases the
  window omits. Background SNPs beyond the window had the same effect through a path that
  repeated an Alu copy. Scoring against padded haplotypes, and using only the part of each
  read aligned within 30 bp of the window, fixed both.
- **K-mer content cannot count repeat copies** (v8). In a 35 bp-period repeat, every
  junction k-mer of a 135 bp deletion exists elsewhere in the reference, so reads gained
  only 0.2 log units for the true allele. Placing reads by seeded diagonals and counting
  mismatches recovered six events.
- **One read must not establish an allele** (v9). Uncapped, 8 discordant reads outvoted
  120 reference reads. A 2% mismapping floor caps each read near 3.9 log units, so
  allele balance matters.
- **The same deletion at two places in a repeat** split its reads between two haplotypes,
  leaving each with no unique support (v10).

## Rejected

- **VNTR sizing from spanning fragments and depth.** With a 380 bp median insert and
  151 bp reads, a fragment must exceed about 302 bp plus the array to span it, so arrays of
  150 to 300 bp see 0 to 12 spanning fragments. A two-haplotype likelihood with the
  empirical insert distribution and Poisson counts sized none of 135 true alleles at
  LLR 10 or more. Array depth tracked expansion length for complex motifs (a 1,615 bp
  expansion of a 33 bp VNTR showed the expected 3.8 times depth), but GA-rich motifs were
  under-covered by half, and arrays shorter than a read cannot hold reads from the extra
  copies. Diagnostic: `crates/sv-caller/examples/tr_profile.rs`.
- **Near-exact join overlaps** (v30 variant). Allowing one mismatch per ten overlap bases,
  for sequencing errors at clip ends, found no further join on chr19 sets 4, so the overlap
  stays exact.

## Reach of short reads here

Of the 176 chr19 panel truth events missed by v1, the tandem-repeat ones are mostly in
arrays longer than a read or a read pair (117 of 139, by TRF extent plus event size plus
40 bp of anchor), which is why Manta also finds few of them.

## Mobile-element insertions (`--mei-library`)

Clipped reads at an insertion point carry the inserted element's bases. `mei.rs` aligns
each soft clip of at least 20 bp (MAPQ at least 20) to a consensus library of mobile
elements (`resources/mei/human_mei.fa`, Dfam: AluY subfamilies, SVA_A-F, L1 5' and 3' pieces,
HERVK), on both strands, by 11-mer seeds and a local alignment at least 20 bp long and 80%
identical. Clips are grouped by junction (30 bp apart, at most 60 bp across). A pile is
called when clips on both sides agree on one family and strand, and the library interval
the two sides' extrapolated ends cover is at least 250 bp. The sequence is that interval,
reverse complemented for an antisense insert. Clips of one side that are only a poly-T
(right) or poly-A (left) run at the junction side count as that side, and give the strand.
A clip that aligns at 90% identity over 60% of its length to the reference within 600 bp
of the pile is reference sequence, not insert, and does not count. Calls then go through
the usual support, genotype, and allele-fraction filters, as direct calls.

| Version | Change | chr19 TP | FP | Precision | chr20 wide TP | FP |
|---|---|---:|---:|---:|---:|---:|
| base (v26b) | | 90 | 11 | 88.2% | 30 | 3 |
| m1 | Aligned clips only; one side plus a tail also called | 109 | 72 | 56.9% | | |
| m2 | Tail-only segments count; reference check; tail anywhere in a clip | 106 | 73 | 56.0% | | |
| m3 | Tail must sit at the junction side of its clip (no change) | 106 | 73 | 56.0% | | |
| m4 | Two sides required; one-sided calls dropped | 104 | 20 | 82.0% | | |
| m5 | Minimum length 250 bp (the target class) | 103 | 14 | 86.5% | 34 | 4 |
| m5 symbolic | `--mei-symbolic`: `<INS>` with SVLEN (identical) | 103 | 14 | 86.5% | | |
| m5, faster | Skip one-sided piles before the reference check (identical) | 103 | 14 | 86.5% | 34 | 4 |
| mei2 | The 5' end is aligned; the 3' end is a poly-A tail, or an aligned end within 10 bp of a consensus end that is itself poly-A | 104 | 12 | 88.3% | 33 | 3 |

Baseline here is svx-v32 (HEAD eca91f8: chr19 sets4 104 TP, 14 FP; chr20 wide 34 TP, 4 FP).
Whole chromosomes, mei2 against v32: chr19 TP 175 against 175 and FP 31 against 34
(precision 83.8%); chr20 TP 145 against 146 and FP 22 against 24 (precision 86.4% against
85.5%).

- **Tail-defaulted far ends** (mei2). A side with no aligned segment was taken to end at
  the library's end. One aligned segment of 20 to 22 bp plus a poly-A pile on the other side
  therefore gave a whole entry: L1HS_5end (1,212 bp) and L1P1_orf2 (1,877 bp) false calls.
  Those entries end in L1 interior sequence, not a 3' end, so that end is assumed only where
  the consensus itself ends in poly-A (AluY, SVA and L1HS_3end do). The 5' end must be
  aligned. An aligned 3' end 251 to 287 bp into AluY, with no tail, was also a false call
  (21564730, 251 bp); the 10 bp tolerance is one poly-A tail's length, and the chr19 true calls
  whose far ends fall 7 to 14 bp short of the consensus end are kept. On held-out chr20 the
  rule changed the total by one true call lost and one false call removed.
- **Terminal and TSD geometry**. In the whole-chromosome log every chr19 call has its far
  junction 0 to 27 bp from the near one, so a target-site check removes nothing here and was
  not added.
- **Offset junctions** (mei2 v2, rejected). Pairing a right-only pile with a left-only pile
  of the same family and strand within 151 bp (one read), and replacing the reference between
  them, added one call on chr19 (36170118, AluY, 2 fragments, LowSupport) and changed no PASS
  call on sets4. The 6318734 junctions have no library match, so the pairing never reached
  them.
- **Aligned fraction of clips** (not implemented). The median share of each clip covered by
  its alignment is 48 to 100% in true calls, and 43% in the chr19 false call at 47761333 (3
  right clips, 36 bp median). A cut between 43 and 48% is too fine to be a general rule.
- **Sizing of SVA with a variable VNTR** (not addressed). The false SVA call at 23845132
  (1,366 bp) is sized by the consensus interval, and the truth insertion is 2,436 bp. The
  clips cover the 5' hexamer array only in part, so its length is not measured. A symbolic
  record would still mismatch on size, so this call stays a false positive.

Per-class insertions, chr19 sets4 (truth; base TP to m5):

| truth class | n | base | m5 |
|---|---:|---:|---:|
| INS 50-99 TR | 69 | 4 | 4 |
| INS 100-299 TR | 83 | 5 | 5 |
| INS 300-999 TR | 61 | 0 | 0 |
| INS 1k+ TR | 38 | 0 | 0 |
| INS 50-99 nonTR | 7 | 5 | 5 |
| INS 100-299 nonTR | 20 | 1 | 3 |
| INS 300-999 nonTR | 52 | 0 | 9 |
| INS 1k+ nonTR | 35 | 0 | 2 |

Held-out chr20 gained 4 TP for 1 FP. The minimum-length change removed six two-sided
false positives of 54 to 96 bp, and one true call of 99 bp (a 100-299 class event).
Per-call evidence from the logs showed one-sided calls at 53 false positives against 2
true, and two-sided calls at 9 against 9 before the length change.

- **One-sided piles are mostly not insertions** (m4). Calls from one side plus a poly-A
  tail, with the other end filled to the library end, matched 2 truth events and matched
  no truth in 53 cases. Requiring both junctions removed most false positives.
- **Reference sequence beside a pile** (m2). Clips that match the reference within 600 bp
  at 90% identity are read-continuation or repeat artifacts. Its effect is not separated
  from the tail change in m2. At 3145577 (an insert beside a near-identical reference Alu
  copy) three of four junction clips match the reference, so the check discards them; clips
  alone cannot separate that case from a read-continuation artifact.
- **Short calls** (m5). Two-sided calls of 54 to 96 bp aligned over about 20 to 35 bp were
  false, against true calls of about 290 bp and up. The length floor is the target class
  of the brief (about 250 bp and longer), not a per-case choice; shorter insertions stay
  with local assembly.
- **Symbolic output** gives the same Truvari matches as the consensus sequence, so
  sequence fill is not limiting here; the sequence is kept as the default.
- **Cost**: about 0.25 s per 1 Mb window with the library (2.37 s against 2.12 s).
- **One library entry per family** (rejected). Requiring a pile's clips to agree on one
  entry splits votes between near-identical Alu subfamilies and keeps the two junctions of
  an L1 on different pieces. A library of one sequence per family (AluY; L1 5' end, ORF2
  and 3' end joined; SVA_F; HERVK) found the same chr19 insertions with 2 more false
  positives (16), and chr20 with 1 more (5): the extra calls were L1-like. The Dfam entries
  stay as they are, with the family name first in each header so that `MEI=` is readable.

Misses still open (chr19 sets4, non-tandem insertions of 300 bp and up, 52 truth, 9 found):
- Junctions about 100 bp apart, with reference missing between them (6318734, 680 bp):
  right clips at 6318810 and left clips at 6318911 form separate piles. A call would need a
  deleted-reference interval, a mixed event. Pairing such piles was tried (mei2 v2) and does
  not reach this locus, whose clips match no library entry.
- Insertions with one junction missing or clipped below 20 bp (3742665, 847 bp).
- Insertions next to a near-identical reference element, where the junction clips also
  match reference (3145577, 507 bp).
- Long elements (SVA, L1) whose consensus interval is not spanned by clips at both ends.

## Insertions in tandem repeats (t1 to t4, 2026-11-07)

Insertions of 50 to 299 bp inside tandem repeats are 152 truth events on chr19 sets 4
(69 at 50 to 99 bp, 83 at 100 to 299 bp); svx at v26 finds 9. The 143 misses lie at 132
distinct positions. Each position was run through `SVX_DEBUG` and classified by the first
stage that lost the event:

| Stage that loses the event | Misses |
|---|---:|
| No assembled window covers the position | 8 |
| Window found, no unique k (search falls back to the largest k) | 6 |
| Path search finds no path besides the reference | 7 |
| Paths found, none with an SV-sized event | 14 |
| Locus assembled, right-size insertion not among the candidate haplotypes | 73 |
| Right-size candidate offered, not in the chosen pair | 9 |
| Right-size insertion chosen, then filtered (LowSupport 13, Unbridged 5) | 15 |

Of the 73 absent candidates, 16 have arrays of 300 bp or less in the reference (TRF span),
and 37 have arrays of more than 600 bp, which are longer than a read pair can bridge.

What the debug output shows:

- **Shortcut paths.** In a 37 bp period array, a 71 bp k-mer recurs once per copy. The
  path search charges each base at least one unit, so paths that skip copies are cheaper
  and arrive first. At one locus (a 608 bp array, 185 bp insertion, 105 reads) all 40
  paths found were deletions of 185 to 481 bp, and the search had run out of states with
  the visit cap removed (expansions reached their 20,000 limit with 237 states queued).
  The insertion path is not in the graph at that locus, so it is not a candidate at all.
- **Copy number is not identifiable from these reads.** Adding one to 32 copies of the
  array unit as candidate haplotypes (t1) gave the insertion a haplotype with its
  position within 1 bp of truth. No read at that locus fit it more than 1 nat better
  than the reference: a read that spans only one end of a copy-rich array fits every
  copy number equally, and reads inside the array carry no copy-specific sequence. Calls
  on chr19 were unchanged except for extra filtered records, and runtime rose 2.5 times.
- **Support for the right-size records is structural.** Many right-size insertions have
  SUPPORT=0 and REFR=0, because the support rule needs a read to fit the alternate by 1
  nat more than the reference and to cross a junction. Reads inside a tandem insertion
  fit reference copies as well, so none passes. Where a read does discriminate (one case
  at 80 bp), the reads favour the insertion by about 5.3 nats and the 10 nat
  per-haplotype prior decides.

Rejected:

- **t1, copy-number candidates.** Offered as above. Calls unchanged, runtime 2.5 times
  slower, so reverted.
- **t2, visit cap scaled to the array.** Raising the per-k-mer cap for periodic windows
  to the number of copies that the window could hold made the search admit more shortcut
  paths, not insertion paths. It lost 5 TP (DEL 50 to 99 TR 26 to 24, INS 50 to 99 TR 4
  to 3, INS 100 to 299 TR 5 to 4, INS 100 to 299 nonTR 1 to 0) and gained none.
- **t3, seed hit limit.** Seeds with more than 64 hits are skipped in ungapped placement,
  which affects reads in longer repeat copies. Removing the limit left every chr19 call
  unchanged, so this is not what loses these events.
- **t4, prior 5.** Only one more deletion (DEL 50 to 99 TR). The prior is not the
  constraint on insertions.

Not run: chr20 wide. No change was carried forward, so there is nothing to confirm on the
held-out contig.

What remains open for these events is the graph and copy-number problem itself: a
candidate generator that counts copies from evidence the reads do carry, and a support
rule that can credit reads inside the insertion. Neither is a threshold change.

## Direct deletions: depth test (v33, 2026-11-07)

Eight of the 34 whole-chr19 false positives at v32 are direct deletions, with no
assembled allele (no `SPAN`). Those direct deletions are 25 true positives (no `GAPR`,
no `SPAN`) and 8 false positives, all with `GAPR=0`. The eight false positives:

| Locus | Length | Evidence | Depth ratio | Note |
|---|---:|---|---:|---|
| 15212255 | 753 | 9 pairs | none (under 1 kb) | size against a 1,127 bp truth |
| 21567923 | 969 | 1 split read, 7 pairs | none (under 1 kb) | 200 bp test: 0.74 |
| 21575773 | 324 | 13 split reads, 1 pair | none (under 1 kb) | 200 bp test: 0.75; no truth nearby |
| 23466452 | 66 | 8 split reads, 1 pair | none | in a complex tandem repeat |
| 23466763 | 505 | 10 pairs | 0.83 | next to the same repeat |
| 34391539 | 399 | 6 split, 10 pairs | 0.48 | inside a 16.9 kb expansion |
| 34391882 | 597 | 4 split, 4 pairs | 2.18 | inside the same expansion |
| 54219974 | 19,658 | 11 pairs | 0.73 | no truth nearby |

Depth ratios of the 25 true direct deletions measured at 1 kb or more are 0.00 to 0.58
(homozygous near 0, heterozygous near 0.5). Below 1 kb, the ratio was not measured at
v32, so it was measured here with flanks as long as the deletion (`dr200`):
true deletions gave 0.02 to 0.53, and the false ones 0.48 to 2.18. Two false ones (0.48
and 0.52) are as consistent with heterozygosity as the true ones, so this is not a
separation.

**Change (v33).** A deletion of 200 bp or more has its depth ratio tested against a
heterozygous expectation of 0.5. The unsupported limit is 0.5 plus three standard
deviations of the ratio. The ratio is `inside / mean(flanks)`, so its relative spread is
the spread of the inside block plus half the variance of the two flanks. That spread is
measured on the contig itself: the coefficient of variation of mean depth over blocks of
each length (200 bp to 50 kb, interpolated on log length), counting only blocks with no
uncovered bin, so that gaps do not inflate it. On whole chr19 this gives limits from about
0.67 (19.7 kb) to 0.89 (505 bp), against the 0.8 cut at 1 kb and above that was used
before. The constant (3) was chosen before the results and not changed.

| Version | Change | chr19 sets4 TP | FP | Precision | chr20 wide TP | FP | Precision |
|---|---|---:|---:|---:|---:|---:|---:|
| v32 | | 104 | 14 | 86.7% | 34 | 4 | 88.9% |
| v33 | Depth test above | 104 | 12 | 88.4% | 34 | 4 | 88.9% |

Whole chromosomes: chr19 TP-base 175 (unchanged), FP 34 to 32, precision 82.5% to 83.3%.
chr20 TP-base 146 and FP 24 (unchanged; there is no false positive of this kind on
chr20, so the held-out contig confirms no loss, not a gain). The two removed calls are
19,658 bp at 0.73 and 597 bp at 2.18. The 505 bp deletion at 0.83 stays, since its limit
is 0.89.

Measured and not adopted:

- **Assembly contradicting a direct deletion.** Where the window of a direct deletion was
  assembled, and no assembled event overlapped it, there were 3 false positives (15212255,
  21567923, 21575773) and 7 true positives (1156, 1700, 3030, 4056, 4168, 4721, 5143).
  The pair choice can prefer a background haplotype carrying the sample's own SNPs over
  a heterozygous deletion, because each read pays ln 2 for a 50:50 mixture. At 15212255 the
  deletion haplotype was uniquely best for 16 reads, but the chosen pair was a background.
  So a missing overlap is not evidence against an event.
- **Pairs with an end in a tandem repeat as evidence against.** Pairs whose end lies in a
  repeat (at least 20 bp of tandem extent within 150 bp) were 10 of 10 for 23466763,
  7 of 10 for 34391539, and 3 of 4 for 34391882, but also 11 of 11 for two true
  deletions (519 and 520, 2.5 kb, depth near 0), and 9 of 9 for a true 802 bp deletion.
  Not separable by this fraction.
- **A 2 SD limit.** By the same noise model it would reject 21567923 (0.74, limit 0.73 at
  2 SD against 0.84 at 3 SD) and probably 21575773 (0.75). It was not run and is not
  adopted: the 3 SD constant was fixed beforehand, and 2 SD would be chosen by looking at
  these cases.
- **Pair-only sizing at 15212255.** Its pairs form two populations: about 800 bp of
  template with right reads at 15213009 to 15213233, and about 1,500 bp with right reads at
  15213400 to 15213700. The size is the median template length less the insert median,
  bounded by the span of the pairs' inner gaps; one outlier right read at 15213009 limits
  that span to 753 bp. A robust bound would still follow the shorter population. Not
  changed.
- **Junction inside a tandem repeat** (23466452). The 66 bp call and a homozygous 97 bp
  deletion (truth) start at the same base, inside a repeat whose copies make the junction
  ambiguous. No change; it needs a left-shift and a copy-count test.
- **One split read** (21567923). Dropping the junction leaves seven pairs, which still meet
  the six needed below 1 kb, so no change.

Remaining direct false positives at v33 on whole chr19: 15212255, 21567923, 21575773,
23466452, 23466763, 34391539.

## Wrong alleles of assembled tandem-repeat events (trc, 2026-11-07)

On whole chr19 (v32, 34 false positives), 18 are assembled calls inside a tandem repeat
whose allele is wrong, against 60 true calls of the same kind (SPAN alt 0: 14 false, 28
true; SPAN alt above 0: 4 false, 32 true). "Inside a tandem repeat" means the repeat extent
(`repeat_extent`, as in `finish`) runs at least 40 bp beyond a deletion, or spans at least 20 bp for an
insertion. Those 60 include real deletions in arrays with
no spanning read, so the class is 23% precise. No change was committed. Each candidate
was measured as a filter on the whole-chromosome calls:

| Candidate | chr19 FP removed | chr19 TP removed | chr20 FP removed | chr20 TP removed |
|---|---:|---:|---:|---:|
| Array depth excess over the depth a deletion implies, deletions in arrays of at least 151 bp, excess above 0.2 (MAPQ 0 reads counted) | 3 of 16 | 3 of 32 | 5 of 9 | 3 of 26 |
| Same, genotype-aware prediction (hom 1 - D/L, het 1 - D/2L), above 0.2 | 5 of 16 | 4 of 32 | | |
| SPAN 0 and BRIDGE at most 5 | 7 of 14 | 12 of 28 | 6 of 12 | 7 of 26 |

- **Array depth.** Whole-array depth with all primary reads (MAPQ 0 included), relative to
  flanks at MAPQ 20 or more, does follow deletions: many true deletions of 1 kb or more
  fall near the hom or het prediction, though not all. Of the 16 false assembled deletions
  in arrays of 151 bp or more, 10 lie above the het prediction. Two direct deletions
  outside this class, inside the 16.9 kb expansion, sit at 4.6 to 5.1 times flank depth.
  True deletions scatter over the same range. Arrays shorter than a read cannot hold
  the extra copies, and depth noise at 30 times is about 0.1 to 0.2, so the effect of
  a 50 to 150 bp event in a 150 to 400 bp array is about the size of the noise. The
  threshold of 0.2 was chosen from chr19, and chr20 agrees only in aggregate. Not adopted.
- **Repeat-continuing clips.** Clipped reads ending inside an array whose clipped bases
  occur in the array (15-mers) were almost absent for both classes, so this test cannot
  separate them. Not adopted.
- **Several events in one array.** Only two overlapping assembled groups exist on chr19
  (one false pair with one true, one false pair). Too few to act on, and the true
  member would be lost. Not adopted.
- **Genotype.** Homozygous calls are not more often false in arrays (6 of 39 on chr19,
  against 12 of 39 heterozygous), so genotype does not separate them either.
- **Why the allele is wrong.** At chr19:816345 (DEL 93, truth INS 243 heterozygous), the
  nine haplotypes offered have no insertion, and the chosen deletion pair scores 60 nats
  above the reference. The class is therefore a candidate-generation problem: the right
  copy number is not among the haplotypes, and reads inside the array do not identify it
  (see t1). Filters on what the chosen allele already has cannot correct that.

## Paralog check on whole chr19 false positives (para, 2026-11-07, rejected)

Hypothesis: confident-looking assembled deletions with no truth nearby (580809, 38065863,
1499253, 54490655, the 21564730 cluster) come from a paralogous copy whose sequence carries the
event, so the sample is unchanged here. Tested on the 143 PASS deletions of v32 on whole chr19
(23 false positives, 109 true positives among them), with no change to the caller.

- **Junction elsewhere.** The 100 bp ALT junction (50 bp each side of the event) was screened
  for exact 25-mers over all of hs38DH (a single 75 s pass), and diagonal-consistent hits were
  scored by ungapped identity against the reference window. Away from the locus (2 kb or more,
  or another contig), identity at least 0.95 occurred for 2 of 23 false positives and 3 of 109
  true positives; at least 0.90, for 3 of 23 and 8 of 109. Within 2 kb, at least 0.95 occurred
  for 4 of 23 and 17 of 109. Repeat-derived junctions match elsewhere in true and false calls
  alike.
- **The named cases.** 580809: the best far identity is 0.69, so the ALT junction is not
  elsewhere. Its 24 supporting reads have placement MAPQ mostly 20 to 60, and all 60 reads with
  an XA tag place their alternatives in the same 10 kb bin, which is the local array. The
  reference holds two near-identical copies of a 46 bp unit there (two bases apart), and
  REFR is 0 because no read spans the array. This is a tandem-array case (see Open classes).
  38065863: best far identity 0.79. 1499253: 0.85, with a 48 bp exact match on chr6 inside a
  repeat. 54490655: 0.99 to `chr19_GL949752v1_alt`, an alternate scaffold of this region, but
  0.80 to the primary locus. That is an alternate haplotype in the reference, not a paralog,
  and it is noted for the truth question rather than as a filter.
- **Read placement.** Each call's supporting fragments were tagged by their best placement
  MAPQ (gap observations, assembled alleles). At a cut of 20, the threshold for pairs and
  splits, no panel call had at least half its support below 20, and on whole chr19 one false
  positive did (no true positive did). At a cut of 60 (any MAPQ below
  the maximum), 3 false positives and 3 true positives had at least half their support so
  placed. Neither cut separates the classes, so no MAPQ rule was added.
- **XA targets.** Among breakpoint reads with XA tags, the most common alternative 10 kb bin
  holds most of them for most false and true calls alike, and it is usually the call's own
  bin (local repeat copies), so XA does not name a distant paralog.

Tools were scratch scripts (k-mer screen over the reference, junction identity, read
statistics); no production code changed. A genome-wide screen costs about 75 s per pass
whatever the number of queries, so a paralog check would need a precomputed index to be
usable inside a call. That is not justified by these numbers.

## Calibrated quality (cal1, 2026-11-07, rejected as a default)

Question: can a small logistic score over features svx already computes replace some of
the hand cuts (support, allele fraction, bridge, QUAL, depth), reaching precision at or
above Manta's on whole chromosomes with recall kept? The score was tried as a final filter:
a call that passes every other filter but scores under the cut gets `LowCalibratedQual`.

Guardrails:
- Training used whole chr19 only (development). chr20 was not used to choose the features,
  the model, the regularization, the block size, the cut rule or the cut. chr20 (wide and
  whole) was run once, after the constants were fixed. Its individual calls were not read.
- Labels: the v34 candidate set with every record kept (FILTER not applied), from the same
  binary plus a features dump. Truvari bench with the benchmark settings of
  `scripts/benchmark-real-svs.sh` but without `--passonly`: `tp-comp` is label 1, `fp` is
  label 0. Candidates outside the benchmark BED or under 50 bp have no label and are dropped.
- Population: candidates that pass the basic support and size gates (no `LowSupport`, no
  `Small`), 284 on whole chr19, 230 labelled (167 matched). Calls passing every other filter
  are 189 of those (158 matched).
- Features, fixed before fitting (15): ln(1 + support), ln(1 + reference reads), allele
  fraction, ln(1 + QUAL), GQ/99, `SPAN` alternate above 0, `BRIDGE` over median depth, depth
  ratio minus 0.5 (0 where absent), ln(size), deletion flag, assembled flag, mobile-element
  flag, in-repeat flag, repeat extent over read length (capped at 3), ln(1 + other candidates
  within 1 kb). No position, contig, window or case identity is a feature. Positions only
  form the cross-validation blocks.
- Model: L2 logistic regression, C = 1 on standardized features (scikit-learn). Coefficients
  are fixed in `calib.rs` on the raw feature scale. Rust and Python scores agree on all 284
  gated calls to the 3-decimal rounding of CALQ (maximum difference 0.0005), and the filter
  decisions agree on all of them.
- Cut rule, written into the fitting script before any evaluation: among calls passing every
  other filter, walk the cut down from 1.0 in steps of 0.005. The cut is the lowest value
  at which pooled out-of-fold precision is at least 0.90 at every higher cut.

Cross-validation on chr19 (5 folds, 27 blocks of 2 Mb, no block in both train and test):

| Cut | Calls | Matched | Precision | Share of passing matched kept |
|---|---:|---:|---:|---:|
| none (passing other filters) | 189 | 158 | 83.6% | 100% |
| 0.50 | 170 | 147 | 86.5% | 93% |
| 0.70 | 149 | 134 | 89.9% | 85% |
| **0.73 (chosen)** | **144** | **130** | **90.3%** | **82%** |
| 0.90 | 99 | 92 | 92.9% | 58% |

Per fold at 0.73: precision 0.84, 0.83, 0.97, 0.91, 0.96. The pooled estimate is not stable
at 144 calls.

Side by side (precision is Truvari's, TP-comp over TP-comp plus FP):

| Set | Role | v34 TP-base / FP / precision | cal1 TP-base / FP / precision | Manta TP / FP / precision |
|---|---|---:|---:|---:|
| chr19 whole | training, in-sample | 175 / 29 / 84.7% | 149 / 6 / 95.8% | 138 / 16 / 89.0% |
| chr19 sets 4 | overlaps training | 104 / 10 / 90.1% | 64 / 2 / 96.7% | 77 / 8 / 90.0% |
| chr20 wide | held out | 33 / 3 / 91.2% | 18 / 0 / 100% | 35 / 1 / 96.8% |
| chr20 whole | held out | 145 / 22 / 86.4% | 103 / 9 / 91.8% | 136 / 9 / 93.2% |

Whole-chromosome F1 (benchmark summary): chr19 0.294 (v34) against 0.262 (cal1); chr20
0.299 against 0.225 (Manta 0.287). Held-out chr20 keeps 71% of v34's matched calls (the
cross-validation kept 82%), and its precision is still 1.4 points below Manta's.

Coefficients (raw feature scale, as in `calib.rs`; standardized coefficient in brackets):

| Feature | Mean | SD | Raw coefficient | [standardized] |
|---|---:|---:|---:|---:|
| ln1p support | 2.542 | 0.512 | -0.7434 | [-0.380] |
| ln1p reference reads | 1.512 | 1.341 | 0.4614 | [0.619] |
| allele fraction | 0.677 | 0.299 | 4.1041 | [1.228] |
| ln1p QUAL | 5.340 | 1.223 | -0.0189 | [-0.023] |
| GQ / 99 | 0.527 | 0.304 | 2.4510 | [0.745] |
| SPAN alternate above 0 | 0.478 | 0.500 | 1.4913 | [0.745] |
| BRIDGE / median depth | 0.236 | 0.239 | 4.7251 | [1.128] |
| depth ratio minus 0.5 | -0.045 | 0.236 | -5.9335 | [-1.397] |
| ln size | 5.399 | 1.363 | 0.2038 | [0.278] |
| deletion | 0.761 | 0.427 | -0.5345 | [-0.228] |
| assembled | 0.730 | 0.444 | -0.3867 | [-0.172] |
| mobile element | 0.057 | 0.231 | 0.2132 | [0.049] |
| in repeat | 0.900 | 0.300 | -0.2112 | [-0.063] |
| repeat extent / read length | 1.027 | 1.059 | -0.3248 | [-0.344] |
| ln1p neighbours within 1 kb | 2.892 | 0.871 | 0.3908 | [0.340] |
| intercept | | | -4.0570 | |

The support, reference-read and allele-fraction terms are collinear, so their individual
signs say little. The depth-ratio term has a large coefficient because its SD is 0.24.

Why it is rejected:
- The cut keeps 71% of v34's matched calls on held-out chr20 whole, and 64% on sets 4
  (58 of 91 matched). F1 falls on both chromosomes.
- Precision on held-out chr20 whole rose from 86.4% to 91.8%, but stays below Manta's
  93.2%, so the goal (precision at or above Manta's with recall kept) is not met.
- Cross-validated precision (90.3%) predicted held-out precision (91.8%) well. The recall
  cost was larger on held-out data than in cross-validation, and in-sample chr19 precision
  (95.8%) is optimistic by about 4 points.

The code was not committed. The patch and the new files are kept outside the repository
in the session scratchpad (`cal/cal-filter-tracked.patch`, `cal/calib.rs`,
`cal/fit-calibration.py`). A recall-preserving version would need a feature set that does
not lean on a few collinear terms, and its cut would need a rule that accounts for the
recall cost on held-out data, stated before any held-out run. Neither was tried.

## Gapped read placement (gap, 2026-11-07, rejected)

Hypothesis: a read with a small indel relative to a haplotype is scored as many mismatches
after the indel, so it cannot support that haplotype (or contradict the others). Tested by
placing each read on each haplotype with a banded affine alignment (band of 16 diagonals
either side of the seeded diagonal, read end to end, haplotype local, free start on any
band diagonal). Edits: mismatch 1 (as `edit_cost` already scores it), gap of n bases
1.5 + 0.5n (g1). A gapped placement replaces the ungapped one only when strictly cheaper, so
gap-free reads are placed as before. Placement and cost feed `ll`, `SPAN`, `over`, `BRIDGE`
and `UNEXP` unchanged in form, with the start and end of the gapped alignment in place of the
ungapped diagonal and read length. The code is not committed; the patch is kept in the
session scratchpad as `gapped-placement.patch`.

Why it changes almost nothing. The per-read log likelihood is
`ln((1 - mismap) exp(-edit_cost c) + mismap)`, which at the default mismap of 0.005 takes these
values: 0 edits 0.00; 1 edit -4.20; 1.5 edits -5.12; 2 edits -5.28; floor -5.30. A gapped
read with any gap costs at least 2 edits (g1), so it sits at the mismap floor, where an
ungapped read with 8 mismatches already is. Debug output at 2,805,909 (chr19 02.8M window)
shows exactly those three values (0, -4.2, -5.3) for all 99 reads on 6 haplotypes, with the
gapped version identical to the 1e-8 level. Over the sets4 panel (1.1 million read-haplotype
pairs), gapping gave a fewer-edit placement for 19,747 pairs, changed the likelihood by more
than 0.05 nats for 3,314, and brought 1,390 pairs within one edit that were not. Those
changes move `UNEXP` by a read or so (and `REFR` by one in a few records), and no call
changes.

| Version | Change | chr19 sets4 TP | FP | Precision | chr20 wide TP | FP |
|---|---|---:|---:|---:|---:|---:|
| v34 | | 104 | 10 | 90.1% | 33 | 3 |
| g1 | Banded gapped placement, gap 1.5 + 0.5 per base | 104 | 10 | 90.1% | 33 | 3 |
| g2 | g1 with gap 0.5 + 0.5 per base (one base = one edit) | 104 | 10 | 90.1% | | |
| v34, mismap 0.001 | | 105 | 10 | 90.2% | 33 | 3 |
| g1, mismap 0.001 | | 105 | 10 | 90.2% | | |
| v34, mismap 0.0001 | | 106 | 10 | 90.3% | 33 | 3 |
| g1, mismap 0.0001 | | 106 | 10 | 90.3% | | |

Whole chromosomes, g1 against v34: chr19 TP 175 and FP 29 (84.7%), with the same 208 PASS
calls, and the same INFO apart from `UNEXP`, which moves by one to three reads on some
records. chr20 TP 145 and FP 22 (86.4%), identical. The mismap rows are a sensitivity
check, not a change: the mismap 0.0001 setting gains two chr19 sets4 TP and nothing on chr20
wide, which is not a basis for a change to a shared threshold.

Cost: about 1.1 to 1.2 times the caller time on sets4 (81 s against 88 s at the same load;
noisy, since the machine was shared), within the 2x budget.

Read as a result: the reads that indel-shift the ungapped placement are a small share here,
and once the floor is reached, a read with a gap neither favors nor disfavors a haplotype
that an ungapped read would not. Making gap-carrying reads count needs a likelihood that is
graded past about two edits, which is a change to the mixture itself rather than to placement.
Lowering the floor to 0.0001 did not change the calls under gapped placement either, so the
pair choice on these panels is not decided by reads with small indels. The false positives
(wrong copy number, truncated insertions, direct deletions with noisy depth) therefore do not
come from read-level indel scoring; the open class stays the candidate-generation one
described above.

## Size identifiability of assembled tandem-repeat events (size, 2026-11-07)

The wrong-allele false positives (trc) are assembled events in tandem repeats whose size
the reads do not establish: 18 of the 29 whole-chr19 false positives at v34. Earlier
filters used the chosen allele's own features (SPAN, BRIDGE, depth), which did not separate
them. This asks whether the reads prefer the chosen size to the sizes next to it.

**Method** (`asm.rs`, `size_neighbours`, `SIZEQ` in the VCF):

- Each assembled event whose reference span lies in a repeat of at least 20 bp has the
  period `p` of that repeat (`call::repeat_unit`, the widest repeat containing either end).
- Neighbours are the chosen haplotype with 1 to 4 units of `p` bases copied in or removed
  beside the event, on the side with more of the repeat. The unit is copied from the
  adjacent sequence. Periodicity is not required: the first version demanded it and
  rejected every neighbour of the degenerate VNTR at 6,995,489, leaving only the no-event
  haplotype.
- Every read is placed on each neighbour with the existing ungapped placement and
  mismapping rate, and the chosen pair's read likelihood (no haplotype prior) is compared
  with the same pair with the event's haplotype replaced. `SIZEQ` is the chosen minus the
  best neighbour, in nats. Negative means the reads prefer a neighbour.
- Filter `SizeUnresolved` when `SIZEQ` is below 1 nat per supporting fragment, the per-read
  margin the support rule uses, applied as an average. This threshold was written down
  before any whole-chromosome `SIZEQ` was read.

**Deviation: the no-event haplotype is not a size neighbour.** Against no event, the margin
is the presence evidence that QUAL already reports (6,995,489: 85 nats, QUAL 326). It would
make the size test pass every strongly supported event. The no-event haplotype is kept in
the debug output (`SVX_DEBUG`) only.

**Range.** A 16-unit range gave the same margins as 4 units for every whole-chr19 call
checked (the best neighbour is always within 4 units), so the range is not the limit.

**Whole chr19, record run** (no filter; the 80 assembled tandem-repeat calls with `SIZEQ`:
62 matched to truth, 18 false). Margin per supporting fragment:

| Margin (nats per fragment) | True | False |
|---|---:|---:|
| below 0 | 1 | 1 |
| exactly 0 | 0 | 2 |
| 0 to 1 | 4 | 2 |
| 1 to 2 | 6 | 2 |
| 2 to 3 | 11 | 4 |
| 3 and above | 40 | 7 |

The two exact zeros are calls whose reads fit the chosen size and its nearest neighbour
equally, so the reads do not test the size at all. False calls sit throughout the range,
including the brief's examples: 816,345 (DEL 93, truth INS 243) at 3.5 per fragment,
58,258,423 (DEL 60, truth DEL 105) at 2.9, and 6,995,489 (INS 81) at 13.8. Reads inside a
long array fit every copy number equally (t1). Several true sizes lie beyond a 4-unit range
(336 bp from 816,345's call), and the 16-unit range gave no different margin. The margin
tracks how exactly the reads' sequence matches the allele's junction in its repeat, which a
wrong-size allele can match too.

**Results** (final build; sets 4 and chr20 wide through `real-panel.py`, whole chromosomes
through truvari with the same settings as the brief):

| Build | chr19 sets 4 TP | FP | Precision | chr20 wide TP | FP | Precision |
|---|---:|---:|---:|---:|---:|---:|
| v34 | 104 | 10 | 90.1% | 33 | 3 | 91.2% |
| size, filter off (default) | 104 | 10 | 90.1% | not run | | |
| size, filter at 1 nat per fragment | 97 | 9 | 90.5% | 32 | 2 | 93.8% |

Whole chromosomes, raw bench lane, GIAB settings as in the brief:

| Build | chr19 TP-base | FP | Precision | Recall | chr20 TP-base | FP | Precision | Recall |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| v34 | 175 | 29 | 84.7% | 17.8% | 145 | 22 | 86.4% | 18.1% |
| size, filter off (default) | 175 | 29 | 84.7% | 17.8% | not run | | | |
| size, filter at 1 nat per fragment | 168 | 24 | 86.6% | 17.1% | 141 | 18 | 88.3% | 17.6% |
| Manta | 138 | 16 | 89.0% | | 136 | 9 | 93.2% | |

The filter removes 5 of the 62 true and 5 of the 18 false tandem-repeat calls on chr19
(8% of true calls). The 5 true calls matched 7 truth records (TP-base 175 to 168), since
two of them matched two records each. On chr20 it removes 4 true calls, which matched 4
truth records (TP-base 145 to 141), and 4 false calls. Precision rises about two points on both
contigs, but recall falls about 3% relative and F1 falls slightly (0.294 to 0.286 on chr19,
0.299 to 0.293 on chr20). The removed calls are about half false, against 85% precision
overall, so the filter is a trade rather than a gain. Precision with recall kept, the
brief's bar, is not met.

**Decision.** Rejected. The filter removes about as many true as false calls, so the code
(the neighbour scoring, `SIZEQ`, and an opt-in `--min-size-margin`) was not merged; it is on
branch `worktree-agent-a6f73e11e698288b3`, commit `20a06d6`. With the filter off it gave calls
identical to v34 (whole chr19 175 TP, 29 FP), at 109 to 126 s for whole chr19 against 117 s.

Measured and not adopted:

- **Margin of 0 or below** (no size preferred, or a neighbour preferred). On whole chr19
  this would remove 1 true and 3 false calls (two of the false ones at exactly 0). It was
  not fixed beforehand, and it has not been checked on chr20. It is recorded here, not
  adopted.
- **First build** (strict periodicity, and the no-event haplotype as a neighbour, with the
  same 1-nat rule). On sets 4 its filter gave 98 TP and 9 FP, and its record run gave 104
  and 10. The design was changed after that run for the two reasons below, not for its
  calls; the threshold was not changed. Strict periodicity rejected every neighbour of the
  degenerate VNTR at 6,995,489, so its margin was the no-event comparison (85 nats).
- **No-event neighbour.** Replaced by presence evidence (see Deviation above).
- **Wider range** (16 units). Same margins; not kept.

## Manta's breakend filters (manta, 2026-11-08)

Question: Manta has 16 whole-chr19 false positives against svx's 29, and both callers see
the same reads. Which of Manta's filters, or which evidence requirement, accounts for the
difference, and what would each cost in true calls?

**Manta side (whole chr19, development).** Manta 1.6.0 diploid calls, with FILTER values
MaxDepth 12, SampleFT 15, MaxMQ0Frac 2, MinQUAL 1; Ploidy and NoPairSupport did not fire.
On chr20 the single labels are MaxDepth 13, SampleFT 18, MinQUAL 2, NoPairSupport 1, and the
combined labels are MaxDepth;MaxMQ0Frac 5, MaxDepth;SampleFT 1, MinQUAL;SampleFT 2; Ploidy 0. Manta's
candidate set (`candidateSV`, 3,324 records) is much larger than its output (241), so most
candidates are scored as reference and never written.

svx v35's 189 PASS calls inside the GIAB BED (160 matched, 29 false) against Manta's status at
the same site (start within 500 bp, end within 500 bp or 25% of the larger size):

| Manta at the site | svx TP | svx FP |
|---|---:|---:|
| PASS | 105 | 5 |
| Filtered, MaxDepth | 3 | 1 (a different, 819 bp Manta allele) |
| Filtered, MaxMQ0Frac | 2 | 0 |
| Filtered, SampleFT (GQ below 15) | 5 | 0 |
| Candidate only (scored as reference) | 10 | 5 |
| No record | 35 | 18 |

Of the 5 false calls where Manta has a PASS record, two are false in Manta as well (21575773,
4511363), one is an unknown-length Manta insertion (23845132, which Truvari neither matches
nor penalizes), and two are sizes that Manta gets right: 350685 (svx 52 bp; Manta 252 bp at
350744, matched to truth) and 58258423 (svx 60 bp; Manta 105 bp at 58258467, matched to
truth). The remaining 18 false calls have no Manta record at all, and the 5
candidate-only ones were scored as reference. No Manta filter applies to any of these: Manta
never reached its filters. Their evidence is the same as the true calls': 13 of the 18 have
CIGAR-gap support only, as do 135 of 160 true calls. A split-read or pair requirement would
therefore remove 23 false and 135 true calls, so it is not a usable filter here.

Manta's filters, applied to the svx true calls they hit (chr19, whole):

- **MaxDepth** removes 3 true deletions of 2.5 to 4.3 kb, all homozygous, with 16 to 22
  split and 23 to 25 pair fragments for the alternate, and high MAPQ 0 shares at the
  breakends (0.49 to 0.66).
- **MaxMQ0Frac** removes 2 true deletions of 94 and 327 bp, also MAPQ 0-rich.
- **SampleFT** (GQ below 15) removes 5 true deletions of 53 to 60 bp, all homozygous, with
  6 to 21 alternate split fragments and no alternate pairs in four of the five.
- MinQUAL and Ploidy hit no svx true call on chr19. On chr20 (aggregate, held out) the
  svx true calls that Manta filters are two SampleFT, one MinQUAL, one MaxDepth and one
  MaxDepth with MaxMQ0Frac.

Manta's MaxDepth is not a plain depth test. Measured as the breakend depth over 200 bp
against the chromosome median (all reads), Manta's PASS calls are at most about 2.0 times the
median, while only 3 of its 12 MaxDepth labels are above 3.0 and 7 are above 2.0. Wider
windows made it worse (no MaxDepth label above 3.0 at +-3 kb). Its labels follow MAPQ 0
pile-ups, which a 3.0 cut on total depth does not reproduce, so Manta's depth definition is
not recoverable from these files.

**Implemented: `MaxDepth`** (kept). A breakend's depth is the mean of svx's depth bins over
200 bp centred on it (MAPQ 20 or more, as the other depth tests), and a call is `MaxDepth`
when it is above 3 times the contig's median depth at either breakend (one breakend for an
insertion). Manta's 3 times default and the 200 bp window were chosen before any svx depth
was measured, and the threshold was not changed afterwards. A general argument: a breakend
over three times the median is more likely to receive reads from other copies of a sequence
(segmental duplications, collapsed arrays) than from its own locus.

**Rejected: `MaxMQ0Frac`** (Manta's 0.4 cut over the bases of MAPQ 0 reads in 100 bp bins
around each breakend, small events only). It removes true calls in repeat-rich sequence:
on chr19 whole, 5 true calls and 1 false call (with `MaxDepth`: TP 170, FP 27 against
175 and 29); on chr20 whole, 4 true and 1 false (141 and 21 against 145 and 22); on
sets 4, 2 true and 1 false (102 and 9 against 104 and 10). svx's evidence already excludes
the reads that MAPQ 0 implies: split and pair evidence needs MAPQ 20 or more, and gap
observations need MAPQ 5 or more, so a MAPQ 0 pile-up adds no false support of its own.
Nine true calls lost for two false calls is a loss of recall, not a gain of precision.

**Rejected: per-breakend evidence.** Each deletion's start and end were counted separately
(fragments with a gap, split, pair end or clip within 20 bp of the breakend). Direct PASS
deletions on chr19 whole: 25 true, 17 with two or more at both ends, 8 with one end below
two; 5 false, 3 with two or more at both ends. Requiring two at both ends would remove 8 true
calls for 2 false. Assembled calls do not have comparable counts: their fragments fit the
allele, and need not cross its junctions (16 false and 25 true have fewer than two at both
ends). The gap observations are single reads that span both breakends, so Manta's
both-breakend rule mostly constrains split-read-only candidates, of which svx has few.

**Rejected: MinGQ** (GQ below 15, Manta's SampleFT). On chr19 PASS calls, 10 true calls and
1 false call have GQ below 15.

**Not applicable:** MinQUAL (svx's `LowQual` at QUAL 20 covers it), NoPairSupport (no chr19
firings), Ploidy (no firings on either chromosome).

Results (same binary for all rows; `MaxDepth` only). Strict is Truvari's; location-aware is
`sv-funnel.py` on whole chromosomes and the panel's own score on the panels:

| Set | svx v35 strict found / FP / prec | svx v36 strict | Manta strict | svx v35 location | svx v36 location | Manta location |
|---|---|---|---|---|---|---|
| chr19 sets 4 (development) | 104 / 10 / 90.1% | 104 / 9 / 91.0% | 77 / 8 / 90.0% | 113 / 7 / 93.1% | 113 / 6 / 94.0% | 104 / 3 / 96.8% |
| chr20 wide (held out) | 33 / 3 / 91.2% | 33 / 3 / 91.2% | 35 / 1 / 96.8% | 34 / 3 | 34 / 3 | 43 / 0 |
| whole chr19 (development) | 175 / 29 / 84.7% | 175 / 28 / 85.1% | 138 / 16 / 89.0% | 190 / 25 / 86.8% | 190 / 24 / 87.2% | 191 / 9 / 94.5% |
| whole chr20 (held out, aggregate) | 145 / 22 / 86.4% | 145 / 22 / 86.4% | 136 / 9 / 93.2% | 153 / 16 / 90.1% | 153 / 16 / 90.1% | 170 / 3 / 98.0% |

What `MaxDepth` removed, true and false: on chr19 sets 4 and on chr19 whole, one false call,
the 399 bp deletion at 34,391,539 inside the 16.9 kb expansion (breakend depth 9.1 times the
median, although its inside-to-flank depth ratio is 0.48), and no true call. The
location-aware whole-chromosome funnel changes only at that 16.9 kb insertion: its
wrong-type call (the removed deletion) is gone, and the event is now `none`. On chr20 wide
nothing is removed. On chr20 whole four calls are removed, all outside the GIAB benchmark
BED, so the score does not change; no true call is removed.

Recall is unchanged everywhere. Precision rises by 0.4 points on chr19 whole and 0.9 points
on sets 4. Against Manta, the remaining precision gap on whole chr19 is 85.1% against 89.0%.
svx finds 68 truth events (distinct position and type, from the two Truvari bench outputs)
that Manta does not, while Manta finds 37 that svx does not (chr20: 55 and 41). Those 37
events are a recall target, not a filter target.

Files: the comparison and metric scripts are in the session scratchpad
(`mcmp/step1.py`, `step2.py`, `step5.py`); the branch's binary is `target/svx-manta-final`
in the worktree.

## Quality-aware read likelihood (qll, 2026-11-08)

Hypothesis. The per-read likelihood `ln((1 - mismap) exp(-4.6 m) + mismap)` counts every
mismatch alike, and saturates: at mismap 0.005 the values are 0, -4.2 and -5.3 for 0, 1 and
2 or more edits, so reads 2 to 7 mismatches from a haplotype do not say which one fits
better. Base qualities were read for nothing (locus reads kept only the bases). A
mismatch at Q37 is far less likely to be a sequencing error than one at Q11, so its cost
should follow the quality, as in a pair-HMM. A read's chance of being elsewhere also
differs by mapping quality.

Changes (`asm.rs`, `main.rs`):

- `locus_reads` keeps the base qualities, trimmed and reversed exactly as the bases
  (missing qualities, 0xFF, become Q30).
- A mismatch costs `ln(3 (1 - e) / e)` for its base's error chance `e = 10^(-Q/10)`, with Q
  capped at 40 (a Q0 base costs 0). Each read's placement on a haplotype is the diagonal of
  least cost. Its mismatch count is still used unchanged by SPAN, BRIDGE and UNEXP.
- The likelihood is `ln((1 - mu) exp(-cost) + mu)`. The fixed edit cost is removed.
- `mu` is per read: `10^(-MAPQ/10)` (the mapper's own chance of a wrong placement), never
  below `--mismap`, whose default is 1e-6. That is the chance at MAPQ 60, the highest MAPQ
  BWA reports. So the most one read can favor a haplotype is `ln(1/mu)`, 13.8 nats at
  MAPQ 60 and 2.3 nats at MAPQ 10, where the old floor was 5.3 for every read.

What the base qualities are. In these BAMs they are binned: Q37 for 94% of bases, then
Q25, Q11 and Q2. A Q37 mismatch costs 9.6 nats, so two of them (19 nats) exceed `ln(1/mu)`
for any mu from 1e-4 to 1e-6, and the grading of a read's haplotype choice then covers
only 0 or 1 high-quality mismatch. The brief's example (2 against 6 mismatches still
prefers the first) grades only where the mismatches are of lower quality. Grading past two
high-quality mismatches would need mu near 1e-9, which is not a mapping error rate, so I
did not use it.

Constant mismap (qll-v1), chr19 sets 4, before the MAPQ floor:

| Build | TP | FP | Precision |
|---|---:|---:|---:|
| v35 | 104 | 10 | 90.1% |
| qll-v1, mismap 0.001 | 105 | 10 | 90.2% |
| qll-v1, mismap 0.0001 | 105 | 12 | 88.5% |
| qll-v1, mismap 0.000001 | 107 | 12 | 88.9% |
| qll-v2, MAPQ floor 0.0001 | 104 | 12 | 88.3% |
| qll-v2, MAPQ floor 0.000001 (adopted) | 106 | 11 | 89.4% |

The constant-mismap runs changed the calls by one or two events each way; sets 4 is too
small to read them. The MAPQ floor was adopted for its argument (a per-read chance from the
mapper's own estimate), not for these counts. The 1e-4 floor was not chosen over 1e-6 by
sets 4, which favours 1e-6 only by 2 TP and 1 FP.

Results (adopted build, `--mismap` at its default; sets 4 and chr20 wide through
`real-panel.py`, whole chromosomes through the raw bench lane with GIAB settings):

| Build | chr19 sets 4 TP | FP | Prec. | Location TP | FP | Prec. | chr20 wide TP | FP | Prec. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v35 | 104 | 10 | 90.1% | 113 | 7 | 93.1% | 33 | 3 | 91.2% |
| qll-v2 | 106 | 11 | 89.4% | 117 | 8 | 92.3% | 33 | 3 | 91.2% |

| Build | chr19 TP | FP | Prec. | Location TP | FP | Prec. | chr20 TP | FP | Prec. | Location TP | FP | Prec. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v35 | 175 | 29 | 84.7% | 190 | 25 | 86.8% | 145 | 22 | 86.4% | 153 | 16 | 90.1% |
| qll-v2 | 177 | 27 | 85.9% | 195 | 22 | 88.5% | 149 | 23 | 86.1% | 158 | 16 | 90.4% |

(The whole-chromosome columns are chr19 then chr20, strict then location-aware. chr20 is
held out: aggregate only, and the chr20 wide panel is identical.)

Funnel changes. On whole chr19, the losses move from `no-allele` 51 to 42 and `none` 309
to 314; `LowSupport` 308 to 306; `ins-location` 15 to 18. On whole chr20: `none` 251 to 245,
`LowSupport` 241 to 249, `no-allele` 40 to 39, `one-end` 34 to 32, `Unbridged` 30 to 25,
`Small` 17 to 20. Sets 4: `LowSupport` 181 to 177, `none` 175 to 177, `one-end` 45 to 44,
`no-allele` 30 to 25. Most of the movement is a read or so at a support threshold: a
discordant read that now favours the alternate by a margin of a nat counts, in both
directions, so a few borderline calls flip. The candidate-generation losses (`none`,
`LowSupport` at no assembled allele) do not move, which fits the earlier finding that
read-level scoring is not what loses these events.

Other outputs.

- QUAL is on a larger scale. Each read can now carry up to 13.8 nats, and each mismatch
  costs up to 10 nats, so the phred-scaled pair likelihood grows. On whole chr19, records
  at the 999 cap go from 74 to 545 of 5,335, and PASS calls at the cap from 18 of 208 to
  100 of 212. `LowQual` (min QUAL 20) fires on fewer records (211 to 183 on chr19, 204 to
  193 on chr20). The threshold was not re-derived, so QUAL no longer ranks the PASS calls
  above the cap. A rescaling of QUAL, or a threshold re-derived from the new evidence, is a
  separate change and is not made here.
- GQ is unchanged in distribution: 39 of 208 PASS calls at GQ 99 in v35 and 39 of 212 in
  qll-v2 (mean 58.3 to 60.0).
- `BRIDGE` changed on 13 of about 7,400 matched records on whole chr19, and `SPAN` on about
  240 (usually by one or two reads), since placement now follows quality.
- Runtime. Four chr19 panel windows, back to back, same machine: user time 12.3 s for v35
  and 12.6 s for qll-v2 (about 2%), with the same peak memory. The whole-chromosome wall
  times differ more than that, but the machine was shared, so they are not a basis for
  a runtime claim.

Rejected or not tried:

- **Constant mismap** (qll-v1, above). Its per-read cap is the same for every read, so a
  MAPQ 10 read gets the same weight as a MAPQ 60 read. Within sets 4 it is no better.
- **Cap relative to each read's best haplotype.** Grading the difference from the best
  haplotype, so that any two haplotypes differ by at most `ln(1/mu)` on every read, would
  keep grading past two high-quality mismatches. It also gives the full cap to a read that
  fits no haplotype (a gapped read, or a read from elsewhere). Those reads contribute
  nothing now. Not tested for that reason.
- **Lower mu for high-quality reads only.** Would need a mapping error rate below any that
  is available here.

Read as a result: a principled, small gain. Recall rises by a few events on each
whole chromosome (strict +2 on chr19, +4 on chr20; location-aware +5 on each) while
precision stays within a point (strict chr19 up 1.2 points, chr20 down 0.3). It is not a
precision gain on its own. The QUAL scale and the LowQual threshold are the open follow-up.

## Read-backed phasing (ph1, 2026-11-07, rejected as a filter)

Idea: a heterozygous SV lies on one haplotype, so its ALT fragments should carry one allele
at each nearby heterozygous SNP, and its unchanged REF fragments the other. A mixed or
paralog-driven artifact should draw ALT support from both alleles. A homozygous SV should
show ALT on both alleles.

What was built (commits 231ff1e, then reverted in 095b9b8, so the code is in history only):
for each call that passes the other filters, the SNPs in its window (two alleles, each
0.25 to 0.75 of fragments, depth at least 8, base quality at least 20, outside the call's
tandem repeat and 20 bp of each breakpoint) are tallied over the fragments that support the
call (ALT) and over unchanged-REF fragments (reads that cross a breakpoint with at least
20 bp of gap-free alignment on each side). Reads are streamed per call from the BAM index,
within the fragment reach (insert median plus 4 sigma). The statistic is the binomial tail
of contradictions (ALT fragments off the majority ALT allele, plus REF fragments on it) out
of all observations. It was written as INFO `PHASE` and `PHASEP` and, behind a flag, as a
`PhaseMismatch` filter on hets.

Coverage (whole chr19, PASS calls of v36 calls, matched by Truvari):

| Call | Matched TP | with informative SNP | FP | with informative SNP |
|---|---:|---:|---:|---:|
| het | 83 | 61 | 16 | 11 |
| hom | 81 | 29 | 10 | 8 |

So about half the calls have no usable SNP. Among SNP-bearing calls, pooled fragments:

| Calls | ALT fragments, minority allele | REF fragments, on the ALT allele |
|---|---:|---:|
| TP het | 615, 19 (3.1%) | 573, 53 (9.2%) |
| FP het | 246, 14 (5.7%) | 334, 60 (18.0%) |
| TP hom | 404, 90 (22%) | 192, 77 (40%) |
| FP hom | 50, 6 (12%) | 40, 16 (40%) |

Per call, the ALT minority fraction of TP het calls is zero for 54 of 61. The haplotype model
holds for most true hets, but REF fragments carry the ALT allele at about 9% of observations
in true hets, against 18% in false ones. The 1% base-error rate that the binomial test
assumes is therefore far too tight, and the excess is not caused by alignment at the
breakpoint: excluding SNPs within 20 bp of each breakpoint (v2 to v3) left the REF rate at
8.6% to 9.2%. The source of the remaining contradictions was not identified (candidates are
duplicated sequence at the SNP and unchanged fragments that partly come from the SV
haplotype). Homozygous TP calls are split across the two alleles only in part (22% minority
pooled), which is not the balanced split the model predicts.

Effect of each rule on whole chr19 PASS calls, computed from the INFO counts (matched TP
164, FP 26 before any rule; precision 86.3%):

| Rule | TP removed | FP removed | Precision after |
|---|---:|---:|---:|
| Het, binomial at error 0.01, alpha 0.01 | 13 | 3 | 86.8% |
| Het, binomial at error 0.01, alpha 0.001 | 11 | 3 | 86.9% |
| Het, binomial at error 0.05, alpha 0.01 | 6 | 2 | 86.8% |
| Het, binomial at error 0.1, alpha 0.01 | 4 | 2 | 87.0% |
| Hom, ALT split from 0.5, alpha 0.001 | 6 | 0 | 85.9% |

Every rule removes more true calls than false ones, and the precision gain is at most
0.7 points for a recall loss of 2 to 8%. None is adopted. The one false call with a clearly
mixed pattern (DEL 396 bp at chr19:4511363, 18 of 79 ALT fragments on the minority allele,
49 of 95 REF fragments on the ALT allele) is the only class the statistic isolates here,
which is one call on chr19.

Checks: the annotation changes no call. The whole chr19 records (7,580, with CHROM, POS,
REF, ALT, FILTER, SVLEN, SUPPORT and GT) and the whole chr20 records (5,684) are identical to
v36. On the panel, chr19 sets 4 gives TP 106, FP 10 (strict) and location 117 and 7, the
same funnel as v36 (`funnel phase-v1 --sets 4`), and chr20 wide gives 33 and 3.

Runtime: whole chr19 took 104 to 110 s against 92 s for v36 on a loaded machine (about
15% more), and peak RSS stayed near 0.5 GB. An earlier build annotated every candidate and
took about 5 s per 1 Mb window against 2 s; annotating only calls that pass the other
filters removed most of that.

## Open classes

- Non-repeat insertions longer than a read (38 of 307 wide chr19 truth events; svx 0).
  Partly addressed by clip-based mobile-element calls (`--mei-library`, section above),
  which need no mates, and by joining the two clips on a unique overlap (v30), which
  recovers insertions up to about the sum of the two longest clips (about 120 bp here).
  Still open: insertions whose junctions are offset or thinly clipped, and insertions beside
  near-identical reference copies. Mates on other chromosomes are not in these chr19-only
  BAMs, so mate-based evidence still waits for a whole-genome BAM.
- Wrong-sized alleles in VNTRs next to real events, which are most of the remaining false
  positives. `SPAN` (alternate and reference reads spanning the event and its repeat) is 0
  for most of them, but also for 5 true events. Reads do not identify the size against
  repeat-unit neighbours either (see the size section): a wrong size matches its own
  junction as well as a right one does.
- Expansions of perfect short repeats, which a k-mer graph cannot spell.
- Pair-only deletions sized from the median insert (one at 753 bp against 1,127 bp truth;
  its pairs form two populations, see the depth section).

## Location-aware accuracy and the miss funnel (v35, 2026-11-08)

For insertions, the right location matters more than the full length, so results now also
carry a location-aware score (`scripts/sv-funnel.py`, rules in AGENTS.md), and a funnel of
where each missed truth event was lost. chr19 sets 4 (570 truth events by the funnel's
count; Truvari counts 566):

| Caller | Strict found | FP | Precision | Location found | FP | Precision |
|---|---:|---:|---:|---:|---:|---:|
| svx v35 | 104 | 10 | 90.1% | 113 | 7 | 93.1% |
| Manta | 77 | 8 | 90.0% | 104 | 3 | 96.8% |

Manta gains 27 events from insertions at the right place with no usable length (13 of them
with no length at all). svx has breakpoint evidence at 75 missed events that it never
reports: one end only at 45, both ends without an allele at 30. Another 181 have a
LowSupport record nearby, mostly single split reads or thinly supported assembled alleles.


## Unique k-mers as read evidence (kmer, 2026-11-08, rejected: no change)

Question: do sequences the reference lacks, carried by reads, support a call whatever the
reads' placement? For each candidate of at least 50 bp on whole chr19 (3,875 deletions and
insertions of 50 bp to 30 kb; 158 PASS true and 31 PASS false, labelled by truvari with
`--no-passonly` on the v34 candidate set, as in the calibration section; the pass-only
summary has 29 false positives, the difference being matching among all candidates), the ALT haplotype
is the reference with 60 bp of flank each side and the event. Its k-mers that span a junction
(`ALT_J`), and for insertions the k-mers inside the insert (`ALT_I`), are unique when absent
from the whole chr19 (count 0, both strands). REF k-mers spanning the reference breakpoints
and absent from the ALT (`REF_J`) are unique when they occur once in chr19. Fragments (read
names) in the window of the event plus 1 kb each side carry them, any MAPQ, soft clips and
unmapped mates included. Counts are from `kcount`, a one-pass canonical k-mer counter over
the contig, and from `samtools view` SEQ. Scratch scripts are outside the repository.

**Distribution, PASS calls (k = 31; 158 TP, 31 FP).** Classes by unique junction k-mers and
fragments carrying them (`fAJ`):

| Class | TP | FP |
|---|---:|---:|
| No unique junction k-mer (repeat-equivalent junctions) | 27 | 8 |
| Unique, no fragment | 25 | 6 |
| 1 to 4 fragments | 0 | 2 |
| 5 or more fragments | 106 | 15 |

By type. Deletions: TP 119, FP 26; `fAJ` of at least 5 for 70 TP and 11 FP. Insertions: TP
39, FP 5; `fAJ` of at least 5 for 36 TP and 4 FP. Cutting `fAJ` at 5 keeps 106 of 158 TP
and 15 of 31 FP (precision 87.6% against 83.6%). Cutting at 15 keeps 73 TP and 7 FP. At
k = 25 the cut at 5 keeps 96 TP and 12 FP.

**Completeness.** The share of a call's unique junction k-mers seen in at least one read.
Median 1.00 for TP (131 with unique junction k-mers) against 0.29 for FP (23). The FP
side separates, but TP with incomplete junctions are not rare: among calls with unique
junction k-mers, a cut at 0.5 removes 15 FP and 38 TP, and a cut at 0.9 removes 15 FP and 49 TP. Most of those TP have a breakpoint
a few bases from the reads' junction, in a repeat (for example the 311 bp call at 51,273,153:
its clipped reads place the right junction at 51,273,448, 16 bp before the call's end).
Truvari still matches such calls, so an exact-junction test removes true calls that the
score counts.

**Allele balance** `fAJ / (fAJ + fRJ)` (REF junction-unique fragments as the other side).
TP and FP both fill the low and high buckets: below 0.1, TP 27 and FP 11; 0.3 to 0.7, TP
43 and FP 7; 0.9 and above, TP 50 and FP 6.

**Recall test (oracle sequence, not a caller change).** The 803 chr19 truth events of at
least 50 bp that svx v35 misses (`FN`, matched by position to truvari's FN file), built from
their own truth sequence, against 175 truth events it finds (`TP-base`), and against 1,500
random deletions of 50 to 1,000 bp in the confident BED, at least 2 kb from any truth event
(the null):

| Group | n | Unique junction k-mer | 1+ fragments | 5+ fragments |
|---|---:|---:|---:|---:|
| Truth, missed by svx | 803 | 589 | 533 | 467 (58%) |
| Truth, found by svx | 175 | 141 | 129 | 127 (73%) |
| Random deletions (null) | 1,500 | 1,500 | 40 | 1 (0.07%) |

Missed truth by type: insertions 412 of 579 at 5+ fragments (480 with unique junction k-mers,
86% of those); deletions 55 of 224 (109 with unique junction k-mers, 50% of those). Most
missed deletions have no unique junction k-mer, which is the tandem-repeat class. The truth
sequences are used here as the oracle; a caller cannot know them, so this shows that the
reads carry the missed alleles, not that they can be found.

**Why it is not a filter.** With 15 of 31 PASS false calls (48%) carrying 5 or more
fragments with their own junction k-mers, presence in the reads does not separate true from
false calls. A false call whose allele is in the sample (a wrong representation of a nearby
real event, or a truth event matched by size and position) has the same reads as a true call.
Read placement, which the current support rule uses, catches that distinction no worse than
these k-mers do. The brief's expectation that wrong-size tandem-repeat calls have few unique
k-mers holds only weakly: 14 of 31 PASS false calls have no unique junction k-mer or no
fragment with one, against 52 of 158 true calls.

Rejected (none changed the calls; nothing committed):
- Replacing read-placement support with `fAJ` at 1, 5 or 15 (precision 86.2%, 87.6%, 91.2%
  against 83.6%; loses 52, 52 and 85 TP, respectively).
- Completeness at 0.5 or 0.9 as a PASS filter (loses 38 or 49 TP for 15 FP).
- k = 25 in place of 31 (cut at 5 keeps 96 TP and 12 FP).
- A rescue of filtered calls with `fAJ` of at least 5 (39 TP against 69 FP among filtered
  labelled candidates; precision 36%, too low to add).
- A rule that requires unique k-mers before a call may pass. That would remove 27 TP for 8
  FP, and an event with no unique sequence should not pass on k-mers alone.

**Open:** the recall result is an upper bound from oracle sequence. A test that finds the
junctions without the truth (for example the unexplained clip piles already written as
`<BRK>` records, using their consensus junction sequence, which is the other lane's
insertion class) would show how much of this reaches a call. Chr20 and whole-chromosome
scoring were not run, since no caller change was made.

## Insertions of unknown length from clip piles (uins, 2026-11-08, rejected)

Question: which features separate a real insertion's `<BRK>` pile from noise, and can a pile
that passes emit a PASS symbolic `<INS>` without SVLEN (counted by the location-aware score,
ignored by Truvari strict), with the clipped sequence on each side in INFO?

**Piles.** Of the 1,504 `<BRK>` records on chr19 sets 4 (clip piles with at least the
depth-scaled support, not explained by a call), 72 lie in a truth insertion's window, 11 in
a deletion's, and 1,421 in neither. Clip sequences were taken from the slices, MAPQ 20 or
more, clips of 10 bp or more. Per side, agreement is the number of reads sharing the most
common 12-mer within 30 bp of the clip junction (offset-tolerant, since aligners move a
junction within repeats). Anchored unmapped mates are unmapped reads whose mate is mapped,
within 400 bp. Allele fraction at a junction is clipped reads (clip of 10 bp or more, within
3 bp) over clipped plus reads aligned 10 bp each side through it.

| Feature (per pile) | Truth insertion piles (72) | Other piles (1,421) |
|---|---:|---:|
| Median agreement, right / left | 2 / 3 | 1 / 1 |
| Both sides agree on 3 or more reads | 21% | 6% |
| 3 or more anchored unmapped mates | 35% | 9% |
| Allele fraction at 0.25 or more (stronger side) | 64% | 39% |
| Mean clip quality 26 or more | 58% | 20% |
| Low-complexity consensus (half or more of 20-mer windows) | 19% | 36% |

Novelty of the consensus against the reference (exact 20-mers, within 1 kb and within 10 kb)
does not separate them: most piles are novel in both. Of 59 both-sided consensus sequences
that met a 3-read agreement, 14 matched an ALT, random or unplaced contig of hs38DH, with no
difference by label. Single rules are weak. Both sides agreeing on 3 or more reads keeps 15
truth piles and 89 others (14%); 8 or more on both keeps 6 and 4 (60%). No single feature or
pair reaches the 93% precision that a new call needs: each added false call needs about 13
true calls on sets 4 to leave location-aware precision unchanged.

**Rule (R1), chosen by search on chr19.** A grid of 4,800 combinations of the features above
(both sides, stronger side, anchored mates, allele fraction, quality) on the chr19 piles
found 2,669 with no false pile. R1 was the one with the most truth piles and no false pile
among simple, round thresholds: both sides at least 2 reads, the stronger side at least 3,
at least 2 anchored mates, allele fraction at least 0.4, mean clip quality at least 24. It
keeps 10 truth piles and no others on chr19 sets 4 (Python screen; the Rust build keeps 9).
Its neighbours are not all clean: 1 anchored mate instead of 2 adds 4 false piles, and quality
20 adds 2. This is a fitted rule, so it had to meet the held-out contig.

**Build (uins-v1).** The rule is in `call::insertion_piles`, run on the piles that
`breakends` reports, after the calls are merged. Clips of 10 bp or more and anchored
unmapped mates are collected in `scan.rs`. Calls are PASS `<INS>` without SVLEN, with
`LEFT_SVINSSEQ` (clipped sequence of reads aligned up to the breakpoint) and
`RIGHT_SVINSSEQ` (clipped sequence of reads aligned from it), `SUPPORT`, `REFR`, and genotype
from clipped against through reads. No filter was changed. Code: branch
`uins-insertion-piles`, commit fc26671, not merged.

| Build | chr19 sets4 strict | chr19 sets4 location | whole chr19 location | chr20 wide location | whole chr20 location |
|---|---:|---:|---:|---:|---:|
| svx v35 | 104 / 10 / 90.1% | 113 / 7 / 93.1% | 190 / 25 / 86.8% | 34 / 3 / 91.2% | 153 / 16 / 90.1% |
| uins-v1 | 104 / 10 / 90.1% | 128 / 7 / 93.6% | 201 / 26 / 86.8% | 39 / 4 / 89.5% | 169 / 17 / 90.3% |

Cells are found / FP / precision. Strict is unchanged on all four sets (whole chr19 175 / 29,
whole chr20 145 / 22). Location-aware unknown-length insertions at a truth insertion, against
those not, were 9 / 0 (sets 4), 7 / 1 (whole chr19), 3 / 1 (chr20 wide) and 12 / 1 (whole
chr20). On sets 4 the funnel moves one-end 45 to 38, no-allele 30 to 22, and
insertion-location 9 to 24.

**Decision: not adopted.** The added calls were 9 of 9 true on sets 4 but 3 of 4 on chr20
wide, and whole-chromosome precision moved by 0.03 points on chr19 and 0.2 points on chr20.
The rule was selected by search on chr19, and chr20 wide (held out) lost precision, so by
the rule for held-out contigs this is overfitting until shown otherwise. Whole chr20 gained
(12 true, 1 false), which is consistent with real gains but too small to choose the rule on.
The next step would need a pre-registered rule and a new held-out contig, not a tighter
threshold on these four sets.

Measured and not used: anchored unmapped mates alone (17% precision at 3 or more), allele
fraction alone (about 7% at 0.25 or more), and the wide-novelty and low-complexity conditions
added to the both-sided rule, which removed 20 and 8 false piles of 89 and at most one true
pile.

### v36 on whole chromosomes, both scores (2026-11-08)

| Chromosome | Caller | Strict found | FP | Precision | Location found | FP | Precision |
|---|---|---:|---:|---:|---:|---:|---:|
| chr19 | svx v35 | 175 | 29 | 84.7% | 190 | 25 | 86.8% |
| chr19 | svx v36 | 177 | 26 | 86.3% | 195 | 21 | 88.9% |
| chr19 | Manta | 138 | 16 | 89.0% | 191 | 9 | 94.5% |
| chr20 (held out) | svx v35 | 145 | 22 | 86.4% | 153 | 16 | 90.1% |
| chr20 (held out) | svx v36 | 149 | 23 | 86.1% | 158 | 16 | 90.4% |
| chr20 (held out) | Manta | 136 | 9 | 93.2% | 170 | 3 | 98.0% |

Whole chr19 funnel for v36: strict 177, ins-location 18, wrong-length 19, wrong-type 26,
filtered 325 (LowSupport 306, Unbridged 11, Small 8), one-end 63, no-allele 42, none 316.
On the location-aware score Manta leads on whole chromosomes, from insertions placed at
clip piles without a usable length.


## Read-pair evidence in genotyping and filtering (pe, 2026-11-07)

Question: do concordant fragments whose two reads both lie outside an event, the way
Manta's diploid model and DELLY/LUMPY's paired-end evidence use them, contradict calls that
the split-read and spanning-read evidence supports?

**Model.** For each call, the concordant fragments (inward pairs, MAPQ at least 20 on both
reads, span within the discordant limit of 1,038 bp) whose reads both end outside the
event's repeat-extended extent, plus the anchor, are informative. A fragment with reference
span `s` has density `p(s + n)` under an allele of net size `n` and `p(s)` under the
reference. The fragment starts that can show the event number `s - offset`, with `offset`
the footprint plus room for both reads and the anchor, the same for every allele. Starts are
Poisson at the contig's median depth over `2 * read length`. Observed fragment density within
20 kb of the calls was within about 5% of that rate for the calls checked in one window, so
the rate is not the weak point. The log likelihood at alternate fraction `f` is
`sum ln((1 - f) p(s_i) + f p(s_i + n)) - rate * ((1 - f) Z_ref + f Z_alt)`, with `Z` the
integral of density times room up to the discordant limit, plus a 0.1% outlier share per
fragment. The fractions are those of the genotypes (0.03, 0.5, 0.97).

A consequence limits every use: a fragment of span `s` shows a `L`-bp event only when
`s >= L + 2 (read + anchor)`, about 680 bp for a 300 bp event with 151 bp reads and the 20 bp
anchor, which is 1.8 insert sigmas above the median. Most fragments of a typical call are
therefore uninformative.

**Modes** (`svx call --pair-test`, default `off`):

- `off`: diagnostics only (`PN`, the informative fragment count, and `PLR`, the natural log
  likelihood ratio of the reference over the best alternate genotype, in INFO). Its records
  are identical to v36 on all chr19 sets-4 windows and on whole chr19.
- `filter`: `PairRef` when the reference beats the best alternate genotype by a likelihood
  ratio of at least 10, with at least 3 informative fragments.
- `joint`: the pair log likelihoods are added to the binomial read genotype before GT, GQ
  and QUAL are called, as Manta combines its evidence. No filter is added.

The thresholds (likelihood ratio 10, three fragments) were written here before any pair-based
run was scored in this round. An earlier attempt (killed, untracked scratch outputs, one
unscored panel label) had the same thresholds and no scores; its code was reviewed and
rebuilt here.

**Scores.** Strict is Truvari with GIAB settings, location-aware as in AGENTS.md. Cells are
found / FP / precision. The `off` build equals v36 on every set.

| Build | chr19 sets 4 strict | chr19 sets 4 location | chr20 wide strict (held out) | chr20 wide location |
|---|---|---|---|---|
| svx v36 (= off) | 106 / 10 / 90.3% | 117 / 7 / 93.2% | 33 / 3 / 91.2% | 34 / 3 / 91.2% |
| filter (PairRef, LR 10) | 106 / 10 / 90.3% | 117 / 7 / 93.2% | 33 / 3 / 91.2% | 34 / 3 / 91.2% |
| joint | 106 / 10 / 90.3% | 117 / 7 / 93.2% | 33 / 3 / 91.2% | 34 / 3 / 91.2% |
| size, footprint shared with the alternate (rejected) | 93 / 10 / 89.1% | 104 / 7 / 92.4% | not run | not run |
| size, alternates within the footprint (rejected) | 101 / 10 / 90.0% | 112 / 7 / 93.0% | not run | not run |
| Manta | 77 / 8 / 90.0% | 104 / 3 / 96.8% | 35 / 1 / 96.8% | 43 / 0 / 100% |

| Build | whole chr19 (986 truth) strict | whole chr19 location | whole chr20 (804 truth, held out) strict | whole chr20 location |
|---|---|---|---|---|
| svx v36 (= off) | 177 / 26 / 86.3% | 195 / 21 / 88.9% | 149 / 23 / 86.1% | 158 / 16 / 90.4% |
| filter | 176 / 25 / 86.7% | 194 / 20 / 89.4% | 148 / 22 / 86.6% | 157 / 15 / 90.9% |
| joint | 177 / 26 / 86.3% | 195 / 21 / 88.9% | 149 / 23 / 86.1% | 158 / 16 / 90.4% |
| Manta | 138 / 16 / 89.0% | 191 / 9 / 94.5% | 136 / 9 / 93.2% | 170 / 3 / 98.0% |

The filter's funnel differs from v36's only by one truth event on each chromosome, moved from
`strict` to `filtered:PairRef` (whole chr19: strict 177 to 176, PairRef 1; whole chr20:
149 to 148, PairRef 1). The joint build changed genotypes on 868 of 5,123 sets-4 records
(for example 0/0 to 0/1 at a few sites, and LowQual and RefGenotype flags), and no
Truvari outcome changed on any set.

**Informative fragments and the truth (whole chr19, PASS calls, Truvari labels).** Calls
matched by Truvari (`tp-comp`) against false calls (`fp`), by informative fragment count:

| Informative fragments | True | False |
|---|---:|---:|
| 0 | 44 | 10 |
| 1 to 2 | 17 | 5 |
| 3 to 4 | 24 | 4 |
| 5 to 9 | 48 | 5 |
| 10 or more | 31 | 2 |

Among calls with at least 3 fragments, `PLR` has median -3.4 for true calls and -0.8 for
false ones. The likelihood ratio of 10 fires on one true and one false call on whole chr19,
and on one true and one false call on whole chr20 (aggregate counts only). A looser
cut, `PLR` at least 0, would reject 22 true calls to catch 3 false ones on chr19, and 23 true
calls to catch 3 false ones on chr20, so it is not a usable rule.

Homozygous calls with no reference reads: 86 PASS `1/1` calls with `REFR` 0 on whole chr19
(74 true, 9 false, 3 neither matched nor counted as false), and 58 of them have at least 3 informative
fragments. Deletions where truth is an expansion: 26 wrong-type truth events on whole chr19
(22 insertions, 4 deletions); PASS deletions lie within 150 bp of them, 6 false calls and 4 true.
Of the six false calls, three have no informative fragment and three have 1 to 5, with `PLR`
from -9.8 to +0.2. None is contradicted by its fragments at a likelihood ratio of 10, so the
pair evidence does not separate these calls here. Four true deletions lie in the same windows.

**Cost.** On one 1 Mb window (chr19_02.8M, shared machine, three runs each): v36 about 2.3 s, `off`
about 2.3 s, `joint` about 2.4 s, `filter` about 2.5 s. Only the `filter` mode, which adds nothing to the
genotypes, is a visible cost.

**Rejected and limits.**

- **Size test (PairSize).** The first version compared alternative sizes by the same
  likelihood, with the footprint of the largest alternative, and removed 13 true calls on
  sets 4 and no false ones (93 / 10). A second version kept alternatives within the called
  footprint, so every allele saw the same fragments, and removed 5 true calls with no false
  one removed (101 / 10). Short deletions were the ones lost. The size test stays out of the
  code. Both versions lose true short deletions. The likely reason is that the size comparison
  rests on the far tail of the insert distribution, whose shape the library estimate does not fix.
- **An earlier size grid bug.** The first size grid kept the called footprint for every
  alternative size, so alternatives were scored on fragments chosen for another allele.
  Review found it; the size code was then rebuilt as above.
- **Joint genotypes.** Genotypes move, and no scored outcome does. Manta-style joint scoring
  needs a pair signal that is both present and separable, which these events mostly lack.
- **Filter as a default.** The filter changes one call on each chromosome (precision +0.4 and
  +0.5 points, recall -1 event each, on whole chr19 and held-out chr20). That is within what
  one call can move, and it is below the 2% step that AGENTS.md asks for. It stays opt-in
  (`--pair-test filter`) and is not the default.

The `off` default keeps the diagnostics (`PN`, `PLR`) in the VCF. The filter could be made
the default only with a rule chosen before results on a new held-out contig.

## Unknown-length insertions in tandem repeats (lenh, 2026-11-08, rejected as default)

Question: should an assembled insertion whose reads do not establish its length be written
as `<INS>` without SVLEN, so that Truvari neither matches nor penalizes it while the
location-aware score counts it where it lies? The three truncated false positives named in
the brief (6995489, 29010245, 18442158) are the motivating cases.

**When the length is established.** A read fixes an insertion's length in two ways. (a) A
read that carries the whole event with unique anchors on both sides (`SPAN` alt at least
1, on the alternate haplotype) states the length directly. (b) Outside a tandem repeat, reads
that fit the haplotype at every base (`BRIDGE`, enforced by the Unbridged filter) determine
the sequence, and so its length; a chain of overlapping reads through a unique insertion
cannot be shifted by a different length without mismatches at the overlap. Inside a tandem
repeat, neither suffices for copy number: an interior read fits every copy count, so
`BRIDGE` is satisfied by a wrong count, and only (a) fixes the count. Hence the rule: an
assembled insertion is unknown-length when its reference event lies in a tandem repeat
and no alternate read spans it (`SPAN` alt 0). Gap, split and mobile-element calls carry
their own sequence or consensus, so they are not affected. `TANDEM` marks a reference event
in a tandem repeat of at least two copies (periods up to 100, the `repeat_extent` used
elsewhere); it is broad, covering 197 of 242 assembled insertions on sets 4 (81%).

**Build (lenh-v3, opt-in `--unknown-length-ins`, default off).** `TANDEM` is always written
to INFO (no call changes; the default output matches v36 on all 33 chr19 windows of sets 4
apart from that flag). With the flag, an assembled insertion that is unknown-length is
written as `<INS>` with `END`, `MINLEN` (the assembled net size, a lower bound), `INSSEQ` (the
assembled inserted sequence, up to 10 kb) and `IMPRECISE`, and no SVLEN. Assembled insertions
have no separate left and right clip sequences, so the assembled sequence stands for the
inserted-sequence evidence. Code: `Call::length_established`, `vcf::record`, `main.rs`
(`Call.tandem` from `asm::Found.tandem`).

**Why the location-aware score cannot move.** An unknown-length PASS insertion counts as
found at a truth insertion and as false elsewhere. A wrong-length PASS insertion counts the
same way (it is moved from strict false positives), so only strict Truvari results change.
The change can raise strict precision only by dropping calls out of the strict comparison,
and it cannot raise location-aware precision.

**Cross-tab (sets 4, PASS assembled insertions, v36 calls with TANDEM).**

| Tandem | SPAN alt | Strict TP | Location only | Other FP |
|---|---|---:|---:|---:|
| no | 0 | 2 | 0 | 0 |
| no | 1 or more | 0 | 0 | 0 |
| yes | 0 | 8 | 1 | 1 |
| yes | 1 or more | 4 | 1 | 0 |

The rule's unknown set is the yes/0 row: 8 strict TP and 1 location-only (6995489, the
truncated call). The other two named cases have SPAN 1 (29010245) or 2 (18442158), so the
rule does not reach them. Among the 8 strict TP, the call length equals the truth size in
most cases (64 vs 64TR, 52 vs 52TR, 55 vs 55, 114 vs 114TR, 224 vs 224TR), so the rule
removes correct calls.

Alternatives looked at, not run. UNEXP does not separate them (the 8 strict TP sit at 2 to 88, the truncated call at 38, the other false call at 31): the two named truncated cases with SPAN 1 or 2 have UNEXP 124 and 153, but
a threshold on UNEXP would be chosen on those cases, so it is not tested. Requiring SPAN 1
or more for every assembled insertion, not only in repeats, would also drop the 2 non-tandem
strict TP (an upper bound on the loss, from the same table). Deletions: the same condition
(tandem, SPAN 0) selects 7 strict TP and 4 FP among PASS assembled deletions on sets 4. A
deletion's length is fixed by its reference breakpoints, not by sequence the reference lacks,
but copy number in a repeat is ambiguous in the same way, so the argument is symmetric and
the count is not in favor. Deletions are not changed.

**Results.** Cells are found / FP / precision. Location-aware found and FP are identical on
all four sets. The opt-in run is `--unknown-length-ins`.

| Set | Build | Strict | Location-aware |
|---|---|---:|---:|
| chr19 sets 4 | svx v36 | 106 / 10 / 90.3% | 117 / 7 / 93.2% |
| chr19 sets 4 | opt-in (lenh-v3u) | 95 / 9 / 90.4% | 117 / 7 / 93.2% |
| whole chr19 | svx v36 | 177 / 26 / 86.3% | 195 / 21 / 88.9% |
| whole chr19 | opt-in | 156 / 25 / 85.6% | 195 / 21 / 88.9% |
| chr20 wide (held out) | svx v36 | 33 / 3 / 91.2% | 34 / 3 / 91.2% |
| chr20 wide (held out) | opt-in | 25 / 3 / 88.9% | 34 / 3 / 91.2% |
| whole chr20 (held out) | svx v36 | 149 / 23 / 86.1% | 158 / 16 / 90.4% |
| whole chr20 (held out) | opt-in | 124 / 18 / 87.0% | 158 / 16 / 90.4% |

Funnel changes (opt-in against v36). On sets 4, strict 106 to 95 and ins-location 11 to 22; on
whole chr19, strict 177 to 156 and ins-location 18 to 39; on chr20 wide, strict 33 to 25 and
ins-location 1 to 9; on whole chr20, strict 149 to 124 and ins-location 9 to 34. Every other
category is unchanged.

Whole chromosomes give mixed strict precision: down 0.7 points on chr19 (development) and up
0.9 on chr20 (held out), with strict recall down 10 to 24% (relative) in the four sets. The strict
false positives removed are few (1 on sets 4, 1 on whole chr19, 5 on whole chr20), against 11,
21 and 25 strict true positives lost.

**Decision: not adopted as the default.** The rule is principled (it follows where reads
establish copy number), but in these data it removes correct calls, not truncated ones, and
it cannot move the location-aware score. The flag stays opt-in so the numbers reproduce. The
open question is a separator for truncated calls in repeats: SPAN and BRIDGE do not provide
one, and a UNEXP rule would need a pre-registered threshold tested on chr20 before any use.

## Population SV catalog as a prior (pop, 2026-11-08, neutral; opt-in)

`--population-sv VCF` (default off) reads gnomAD-SV v4.1 sites for the contig being scanned
(chr19: 36,334 PASS DEL/INS/DUP records; chr20: 27,399; only one contig is held in memory).
A call matches a catalog allele when a breakpoint lies within the tandem repeat around the
event plus 100 bp (the repeat extent at either breakpoint), with size ratio at least 0.7
(`similar`, as in Truvari). DEL matches on both breakpoints; INS on its position; DUP as an
insertion at either junction of the duplicated segment. The highest matching AF is used.

The prior was fixed before running. A matched allele's haplotype costs
`--hap-prior - bonus` in the pair choice, with `bonus = min(ln(AF / 1e-3), 5)` nats: zero
below AF 1e-3 (fewer than about 126 carriers of about 126,000 alleles, too little to tell a
population allele from a private one), and capped at 5 nats, half of `--hap-prior`, which
reaches AF about 0.15. Reads still decide; the prior cannot create an allele the reads do
not favor. `--population-no-prior` keeps only the `POPAF` annotation.

**Circularity.** Whether HG002 (NA24385) or its parents are in gnomAD-SV v4.1 is not
established. The gnomAD v4 SV announcement (https://gnomad.broadinstitute.org/news/2023-11-v4-structural-variants)
describes 63,046 unrelated genome-sequenced samples, cites 15 HGSVC samples for long-read
precision checks (without saying they are in the callset), and names neither HG002 nor its
family, nor GIAB. The bound: a site enters the prior only at AF of at least 1e-3, about 126
alleles. One carrier changes such an AF by under 1%, so the bonus by under 0.01 nats. An
allele carried only by HG002 falls below the floor and earns nothing. The GIAB truth was
built from the HG002 reads and not from gnomAD, so no label leaks through the catalog.

Chr19 sets 4 (PASS calls, strict and location-aware; Manta and v36 from the tables above):

| Variant | Strict found | FP | Precision | Location found | FP | Precision |
|---|---:|---:|---:|---:|---:|---:|
| v36 (baseline) | 106 | 10 | 90.3% | 117 | 7 | 93.2% |
| pop-p1: prior and POPAF | 106 | 10 | 90.3% | 117 | 7 | 93.2% |
| pop-f0: NovelRepeat filter only | 96 | 7 | 92.2% | 103 | 5 | 94.4% |
| pop-f1: prior and NovelRepeat filter | 96 | 7 | 92.2% | 103 | 5 | 94.4% |
| pop-s1: prior, support floor 2 for matched (rejected) | 107 | 12 | 88.7% | | | |

Whole chr19 (986 truth; v36 strict 177/26, location 195/21):

| Variant | Strict found | FP | Precision | Location found | FP | Precision |
|---|---:|---:|---:|---:|---:|---:|
| v36 | 177 | 26 | 86.3% | 195 | 21 | 88.9% |
| pop-p1 | 177 | 26 | 86.3% | 195 | 21 | 88.9% |
| pop-f0 | 161 | 21 | 87.6% | 174 | 17 | 89.9% |

Chr20 held out, wide (161 truth; v36 33/3, location 34/3) and whole chr20 (804 truth; v36
strict 149/23, location 158/16), aggregate:

| Variant | Chr20 wide strict | FP | Whole strict | FP | Whole location | FP |
|---|---:|---:|---:|---:|---:|---:|
| v36 | 33 | 3 | 149 | 23 | 158 | 16 |
| pop-p1 | 33 | 3 | 149 | 23 | 158 | 16 |
| pop-f0 | 30 | 2 | 138 | 17 | 144 | 12 |

The funnel shows what the prior does. On chr19 sets 4 it moves 7 truth events from
`no-allele` to `filtered:LowSupport` (25 to 18), and it leaves the strict set unchanged. On
whole chr19 `no-allele` falls from 42 to 35 and `LowSupport` rises from 306 to 314. The
prior reaches the right allele, but reads do not support it enough.

What catalog matches say about truth (chr19 sets 4, all records scored with filters
ignored, so this includes the filtered ones; `pop-p1`):

| Records | Matched TP | Unmatched TP | Matched FP | Unmatched FP |
|---|---:|---:|---:|---:|
| PASS | 49 | 44 | 5 | 5 |
| LowSupport (alone or with other filters) | 18 | 19 | 38 | 143 |

Matching is informative: 51% of truth-scored records match a catalog allele, against 22%
of false ones. Among PASS calls, though, it does not discriminate (91% against 90%),
because the filters already remove most false calls. Among LowSupport records, a match
gives about 1 TP to 2 FP (18 TP, 38 FP). So a rescue rule is not justified: a support relaxation for
matched alleles would have to pass records that are about one-third true, and the
measurement agrees (pop-s1: +1 TP, +2 FP on sets 4).

Rejected variants:
- **Support floor for matched alleles (pop-s1).** The depth fraction of `LowSupport` is
  dropped for matched alleles (absolute floor 2). +1 TP, +2 FP on sets 4; not run further.
  Code removed.
- **NovelRepeat filter (pop-f0, pop-f1).** Assembled calls inside a tandem repeat (extent of
  at least 20 bp at a breakpoint) that no alternate read spans, and that match no catalog
  allele, are marked `NovelRepeat`. Sets 4 loses 10 TP and removes 3 FP; the 10 lost TP are
  all true tandem-repeat events of 50 to 299 bp. A true event in a repeat longer than a read
  is seldom spanned, so spanning is not a class signal. Whole chr19 loses 16 TP for 5 FP,
  chr20 aggregate 11 TP for 6 FP. Code removed.

Costs and limits. The whole-genome gnomAD VCF is 1.7 GB, and the catalog reader scans the
whole file once for each contig it is given, so use the per-chromosome files. Whole chr19
took 102 s to call with the prior (run concurrently with other agents, so not a timing
comparison). The change to default output is nil: the default run matches v36 byte for byte
on the chr19_01M window, and the prior-only run differs only in the POPAF annotation.

Verdict: opt-in, neutral on every score, kept for the POPAF annotation and as a place to
test a better prior. It is not a caller improvement, and it should not be defaulted.

## Round of 2026-11-08: four precision ideas, none adopted

Read-pair evidence (pe), length-honest insertions (lenh), read-backed SNP phasing (ph1)
and a population SV catalog prior (pop) were each tested on v36 (sections above). None
improved precision without a recall cost large enough to reject it, so the caller is
unchanged at v36. The opt-in flags named in those sections (`--pair-test`,
`--unknown-length-ins`, `--population-sv`) were not merged; their code is on the branches
worktree-agent-a0d18673b9d0b5cce (pe, 957375e), worktree-agent-a16e75ce9039e5883 (lenh,
df51565) and worktree-agent-a844080ae09672f65 (pop, 379d074). Phasing code was reverted on
its own branch (worktree-agent-a6d218087eb5e1169).

What the round showed:
- Spanning read pairs are uninformative for most events at this library (a fragment must
  exceed the event plus two reads and anchors), and the contradiction test fired on one
  true and one false call per chromosome.
- Writing tandem-repeat insertions without spanning reads as unknown-length cannot change
  the location-aware score (a call at a truth insertion counts either way) and cost strict
  recall, mostly correct-length calls.
- SNP phase holds for true heterozygous calls, but reference reads carry the ALT-side
  allele about 9% of the time in true calls, and every rule removed more true than false.
- gnomAD-SV matches separate true from false records overall (51% against 22%) but not
  among PASS calls (91% against 90%), so a prior changes nothing that reaches PASS; HG002 is
  not named in gnomAD-SV v4.1's sample description.

## Novel 31-mer discovery (nkd, 2026-11-08, rejected as a default)

Hypothesis. Missed events in the `none` and `one-end` classes never get an assembly window,
because no run of clip or gap signal from three fragments marks them. Their reads still carry
31-mers absent from the reference (the oracle in the kmer section), so a trigger built on
sample-novel 31-mers, as NovoBreak and SVDSS use them, might open windows where assembly then
finds the allele.

**Trigger as built** (`novel.rs`, `scan.rs`, `main.rs`; on by default, `--no-novel-trigger`
turns it off). The reference set is the contig's canonical 31-mers (chr19: 48.5 million,
sorted, deduplicated, bucketed on the top 24 bits; about 0.5 GB), built once per contig. A
read's 31-mer is a candidate when it is not wholly inside an aligned block with at most one
mismatch: it overlaps a soft clip of 10 bp or more, an insertion or deletion of any size, or
two or more mismatches (a clip under 10 bp counts as a mismatch), or the read is of MAPQ below
10 or is an unmapped mate placed at its anchor (all its 31-mers). Reads are decoded only when
they can carry a candidate (low MAPQ, a non-M CIGAR, or an edit distance of 2 or more).
A candidate absent from the reference set is novel. A novel 31-mer is solid where three
distinct fragments carry it within 300 bp, tracked in a sliding window over the coordinate-sorted
reads (no contig-wide table). Solid fragments are grouped by anchor, and a group of three
fragments is a locus. A locus gets a window only where no signal window already overlaps it,
with the existing repeat extension, flank and 3 kb cap. The existing filters are unchanged.
Diagnostics: `SVX_NOVEL_DUMP=PREFIX` writes the windows (with source) and solid entries (with
candidate kind).

**Step 1: measurements on whole chr19 (development, no truth in the caller).** The trigger
ran once with the dumps; the truth events are joined to the funnel categories.

| Funnel category (v36) | events | signal window covers | novel window only | no window |
|---|---:|---:|---:|---:|
| none | 316 | 278 | 12 | 26 |
| one-end | 63 | 63 | 0 | 0 |
| filtered:LowSupport | 306 | 269 | 16 | 21 |

Most `none` events already have a window, so window opening is not what loses them. The
trigger could open at most 38 more for `none` (26 uncovered and 12 novel-only), before the
assembly would still have to build the allele. The assembly already fails there (see the
tandem-repeat sections), so this ceiling is small.

Cluster precision (a window overlaps a truth event's nearby region: TR extent plus 200 bp, or
500 bp outside a TR). A random 1 kb window in the confident BED is near a truth event 4.15% of
the time, so these shares are at or below chance:

| Windows | count | near truth | share |
|---|---:|---:|---:|
| signal (clip and gap piles, v36) | 22,033 | 814 | 3.7% |
| novel (trigger) | 10,459 | 140 | 1.3% |

Novel windows by the candidate kind that dominates their solid entries: unexplained (clip of
10 bp or more, indel) 7,145 windows, 0.9% near truth; mismatch cluster 2,703, 1.7%; all-31-mers
of low MAPQ or unmapped reads 611, 5.1%. The solid entries (11.7 million, about 200 per kb)
are of the same kinds (6.5 million, 2.8 million and 2.5 million).

Why it is noisy. Solid novel 31-mers are almost everywhere. Of 1,500 random 1 kb positions
(more than 2 kb from truth), 49% have three or more distinct fragments with solid novel
31-mers within 500 bp (median 1), against 95% of truth events (median 36). The three-fragment
rule therefore flags about half of random 1 kb positions, and the truth events differ only in
their higher counts. The source of the background was not separated further (two-mismatch clusters from the
sample's own sequence, and diverged repeat copies in low-MAPQ reads are the likely ones). A
stricter solidity rule, or one that uses only the unexplained kind, would be a parameter change
on chr19 without a new reason, and none of the kinds is above chance, so none was tried.

**Step 2: panel and whole-chromosome results.** Build `nkd-v2` (the trigger on, as the brief
asked), against svx-v36 and Manta. Cells are found / FP / precision.

| Set | svx v36 strict | nkd-v2 strict | Manta strict | svx v36 location | nkd-v2 location | Manta location |
|---|---|---|---|---|---|---|
| chr19 sets 4 (development, 570 truth) | 106 / 10 / 90.3% | 106 / 11 / 89.4% | 77 / 8 / 90.0% | 117 / 7 / 93.2% | 117 / 8 / 92.3% | 104 / 3 / 96.8% |
| chr19 whole (development, 986 truth) | 177 / 26 / 86.3% | 179 / 27 / 86.0% | 138 / 16 / 89.0% | 195 / 21 / 88.9% | 197 / 22 / 88.6% | 191 / 9 / 94.5% |
| chr20 wide (held out, 161 truth, aggregate) | 33 / 3 / 91.2% | 33 / 3 / 91.2% | 35 / 1 / 96.8% | 34 / 3 / 91.2% | 34 / 3 / 91.2% | 43 / 0 / 100% |

Whole chr20 was not run: the panel did not look promising, as the brief's rule requires.
The trigger-off build (`--no-novel-trigger`) reproduces v36 exactly: identical records on whole
chr19 and identical panel scores on sets 4.

Funnel changes (strict categories).

| Set | none | one-end | LowSupport | no-allele | wrong-type |
|---|---:|---:|---:|---:|---:|
| sets 4, v36 to nkd-v2 | 179 to 176 | 44 to 46 | 177 to 177 | 25 to 25 | 8 to 9 |
| whole chr19, v36 to nkd-v2 | 316 to 311 | 63 to 65 | 306 to 305 | 42 to 43 | 26 to 27 |
| chr20 wide, v36 to nkd-v2 | 47 to 46 | 10 to 10 | 40 to 41 | 9 to 9 | 6 to 6 |

Added calls. The trigger adds 3 PASS calls on whole chr19 (none removed), and each lies in a
novel-only window: chr19:468804 (80 bp deletion, true), chr19:9548945 (135 bp deletion, true),
and chr19:36728738 (224 bp deletion, false). That is 2 true to 1 false, against the bar of 10
true to 1 false, so the precision bar is not met. On sets 4 the change is one more false call and
no truth event gained or lost.

Runtime and memory (same machine, under the shared lock).

| Run | Caller time | Peak RSS |
|---|---:|---:|
| Whole chr19, `--no-novel-trigger` (= v36) | 98 s | 0.54 GB |
| Whole chr19, trigger on | 232 s | 1.36 GB |
| Panel sets 4 (33 windows), trigger off | 64 s (2 s per window) | |
| Panel sets 4 (33 windows), trigger on | 191 s (about 6 s per window) | |

The added time is the chromosome-wide reference set (about 3 to 4 s, paid again by each
1 Mb panel window, since each slice is its own process), and about 120 million candidate
31-mers, 85 million of them novel, handled on the scan. The trigger added about 130 s to the
whole-chromosome run.

Verdict: rejected as a default. The trigger's windows are near truth 1.3% of the time, against
3.7% for clip piles and a chance rate of 4.2%, and it adds calls at 2 true to 1 false, far
below the 10 to 1 bar. The window-opening ceiling is small (38 `none` events at most). The branch keeps the code
on by default, as the brief asked; `--no-novel-trigger` gives v36 exactly. Unit tests (18)
pass. Not done: a stricter solidity rule, an unexplained-only trigger, and any test of the
background source; these were not justified by the step-1 numbers.

Scripts for the measurements are kept in the session scratchpad (not in the repository):
`nkd_measure.py` (window coverage, fragment counts), `nkd_measure2.py` (cluster precision and
candidate kinds) and `nkd_added.py` (added calls with their Truvari status).

## Unexplained novel k-mers (unx, 2026-11-08, rejected as a filter; metrics kept as INFO)

Question: do the reads at a locus carry solid 31-mers that the reference lacks and that a
call's chosen haplotypes do not contain? A complete allele should explain nearly all of
them, so the count separates a complete call from a wrong or partial representation. This
is the converse of the kmer section above, which tested the call's own junction k-mers.

**Build.** `novel.rs`. The reference is the canonical 31-mers of the whole contig, sorted
and deduplicated (`ContigKmers`, built once per contig; about 0.5 GB for chr19). Locus
reads are those `assemble` already uses (primary reads trimmed to the window plus 30 bp,
and unmapped mates placed there). A read k-mer is novel when the contig lacks it. A novel
k-mer is ignored when its read occurrence lies in one aligned block of the read with at most
one mismatch against the reference (a sample SNP); `LocusRead.ref_pos` carries the
alignment. Unaligned reads skip that test. A novel k-mer is solid in 3 or more fragments. It
is explained when the chosen haplotype pair (padded with 200 bp of flank) holds it. INFO
fields: `UNX` (solid and unexplained), `EXP` (solid and explained), `UFRAG` (fragments with
an unexplained k-mer). Assembled calls take their window's values. Direct calls are measured
on reads over the event plus 150 bp, against the reference with the event applied (spans
above 10 kb and imprecise insertions have none).

**Calls unchanged.** The metrics-only build reproduces v36's calls: identical records in
all 33 chr19 sets-4 windows, and whole chr19 177 TP, 26 FP. Peak RSS is 1.04 GB against
545 MB for v36 (whole chr19); the contig k-mer set is most of the difference. Novelty costs
about 25 s of a 122 s call. It is INFO-only, so it could be made opt-in.

**Distribution (whole chr19, labelled by the GIAB whole-chromosome benchmark; PASS calls
only).** Labels: TP is in `tp-comp`, FP in `fp`; 164 TP and 26 FP are labelled.

| Group | n | UNX 0 | UNX 5+ | UNX 20+ | median UNX | median UNX / (UNX + EXP) |
|---|---:|---:|---:|---:|---:|---:|
| TP, all | 164 | 51% | 41% | 28% | 0 | 0.02 |
| FP, all | 26 | 23% | 77% | 62% | 43.5 | 0.92 |
| TP assembled | 132 | 59% | 32% | 18% | 0 | 0.00 |
| FP assembled | 19 | 32% | 68% | 53% | 25 | 0.75 |
| TP direct, precise | 20 | 20% | 75% | 70% | 25 | 0.56 |
| FP direct, precise | 5 | 0% | 100% | 100% | 166 | 0.95 |
| TP direct, pair-only | 12 | 17% | 83% | 67% | 34.5 | 1.00 |
| FP direct, pair-only | 2 | 0% | 100% | 50% | 425 | 1.00 |
| TP deletion, TR | 109 | 55% | 36% | 24% | 0 | 0.00 |
| FP deletion, TR | 19 | 32% | 68% | 53% | 25 | 0.92 |
| TP insertion, TR | 34 | 41% | 56% | 41% | 7.5 | 0.05 |
| FP insertion, TR | 5 | 0% | 100% | 100% | 157 | 0.62 |

Tandem-repeat status is a port of `repeat_extent` at each breakpoint. The direct-call
rows are not a clean test: a breakpoint a few bases off, or a sample small indel the
haplotype lacks, makes its junction k-mers unexplained even for a true call. In the chr19:30.8M
window, the unexplained k-mers of a true deletion at 30,796,449 (unexplained 91, explained
0) lie 1 to 4 kb from it, at 30,797,000 to 30,801,000, in neighbouring sequence that its
own window does not reach. Unaligned mates were not the source there: all 832 unexplained
solid k-mers over its 20 loci were supported by aligned reads.

**Rescue of filtered calls.** Among non-PASS calls of at least 50 bp, 95 lie near a truth
event of the same type and size (approximate: 500 bp and 0.7 size similarity, not Truvari).
Of these, 33 have UNX of 20 or more, against 951 of 3,577 other filtered calls. A rule
that rescues high-UNX filtered calls would add about 30 true calls for about 950 false ones.
Not pursued.

**Rules tried.** Each was built and measured on the chr19 sets-4 panel and on whole chr19.

- (b) Pair choice: among pairs within `hap_prior` nats of the best, the pair that explains
  the most solid novel k-mers. No change in PASS calls on chr19 sets 4 (125 and 125) or on
  whole chr19 (211 and 211, identical scores). Not committed; code reverted.
- (a) Window retry. A locus whose chosen pair leaves UNX of 20 or more, with UNX at least
  EXP, is assembled again over a window that reaches its unexplained k-mers within 1 kb
  beyond the window (at most `max_window`). The wider result is kept when it leaves fewer
  unexplained. Retried 60 loci and kept 21 on sets 4, changing three PASS calls, all deletions
  of 50 bp or less (not scored). Whole chr19: 177 TP and 27 FP (v36: 26). Against v36's
  PASS records, one deletion at 950 kb changed size, one at 38.86 Mb was lost, and two
  deletions at 6.70 Mb were added (55 and 122 bp, so the extra FP). Rejected. Commit d48da98.
- (c) Bare filter, `Unexplained` (non-PASS), for assembled calls with UNX of 20 or more and
  UNX at least EXP. Pre-registered before any chr20 run: the rule and its origin (chr19
  distributions only) were written to a note with a timestamp at 15:54Z, 2026-11-08, and the
  threshold was chosen from those chr19 numbers, so chr20 is the only held-out check.
  Results below. Rejected; commit 3cb45b4 (the code is removed in 4078b22).

**Scores.** Strict Truvari (GIAB settings) and location-aware, found / FP / precision.

| Set | svx v36 | unx-c1 (c) | Manta |
|---|---|---|---|
| chr19 sets 4, strict | 106 / 10 / 90.3% | 102 / 8 / 91.8% | 77 / 8 / 90.0% |
| chr19 sets 4, location | 117 / 7 / 93.2% | 111 / 6 / 93.9% | 104 / 3 / 96.8% |
| chr20 wide (held out), strict | 33 / 3 / 91.2% | 31 / 1 / 96.7% | 35 / 1 / 96.8% |
| chr20 wide (held out), location | 34 / 3 / 91.2% | 32 / 1 / 96.7% | 43 / 0 / 100% |
| whole chr19, strict | 177 / 26 / 86.3% | 169 / 18 / 89.7% | 138 / 16 / 89.0% |
| whole chr19, location | 195 / 21 / 88.9% | 179 / 16 / 90.9% | 191 / 9 / 94.5% |
| whole chr20 (held out), strict | 149 / 23 / 86.1% | 143 / 16 / 89.6% | 136 / 9 / 93.2% |
| whole chr20 (held out), location | 158 / 16 / 90.4% | 150 / 10 / 93.5% | 170 / 3 / 98.0% |

Precision rises on all four score sets on both chromosomes, but the recall cost is not
little: whole chr19 loses 8 strict and 16 location-aware found events (4.5% and 8.2%); whole
chr20 loses 6 and 8 (4.0% and 5.1%). About half of the calls it removes are true (chr19
strict: 8 true, 8 false), so it trades recall for precision one for one. The sets-4 losses
were all tandem-repeat deletions of 50 to 299 bp. Whole chr19 funnel for c1 (v36 in
brackets): strict 169 (177), ins-location 10 (18), wrong-length 14 (19), wrong-type 13 (26),
filtered 323 LowSupport, 11 Unbridged, 10 Small, 5 Unexplained (v36: 306 LowSupport, 11
Unbridged, 8 Small, no Unexplained), one-end 63 (63), no-allele 42 (42), none 326 (316).

**Runtime and memory** (whole chr19 call alone, `/usr/bin/time -v`, shared machine). v36:
1 min 38 s, 545 MB. Metrics build: 2 min 01 s, 1.04 GB, of which novelty 25 s. Filter build
(same work): 2 min 23 s, 1.04 GB. Pair-choice build: 2 min 11 s, 1.04 GB.

**Why it is not a filter.** The unexplained count does separate calls, which is the
useful result: 82% of true assembled calls leave fewer than 20 unexplained k-mers, against
47% of false ones. But the separation is not clean enough to remove calls without
recall cost. True calls in neighbouring unrepresented sequence (the unexplained k-mers
lie beyond their own window) and direct or pair-only calls with imprecise breakpoints both
carry high counts. Retrying the window found no better allele there, and the pair choice
never changed a call.

**Open:** the explanatory k-mers may need a locus for the neighbouring sequence, that is an
assembly seeded at the cluster of unexplained k-mers rather than an extended window. A
test that scores breakpoint error for direct calls would separate imprecise representation
from missing alleles. The threshold of 20 is not calibrated against a null (complete calls
at random loci), which would be the next step before any filter.

Branch `worktree-agent-a058d220d6937c7a8` (not pushed). Commits: 9d103cc (metrics, WIP),
d48da98 (window retry, WIP, rejected), 3cb45b4 (bare filter, WIP, rejected), 4078b22
(metrics kept, filter removed; the code the default calls come from). The final tree equals
9d103cc in `crates/svx`, so calls match v36.

## Joint genotyping of candidate alleles (jgt, 2026-11-08, rejected as a default)

Question: do the candidate alleles of a locus compete for the same reads? Each assembly
window chooses its own pair, and direct calls are genotyped alone, so a right allele from
another source or window is never offered against a wrong one. A joint choice over every
candidate at a locus (Paragraph, GraphTyper, Octopus style) might recover LowSupport
tandem-repeat deletions and demote VNTR false positives.

**Step 1: bound from existing candidates (whole chr19, v36, 986 truth; 306 LowSupport).**
Candidates are every svx record of type DEL or INS in `svx-v36.chr19.vcf.gz`, filtered or
not. A candidate matches a truth event when its type agrees, sizes are within 70%, and both
breakpoints lie within 500 bp (or, for a tandem-repeat truth event, both lie in its repeat
extent plus 500 bp).

| Question | 500 bp | 500 bp or repeat extent |
|---|---:|---:|
| LowSupport truth events with a matching candidate of any filter | 94 of 306 | 97 of 306 |
| of which every matching candidate carries LowSupport | 84 | 87 |
| LowSupport-only matching candidate (the rule's rescue scope) | 33 | 34 |
| PASS false calls (26) with a competing candidate matching an unmatched truth event | 2 of 26 | 2 of 26 |

The ceiling on recall from re-genotyping existing candidates is therefore about 97 of 986
truth events, and only about a third of those carry no other filter. The loser side is
similarly small: 2 of 26 PASS false calls have a competitor that matches a truth event.
The remaining false calls have no candidate of the right size and place at all (the
wrong-allele class in the VNTR sections above). A joint choice over existing candidates
cannot reach them.

**Build (jgt-v1 to v4, `crates/svx/src/joint.rs`, default on; `--no-joint` turns it off).**
After `finish`, all candidates with a sequence are grouped into loci (overlapping spans,
or spans within 150 bp of each other's tandem-repeat extent). Each read in a locus (as
`locus_reads`, trimmed to the locus plus 30 bp) is placed on each haplotype with the
assembler's ungapped placement and mismatch costs (`asm::ungapped_mismatches`, reused).
Haplotypes are the reference; each candidate alone; each candidate on each substitution-only
assembled background; pairs of non-overlapping candidates on the reference (at most 32).
A diploid pair is scored by the read mixture, with `ln(1 / 1e-3)` = 6.9 nats per allele copy
(a locus carries an SV allele copy with probability about 1e-3). Winners take GT from the
pair and GQ from the likelihood ratio against the best pair without them. A `LowSupport`
winner loses that filter when its QUAL (the same ratio, phred-scaled) is at least 20. Other
filters are unchanged. Losers get `Outcompeted`.

Every version below ran on chr19 sets 4 against svx-v36 (`real-panel.py`, strict, Truvari
GIAB settings). Cells are found / FP / precision.

| Build | Change | chr19 sets 4 | chr20 wide (held out) |
|---|---|---:|---:|
| svx-v36 | baseline | 106 / 10 / 90.3% | 33 / 3 / 91.2% |
| jgt-v1 | candidates only, reference haplotypes; demote and rescue | 80 / 12 / 86.4% | |
| jgt-v1, no demotion | rescue only | 111 / 15 / 87.3% | |
| jgt-v1, no rescue | demotion only | 70 / 7 / 90.4% | |
| jgt-v2 | + substitution-only assembled backgrounds | 81 / 12 / 86.5% | |
| jgt-v3 | + demotion not applied to an allele the pair carries in another representation (`same_event`) | 85 / 12 / 87.0% | |
| jgt-v4 | + demotion only where some read fits the reference over the allele by more than 1 nat | 87 / 12 / 87.2% | 31 / 4 / 88.2% |
| jgt-v4, no rescue | demotion only | 77 / 7 / 91.1% | 29 / 1 / 96.6% |
| jgt-v4, no demotion | rescue only | 111 / 15 / 87.3% | 34 / 6 / 84.6% |
| `--no-joint` on jgt-v4 | identical calls to svx-v36 (checked per window) | 106 / 10 / 90.3% | |
| Manta | | 77 / 8 / 90.0% | 35 / 1 / 96.8% |

The v4 full build was also scored on whole chr19 (strict and location-aware, with the same
method as the table at the top of this log):

| Build | whole chr19 strict | location-aware |
|---|---:|---:|
| svx-v36 | 177 / 26 / 86.3% | 195 / 21 / 88.9% |
| jgt-v4 | 162 / 28 / 84.9% | 180 / 23 / 87.6% |
| Manta | 138 / 16 / 89.0% | 191 / 9 / 94.5% |

Location-aware on chr19 sets 4: svx-v36 117 / 7 / 93.2%, jgt-v4 101 / 8 / 91.5%, Manta 104
/ 3 / 96.8%.

**Funnel changes.** Sets 4 (v36 to jgt-v4): strict 106 to 87, `filtered:LowSupport` 177 to
149, `filtered:Outcompeted` 0 to 12, `filtered:Unbridged` 10 to 18, `filtered:Small` 5 to
16, `ins-location` 11 to 14. Whole chr19 (v36 to jgt-v4): strict 177 to 162,
`filtered:LowSupport` 306 to 254, `filtered:Small` 8 to 31, `filtered:Unbridged` 11 to 29,
`filtered:Outcompeted` 0 to 13, `wrong-length` 19 to 12, `none` 316 to 318. The rescue moved
truth events from LowSupport to Small and Unbridged; a rescued call still fails those, so it
gains nothing.

**Runtime and memory.** Whole chr19, one run each under the lock: svx-v36 95 s wall, 544 MB
peak RSS; jgt-v4 110 s, 549 MB. The joint pass itself took 11.5 s of that (about 0.3 to 0.4
s per 1 Mb window). Sets 4 caller time 63 s against 78 s.

**What the failures showed** (chr19, from `SVX_DEBUG` at the lost calls):

- **Reference-only haplotypes lose true tandem-repeat deletions** (v1). At
  chr19:10,526,027 (50 bp, 12 fragments, REFR 20) the assembler's chosen pair is the
  reference with a 50 bp deletion haplotype, which it scores 142 nats above the reference.
  In the joint model the deletion on the reference is worse than the reference overall, with
  about 20 reads fitting the reference better by about 10 nats each, and the reference pair
  wins. The assembler's own haplotypes for that window were not compared allele by allele,
  so the cause is not pinned down beyond this. Backgrounds that differ from the reference by
  an indel cannot be cut at the locus's coordinates, so v2 offered only the
  substitution-only backgrounds, and this locus was not re-examined under v2. At
  chr19:6,948,981 (84 bp, PASS, SPAN 7) the assembler's chosen background is a 13 bp
  deletion, which the joint model does not have (the reads favour the reference by about
  100 nats, v4). v2 gained one TP.
- **Alleles in another representation demoted true calls** (v1 to v3). At chr19:4,672,105 the
  PASS 52 bp deletion lost to an assembled 57 bp replacement with 5 bp inserted, a different
  sequence for the same event that Truvari matches. The winner was not PASS, so the event
  vanished. Demotion now skips an allele that the pair carries in an equivalent form
  (`asm::Ev::same`'s criterion: similar net size, starts within 50 bp). +5 TP.
- **Absent evidence demoted true calls** (v3 to v4). The AluY insertion at chr19:45,010,329
  (304 bp, 19 clipped fragments) has reads that place at the ungapped mismatch floor on both
  haplotypes. The prior of 6.9 nats then decides against it, although no read favours the
  reference. Demotion now needs a read that fits the reference over the allele by more than
  1 nat. +2 TP.

What remains is not a threshold: the joint model, with ungapped placement and
reference-or-substitution backgrounds, cannot score the calls that carry most of the
recall loss (tandem-repeat deletions and insertions whose reads carry the sample's indels,
and insertions whose clipped reads do not place). Demotion on the remaining rule removes
true calls at about ten to one against false ones on chr19, and on held-out chr20 the
demotion-only build gives 4 fewer true calls for 2 fewer false ones. The rescue rule adds
as many false calls as true ones on chr19 (+5 each) and more on held-out chr20 (+1 true,
+3 false).

**Not tried.** Indel-carrying backgrounds, mapped to the locus through an alignment of each
assembled path (`asm::align`), would be the next test of the first class. They need the path's
coordinates mapped onto the locus, and the candidate's reference span mapped onto the
background, so the change is more than a relabelling. The prior's rate (1e-3) was kept as
stated; it was not tuned.

**Decision.** Not adopted. The default build stays on in this branch only because the brief
asks for it; it loses recall on chr19 (sets 4, whole chromosome) and on held-out chr20 wide,
and it should not be merged. `--no-joint` reproduces svx-v36 calls.

Code: `crates/svx/src/joint.rs` (new), `asm.rs` (`seed_index`, `mismatch_costs`,
`ungapped_mismatches` made `pub(crate)`; `assemble` returns its substitution-only
backgrounds), `main.rs` (candidates pooled after `finish`, joint pass, flags
`--no-joint`, `--no-joint-demote`, `--no-joint-rescue`), `vcf.rs` (`Outcompeted` FILTER
header). Branch `worktree-agent-a1a2f1faddaffabf0`.

## Mate-anchored read recruitment (mrr, 2026-11-08, not adopted)

Hypothesis. Tandem-repeat insertions are the largest missed class (whole chr19: `none` 316, `wrong-type` 26). A plausible cause is that the reads carrying an expanded array are missing from the windows. Such reads often map with MAPQ below 10, so the window never sees them, while their mates anchor confidently outside the array. Manta, SvABA and GRIDSS recruit those mates. Question: do the recruitable mates exist, do they carry the insertion, and does recruiting them change the calls?

### Step 1: measurement (whole chr19 BAM)

Loci: truth TR insertions in `none`, `wrong-type` and `strict`, v36 PASS false calls in tandem repeats, and random TR loci in the confident BED at least 2 kb from any truth position (null). The TR extent is a port of `call::repeat_extent` at the position. An anchor is a primary read with MAPQ at least 20, lying within 600 bp outside the TR extent and facing the locus. A recruitable mate has MQ below 10, lies more than 1 kb away, or is unmapped. A mate on another contig is absent from this BAM and is counted separately.

Per locus, all TR lengths:

| Class | Loci | Mean recruitable mates | Loci with one or more | Mean anchors | Mates on another contig (per locus) |
|---|---:|---:|---:|---:|---:|
| truth, strict | 24 | 3.3 | 83% | 98.7 | 2.4 |
| truth, `none` | 233 | 9.0 | 84% | 99.2 | 6.0 |
| truth, `wrong-type` | 22 | 8.3 | 82% | 102.9 | 3.2 |
| v36 PASS false call in a TR | 17 | 8.5 | 94% | 112.8 | 3.7 |
| null TR loci | 400 | 1.2 | 43% | 99.4 | 1.1 |

Length matched, by TR extent (truth `none` against null):

| TR extent (bp) | Truth `none` loci | Mean | Null loci | Mean |
|---|---:|---:|---:|---:|
| 0 to 49 | 46 | 5.4 | 153 | 0.5 |
| 50 to 99 | 39 | 8.1 | 16 | 1.0 |
| 100 to 199 | 72 | 8.9 | 120 | 1.3 |
| 200 to 399 | 34 | 10.8 | 86 | 1.6 |
| 400 and over | 42 | 12.5 | 25 | 3.0 |

Of the recruitable mates at truth `none` loci, 1,736 are low-MAPQ (62% of all of them at MAPQ 0), 248 unmapped and 106 distant (MAPQ 10 or more).

Sequence check (`step1b`). For each recruitable mate, the share of its 12-mers (both strands) found in the truth insertion's ALT sequence, and in the reference TR extent. A mate is ALT-specific when at least half its 12-mers are in the ALT and fewer than half are in the TR extent. Controls are ordinary anchored mates (MAPQ 10 or more, within 1 kb) at the same loci.

| Group | Mates | ALT-specific |
|---|---:|---:|
| truth `none`, recruited | 2,090 | 335 (16%) |
| truth `none`, control | 1,847 | 121 (7%) |
| truth strict, recruited | 80 | 28 (35%) |
| truth strict, control | 192 | 4 (2%) |
| truth `wrong-type`, recruited | 183 | 25 (14%) |
| truth `wrong-type`, control | 176 | 14 (8%) |

Reading. Recruitable mates are 4 to 12 times more common at missed TR insertions than at null loci of the same TR length, and enriched for the insertion's sequence (2.3 times at missed loci, 17 times at strictly found ones). Most of them (84% at missed loci) carry no ALT-specific sequence, so they are mainly repeat copies. The chr19-only BAM hides about 6% of anchors at missed loci (their mates lie on other contigs, against 1% at null loci). Whether those mates carry the expansion cannot be measured here. If their low-MAPQ share matched the chromosome's, a whole-genome BAM would add about 5% more recruitable mates per locus.

### Step 2: build

Code: `crates/svx/src/main.rs` (`locus_reads`, `anchor_of`, `recruit_mates`), `asm.rs` (`LocusRead.recruited`, `AsmParams.recruit_reach`, `recruit_cap`).

- Anchors: primary, MAPQ at least 20, inward pair, facing the window when beside it, within the insert reach (median + 2 sigma, 709 bp for this library), mate on the same contig with MQ below 10.
- Fetch: each recruited mate is read by its PNEXT through the index (requests within 500 bp merged), matched by name and read-of-pair bits, and taken whole (151 bp, not trimmed to the window).
- Orientation: a pair that is inward keeps the stored sequence (reference orientation); one that is not is reverse-complemented to the orientation its pair implies.
- Mapping chance: the anchor's MAPQ capped at 20 (chance 0.01). The cap of 10 gave the same calls as 20 but one, so it is not the lever.
- Evidence: a recruited fragment informs the likelihood only. It does not add support, allele fraction or spanning reads, because those thresholds are set for fragments observed at the locus.
- Not recruited: distant mates with MAPQ 10 or more. Those are confidently placed at their own locus, so their sequence is not this window's.
- Window cap kept at 3 kb.
- Default on. `--no-recruit` gives v36 output byte for byte (checked on the chr19_02.8M slice). `--recruit-mapq` sets the cap.

### What was tried (chr19 sets 4, strict; v36 is 106 TP, 10 FP)

| Variant | TP | FP | Precision | Location TP / FP |
|---|---:|---:|---:|---|
| v36 | 106 | 10 | 90.3% | 117 / 7 (93.2%) |
| All mates (low, distant, unmapped), cap 20 | 107 | 16 | 85.5% | 119 / 12 (89.1%) |
| All mates, cap 10 | 107 | 16 | 85.5% | calls equal to the cap-20 run but one |
| Low-MAPQ mates only | 107 | 13 | 87.8% | |
| All mates, recruited fragments not counted as evidence | 107 | 15 | 86.2% | |
| Low-MAPQ only, not counted (the default) | 107 | 12 | 88.7% | 118 / 9 (91.5%) |
| Default plus 20 kb window cap (rejected) | 108 | 12 | 88.7% | 1 more TP (DEL 100 to 299 TR at 3,175,613) |
| Manta | 77 | 8 | 90.0% | 104 / 3 (96.8%) |

The first build added six strict false positives. All were deletions, or a 113 bp insertion, that moved from `LowSupport` or `LowAlleleFraction` to PASS, so recruited fragments were raising support and allele fraction. Not counting them removes most of that. The default adds two (15,677,263 DEL 97 and 56,079,990 DEL 621). The low-MAPQ restriction and the not-counted rule were both chosen after looking at these chr19 false positives, so chr20 is the only held-out check of those choices.

Why no TR insertion class moves. On sets 4 every insertion class is unchanged (50 to 99 TR 5, 100 to 299 TR 5, 300 to 999 TR 0, 1 kb and over TR 0). The largest recruitment signal is the 16.9 kb expansion at chr19:34,392,183, with 80 recruited ALT-specific mates. Its assembly window is 4.3 kb with 3,567 reads, and the path search finds only the reference (`SVX_DEBUG`). Those mates lie inside the array, where their 12-mers are repeats, so no unique path spells the expansion. The window cap is not its limit (the window is 4.3 kb), and raising the cap to 20 kb left it unchanged. Recruited reads do not supply copy number, as in t1.

### Results

Chr19 sets 4 (development), chr20 wide (held out, aggregate), whole chromosomes. Strict is Truvari with GIAB settings; location-aware is `sv-funnel.py` as in AGENTS.md. Cells are found / FP / precision.

| Set | svx v36 strict | mrr strict | Manta strict | svx v36 location | mrr location | Manta location |
|---|---|---|---|---|---|---|
| chr19 sets 4 | 106 / 10 / 90.3% | 107 / 12 / 88.7% | 77 / 8 / 90.0% | 117 / 7 / 93.2% | 118 / 9 / 91.5% | 104 / 3 / 96.8% |
| chr20 wide (held out) | 33 / 3 / 91.2% | 38 / 1 / 97.1% | 35 / 1 / 96.8% | 34 / 3 / 91.2% | 39 / 1 / 97.1% | 43 / 0 / 100% |
| whole chr19 (development, 986 truth) | 177 / 26 / 86.3% | 180 / 28 / 85.6% | 138 / 16 / 89.0% | 195 / 21 / 88.9% | 194 / 24 / 87.7% | 191 / 9 / 94.5% |
| whole chr20 (held out, 804 truth) | 149 / 23 / 86.1% | 160 / 23 / 86.8% | 136 / 9 / 93.2% | 158 / 16 / 90.4% | 170 / 15 / 91.4% | 170 / 3 / 98.0% |

Funnel changes (v36 to mrr):

| Category | Sets 4 | Whole chr19 | Whole chr20 |
|---|---:|---:|---:|
| strict | 106 to 107 | 177 to 180 | 149 to 160 |
| `none` | 179 to 175 | 316 to 312 | 245 to 239 |
| `filtered:LowSupport` | 177 to 176 | 306 to 304 | 249 to 249 |
| `wrong-type` | 8 to 11 | 26 to 29 | 25 to 22 |
| `wrong-length` | 5 to 8 | 19 to 22 | 11 to 12 |
| `ins-location` | 11 to 11 | 18 to 14 | 9 to 10 |
| `no-allele` | 25 to 27 | 42 to 44 | 39 to 40 |
| `one-end` | 44 to 43 | 63 to 63 | 32 to 30 |

Sets 4 insertion classes, strict, v36 against mrr: seven of eight unchanged. The eighth, 100 to 299 bp insertions outside a TR, gains one truth event (chr19:4,965,573); the TR classes do not move.

Runtime and memory. Sets 4, back to back: v36 57 s, mrr 67 s (about 1.7 s and 2.0 s per 1 Mb window). Whole chr19: v36 95 s (assembly 74 s), mrr 118 s (assembly 94 s), peak RSS 544 MB for both. Whole chr20 mrr: 104 s, 572 MB. Recruitment adds about 25% to assembly time, within the 2 s per Mb budget on the panel.

Verdict. Not adopted. The adoption rule needs both contigs to rise on both scores (or recall to rise with precision unchanged). Strict precision falls 0.7 points on whole chr19 and rises 0.7 on chr20. Location-aware precision falls 1.2 points on chr19 (21 to 24 false positives, one fewer truth event found) and rises 1.0 on chr20. The held-out gain is real but the development contig does not confirm it. Whole chr20 gains 11 strict TP with no new false positives (23 before and after). The branch keeps recruitment on by default as requested, with `--no-recruit` to turn it off, so the team can decide on the held-out result.

Limits.
- Only chr19 and chr20 BAMs are available, so mates on other contigs are absent (6% of anchors at missed loci, 1% at null loci). A whole-genome BAM would add those mates, perhaps about 5% more recruitable mates per locus. The effect on the expansion's sequence is not measured.
- Recruitment reaches only existing windows. Events with no signal window (8 of the 143 TR-insertion misses in the t-round table) get nothing.
- Distant mates with MAPQ 10 or more are not recruited (a design choice, argued above). Step 1 counted them and they add little (0.45 per truth locus against 0.20 null).
- The call-level diff was inspected for the first build and the final build, and one locus was debugged. No jigv review of individual chr19 gains or losses was done.

Files and commits. Branch `worktree-agent-a17fdc79a0c2f75ca`: `bba7b49` (WIP, first build), `8de3b05` (final code), this section in a following commit. Scratch measurements (Step 1 scripts, panel and whole-chromosome outputs) are in the session scratchpad, not in the repository.

## Round of 2026-11-08 (second): k-mers, joint genotyping, mate recruitment; none adopted

Sample-novel 31-mer discovery (nkd), unexplained novel 31-mers (unx), joint genotyping of
candidate alleles (jgt) and mate-anchored read recruitment (mrr) were tested on v36
(sections above). None met the adoption rule, so the caller in main is unchanged at v36. The
code is on branches, not merged: worktree-agent-aa2bbece3283a3bcd (nkd, 1752ff1),
worktree-agent-a058d220d6937c7a8 (unx metrics as INFO and the rejected rules, 9d103cc to
1c3edb1), worktree-agent-a1a2f1faddaffabf0 (jgt, f25ed3f) and
worktree-agent-a17fdc79a0c2f75ca (mrr, 8de3b05). Each has a flag that restores v36 output.

Whole-chromosome scores, found / FP / precision:

| Build | chr19 strict | chr19 location | chr20 strict (held out) | chr20 location (held out) |
|---|---|---|---|---|
| svx v36 | 177 / 26 / 86.3% | 195 / 21 / 88.9% | 149 / 23 / 86.1% | 158 / 16 / 90.4% |
| nkd-v2 | 179 / 27 / 86.0% | 197 / 22 / 88.6% | not run | not run |
| unx filter (c) | 169 / 18 / 89.7% | 179 / 16 / 90.9% | 143 / 16 / 89.6% | 150 / 10 / 93.5% |
| jgt-v4 | 162 / 28 / 84.9% | 180 / 23 / 87.6% | not run | not run |
| mrr | 180 / 28 / 85.6% | 194 / 24 / 87.7% | 160 / 23 / 86.8% | 170 / 15 / 91.4% |
| Manta | 138 / 16 / 89.0% | 191 / 9 / 94.5% | 136 / 9 / 93.2% | 170 / 3 / 98.0% |

What the round showed:
- Opening windows is not what loses most missed events: 278 of 316 `none` and all 63
  one-end events already lie in a signal window, so the loss is in assembly or allele choice.
  Solid novel 31-mers are near half of random positions, so as a trigger they are noisier
  than clip piles.
- Unexplained novel 31-mers are the first measure here that separates PASS false from true
  calls on both contigs (median 43.5 against 0 on whole chr19). As a filter it raised
  precision on all four scores of both contigs but removed about one true call per false
  one, because direct and pair-only true calls leave sample sequence unrepresented too.
- Joint genotyping can only reach existing candidates: 97 of 306 LowSupport truth events have
  a Truvari-compatible candidate, and only 2 of 26 false calls have a right-size competitor.
  Reads prefer the reference over true tandem-repeat deletions when backgrounds cannot carry
  the sample's own indels.
- Recruitable mates are 7 times enriched at missed tandem-repeat insertions over null repeats,
  but the k-mer graph still cannot spell long expansions from repeat-copy reads. Recruitment
  gained 11 true calls with no false ones on held-out whole chr20, and lost precision on chr19.

## Read-threaded repeat assembly (v37, 2026-11-08, adopted)

Read-order constraints at repeat merges and forks prevent a graph path from entering
one repeat copy and leaving another when spanning reads support a different ordered
transition. If no read spans that context, the traversal remains unconstrained.
This removes unsupported competitors and can free the fixed search budget for real
alleles, without changing support thresholds, genotype likelihoods or benchmark rules.
See [the experiment report](experiment-thread.md) and its committed event inventories.

Implemented in `907318c`, incorporated as `5e6da7c`. Parent review checked the traversal,
changed-call diagnostics and raw whole-chromosome summaries; all 15 svx tests passed
again after incorporation. `--no-read-threads` restores v36, verified by the agent
byte for byte across all 51 panel slices. The other three concurrent experiments
were evaluated independently against v36, not against this new default.

Whole-chromosome results use TP-base for recall and TP-comp/(TP-comp+FP) for precision.
Strict truth totals are 982/802; location-aware totals are 986/804, as produced by
the unchanged respective tools. Cells are found / FP / precision.

| Build | chr19 strict | chr19 location | chr20 strict (held out) | chr20 location (held out) |
|---|---|---|---|---|
| svx v36 | 177 / 26 / 86.32% | 195 / 21 / 88.95% | 149 / 23 / 86.14% | 158 / 16 / 90.36% |
| svx v37 | 197 / 26 / 87.50% | 212 / 22 / 89.42% | 168 / 24 / 87.03% | 177 / 17 / 90.81% |
| Manta | 138 / 16 / 89.04% | 191 / 9 / 94.48% | 136 / 9 / 93.18% | 170 / 3 / 97.95% |

Strict recall rises 18.02% to 20.06% on chr19 and 18.58% to 20.95% on chr20;
location recall rises 19.78% to 21.50% and 19.65% to 22.01%. Paired strict truth
gains/losses are 24/4 and 21/2; location gains/losses are 26/9 and 24/5.
Manta-found events missed by svx fall from 37 to 29 (chr19 strict), 44 to 37
(chr20 strict), 75 to 67 (chr19 location), and 75 to 70 (chr20 location).

Adopted because recall and precision rise on both contigs under both metrics.
This is primarily a recall gain: false calls do not fall on whole chromosomes,
and Manta retains higher precision. Short repeat insertions drive many gains;
insertions of at least 1 kb have no strict gain. A hard exact read context and
the existing global visit budget can still remove true paths. Whole caller times
were 149.57 s and 115.94 s at roughly 544/563 MiB RSS on the shared machine;
historical v36 chr19 was about 95 s. Timing is not a controlled overhead estimate,
but the added CPU cost is material and both full calls remain under three minutes.

## Round of 2026-11-08 (third): four concurrent precision experiments

All experiments started from the same committed v36. Read threading is adopted
as v37; the other implementations remain on their isolated branches. No combined
configuration was tested. Each experiment froze its structural rule before the
held-out aggregate evaluation; no repeated small parameter sweep was performed.

Panel comparison: cells are truth events found / false comparison calls / precision.
Strict denominators are 566 (chr19 sets 4) and 160 (chr20 wide); location-aware
denominators are 570 and 161. Precision uses comparison calls, not truth events.

| Experiment | chr19 strict | chr19 location | chr20 strict (held out) | chr20 location (held out) |
|---|---|---|---|---|
| v36 baseline | 106 / 10 / 90.29% | 117 / 7 / 93.20% | 33 / 3 / 91.18% | 34 / 3 / 91.18% |
| Matched-background competition | 105 / 9 / 91.09% | 116 / 6 / 94.06% | 33 / 2 / 93.94% | 34 / 2 / 93.94% |
| Independent-fragment validation | 96 / 5 / 94.51% | 105 / 2 / 97.80% | 29 / 3 / 90.32% | 30 / 3 / 90.32% |
| Read threading (adopted) | 117 / 7 / 93.75% | 125 / 6 / 94.64% | 40 / 2 / 95.00% | 42 / 1 / 97.50% |
| Multi-k pooling only | 98 / 10 / 90.10% | 107 / 7 / 93.07% | 38 / 4 / 90.24% | 39 / 3 / 92.68% |
| Multi-k with stability filter | 96 / 4 / 95.70% | 102 / 3 / 96.77% | 28 / 1 / 96.55% | 28 / 1 / 96.55% |
| Manta | 77 / 8 / 90.00% | 104 / 3 / 96.77% | 35 / 1 / 96.77% | 43 / 0 / 100.00% |

- [Matched backgrounds](experiment-ablate.md): adding no-SV haplotypes that retain
  nearby sample indels removes some false calls. Whole chr19 loses one true event
  for two fewer strict false calls; chr20 loses two for three fewer false calls.
  Added competitors can take per-read support from an SV even when its diploid
  pair still wins unchanged. This inconsistency merits a genotype-coherent
  support model rather than a stronger threshold. Rejected implementation
  `8e945a3`, report `3871f8e` on `t3/matched-background-ablation`.
- [Independent validation](experiment-holdout.md): reciprocal half-fragment
  assembly rejects weak alleles but also loses true alleles through half-depth
  graph disconnection and selection instability. Held-out false calls do not
  decrease. No whole run after the negative panel. Rejected implementation and
  audit script `f4d78e1` on `t3/holdout-fragment-validation`.
- [Read threading](experiment-thread.md): preserving ordered repeat entry/exit
  sequence prevents unsupported competitors and improves search. Whole results,
  miss funnels, runtime, Manta-only counts and losses are in the v37 section above.
- [Multi-k](experiment-multik.md): pooling discovers some missing alleles but adds
  competitors that remove support from true calls. Cross-k recurrence rejects
  genuine long-k-only rescues. One structural correction made event equivalence
  consistent; the negative first and final builds are both documented. No whole
  run after the negative panel. Rejected implementation and audit script
  `cd3700d` on `t3/multik-allele-pooling`.

The next structural lead is coherent event support under the diploid model:
multiple experiments expose unchanged winning alleles losing support when
unselected haplotypes are added. Another is distinguishing true path rejection
from search-budget starvation in the read-thread losses. Neither follow-up has
been implemented in this round. Long-repeat expansion sizing and the remaining
Manta precision gap remain open; v37 is a measured improvement, not completion
of the broader recall/precision goal.

## Round of 2026-11-08 (fourth): four precision challenges

Four independently evaluated experiments started at v37 (`6d08cc8`). None is
adopted. The same NovaSeq chr19 development panel (33 slices) and chr20 panel
(18 slices) were scored against the cached v37 and Manta calls. Strict uses raw
GIAB Truvari; location-aware allows insertions of any length within the truth
repeat plus 100 bp (or 100 bp without a repeat), with strict deletion matching.
Recall is truth matches / truth; precision is TP-comp / (TP-comp + FP).

| Panel / caller | Strict recall / precision | Location recall / precision |
|---|---:|---:|
| chr19 v37 | 117/566, 20.67% / 93.75% | 125/570, 21.93% / 94.64% |
| chr19 posterior v2 | 125/566, 22.08% / 88.28% | 135/570, 23.68% / 90.62% |
| chr19 Manta | 77/566, 13.60% / 90.00% | 104/570, 18.25% / 96.77% |
| chr20 v37 | 40/160, 25.00% / 95.00% | 42/161, 26.09% / 97.50% |
| chr20 posterior v2 | 38/160, 23.75% / 92.31% | 42/161, 26.09% / 97.44% |
| chr20 Manta | 35/160, 21.88% / 96.77% | 43/161, 26.71% / 100.00% |

Slippage, three-haplotype and erasure experiments matched v37's scored calls on
both panels, so their scores are the v37 rows above. Manta-found truth events
missed by v37 and these three experiments were 13 strict / 33 location on chr19
and 13 / 21 on chr20. Posterior v2 missed 12 / 30 and 13 / 21, respectively.

- **Posterior fragment support** (`t3/genotype-coherent-support`, `aeac8ec`):
  coherent diploid and fragment responsibilities recover chr19 truth, but strict
  false calls rise from 7 to 15 and chr20 strict recall and precision fall. A
  false deletion attained high posterior under the existing read model. The v1
  chr20 aggregate was inspected before the v2 correction, so v2 chr20 is not a
  completely untouched holdout. See `docs/experiment-post.md` on the branch.
- **Repeat-slippage error channel** (`t3/repeat-slippage-channel`, `80e9d6f`):
  the independent-error null won none of 134 tests. A truth-free scan found
  residual repeat-length observations but could not establish PCR stutter or an
  SV-length error tail. The restricted short-perfect-repeat result does not rule
  out correlated errors or degenerate VNTRs. See `docs/experiment-slip.md`.
- **Three-haplotype challenge** (`t3/tri-haplotype-mixture`, `d472e42`): no
  calls met the frozen veto; only three chr19 and zero chr20 eligible events had
  a testable event-free triple. Local candidate availability and the bounded
  search limit its power. See `docs/experiment-tri.md`.
- **Synthetic allele erasure** (`t3/erased-haplotype-null-assay`, `27b6fd4`):
  no event recurred in all three null controls while also passing all positive
  controls. The fitted-source simulation omits mapping and copy-origin artifacts,
  so this is not a calibrated false-call probability. See `docs/experiment-erase.md`.

Each disabled experimental path matched the full v37 VCFs, headers included, on
all 51 slices. The experiments passed 21, 20, 21 and 22 unit tests respectively.
No whole-chromosome or gnomAD harness evaluation was run for this negative round;
the panel results do not justify adoption. Full per-filter and miss funnels,
Manta-only allele inventories, binary hashes, and timing are in each branch's
report and `docs/experiment-{post,slip,tri,erase}/` audit directories. These
branches retain research implementations and are not merged into the caller.

## Round of 2026-11-08 (fifth): cycle, dosage and fragment-influence studies

Visualization of the v37 miss funnel and false-call classes motivated three
separate precision challenges. The panel false positives were chiefly 50-99 and
300-999 bp deletions. A later audit found that the earlier Manta-only plot pooled
overlapping panel and whole-chromosome scopes, so its pooled counts must not be
interpreted as distinct whole-chromosome events. The per-scope whole-chromosome
location-aware inventory in `docs/experiment-thread/manta-missed.tsv` contains
67 chr19 and 70 chr20 Manta-found events missed by v37; their largest categories
are `none` (26 and 23) and `LowSupport` (21 and 16), respectively.

| Panel / build | Strict recall / precision | Location-aware recall / precision |
|---|---:|---:|
| chr19 v37 / cyc / dos / inf | 117/566, 20.67% / 93.75% | 125/570, 21.93% / 94.64% |
| chr19 Manta | 77/566, 13.60% / 90.00% | 104/570, 18.25% / 96.77% |
| chr20 v37 / cyc / dos / inf | 40/160, 25.00% / 95.00% | 42/161, 26.09% / 97.50% |
| chr20 Manta | 35/160, 21.88% / 96.77% | 43/161, 26.71% / 100.00% |

All three callers matched v37 on both panels. Manta-found events missed by each
were 13 strict / 33 location-aware chr19 events and 13 / 21 chr20 events.

- **Cycle/strand null** (`t3/59b5a631`, `9e68d5e`): only 3 of 94 passing chr19
  deletions and 2 of 34 chr20 deletions had both ALT and reference proxy
  evidence; its structural-error prior is uncalibrated and the proxy does not
  represent assembled-allele support. Calls were unchanged. See the branch's
  `docs/experiment-cyc.md`.
- **Repeat-copy signature dosage** (`t3/bec9cd66`, `b5a92ad`): a bounded
  truth-free diagnostic ranked 10 of 94 chr19 deletions and none of 34 chr20
  deletions. Most lacked retained or deleted signatures. A deletion plus a
  modeled expansion can reproduce reference dosage, so the ranking provides no
  calibrated veto. See `docs/experiment-dos.md`.
- **Fragment influence** (`t3/c05a7d4d`, `a1368b0`): across 54 assays, five
  chr19 false positives and one chr20 false positive produced no veto; TP calls
  showed equal-or-more control noise, and held-out chr20 had no firing.
  `--no-inf` matched v37 byte-for-byte on all 51 slices. See
  `docs/experiment-inf.md`.

Thus no caller change is adopted from this fifth round. Whole-chromosome runs
were not warranted. This visualization exercise is also archived as images in
`/tmp/kilo/svx_visuals/funnel.png`, `false-classes.png`, `features.png`, and
`manta-misses.png`; the feature histogram label recovery was incomplete, so
those plots are diagnostic only and not used as quantitative evidence.

## Round of 2026-11-08 (sixth): graph stability, copy bridges and a local noise null

Three ideas from the v37 funnel and false-call visualization, each in its own
checkout, scored on the chr19 sets 4 and chr20 wide panels with the verified
cached chr19/chr20 reference (`e1e38e0`; v37 reproduces all 51 cached slice VCFs
with it). None is adopted; the caller stays at v37.

| Panel / build | Strict found / FP / precision | Location found / FP / precision |
|---|---|---|
| chr19 v37 | 117/566 / 7 / 93.75% | 125/570 / 6 / 94.64% |
| chr19 graph stability | 115/566 / 7 / 93.69% | 123/570 / 6 / 94.59% |
| chr19 graph pool | 119/566 / 9 / 92.31% | 126/570 / 8 / 93.16% |
| chr19 copybridge, localnull | identical to v37 | identical to v37 |
| chr19 Manta | 77/566 / 8 / 90.00% | 104/570 / 3 / 96.77% |
| chr20 v37 | 40/160 / 2 / 95.00% | 42/161 / 1 / 97.50% |
| chr20 graph stability | 40/160 / 2 / 94.87% | 42/161 / 1 / 97.44% |
| chr20 graph pool | 40/160 / 2 / 95.00% | 42/161 / 1 / 97.50% |
| chr20 copybridge, localnull | identical to v37 | identical to v37 |
| chr20 Manta | 35/160 / 1 / 96.77% | 43/161 / 0 / 100.00% |

- **Graph construction stability** (`t3/graph-evidence-stability`, `f9a7bab`;
  `docs/experiment-graphstab.md`): requiring an allele to survive several graph
  construction levels lost two chr19 truth events and no false calls; pooling
  alleles across levels gained two chr19 strict truth events for two false calls
  and nothing on chr20.
- **Two-flank copy bridges** (`t3/repeat-copy-bridge`, `d16daf4`;
  `docs/experiment-copybridge.md`): fragments carrying a deletion junction and a
  copy-specific 17-mer on each flank were to veto deletions that join
  incompatible repeat copies. Only 34 of 408 checked chr19 deletions (7 of 148 on
  chr20) had identifiable markers, and none conflicted. No call changed.
- **Local breakpoint-noise null** (`t3/local-fragment-null`, `6a95d86`;
  `docs/experiment-localnull.md`): an assembled call was to be vetoed when its
  allele-specific support did not stand out from breakpoint-signal piles at
  matched positions within 5 kb. 37 of 107 eligible chr19 calls (14 of 44 on
  chr20) had enough controls, and every one ranked above them. No call changed.

Enabled and disabled copybridge and localnull builds matched v37's record bodies
on all 51 slices. Whole chromosomes were not run for this round.

Across rounds four to six, ten vetoes and support models have either never fired
on real calls or removed true calls along with false ones. The remaining false
calls in these panels carry real, allele-specific read support. What separates
them from true calls is which allele the evidence implies (tandem-repeat copy
number, the full length of an insertion), not whether evidence exists.

## Pre-registered unexplained-k-mer rule (unx2, 2026-11-08, v37)

Branch `worktree-agent-a93281473ed5eaabb`. Question: can the unexplained solid novel 31-mers
(UNX, see the unx section above) raise precision on v37 without losing recall, and does
mate recruitment (mrr) add to or interfere with that? Three parts: an equal-recall comparison
with Manta (no caller change), the unexplained-k-mer rule on v37, and the rule combined with
recruitment.

### Pre-registered rule (written before any chr20 build or score in this round)

Written 2026-11-09T00:02Z (2026-11-08, 16:02 PST), before any chr20 run of this round.
Chr20 aggregate numbers for the unrestricted v36 rule were already seen in the unx section, so
chr20 is only partly held out for this rule.

Candidate, from the v36 distributions (chr19 only, not tuned to any call):

- A non-PASS `Unexplained` filter on assembled calls whose breakpoint lies in a tandem repeat
  (`TR`: `repeat_extent` at either breakpoint, 2 kb window), with UNX at least 20 and UNX at
  least EXP.
- v36 motivation: insertions in tandem repeats at UNX of 20 or more were 5 of 5 false against
  41% of true; deletions in tandem repeats were 53% true against 24% at that level (both from
  the unx section's distribution table).
- Permitted variants, chosen only on v37 whole chr19: insertions only; UFRAG at least 3.
  The change is allowed once, with its reason written down. Then the rule is frozen.
- Adoption bar (AGENTS and brief): whole chr19 and whole chr20 aggregate both improve, recall
  up with precision not down, or precision up with no real recall loss, on strict and
  location-aware scores.

Pre-registered flags: `--unx-filter --unx-min 20 --unx-min-frag 0` (candidate) and the
restricted variants with `--unx-ins-only` and `--unx-min-frag 3`.

### Part 1: equal-recall comparison with Manta (no caller change)

Method. The PASS calls of each Truvari run, ranked by QUAL (then by GQ), with the labels of
that run's `tp-comp` and `fp`. Strict recall is Truvari's matched truth records (base count
982 on chr19, 802 on chr20), joined to the comparison calls by MatchId group. Location-aware
labels and recall follow `sv-funnel.py` (any PASS insertion, of any length, in a truth
insertion's window; a PASS insertion in a window is not scored as false). Each table cell
is the highest threshold whose recall reaches Manta's recall, so precision there is the
precision at equal recall. QUAL is capped at 999 and ties at the cap, so some thresholds
hold several calls. Manta's own operating point is its PASS set. Script:
`scratchpad/unx2/pr_curve.py` (not in the repository).

| Set | Score | Manta strict recall (found) | svx precision at it | Manta strict precision | svx location recall (found) | svx precision at it | Manta location precision |
|---|---|---|---|---|---|---|---|
| chr19 whole | QUAL | 14.1% (138) | 90.6% (125 TP / 13 FP) | 89.0% (130 / 16) | 19.4% (191) | 91.6% (164 / 15) | 94.5% (154 / 9) |
| chr19 whole | GQ | 14.1% (138) | 90.1% (128 / 14, found 142) | 89.0% | 19.4% (191) | 89.5% (170 / 20, found 195) | 94.5% |
| chr20 whole | QUAL | 17.0% (136) | 87.2% (130 / 19) | 93.2% (123 / 9) | 21.1% (170) | 90.9% (160 / 16) | 98.0% (143 / 3) |
| chr20 whole | GQ | 17.0% (136) | 91.6% (131 / 12, found 138) | 93.2% | 21.1% (170) | 92.0% (161 / 14) | 98.0% |

svx v37 at all PASS calls, for reference (strict; location-aware): chr19 182 TP / 26 FP
(87.5%; 186 / 22, 89.4%), chr20 161 / 24 (87.0%; 168 / 17, 90.8%).

Reading. On chr19, at Manta's strict recall svx is slightly more precise than Manta (90.6%
against 89.0%), so the strict gap there is a threshold choice. On chr20 it is not: at equal
strict recall svx is 1.6 to 6 points below Manta, and location-aware it still has 14 to 16
false calls against Manta's 3 at equal recall. The chr19 and chr20 results disagree, and a
difference of a few calls is within the noise of 802 to 986 truth events, so no part of
this table is evidence of a gap that threshold choice closes on both sets. Ranking by GQ
instead of QUAL changes the picture by a few points only: strict 90.1% against 89.0% (chr19)
and 91.6% against 93.2% (chr20), location-aware 89.5% against 94.5% and 92.0% against 98.0%.
The location-aware gap is the more consistent one, which points at missing evidence (calls
that Manta supports and svx does not produce or rank low) rather than at the threshold.

### v37 UNX distribution (whole chr19, development)

Build `unx2-m2`: v37 plus the metrics (UNX, EXP, UFRAG, TR as INFO). Its calls equal v37's
on all 7,518 records (same keys, genotypes and filters), and its whole chr19 score is the
v37 score (197 / 182 / 26). Labels are the strict Truvari run on that build; 208 of the 230
PASS calls are labelled (the rest are under 50 bp). `TR` is `repeat_extent` at either
breakpoint (2 kb window, periods up to 100), as in the unx section. `assembled` is a call
with BRIDGE, that is a local-assembly call.

| Group (PASS, labelled) | n | TP | FP | TP share |
|---|---:|---:|---:|---:|
| assembled DEL, TR | 112 | 97 | 15 | 86.6% |
| assembled DEL, non-TR | 9 | 8 | 1 | 88.9% |
| assembled INS, TR | 39 | 37 | 2 | 94.9% |
| assembled INS, non-TR | 11 | 10 | 1 | 90.9% |
| direct DEL, TR | 20 | 16 | 4 | 80.0% |
| direct DEL, non-TR | 5 | 4 | 1 | 80.0% |
| direct INS, TR | 10 | 8 | 2 | 80.0% |
| direct INS, non-TR | 2 | 2 | 0 | 100% |

| UNX (all PASS) | n | TP | FP | TP share |
|---|---:|---:|---:|---:|
| 0 | 102 | 96 | 6 | 94.1% |
| 1 to 4 | 17 | 16 | 1 | 94.1% |
| 5 to 19 | 27 | 23 | 4 | 85.2% |
| 20 and over | 62 | 47 | 15 | 75.8% |

Assembled calls with UNX at least 20 and UNX at least EXP (the candidate's hit set): DEL in TR
11 (6 TP, 5 FP), INS in TR 2 (1 TP, 1 FP), INS outside TR 2 (1 TP, 1 FP).

Candidate simulation, removing PASS calls only (merge effects not replayed; the exact build
run below replays them):

| Variant | Removes | TP | FP |
|---|---:|---:|---:|
| candidate: assembled, TR, UNX at least 20, UNX at least EXP | 13 | 7 | 6 |
| insertions only | 2 | 1 | 1 |
| UFRAG at least 3 (every hit already has UFRAG at least 3) | 13 | 7 | 6 |
| UFRAG at least 3, insertions only | 2 | 1 | 1 |

Non-PASS calls: 152 assembled TR calls at UNX at least 20 and at least EXP are already
filtered; the candidate changes no call that is not PASS unless the merge swaps in a direct call.

### Decision on the rule (before any chr20 score of this rule)

Written 2026-11-09T00:10Z (2026-11-08, 16:10 PST), after the v37 chr19 distribution above and
before any chr20 run of the `unx2-unx` or `unx2-both` builds.

- The candidate removes 7 true and 6 false PASS calls on chr19: more true than false, so the
  brief allows one change. No restriction removes more false than true: insertions only
  removes 1 and 1, and UFRAG at least 3 removes nothing the candidate does not already remove
  (every hit already has UFRAG of 3 or more).
- The v36 pattern (false tandem-repeat insertions at high UNX) is not what v37 shows: v37
  has 2 false tandem-repeat insertions in all, and 1 of the 2 rule hits among insertions is
  true. The v37 threading change removed most of that class before this rule was applied.
- Decision: no change. The rule is frozen as pre-registered: assembled, TR, UNX at least 20,
  UNX at least EXP, no UFRAG or type restriction. Flags: `--unx-filter` (defaults
  `--unx-min 20 --unx-min-frag 0`, no `--unx-ins-only`).
- No chr20 build containing this rule had been run when this was written. Chr20 runs of the
  recruitment build (without this rule) may already be in progress; they say nothing about
  this rule.

### Parts 2 and 3: builds, scores and verdicts

Builds (one binary, `svx-unx2-m2`, v37 plus the metrics; each feature behind a flag, default off,
and the default build's calls equal v37's on whole chr19):

| Build | Flags |
|---|---|
| v37 (thread-v1) | none (baseline) |
| `unx2-rec` | `--recruit-mates` (recruitment alone) |
| `unx2-unx` | `--unx-filter` (frozen rule alone; `--unx-min 20 --unx-min-frag 0`, all types) |
| `unx2-both` | `--unx-filter --recruit-mates` |

Cells are found / FP / precision, strict (Truvari, GIAB settings) and location-aware (sv-funnel).
Panel: chr19 sets 4 (development, 570 truth) and chr20 wide (held out, aggregate only, 161
truth). Whole: chr19 (986 truth, strict base 982) and chr20 (804 truth, strict base 802).

| Set | v37 strict | recruit strict | unx strict | both strict | Manta strict |
|---|---|---|---|---|---|
| chr19 sets 4 | 117 / 7 / 93.75% | 120 / 5 / 95.58% | 115 / 6 / 94.50% | 117 / 5 / 95.45% | 77 / 8 / 90.0% |
| chr20 wide (held out) | 40 / 2 / 95.0% | 46 / 1 / 97.67% | 37 / 0 / 100% | 43 / 0 / 100% | 35 / 1 / 96.8% |
| whole chr19 | 197 / 26 / 87.50% | 204 / 20 / 90.43% | 192 / 20 / 89.85% | 198 / 16 / 91.96% | 138 / 16 / 89.04% |
| whole chr20 (held out) | 168 / 24 / 87.03% | 179 / 22 / 88.48% | 161 / 16 / 90.64% | 169 / 16 / 90.91% | 136 / 9 / 93.18% |

| Set | v37 location | recruit location | unx location | both location | Manta location |
|---|---|---|---|---|---|
| chr19 sets 4 | 125 / 6 / 94.64% | 129 / 4 / 96.46% | 123 / 5 / 95.41% | 126 / 4 / 96.36% | 104 / 3 / 96.8% |
| chr20 wide (held out) | 42 / 1 / 97.5% | 46 / 1 / 97.67% | 37 / 0 / 100% | 43 / 0 / 100% | 43 / 0 / 100% |
| whole chr19 | 212 / 22 / 89.42% | 215 / 18 / 91.39% | 202 / 17 / 91.37% | 208 / 14 / 92.96% | 191 / 9 / 94.48% |
| whole chr20 (held out) | 177 / 17 / 90.81% | 187 / 14 / 92.67% | 167 / 11 / 93.57% | 176 / 9 / 94.89% | 170 / 3 / 97.95% |

Changes against v37, whole chromosomes (truth gained / lost, strict; PASS calls added / removed):

| Build | chr19 truth gained / lost | chr19 PASS added / removed | chr20 truth gained / lost | chr20 PASS added / removed |
|---|---|---|---|---|
| recruit | 7 / 0 | 11 / 10 | 12 / 1 | 16 / 7 |
| unx | 0 / 5 | 4 / 17 | 0 / 7 | 1 / 21 |
| both | 6 / 5 | 13 / 24 | 11 / 10 | 15 / 28 |

Both rows for both builds are against v37. Against recruitment alone, `both` loses 6 strict truth
events on chr19 (204 to 198) and has a net loss of 10 on chr20 (179 to 169). The chr20 columns are
aggregate counts only; positions were printed for chr19 only.

Funnel categories, strict (truth events; v37 in the first row of each chromosome):

| build | chr | strict | ins-location | wrong-type | filtered:LowSupport | filtered:Unexplained | one-end | no-allele | none |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| v37 | chr19 | 197 | 15 | 23 | 269 | 0 | 66 | 49 | 331 |
| recruit | chr19 | 204 | 11 | 27 | 275 | 0 | 65 | 51 | 317 |
| unx | chr19 | 192 | 10 | 14 | 278 | 2 | 66 | 49 | 339 |
| both | chr19 | 198 | 10 | 22 | 282 | 3 | 65 | 51 | 321 |
| v37 | chr20 | 168 | 9 | 22 | 222 | 0 | 50 | 59 | 214 |
| recruit | chr20 | 179 | 8 | 20 | 224 | 0 | 46 | 53 | 218 |
| unx | chr20 | 161 | 6 | 9 | 232 | 3 | 50 | 59 | 226 |
| both | chr20 | 169 | 7 | 8 | 237 | 1 | 46 | 53 | 229 |

Equal-recall precision (Part 1 method) for the best build, `unx2-rec` (recruitment): at Manta's
recall, QUAL and then GQ.

| Set | Manta recall (found) | svx QUAL precision | svx GQ precision | Manta precision |
|---|---|---|---|---|
| chr19 strict | 14.1% (138) | 93.98% (125 / 8) | 90.58% (125 / 13) | 89.04% |
| chr19 location | 19.4% (191) | 93.26% (166 / 12) | 90.91% (170 / 17) | 94.48% |
| chr20 strict | 17.0% (136) | 88.28% (128 / 17) | 92.20% (130 / 11) | 93.18% |
| chr20 location | 21.1% (170) | 93.06% (161 / 12) | 95.35% (164 / 8) | 97.95% |

Against v37 at equal recall (Part 1): strict chr19 90.6% to 94.0% (QUAL), chr20 87.2% to 88.3%.
The chr19 and chr20 results still disagree on the strict gap to Manta. On location-aware
precision, recruitment closes some of the gap on chr19 (QUAL) and not on chr20.

Runtime and memory, whole chromosomes (call only; shared machine, so wall times are noisy).
v37 was re-timed under the same lock in this round.

| Run | chr | Wall | Peak RSS |
|---|---|---:|---:|
| v37 (thread-v1 binary) | chr19 | 1:41 | 557 MB |
| metrics only (`unx2-m2`) | chr19 | 2:11 | 1.06 GB |
| recruit | chr19 | 2:35 | 1.06 GB |
| unx | chr19 | 2:25 | 1.06 GB |
| both | chr19 | 2:44 | 1.06 GB |
| recruit | chr20 | 5:15 | 1.45 GB |
| unx | chr20 | 4:08 | 1.45 GB |
| both | chr20 | 4:38 | 1.45 GB |

The metrics add about 30 s and 0.5 GB on chr19 (contig k-mer set and the novelty pass, which the
run log reports as 25 s). The chr20 runs took longer on the loaded machine, and no metrics-only
run was made on chr20. Panel caller time for the three builds was 131 to 149 s for sets 4 (33
windows, one worker), not re-timed for v37.

Verdicts.

- Recruitment (`--recruit-mates`) meets the adoption bar on whole chr19 and whole chr20 under both
  scores: recall rises (chr19 197 to 204, chr20 168 to 179 strict) and precision rises (87.5 to
  90.4 and 87.0 to 88.5). The chr19 gain is not a development-only effect: chr20 gains 11 strict
  truth events net, with one loss. The v36 result (chr19 precision fell) did not hold on v37. Left
  opt-in, since this round kept the default build equal to v37. Making it the default is a
  one-line change for the parent to decide.
- The frozen unexplained-k-mer rule (`--unx-filter`) is not adopted. It raises precision (chr19
  87.5 to 89.9; chr20 87.0 to 90.6) but loses recall on both (chr19 197 to 192, chr20 168 to 161).
  The chr19 distribution already showed it removing about as many true calls as false, and the
  whole-chromosome runs confirm it.
- Both together is not better than recruitment alone. Against v37 it is at least as precise (92.0%
  and 90.9% strict), with strict recall up by one event on each chromosome, but location-aware
  recall falls by 4 (chr19) and 1 (chr20). Against recruitment alone it loses 6 (chr19) and 10
  (chr20) strict truth events and gains precision of 1.6 and 2.4 points.

Limits. The recruitment code was not changed after any result was seen. Its chr20 panel ran
before its whole chr19 run, so chr20 was looked at before chr19 whole-chromosome numbers existed,
but no choice was made from chr20 (the parameters are the mrr branch's, unchanged). The rule was
not changed after its chr19 distribution. Equal-recall precision comes from one run per build, and
differences of a few calls are within the noise of 802 to 986 truth events. Per-call chr19 changes
were read for the builds (`diffcalls.py`); chr20 was aggregate only.

### Code, branch and scratch material

Branch `worktree-agent-a93281473ed5eaabb` (from v37, f2fb558). Commits: `3e4fc22` (code: unx
metrics as INFO with TR, the opt-in `--unx-filter` and the opt-in `--recruit-mates`), `e08a822`
(pre-registration, Part 1 and the distribution), and the commit that adds this section.
`novel.rs` is the unx branch's module (9d103cc) and `asm.rs`, `call.rs`, `main.rs`, `vcf.rs`
carry the ports. The default build equals v37 record for record on whole chr19 (7,518 records,
same keys, genotypes and filters). Unit tests: 15 pass.

Scripts (equal-recall curves, the distribution and the candidate simulation, per-build panel and
whole-chromosome drivers, call differences) are in the session scratchpad and are not in the
repository: `scratchpad/unx2/pr_curve.py`, `unx_dist.py`, `diffcalls.py`, `aggcount.py`,
`cats.py`, `panel.sh`, `whole.sh`.

## Mate recruitment as the default (v38, 2026-11-08, adopted)

v38 = v37 plus mate recruitment on by default (`--no-recruit-mates` gives v37). Recruitment is
the mrr design, ported to v37 by unx2 (section above): reads with MAPQ at least 20 within the
insert median plus two sigmas of an assembly window, in inward pairs facing it, bring in their
mates of MAPQ under 10, fetched by position and name. A recruited mate's own placement is
ignored. It is credited with its anchor's mapping chance, capped at MAPQ 20, and informs the
haplotype likelihood only, never support, allele fraction or spanning reads. The novel 31-mer
accounting (INFO UNX, EXP, UFRAG) is now opt-in (`--unx-info`, implied by `--unx-filter`), so
the default build does not hold the contig's 31-mer set.

On v36 the same recruitment lost chr19 precision (mrr section); on v37, whose read threading
prunes paths that switch repeat copies, it raises recall and precision on both contigs under
both scores. The v38 default build reproduces the unx2 recruitment runs record for record,
INFO keys of the 31-mer accounting aside (whole chr19 7,553 records, whole chr20 5,665), so the
whole-chromosome scores are those runs' (evaluations `$W/eval-unx2-rec-chr19`, `-chr20`).
Cells are found / FP / precision:

| Build | chr19 strict | chr19 location | chr20 strict (held out) | chr20 location (held out) |
|---|---|---|---|---|
| svx v37 | 197 / 26 / 87.50% | 212 / 22 / 89.42% | 168 / 24 / 87.03% | 177 / 17 / 90.81% |
| svx v38 | 204 / 20 / 90.43% | 215 / 18 / 91.39% | 179 / 22 / 88.48% | 187 / 14 / 92.67% |
| Manta | 138 / 16 / 89.04% | 191 / 9 / 94.48% | 136 / 9 / 93.18% | 170 / 3 / 97.95% |

Panels (label `svx-v38`): chr19 sets 4 strict 120 / 5 / 95.58% and location 129 / 4 / 96.46%
(v37 117 / 7 / 93.75% and 125 / 6 / 94.64%; Manta 77 / 8 / 90.0% and 104 / 3 / 96.8%); chr20
wide strict 46 / 1 / 97.67% and location 46 / 1 / 97.67% (v37 40 / 2 / 95.0% and 42 / 1 /
97.5%; Manta 35 / 1 / 96.8% and 43 / 0 / 100%).

Strict precision on whole chr19 now exceeds Manta's at higher recall; on chr20 and on the
location-aware score Manta still leads in precision. Whole-chromosome calls take 2:05 (chr19)
and 1:52 (chr20) at 568 and 593 MB peak RSS, on the shared machine; about 13,700 and 13,400
mates are recruited. Unit tests: 15 pass.

## Novel-k-mer guided assembly (nka, 2026-11-08, v37, not adopted)

Question. The unexplained solid novel 31-mers of a locus (unx section) mark false calls and
probably missed or truncated alleles. Can the reads that carry them build the missing allele,
as SVDSS and NovoBreak do? Built on v37 (`f2fb558`).

**Port.** `novel.rs` from the unx branch (`9d103cc`) on v37, with the metrics only (UNX, EXP,
UFRAG on every assembled and direct call): whole chr19 records are identical to v37 (7,518
records, 230 PASS, 197 strict found, 26 FP). Peak RSS is 1.06 GB against about 0.55 GB for v37,
the contig k-mer set being most of the difference.

**UNX on v37, whole chr19 (labelled PASS calls; scratch script, not in the repository).**

| Group | n | UNX 0 | UNX 20+ | median UNX | median UNX/(UNX+EXP) |
|---|---:|---:|---:|---:|---:|
| TP, all | 182 | 53% | 26% | 0 | 0.01 |
| FP, all | 26 | 23% | 58% | 40.5 | 0.86 |
| TP assembled | 152 | 59% | 18% | 0 | 0.00 |
| FP assembled | 19 | 32% | 47% | 19 | 0.53 |
| TP direct | 20 | 20% | 70% | 25 | 0.56 |
| FP direct | 5 | 0% | 100% | 166 | 0.95 |

**Build.** The window haplotype set is unchanged. When a locus's chosen pair leaves UNX of 10 or
more (`NKA_MIN_UNX`, stated, not tuned), it is assembled a second time:

1. The fragments that carry the unexplained solid k-mers are taken from the locus, with every
   read of them, whatever its MAPQ, and unmapped mates placed there.
2. A de Bruijn graph at k=31 is built over both strands of those reads, with edges from k-mers
   in two or more fragments. Each unexplained k-mer seeds a walk to the left and to the right
   through the graph. A walk ends at the first k-mer that is unique in the contig (canonical
   count one) and lies inside the window: the anchor. Both orientations of each seed are walked,
   since anchors are forward reference k-mers. Walks are capped at 8 per side, 50,000 steps, and
   the window length.
3. For each pair of walks with anchors in order, the window is replaced between the anchors by
   the spelled sequence (two-sided candidates only; at most 16 per locus).
4. The new haplotypes join the same pair choice, with the same likelihood and prior. Calls from
   them carry `NKA=1`. UNX is recomputed for the new pair.

Two points found while building. (a) The first version walked one orientation of each seed, and
so missed about half the alleles; it now walks both. (b) Offering the new haplotypes before the
combined-haplotype step changed the candidates of non-NKA events, through the 32-haplotype cap
and through combinations with new events. The new haplotypes are now kept out of that step, so
the non-NKA candidate set equals v37's. Records can still change where the chosen pair includes
an NKA haplotype, since a pair's events come from both of its haplotypes.

**Scopes.** `--nka-scope all` runs at every locus with UNX of 10 or more. `empty` runs only where
the first chosen pair has no event (new calls). `events` runs only where it has one (changes to
existing calls). `--no-nka` turns the whole pass off.

**Results.** Cells are found / FP / precision. Strict Truvari, then location-aware.

Whole chromosomes (chr19 development, chr20 held out):

| Build | chr19 strict | chr19 location | chr20 strict | chr20 location |
|---|---|---|---|---|
| svx v37 | 197 / 26 / 87.50% | 212 / 22 / 89.42% | 168 / 24 / 87.03% | 177 / 17 / 90.81% |
| NKA all | 199 / 27 / 87.14% | 215 / 23 / 89.05% | 171 / 24 / 87.23% | 180 / 17 / 90.96% |
| NKA empty | 197 / 27 / 87.08% | not run | not run | not run |
| NKA events (default) | 199 / 26 / 87.56% | 215 / 22 / 89.47% | 169 / 24 / 87.10% | 178 / 17 / 90.86% |
| Manta | 138 / 16 / 89.04% | 191 / 9 / 94.5% | 136 / 9 / 93.18% | 170 / 3 / 97.95% |

Panels (sets 4, chr19 development; chr20 wide, held out):

| Build | chr19 sets 4 strict | chr19 sets 4 location | chr20 wide strict | chr20 wide location |
|---|---|---|---|---|
| svx v37 | 117 / 7 / 93.75% | 125 / 6 / 94.64% | 40 / 2 / 95.0% | 42 / 1 / 97.5% |
| NKA all | 116 / 7 / 93.69% | 125 / 6 / 94.59% | 41 / 2 / 95.12% | 43 / 1 / 97.56% |
| NKA events (default) | 116 / 7 / 93.69% | 125 / 6 / 94.59% | 40 / 2 / 95.0% | 42 / 1 / 97.5% |
| Manta | 77 / 8 / 90.0% | 104 / 3 / 96.8% | 35 / 1 / 96.8% | 43 / 0 / 100% |

Funnel (where each truth event ended up; truth events: chr19 986, chr20 804).

| Category | chr19 v37 | chr19 all | chr19 events | chr20 v37 | chr20 all | chr20 events |
|---|---:|---:|---:|---:|---:|---:|
| strict | 197 | 199 | 199 | 168 | 171 | 169 |
| none | 331 | 302 | 323 | 214 | 197 | 216 |
| filtered:LowSupport | 269 | 299 | 278 | 222 | 244 | 222 |
| one-end | 66 | 67 | 68 | 50 | 42 | 46 |
| no-allele | 49 | 42 | 46 | 59 | 54 | 59 |
| wrong-type | 23 | 25 | 22 | 22 | 22 | 22 |
| ins-location | 15 | 16 | 16 | 9 | 9 | 9 |
| wrong-length | 14 | 14 | 14 | 12 | 12 | 12 |
| filtered:Unbridged | 12 | 13 | 12 | 22 | 26 | 23 |
| filtered:Small | 9 | 8 | 7 | 25 | 26 | 25 |

Precision of NKA=1 calls (PASS records with `NKA=1`, by Truvari label):

| Run | PASS NKA=1 | TP | FP | all NKA=1 records |
|---|---:|---:|---:|---:|
| chr19, all | 2 | 1 | 1 | 69 |
| chr19, empty | 1 | 0 | 1 | 52 |
| chr19, events | 1 | 1 | 0 | 17 |
| chr20, all | 3 | 3 | 0 | 77 |
| chr20, events | 1 | 1 | 0 | 23 |

v37 false PASS calls replaced by a correct allele: 0 in every variant (chr19: 0 of 26; chr20:
0 of 24). Most NKA calls are filtered (LowSupport, with SUPPORT of 0 to 4), so they change the
funnel without changing PASS.

Activity. Whole chr19, loci with UNX of 10 or more: 8,273 of 30,297 (27%), 4,040 haplotypes
offered, 155 loci choose one, 71 events come from one (all); events scope: 265 loci, 785
haplotypes, 55 loci choose one, 19 events. Whole chr20 events scope: 243 loci, 958 haplotypes,
58 loci choose one, 25 events.

Runtime and memory (shared machine, load about 1.5). v37 is about 150 s and 550 MB (brief).
Metrics-only build 165 s and 1.06 GB. Events 170 s and 1.05 GB; all 209 s and 1.06 GB (chr19).
Events on chr20 269 s in the caller and 1.44 GB peak. The window pass itself costs about 5 s
on chr19 in the events scope (assembly 117 s to 122 s). Most of the added time is the
novelty bookkeeping that runs at every direct call and window (`novelty` line in the log: 25 s
on chr19, 161 s on chr20), which only feeds INFO and could be made opt-in.

**What helped and what hurt.**

- *Events scope helps on both chromosomes.* Strict found rises 197 to 199 on chr19 with FP
  unchanged (precision 87.50 to 87.56), and 168 to 169 on held-out chr20 with FP unchanged. This
  meets the rule (recall up, precision not down, on both contigs). The gains are small (two and
  one true calls), so they are weak evidence.
- *New calls (empty scope) do not help on chr19:* no truth event gained, one false call added. On
  chr20 the all-scope build gains two true calls at loci with no prior event, which chr19 does not
  show. Since chr19 is the development contig, this is not adopted; it is the first thing to test
  on a new held-out contig.
- *All-scope fails the precision rule on chr19:* recall up by two, FP up by one (precision 87.50
  to 87.14), from a 186 bp deletion called with `NKA=1` that is false.
- *Panels:* sets 4 loses one true call (an insertion at chr19:6991970, in the same repeat as the
  locus below) under both scopes, and is neutral otherwise. Chr20 wide is unchanged under events
  scope.
- *Wrong allele chosen.* At chr19:6991979, a 96 bp insertion (a v37 true positive) is no longer
  called under the all-scope and events builds. The window's UNX falls from 31 to 0, and the
  pair choice moves to a haplotype with a 60 bp insertion in the same repeat, which explains the
  k-mers. Explaining the novel k-mers does not by itself identify the true allele here; the
  likelihood did not separate the two lengths.
- *Funnel:* the all-scope build turns 29 `none` events into `LowSupport` calls (none 331 to 302,
  LowSupport 269 to 299). Those haplotypes are real enough to be seen but are not supported by
  reads, so the filters remove them. A support-based rule for them would be a new filter, which
  this round does not add.

**Not done.** One-sided candidates (an anchor on one side only). A one-anchored contig has no
complete haplotype, and the only honest representation is an unknown-length `<INS>`, the route
that `uins` and `lenh` took (not adopted, and their held-out evidence was weak). That is a
separate experiment and was not attempted here.

**Agent's proposal.** Default `--nka-scope events` (commit `92dc1c6`; the default output equals the
events run byte for byte). `--nka-scope all` is the full version; `--no-nka` restores v37 calls
(with the INFO metrics). The events scope is chosen from chr19 decomposition, and held-out chr20
agrees in sign; the gain is two true calls on chr19 and one on chr20, so the claim is modest.

Branch `worktree-agent-aa18e7911c3c5b395`. Commits: `378b1fc` (port, walk, first build),
`aac05d1` (both seed orientations, NKA kept out of the combined step), `c30930f` (scope option),
`92dc1c6` (default events). Code: `crates/svx/src/novel.rs`, `asm.rs` (`assemble_full`, `NkaScope`),
`main.rs` (second pass in `assemble_contig`, `--no-nka`, `--nka-scope`), `call.rs`, `vcf.rs`
(`UNX`, `EXP`, `UFRAG`, `NKA`).

**Decision (round review).** Not merged into main. The events scope gains two true calls on
chr19 and one on chr20 with no new false calls, but it loses one true call on chr19 sets 4 (the
96 bp insertion above, where explaining the novel k-mers moved the choice to the wrong length),
doubles peak memory (the contig k-mer set, 1.05 to 1.44 GB) and adds 20 to 120 s per chromosome.
Mate recruitment (v38, previous section) was adopted in the same round and brings the expanded
allele's reads into the ordinary window assembly instead; the nka pass was not re-measured on
v38. It stays on its branch as the starting point for one-sided candidates and for a held-out
test of the empty scope.

## Assembly-stage funnel (afun, 2026-11-08)

Question: inside assembly, where are the truth events lost? Measured on v37 (thread-v1, whole chr19,
development), with the truth used only by diagnostic code. The caller's decisions are unchanged.

**Instrument.** `SVX_AFUN=PREFIX` writes one record per assembly window (k, read set after selection,
k-mer hashes and counts, haplotypes, events, the chosen pair and the five likeliest pairs, budget and
threading counters, paths enumerated without threading, emitted events). `SVX_AFUN_REGIONS=BED` limits
the detailed records to windows near selected truth events and PASS false calls; it selects what is
written, not what is decided. `scripts/afun-funnel.py` joins the dump against the truth VCF, the BAM
(samtools, one region per event, ±1 kb) and the reference. Validation: the instrumented whole-chr19 call
is byte-identical to v37 (same record stream); the instrumented panel build without the flag reproduces
thread-v1 on chr19 sets 4 (117 strict found, 7 FP; location 125 / 6). Dump: 82 MB, 103 s, 559 MB RSS.

**Stages.** S1b no window holds the event's breakpoints ±100 bp. S1x window too long or no unique k.
S2 no fragment within 1 kb carries a truth novel 31-mer (both strands; any MAPQ). S3 no such fragment in
the window's read set. S4 the truth haplotype's non-reference k-mers at the window's k are not all solid
(count ≥ 2). S5 no enumerated path matches the event (Truvari-like: type, size within 70%, start within
2 kb, sequence similarity ≥ 0.7). S6 the chosen pair holds no matching haplotype. S7 no matching event
emitted. pass: the event is found by assembly.

| selected categories, first lost stage | DEL TR | DEL nonTR | INS TR | INS nonTR | total |
|---|---:|---:|---:|---:|---:|
| S1b no window holds the breakpoints | 52 | 33 | 39 | 30 | 154 |
| S1x no unique k / window too long | 15 | 0 | 17 | 0 | 32 |
| S2 no novel fragment within 1 kb | 7 | 6 | 11 | 0 | 24 |
| S3 novel fragments not in read set | 2 | 0 | 3 | 1 | 6 |
| S4 graph: truth k-mers not all solid | 58 | 3 | 274 | 90 | 425 |
| S5 no matching path | 19 | 2 | 39 | 4 | 64 |
| S6 pair choice | 4 | 0 | 6 | 0 | 10 |
| pass (found by assembly) | 21 | 1 | 12 | 0 | 34 |
| all | 178 | 45 | 401 | 125 | 749 |

Strict control (events called strict, same stages): S1b 30, S1x 1, S2 11, S4 56, S5 15, S6 1, S7 1,
pass 78 (of 193). Within the 64 selected S5 events: 11 had no path besides the reference, 47 had no
matching path that was not pruned (not enumerated), and 6 had a matching unthreaded path that threaded
search pruned (`afun-events.json`, `stage` field).

**S1 is mostly a window-extent effect, not discovery.** With the strict window (containing the whole
tandem repeat extent plus 100 bp), 503 of 942 events have only an overlapping window. Of those, 344 have
their breakpoints ±100 bp inside the window, and the median shortfall is about 70 bp: the repeat extent
found from the signal (`repeat_extent`) is shorter than the TRF annotation. The stage analysis above
uses the breakpoint window. A window that holds the breakpoints is not the same as one that holds the
whole annotated repeat, so this is reported as a candidate class, not a fix.

**S4 is the largest assembled-window loss (425 selected).** Per event, median 190 non-reference
k-mers; the median solid share is 0.31 and the present share (count ≥ 1) is 0.42. The window k is
71 for 216 of the 425 events and 25 for 138. Three sub-classes:
- near misses (solid share ≥ 0.9 for 38 events; e.g. 1010 of 1026 k-mers solid, 54 of 74): a few
  missing k-mers break the chain;
- thin support (median solid share below 0.5 for 301 events): reads carry part of the sequence;
- no junction-spanning reads (0-4 reads across an insertion's junction for several 1-4 kb TR
  insertions, while the insertion interior is covered): reads do not carry the truth junction, so no
  k choice can recover the allele.

Read selection is not the main S4 loss. Median 86% of novel-carrying fragments reach the window's read
set. Of unselected carrier records, MAPQ below 10 dominates (carrier records: 76% MAPQ ≥ 10, 23% < 10).
Keeping all MAPQ (whole-read count, no trimming, `scripts/afun-funnel.py` diagnostics, not a caller
change) moves the median solid share from 0.32 to 0.38 and completes 15 of 425 chains, against 1 under
the MAPQ ≥ 10 rule. Recruiting low-MAPQ mates (the `recruit_mates` work) addresses the same reads, but
on this measure it would close at most about 15 of the 425 S4 events.

**Fallback k (tested, rejected).** When no k makes every window k-mer unique, svx takes the largest k
whose two anchors are unique (k = 71 in most tandem-repeat windows), the most error-sensitive choice.
`--small-k-fallback` takes the smallest such k instead (default off, kept as an opt-in flag).

| chr19 sets 4 (570 truth) | strict found / FP / prec | location found / FP / prec |
|---|---:|---:|
| thread-v1 (v37) | 117 / 7 / 93.75% | 125 / 6 / 94.64% |
| afun-base (v37 + instrumentation) | 117 / 7 / 93.75% | 125 / 6 / 94.64% |
| afun-k1 (`--small-k-fallback`) | 113 / 9 / 91.89% | 120 / 8 / 92.79% |
| Manta | 77 / 8 / 90.00% | 104 / 3 / 96.8% |

Fewer calls in both metrics: 7 thread-v1 events are lost and 3 gained (by size and position), with
two more false calls. The flag is not adopted; it is not ported to main, and no whole-chromosome or
held-out run was made for it.

**The 26 PASS false calls.** Eight have no truth event within 500 bp. For the other 18 the nearby truth
events of at least 50 bp are mostly lost at S4 (graph) while the false allele is in the chosen pair,
so the false call competes with an assembled allele that the graph cannot spell at the truth size.
(Per-call stages are in `afun-funnel.md`.)

**Limits.** S4 requires every non-reference truth k-mer to be solid, which is strict; S1 is reported
both by the strict window and by the breakpoint window; the strict control's per-class counts are from
the same join and are not otherwise checked. The join runs on chr19 only (development); no chr20
funnel was made.

**Where the code is.** The dump (`SVX_AFUN`, `SVX_AFUN_REGIONS`), `scripts/afun-funnel.py` and
`--small-k-fallback` are on branch `worktree-agent-a8f86662ad309b7a7` (commits `57f0d82`,
`4bc1085`, `6c6b204`, on v37), not in main. The next candidates from this funnel are the S4 near
misses (a few missing k-mers break a chain that is otherwise solid) and the S1b window extent (the
repeat extent found from the signal falls short of the annotated repeat by a median of about 70 bp).

## Near-miss chain repair on v38 (2026-11-08, not adopted)

Implemented a bounded substitution-consensus bridge across weak graph words,
with independent original-fragment base and junction evidence, solid anchors
on both sides, ambiguity vetoes and fixed input/work caps. Original reads still
drive threading, likelihoods, support and filters. This differs from the rejected
smaller-k fallback: k and minimum word support remain unchanged. Implementation
`5dd0f56` stays on `t3/repair-near-miss-chains`; [report and audit](experiment-chainrepair.md).

The 23 tests pass, including repair at k=25 and k=71, null/error/conflict cases,
and unchanged original-read evidence. Disabled mode matches all 51 cached v38
slice VCFs byte for byte. Both frozen panels have exactly unchanged PASS alleles,
strict/location truth matches, false-call counts, and miss funnels:

| Scope / caller | Strict found / truth; precision | Location found / truth; precision |
|---|---|---|
| chr19 v38 / chain repair | 120/566; 95.58% | 129/570; 96.46% |
| chr19 Manta | 77/566; 90.00% | 104/570; 96.77% |
| chr20 v38 / chain repair | 46/160; 97.67% | 46/161; 97.67% |
| chr20 Manta | 35/160; 96.77% | 43/161; 100.00% |

Precision uses TP-comp/(TP-comp+FP), not found/(found+FP). Manta-found misses
remain chr19 strict13/location32 and chr20 strict8/location16. Six filtered
allele keys change across the panels, through candidate competition; none
changes a truth event's funnel category. Of admitted repair words, only 499
(chr19) and 190 (chr20) were absent originally, versus 14,439 and 4,109 observed
singletons; these are per-window counts, not unique genomic recoveries. This
does not establish recovery of afun's 38 whole-chromosome near misses.

Decision: retain negative research, do not adopt added complexity without a
measured benefit. No whole-chromosome repair run was triggered by the neutral
panels. High-quality errors, indels, unspanned gaps and ambiguous repeat anchors
remain outside this substitution-only mechanism. The window-sizing experiment
is evaluated in the next section.

## Window sizing on v38: broad supplements rejected, merged-seed rescue adopted

The [broad repeat-window experiment](experiment-repeatwindow.md), implementation
`07273ca` and final audit `3b58aa9` on `t3/adaptive-repeat-windows`, adds bounded
reference-anchor supplements while retaining baseline windows. Both whole
chromosomes gain truth without paired losses (chr19 +12, chr20 +10 strict), but
add 9/4 strict false calls. Strict precision drops 90.43% to 87.34% and 88.48%
to 87.32%; location precision also drops. It executes 9557/4092 extra windows,
costing 211.64/188.43 s wall. The code remains on its research branch; this
parent archives only its report and audit. Better boundary coverage alone does
not establish the allele's copy count or type.

Review exposed a smaller window-construction bug: transitive merging turns
individually viable original seeds into an oversized component that is entirely
skipped. The [merged-seed rescue](experiment-mergedseed.md) changes only that
case. For each merged window over the existing 3 kb cap, append at most two
original viable seeds, longest noncontained spans first. No seed expansion,
new reference scan, support change or larger graph budget. `--no-merged-window-rescue`
restores v38 byte-for-byte on all 51 slices. The original 15 plus 3 new tests pass.

Whole results (found / false comparison calls / precision):

| Caller | chr19 strict | chr19 location | chr20 strict | chr20 location |
|---|---|---|---|---|
| v38 | 204 / 20 / 90.43% | 215 / 18 / 91.39% | 179 / 22 / 88.48% | 187 / 14 / 92.67% |
| v38 + merged-seed rescue | 205 / 20 / 90.43% | 216 / 18 / 91.39% | 180 / 22 / 88.54% | 188 / 14 / 92.71% |
| Manta | 138 / 16 / 89.04% | 191 / 9 / 94.48% | 136 / 9 / 93.18% | 170 / 3 / 97.95% |

Strict recall denominators 982/802; location denominators 986/804. Precision
uses TP-comp, not the found column. Paired truth gain/loss is 1/0 on each whole
chromosome under each metric; no FP allele changes. Panel chr19 gains one
truth with unchanged FP/precision; chr20 is unchanged. Manta-found misses remain
whole chr19 strict28/location69 and chr20 strict31/location61 (panels 13/32 and
8/16). The whole rescue adds only 18/36 original windows, versus thousands for
broad expansion, and completes in 133.36/130.11 s with 568216/706128 KiB RSS.
Shared-machine timing is not a controlled overhead estimate.

Adopt the narrow merge fix despite its <2% gain: it prevents a concrete discarded-
input case, with small code and a strict work ceiling, improves recall on both
contigs with no precision loss, and does not adopt the costly broad extension.
The original afun near-miss chain problem remains open beyond the neutral
substitution-consensus attempt. These results do not close the Manta precision gap.
