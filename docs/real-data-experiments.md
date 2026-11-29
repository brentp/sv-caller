# Real-data experiments to run on the realigned HG002 BAM

These changes come from diagnosing the frozen caller (41a1536) on the chr19 5 Mb pilot
described in [hg002-real-data.md](hg002-real-data.md). None is implemented. Each one targets a
class of failure and uses no site-specific rule. Truth was used only to measure these
classes, and any threshold below still needs a reason that holds for SVs in general.

All pilot numbers come from a BAM with `MC` but no `MQ`. Remeasure them on the realigned BAM
before relying on them, because some of these effects may change once `MQ` is present.

## Why simulation did not predict the real result

| | Recall | Precision |
|---|---:|---:|
| Caller, simulated gnomAD panels (chr19 and chr20) | 94.00% | 96.16% |
| Manta, same panels | 68.75% | 90.16% |
| Caller, real pilot | 7.39% | 20.27% |
| Manta, real pilot | 10.34% | 83.33% |

Four differences stand out. Their shares of the gap have not been apportioned:

- **Truth composition.** 168 of the 203 pilot truth events are in tandem repeats, where the
  caller finds 3.6% and Manta 7.1%. Outside tandem repeats both find 25.7%, on only 35 events.
- **Read tails.** Simulated errors are uniform substitutions at one quality. Real read 3' ends
  degrade, and the caller reads those tails as evidence.
- **Local background.** A real haplotype carries many small variants, so reads can prefer any
  long allele that contains them when it has no fair competitor.
- **Library width.** The real insert sigma is about 164, against 50 in simulation. The
  discordant-pair cutoff is 1,030 bp rather than 550 bp, so pairs say less about small events.

## Baseline first

Run these before changing the caller, because the alignments differ from the public BAM:

1. Remeasure the insert size on chr19, then freeze it.
2. Slice the same pilot coordinates, plus chr19 and chr20.
3. Rerun Manta on the new alignments.
4. Run and score the frozen caller, and compare it with the pilot rows above.

The new reference is hs38DH plus `phix`, and chr19 is byte-identical. Neither the public BAM
nor the realignment appears to be ALT-aware.

## Experiments, in suggested order

### 1. Reduce alleles over 1 kb

`reduced_alleles` (`assemble.rs:1085`) leaves an allele whole when its net change exceeds
`MAX_REDUCE_SCORE`, 1,024 bases. It then gets no edit-level reduction and no no-event
competitor, and those competitors exist because reads carrying background variants otherwise
favour any allele that contains them.

43 of the 59 scored false positives are deletions over 1 kb. Their REF is up to about 5.3 kb,
near `asm_max_region`, and their ALT is hundreds to thousands of bases. They carry high GQ
(median 1,094 across all 59), yet flat depth. Only 18 of the 43 reappear in the tiled run.

**Change:** chain shared k-mers between the allele and the reference, then align only the
stretches between them, so an arbitrarily long gap costs almost nothing. This keeps the memory
bound that motivated the budget and offers these alleles the same competitor as short ones.

**Hypothesis to test:** the missing competitor is why these alleles win. This comes from reading
the code and has not been shown by a run. Also inspect how a path acquires the long gap: shared
sequence at the real gap is weak (median 0.08 of 15-mers), so jumps between long repeat copies
are not established.

### 2. Require deletions to remove something

Fragment spans are only tested for insertions (`calling.rs:1197`). A real deletion lowers depth
and produces pairs stretched by its length.

A replay marked a PASS deletion of at least 300 bp as unsupported when its depth ratio was at
least 0.8 and it had at most one pair of the expected length. Against the scored pilot calls:

| | Vetoed |
|---|---:|
| Scored false positives | 43 |
| Scored true positives | 0 |
| Outside the scored lane | 4 |

That would move pilot precision from 20.27% to 48.4% with recall unchanged. This is an upper
bound from one window, and its thresholds were chosen after seeing this data, so chr20 must
confirm it. Experiment 1 may remove the same calls for a better reason, so measure this after 1.

### 3. Require unknown-length insertions to have real inserted bases

The caller reports 779 PASS `<INS>` calls in the scored lane, with no genotype or allele fit.
`two_sided_insertions` (`calling.rs:1287`) only needs two opposing clip piles of at least two
fragments within a read length, with no requirement that their sequence agree. The pilot has
over 6,000 clip clusters per Mb, roughly 750 of them with two or more fragments, so unrelated
piles often fall that close together.

Their clips look like degraded read tails, not inserted sequence:

| Calls | Bases repeated by another fragment | Clip quality | Share at read 3' end |
|---|---:|---:|---:|
| Caller true positives (15) | 0.77 | 35.4 | 0.50 |
| Unknown `INS` within 50 bp of truth of at least 50 bp (19) | 0.25 | 23.1 | 0.82 |
| Unknown `INS` elsewhere (760) | 0.00 | 20.2 | 1.00 |

Across all 779 calls, 97% of the 21-mers sampled from clips of at least 25 bases appear nowhere
in the first 5.4 Mb of chr19. Median clip quality is 20.6, against 33.5 for the aligned part of
the same reads.

**Change:** count a clip as insertion evidence only when another fragment repeats its bases, or
filter calls that fail this. Requiring a repeated share of at least 0.10 keeps 220 of 779 calls
and 15 of the 19 near truth. A base-quality test and the 3' share are alternatives to compare.
Truvari cannot score these calls, so report their count and the share near truth directly.

**Rejected mechanism:** small indels are enriched near these calls (374 versus 31 at a 10 kb
shift), but a gap under 50 bp explains only 2.4% of their clips, and the median clip is 54 bases.
Both probably cluster in the same hard sequence, which the shift control does not remove.

### 4. Revisit `UnexplainedReads` in repeats

Of the 188 pilot misses, 20 have a right-size candidate within 50 bp that was filtered, against
0 at a 10 kb shift. At a 1 kb radius, 15 of the filters on such candidates are `UnexplainedReads`,
whose thresholds [read-balance.md](read-balance.md) calls exploratory. It counts a read as
unexplained when it fits no available haplotype, and real background variation makes that likely.

**Change:** count reads as unexplained only after allowing the local no-event haplotypes from
experiment 1, so background variants do not count against an allele.

The depth and pair check from experiment 2 splits this filter's 23 deletions of at least 300 bp
evenly: 12 look supported and 11 do not. Removing the filter outright is therefore not the goal.

### 5. Size unknown-length insertions from fragments

20 misses have an unknown-length PASS insertion within 50 bp, against 1 at a 10 kb shift. Fragment
spans can estimate size once `MQ` is present. Expect limited power at sigma 164 with about 38
spanning fragments, half of them from the other haplotype when heterozygous.

### 6. Try repeat expansion on real data

Most misses were never proposed as a sized allele, and they are nearly all in tandem repeats. This
is the largest recall class. `--repeat-expansion` exists but is off by default and has not been run
on real data. It uses span evidence, so it needs `MQ`. Measure recall, extra calls and runtime
together, and report tandem-repeat recall separately.

### 7. Reduce the work done on read-tail noise

The pilot took 5,207 s against Manta's 33 s, and 32,733 of its 35,131 candidates are unresolved
clip piles. `Extractor::disagrees` makes a read assembly signal on a clip of at least 5 bases, a gap
of at least 2, or at least 3 mismatches. That covers 13.5% of primary MAPQ of at least 20 reads in
the pilot. At least 3 mismatches alone covers 8.9%, against 0.36% expected from errors under the
simulated profile, so error-rich tails and real variation may be activating assembly widely.

**First step:** profile a fixed window, because no profile exists yet. Then test whether requiring
good-quality clips and mismatches shrinks the active regions without losing true events.

### 8. Make the harness show these failures

Each failure above is invisible to the current panels. Add these to the profile, so that later
changes can be judged in seconds rather than hours:

- Quality decay and error-rich 3' tails, using quality and error rates measured from real reads.
- HG002 small variants as phased background, and a whole-genome index for mapping difficulty.
- Panels with a real library's fragment width.
- A panel comparing `--mate-tags absent` with `filled`, which has no recorded result.

## Missing `MQ`

The realignment should close this gap, so it is not an experiment on its own. It removes
discordant pairs, outward pairs and fragment spans, and it loosens the rescue test: 56,862 reads
pass with a mate in the slice, and only 7,069 of those have a mate with MAPQ of at least 20.

A one-window comparison showed little effect: PASS deletions went from 3 to 2, and unresolved
candidates and runtime barely changed. That window is not a faithful sample, because its deletions
differ from the 5 Mb run at the same coordinates, so only the full pilot comparison can settle this.

## Validation rules

- Tune on chr19 only. Use chr20 only for aggregate confirmation, and do not read its failures.
- Compare to a Manta run on the same BAM. Report TP, FP, FN and unknown-length counts together.
- Record each result in [experiments.md](experiments.md), including those that do not help.
- Rerun the simulated panels to check that a real-data fix does not cost simulated recall.
