# NovaSeq continuation, 2026-11-07

Inputs are `/media/brentp/transcend/workspace/hg002-30x/{HG002.chr19.bam,HG002.chr20.bam,hs38DH.fa}`.
The former `elements` mount was unavailable; no original BAM was modified.
Artifacts, executable snapshots, logs, inventories, provenance and replay checks
are under ignored `.sv-harness/novaseq/`.

## Fixed real-data screens

Each input is chrN:1–750000, selected independently of truth; the scoring core is
chrN:0–500000, intersected with the original GIAB confidence BED. There are 33
truth alleles on chr19 and 10 on chr20. Library calibration is median 380,
sigma 164.5686, read length 151. Chr19 is development; chr20 was used only for
aggregate confirmation, with no inspection of its individual failures.

The sources lack MQ. `scripts/recover-mate-tags.py` adds missing MQ/MC only from
unambiguous reciprocal primary mates of the same read group. The chr19 copy was
verified record-by-record against all 201,264 source records: only MQ additions
on 197,502 records, with 2,103 primary mates unresolved. MC was already present.
The chr20 copy contains 193,783 records, with 176,392 MQ additions and 9,373
unresolved primaries. Unknown mates remain unknown. Synthetic checks covered
ambiguous primary identities, read-group separation, nonreciprocal coordinates
and supplementary records.

All lanes use the same BAM, reference, confidence BED and Truvari 5.5.0 scoring
method. Manta 1.6.0 runs WGS mode. Restricting Manta to the input interval
reproduced every original chr19 VCF record while avoiding empty-contig tasks
(18 versus 306 seconds). Chr20 Manta took 10 seconds.

## Completed real-data results

The final comparison applies the symbolic-INS coordinate correction consistently
to baseline, experimental caller and Manta. It retains every call and inventories
unknown-length INS separately; it does not invent sequence or lengths. Manta
records did not change. See [the encoding analysis](symbolic-insertion-encoding.md).

| Core | Caller | TP-base | FP | FN | Recall | Primary precision | Unknown INS |
|---|---|---:|---:|---:|---:|---:|---:|
| chr19 | Baseline | 0 | 1 | 33 | 0% | 0% | 29 |
| chr19 | Experimental | 1 | 0 | 32 | 3.03% | 100% | 35 |
| chr19 | Manta | 1 | 0 | 32 | 3.03% | 100% | 0 |
| chr20 | Baseline | 0 | 1 | 10 | 0% | 0% | 36 |
| chr20 | Experimental | 0 | 1 | 10 | 0% | 0% | 38 |
| chr20 | Manta | 1 | 0 | 9 | 10% | 100% | 0 |
| Combined | Baseline | 0 | 2 | 43 | 0% | 0% | 65 |
| Combined | Experimental | 1 | 1 | 42 | 2.33% | 50% | 73 |
| Combined | Manta | 2 | 0 | 41 | 4.65% | 100% | 0 |

TP-comp equals TP-base in these screens. Raw/refined results agree where
refinement applies. Chr20 Manta has no refinable regions; the summarizer reports
refined=null explicitly instead of treating its missing refinement summary as a
successful result or swallowing an arbitrary failed benchmark.

**Manta-only original truth events: 2**, one per chromosome. The experimental
caller finds one event Manta misses, the 80 bp deletion at chr19:468804.
The remaining chr19 Manta-only deletion near 350744 has no right-sized caller
candidate; high-MAPQ primary reads around it have many small gaps/clips but no
CIGAR deletion of at least 30 bp. Repeat-mediated discovery remains a major gap.
The combined primary precision target is not met. Unknown insertions also rise
65 to 73, so 50% primary precision is not precision of every reported breakpoint.
These sparse screens cannot establish chromosome-wide rates.

Baseline real calling took 744.8 s on chr19 and 850.2 s on chr20. The experimental
assembly/calling runs before terminal replays took 680.1 s and 815.5 s. They were
run concurrently, so these wall times are not controlled speed comparisons.

## Mechanisms and rejected experiments

The existing allele-fit rejection ran after genotype competition. Unsupported
long haplotypes could win/absorb neighboring candidates and then fail
NoAltSupport. Candidates already failing the same ALT-support minimum now receive
that filter before competition. A focused diagnostic preserved the exact three
original active-region boundaries and recovered the 80 bp deletion with 10 ALT
fragments after this ordering fix, including without the optional retention flag.

Additional opt-in experiments:

- `--retain-graph-alleles`: retain graph haplotypes for independent local-read and
  genotype testing, without granting them global path-fit support.
- `--assembly-background-balance`: offer bounded assembly carrier haplotypes
  against matching background-only competitors in the later read-balance check.
  Background SNPs can explain reads without counting as SV support.
- `--require-deletion-support`: reject large claimed losses contradicted by both
  depth and fragment spans. It requires measurable depth, at least 1,024 bp net
  loss and loss of at least half the replacement interval. Flat depth (ratio at
  least 0.8) and fewer than two independent size-consistent pairs must agree.
  Missing depth, a real depth drop, or two supporting fragments avoid the veto.

The experimental rows above enable all three flags. They remain opt-in because
unresolved calls increased and held-out real precision remains below Manta.

Repeat expansion produced a byte-identical chr19 VCF to baseline. Broad long-gap
reduction lost a simulated tandem duplication by choosing two inserted copies;
the retained implementation therefore reduces long net deletions only. That
component alone removed a simulated null false positive but changed no primary
real-data TP/FP counts. Carrier/background balance alone removed one real FP and
recovered no truth. Bypassing path selection diagnostically recovered the 80 bp
truth deletion in 169.6 s but retained two scored unknown-insertion FPs before
the coordinate correction. It was not adopted as a default algorithm.

A new-depth interaction initially routed deletion ratios through the duplication
FlatDepth filter. The duplication filter is now limited to insertion candidates.
Both this terminal-filter correction and the subsequent VCF-coordinate correction
were replayed over completed real VCFs. Each replay was verified byte-for-byte
against fresh corrected calls on all 80 chr19 simulated VCFs. They change only
terminal filtering/encoding, with no feedback into candidate selection or genotype
scoring. Replay scripts and SHA256 provenance remain in the artifact directory.

## Simulated confirmation and tests

Each panel has 40 gnomAD 1–5 kb events plus 40 paired nulls, seed 7, SNP background
0.001, median 380/sigma 164.5686 and 150 bp reads. Identical exported BAMs were
used for each caller. References/indexes are chromosome-scoped and therefore do
not reproduce whole-genome mapping ambiguity. No individual chr20 failures were
inspected. All harness runs took 4–15 s, exports 6–10 s, cached caller evaluations
about 1–2 minutes; no harness process was killed.

Before the final encoding fix, corrected experimental calls retain 37/40 chr19
matches, change event extras 2 to 3 and null extras 1 to 0, leaving scored
precision 92.50%. On held-out chr20 they change 35/40 matches to 36/40, retain one
extra call, and keep all 40 nulls clean. Final encoding is separately verified
against fresh calls, preserving the same alleles and unknown lengths.

The full workspace suite passed before the final isolated VCF encoding fix; the
200-test caller library suite passes after it. Tests include long-gap reconstruction,
carrier-versus-background preference, fragment deduplication, absent-depth fallback,
deletion/duplication filter separation, and symbolic-insertion position uncertainty.

Profiling and the independently committed exact correction optimization are in
[novaseq-profiling.md](novaseq-profiling.md). It saves 21% CPU on the cached panel
with all 80 VCFs byte-identical.

## Allele-specific confidence screen

A passing site can still have little evidence for the chosen alternate allele:
chr19:1,323,292 is a 1,605 bp deletion with site QUAL 3,089.8 but
`ALLELE_GQ=0.8` and genotype GQ 0.8. The terminal `--require-allele-confidence`
screen adds `LowAlleleGQ` below the existing allele-GQ floor of 20 when the caller
has a complete allele to test. This uses allele existence confidence rather than
FORMAT GQ, which also reflects heterozygous-versus-homozygous uncertainty. Symbolic
insertions without sequence remain unchanged; precise deletions with numeric
`SVLEN` qualify.

Replaying that filter on the chr19 NovaSeq calls changes raw GIAB results from
TP 3 / FP 2 / FN 14 (60.0% precision, 17.65% recall) to TP 3 / FP 1 / FN 14
(75.0% precision, 17.65% recall), matching Manta's 3 / 1 / 14. It removes the
false-positive deletion at chr19:1,323,292 and loses no true match. One
sequence-resolved low-confidence insertion is also filtered; it was not an
additional scored GIAB false positive. Manta-only truth events remain 0.

The held-out full-sites NovaSeq panel (seed 17, 80 events plus 80 matched nulls,
50–5,000 bp) had no passing known-allele call below the allele-GQ floor in either
the baseline or payload VCFs. Both replay scores are unchanged at 76/80 event
matches, 3 event extras, and 0/80 null extras; all 76 baseline matches are
retained. Per-case BAM hashes and VCF hashes, replay reports, and the real-data
quality VCF are saved under `.sv-harness/novaseq-round2/`.

## Next research

The goal remains higher recall with Manta-like specificity on representative real
regions. Use further fixed chr19 windows to diagnose repeat-associated misses;
keep chr20 failure details held out. Separate discovery failures from loss in
hypothesis competition. Unknown-insertion specificity needs independent-fragment
agreement of nonreference clip payloads and read-tail quality, not a coordinate
change or an assumed size. Validate those ideas against phased-background and
matched-null gnomAD panels before another broad real-data run. A full 5 Mb replay
and larger chromosome evaluations are still required before changing the three
experimental defaults or claiming population-level recall/precision.
