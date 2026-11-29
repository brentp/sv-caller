# Full-reference off-target placement of called allele sequences

## Idea and relation to previous work

A false assembled allele may reproduce sequence from a paralog or another repeat
locus. A structural screen would align each candidate's alternate allele plus unique
left/right flanks against the **full** hs38DH reference, then compare the best target
and score gap for the intended locus versus another locus. A close off-target placement
could identify alleles whose assembly is explained by another genomic source.

This is distinct from [experiment-alternate-locus.md](experiment-alternate-locus.md),
which used BWA `AS`, `XS`, and MAPQ tags of local supporting reads as a nonspecific
proxy. It is also distinct from the fixed-graph bootstrap report: it asks where the
assembled allele sequence can map, not whether its local likelihood is stable.

## Index availability check

No suitable full-reference index was available, so no full-genome sequence placements
were attempted. A limited same-contig chr19 seed-and-extend screen is described below.
The provided hs38DH reference has a FASTA and
`.fai`, but no full-reference BWA, minimap2, Bowtie, or BLAST index was found in the
reference directory, cached sv-caller harness, or searched workspace. `bwa` is
installed, but the existing `.sv-harness/scopes/` BWA indexes are single-contig
chr19/chr20 references (about 58.6 Mb each); they cannot identify paralogs on other
chromosomes. `minimap2`, `bowtie2`, and `blastn` were not available on PATH.

The whole-genome-aligned BAM retains read-level BWA tags, but reusing those tags would
repeat the previous proxy screen. They do not report the placement of a newly assembled
allele sequence. I did not build a whole-genome index, use chr20 individual records, or
edit caller code.

## Chr19-only seed-and-extend pilot

The chr19 scoped FASTA is byte-identical to the chr19 slice of hs38DH (length
58,617,616; SHA256
`409e36379b319b0a9c3b81a3b2192723fd5947f768b0df858c5e9e3b931d614c`). The apparent
BWA index is incomplete for installed `/usr/bin/bwa`: `bwa mem -a -T 20 <chr19-scope.fa>
/tmp/allele-queries.fa` exits 1 immediately with `fail to locate the index files`
(2,176 KiB maximum RSS). I did not attempt to repair or rebuild it.

As a limited substitute, a temporary read-only Python script fetched only the indexed
chr19 sequence and searched 31 bp seeds sampled every 75 bp from each query. It skipped
low-complexity seeds and seeds with more than 50 hits, clustered hits into candidate
starts, and considered a site only when at least two distinct seed positions from each
500 bp flank supported it. Sites within `max(5 kb, 2*SV-size+1 kb)` of the intended
start were excluded. The top 12 off-locus clusters per query were aligned with edlib
in query-global/target-local mode and compared with the same query aligned at its
intended chr19 locus. No genome-wide index was built; the script held one 58.6 Mb
contig in memory. `/usr/bin/time -v` measured 29.73 seconds and 198,660 KiB maximum
RSS.

Queries were literal `REF`/`ALT` replacements with 500 bp of reference sequence on
each side. From the cached chr19 strict benchmark there were 17 usable FP queries
(three of 20 were symbolic or contained `N`) and 19 nearest same-type, size-similar
TP controls (18 unique truth loci; one reused). The search returned a flank-supported
off-locus candidate for one FP and one TP. The FP at chr19:38855623 (DEL 223) had a
1,001 bp alternate query whose best alignment among screened same-contig windows was near
chr19:20175483: 84 edits versus 140 at the intended locus. It had four distinct seed
matches (two per flank); aligned identity was 469/500 left and 457/500 right at the
off-locus site, compared with 500/500 left and 399/500 right on-target. The TP control
at chr19:38123837 (DEL 78) had 99 edits off-locus versus 78 on-target, with exact
500/500 identity in both on-target flanks. No other queries passed the two-seeds-per-
flank screen. The off-locus target has 56 fewer edits for one FP, but this is only one
of 17 tested FPs and no evidence of a useful panel-wide filter; seed discovery is
conservative and can miss divergent paralogs.

## Does the off-locus hit explain the FP's reads?

I checked this candidate in a 10 kb indexed BAM slice around chr19:38855623. The
baseline call is PASS with SUPPORT=6 and BRIDGE=6. The local debug run reconstructed
the exact 223 bp deletion in two haps; six uniquely matched QNAME fragments favored
those event haps over the non-carrier haps. For those six fragments' twelve reads, I
compared each read against 1.4 kb windows around the intended and proposed off-target
loci using edlib. Eleven had a finite alignment under the fixed edit-distance cap of
50; all eleven were closer to the intended locus (on-target edit distance 0–28, versus
off-target 17–47). The remaining read exceeded the cap at both loci. The six
event-supporting reads had MAPQ 60; their mates were MAPQ 46–60. Existing BWA AS-XS
gaps across the twelve reads ranged from 5 to 44.

As a second check, I sampled 31 bp seeds every 10 bp from those twelve reads and
searched the chr19 sequence. All twelve reads had at least one 31-mer occurring
exactly once on chr19 (58 unique sampled seeds total); all unique seeds were within
1 kb of the intended locus and none was within 1 kb of the proposed off-target.
The local read comparison used 35,240 KiB maximum RSS and 0.08 s; the 31-mer check
used 196,740 KiB and 6.66 s. These are same-contig uniqueness checks only.

Thus the one sequence-level off-target hit does **not** explain the read evidence for
this assembled FP: the actual allele-supporting fragments map distinctly better to
the intended chr19 locus. The hit is likely shared repeat/paralog sequence in the
assembled allele plus its flanks, rather than a source locus accounting for the reads.
This weakens the proposed off-target veto: it found a suggestive allele-sequence
homology but did not diagnose the source of the false call.

This result is a same-contig diagnostic only. It cannot find off-chromosome paralogs,
and the custom seed screen is not a substitute for a full-reference aligner. A full
reference index may reveal more homologous alleles, but this pilot gives no evidence
that such homology identifies the reads underlying a false call. Any further test
should compare the actual allele-supporting fragments as well as the assembled
sequence and should stop if off-target sequence similarity does not predict their
placement.

## Next step

If a verified full-reference aligner index becomes available, compare alternate
haplotype sequence with sufficient unique flanks from the chr19 strict FP set and
matched TP controls only. Freeze the extraction and score rule before looking at
outcomes, and report whether the best off-target score exceeds the intended-locus
score. Any rank-based veto needs to show that it distinguishes FPs from TPs without
selectively rejecting repeat-spanning true alleles. Truth coordinates should label the
retrospective analysis only; they should not enter the sequence scoring rule.
