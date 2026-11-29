# ScanIndel-style pooled unmapped reads: chr19 availability check

## Literature-derived idea

ScanIndel classifies input alignments into high-quality soft clips, unmapped
reads and other mapped reads. Its assembly branch pools breakpoint-informative
soft clips with the unmapped reads in Inchworm (k=25), while a separate branch
uses semiglobal remapping of clips. The paper's rationale is that unmapped
reads can carry insertion sequence that no local anchor can recruit. This
differs from svx's current local mate recruitment: svx fetches mates from
confident anchors inside an active locus and gives recruited reads allele
sequence evidence, but does not give an unanchored, genome-wide unmapped-read
pool to each locus. See [ScanIndel](https://doi.org/10.1186/s13073-015-0251-2)
and svx's [long-allele recruitment audit](long-allele-recruitment.md).

## Bounded chr19 screen

I selected missed insertion truth records of at least 1 kb from
`.sv-harness/realpanel/whole/eval-dir-A2-chr19/bench/fn.vcf.gz`. The 109 records
collapse to 69 non-overlapping windows when records within 1 kb are grouped;
the largest insertion in each group labels its window. I queried only the
indexed chr19 BAM within +/-300 bp of each truth start. The screen counted
primary nonduplicate reads, reads with a soft clip of at least 30 bp, clips
with at least 80% Q20 bases, and local mapped reads whose mate-unmapped flag is
set.

| Windows | Primary reads | Reads with >=30 bp clip | Clips with >=80% Q20 | Local mapped anchors flagged mate-unmapped |
|---:|---:|---:|---:|---:|
| 69 | 25,239 | 5,942 | 2,176 | 124 |

The existing BAM cannot support the sequence-sharing test. `samtools idxstats`
reports its unmapped (`*`) record count as zero. Although 124 local mapped reads
carry the mate-unmapped flag, `pysam.AlignmentFile.mate()` reports that the
corresponding mate is unmapped and the mate sequence is absent from this BAM.
Therefore I could not compare insertion clips with unmapped-mate sequence or
assemble a pooled haplotype. Counts above establish clip availability only;
they do not show that clips and unmapped reads share a sequence.

## Decision, scope and resources

This is an input-coverage limitation, not a negative result on ScanIndel's
method. A valid test needs the original read pairs (or an alignment file that
retains unmapped records) and should bound candidate retrieval to the 69
development windows, then compare clip-only and clip-plus-unmapped assemblies
using the same assembly budget. No whole-genome index or whole-file unmapped
scan was run. Chr20 was not inspected. No caller source or configuration
changed and no precision/recall claim is made.

The indexed-window screen ran in 0.26 s wall time and peaked at 26,880 KiB RSS.
Reproduce from the repository root with:

```sh
python3 docs/experiment-scanindel-unmapped-pool/screen.py
```

## Source

- Yang et al. 2015. [ScanIndel: a hybrid framework for indel detection via
  gapped alignment, split reads and de novo assembly](https://doi.org/10.1186/s13073-015-0251-2).
