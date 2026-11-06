# XA and MAPQ 0 reads in local assembly

The initial sequential BAM scan now collects two kinds of ambiguous placements:

- Alternative placements from an eligible primary record's `XA:Z` tag, at any
  primary MAPQ. [BWA documents XA](https://bio-bwa.sourceforge.net/bwa.shtml) as
  reference name, signed position, CIGAR and edit distance tuples.
- The primary placement of a MAPQ 0 read, even when it has no XA tag.

These sets overlap but are not identical. `SA` remains split-read evidence; XA is
an alternate placement of the same read, not a new molecule or an independently
confident breakpoint. Secondary/supplementary records are not also indexed from
those tags. Duplicate, QC-failed and unmapped primaries are excluded. Collection
happens before the anchor MAPQ cutoff and only when assembly is enabled.

## Index and recruitment

Store sequence once per collected primary and a compact hit for each usable
placement. Convert signed 1-based XA positions to 0-based half-open intervals using
reference-consuming CIGAR operations. Reject malformed entries independently,
including unknown reference names, invalid coordinates/CIGARs, sequence-length
mismatches and invalid edit distances; count them in `malformed_xa`.

At scan completion, sort hits by reference/start and build prefix maximum ends
within each reference. Assembly windows query that index by interval overlap,
including long/nested alignments and reads scanned on other references. This adds
no BAM fetch or second scan. Memory scales with retained sequences plus reported
placements; it does not store a copy of the read per XA hit.

Recruit hits into the existing active region plus its configured 300 bp context.
The index does not create active regions from ambiguous placements alone. Orient
sequence relative to the hit strand, accounting for the primary BAM strand; build
reverse complements only for recruited reads. Repeated hits for the same read and
orientation supply one sequence per assembly. Already-present local or rescued
sequence from the same fragment is skipped. Ordinary context now carries fragment
identity for that comparison. Palindromic strand alternatives are not doubled.

Ambiguous reads supply assembly bases. They do not create CIGAR, clip, split or pair
observations and do not become high-MAPQ anchors. Contigs still align to local
reference with WFA and proposed alleles still require independent whole-read
fragment validation. The standalone caller reports index read/hit counts and
malformed-XA counts after its initial scan.

## Validation

A hand-built BAM regression exercises remote reverse-strand XA placements, repeated
XA entries, MAPQ 0 reads without XA, malformed entries, duplicate/QC/secondary/
supplementary exclusion, fragment deduplication, sequence orientation and assembly
extension beyond the local signal reads. It verifies that ambiguous reads alone do
not activate assembly. Other fixtures cover signed coordinates, query/reference
CIGAR spans, primary strand handling, overflow and nested half-open interval queries.

Performance experiments use the existing chr19 development panel and aggregate-only
chr20 holdout, preserving selected cases, match rules and informative-fragment rules.

## Two graphs

Each locus with recruited reads is assembled twice, with and without them. Recruited
copies from elsewhere can complete a repeat, but they can also steer a walk off the path
local reads spell, so both sets of contigs become hypotheses for the same read test.
`asm_recruit_alternatives` turns recruitment off. Results are in
[experiments.md](experiments.md).
