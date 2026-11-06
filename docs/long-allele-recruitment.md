# Long-allele recruitment audit

This is development-contig research, not an adopted calling change. It recovers
unfinished diagnostics from the long-allele experiment after the agent stopped.
The broad global-read-pool prototype has no completed panel report and is not merged.

## Evidence and confounds

| chr19 insertion net size | Cases | Full current contig | Full all-read oracle contig |
|---|---:|---:|---:|
| 300–999 bp | 177 | 65 | 105 |
| 1,000–4,999 bp | 86 | 1 | 28 |
| At least 5,000 bp | 29 | 0 | 4 |

“Full” means an exact contig match covering the alternate payload plus 30 reference
bases on each flank. It is not a caller match. The oracle supplies all reads in
both orientations, increases the contig budget from three to six and raises maximum
extension from 3,000 to 40,000 bases per direction. The 1-to-28 result therefore
cannot be attributed to recruitment alone. All oracle-full cases have a longest
exact haplotype repeat below the 150 bp read length, but this condition is not
sufficient: another 28 cases meet it without a full oracle contig.

In the 1–5 kb bin, current assembly input covers more than 99% of truth's 31-mers
in 30/86 cases; all-read input does so in 86/86. Of the 28 oracle-full cases, only
one already had complete current-input coverage. Conversely, 29 current-input-covered
cases still lack a full current contig: graph/path/anchor limits also matter.

Truth sequence is used only in this diagnostic. An interior read has at least 80%
of its 31-mers in the inserted payload, in either orientation. Of 16,682 such primary
reads in these 86 cases, 5,800 reach local assembly and 10,882 (65.2%) do not. Only
397 missing reads are high-MAPQ ordinary-looking local reads; most are remote
MAPQ 0–19/high-NM alignments or unmapped reads. There are 3,873 fragments whose two
interior reads both miss local assembly, which one-end anchoring cannot recover.

An audit approximating the existing extraction predicates finds 12,025/16,682
(72.1%) already retained somewhere globally in XA/MAPQ 0, signal or rescued pools.
Those source counts overlap: 9,169 alternative, 3,835 signal and 1,820 rescued reads.
XA presence is assumed to include a usable entry, and ordinary context is excluded,
so this is a source-availability estimate rather than exact index membership.
Of 4,657 outside that union, 3,020 are mapped and 1,637 unmapped; 1,148 have both
mates unmapped. This points to sequence-based reuse of existing remote evidence
before introducing another global read store.

## Why the broad pool was not adopted

The prototype grows a posting list for essentially every global 31-mer before
removing high-frequency entries. Neither global memory nor its peak is bounded.
Its mate-expansion loop can exceed its nominal 4,000-read locus cap. The partial
panel stopped at 1,961/1,976 cases after 673 seconds, with individual large cases
taking 100–383 seconds; it supplies no valid full-panel recall or specificity claim.

It also fixes orientation on a first seed hit, loses read-end provenance during
mate recruitment, and changes graph budgets. Unique terminal anchors do not prove
that every interior repeat copy count is correct. Isolated-case recruitment is
optimistic about unrelated repeat reads from a whole genome.

## Next bounded experiment

Collect a bounded set of novel-tail seed k-mers per active locus. Stream already
retained sequences once against a seed-to-locus lookup, indexing the sought seeds
rather than every k-mer of every read. Reject saturated seeds during collection;
cap fragments and bytes per locus, including mate additions. Use one or two bounded
waves, preserve read-end/orientation/source provenance, and begin with the existing
graph budgets to isolate the recruitment effect. This needs an in-memory evidence
pass, not another BAM scan. Recruited sequence must not become extra independent
support, and ambiguous internal paths must retain unknown length.
