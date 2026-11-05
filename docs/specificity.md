# Specificity And False Positives

These measurements use isolated simulated HG002 events and their matching
reference-only windows: 30x, 2x150, seed 7, 1/500 substitutions, single-contig
indexes. No background variants or real reads are present.

## Established >=50 bp lane

| Across chr19 and chr20 | Before this iteration | Independent clip flanks | Manta |
|---|---:|---:|---:|
| Matched events / 1,790 | 1,007 | 994 | 538 |
| Matches with known length | 907 | 907 | 484 |
| Extra calls in event windows | 444 | 409 | 94 |
| Event windows with extras | 396 | 368 | 91 |
| Null windows with calls / 1,790 | 1 | 1 | 0 |
| Scored precision | 69.35% | 70.80% | 85.13% |
| Excluded edge/outside calls | 445 | 330 | 16 |

The observed reference-only window FPR is 1/1,790 = 0.056% for this caller and
0/1,790 for Manta. Corresponding observed null specificity is 99.944% and 100%.
Zero observed errors is not proof of zero underlying error rate.

Manta is substantially more specific in event-containing windows. Before this
iteration it has 94 unmatched calls versus our 444, about 4.7 times fewer. The
independent-flank check removes 35 event extras while preserving every known-length
match, at the cost of 13 net position-only insertion matches. This does not close
the gap to Manta.

Scored precision is primary one-to-one matches divided by those matches plus
unmatched non-edge calls in event and null windows. It is not a whole-genome or
clinical precision estimate. Duplicates and imprecise representations near a true
variant count as extras, as do phantom calls. Edge/outside calls are excluded under
the unchanged simulation-edge policy and reported explicitly; the large difference
in excluded calls is another reason not to overinterpret this precision proxy.

## Soft-clip changes

Soft clips already establish calls without any split-read/SA tag. Their consensuses
are realigned to nearby reference, and opposing novel consensuses can establish an
insertion. Resolved alleles still need whole-read support.

For an unknown-length insertion there is no complete allele to validate. Each
opposing clip flank now needs at least two independent fragments instead of counting
one isolated fragment per side as a two-fragment call. Repeated observations of the
same fragment do not satisfy that condition. Pair selection skips an ineligible
nearest opposing cluster so that a supported cluster farther away can still be used.
Known-sequence candidates keep the existing validation path.

On chr19 this changes 551 matches / 234 extras to 543 / 215, retaining all 484
known-length matches. On aggregate-only chr20 it changes 456 / 210 to 451 / 194,
retaining all 423 known-length matches. Null calls remain 1 / 0.

Broadening realignment to seed from either clip end was tested globally and on
multi-fragment clip clusters only. Neither increased primary matches or improved
extras on the development panel, so neither is retained. Requiring a reference
preference at the existing ungapped read diagonals also changed no matches or
extras and added work; that experiment is not retained.
