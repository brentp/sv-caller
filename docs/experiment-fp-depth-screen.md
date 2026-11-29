# Large-deletion internal-depth screen (exploratory; not adopted)

## Question

Do false deletion calls in the cached whole-chromosome chr19 benchmark lack the
expected depth reduction, and can internal depth plus independent spanning-pair
evidence separate them from true calls? This is a read-only screen of the cached
`mergedseed-v1` raw Truvari bench calls and the corresponding BAMs. It does not
reflect the dirty checkout's current production source or a newly generated
callset.

## Data and rule

For each raw `tp-comp` and `fp` deletion in
`.sv-harness/realpanel/whole/eval-mergedseed-v1-chr{19,20}/bench`, read the
caller's `DEPTHR` and `PE` INFO annotations. `DEPTHR` is the caller's normalized
internal depth ratio; values closer to 1 indicate little depth reduction. The
exploratory veto is a deletion with `DEPTHR >= 0.7` and `PE <= 1`. Results are
shown only among calls that carry `DEPTHR`; shorter deletions generally lack a
depth estimate. The 0.7 cutoff is a screen, not a calibrated operating point.

## Results

| Contig | Size | Group | Eligible with DEPTHR | Vetoed by depth >=0.7 and PE <=1 |
|---|---:|---|---:|---:|
| chr19 | >=100 bp | TP-comp | 65 | 0 |
| chr19 | >=100 bp | FP | 8 | 2 |
| chr19 | >=300 bp | TP-comp | 53 | 0 |
| chr19 | >=300 bp | FP | 5 | 1 |
| chr20 | >=100 bp | TP-comp | 49 | 1 |
| chr20 | >=100 bp | FP | 3 | 3 |
| chr20 | >=300 bp | TP-comp | 43 | 0 |
| chr20 | >=300 bp | FP | 2 | 2 |

At >=300 bp, the chr19 screen would improve the annotated deletion subset by
removing one FP without losing a TP-comp, but it catches only one of five such
FPs. The aggregate chr20 result is promising for FPs but loses one TP-comp at
>=100 bp; sample sizes are too small for a threshold claim. In particular, the
held-out aggregate outcome argues against adopting this as a hard filter without
broader panels.

## Frozen-rule rebench

After freezing `DEL size >=300 bp && DEPTHR >=0.7 && PE <=1` from the chr19
screen, I removed matching PASS records from cached caller VCFs and reran the
raw GIAB Truvari lane. `sv-funnel.py` then measured location-aware insertion
scoring on those rebenched VCFs. The chr20 rows are aggregate-only; no chr20
individual calls were inspected to choose or adjust the rule.

| Contig / calls | Strict TP-base / 982 or 802 truth | Strict TP-comp / FP | Location found / FP | Location precision |
|---|---:|---:|---:|---:|
| chr19 baseline | 205 / 982 | 189 / 20 | 216 / 18 | 91.39% |
| chr19 filtered | 205 / 982 | 189 / 19 | 216 / 17 | 91.83% |
| chr20 baseline | 180 / 802 | 170 / 22 | 188 / 14 | 92.71% |
| chr20 filtered | 179 / 802 | 169 / 20 | 187 / 12 | 93.65% |

Strict precision is 90.43% -> 90.87% on chr19 and 88.54% -> 89.42% on chr20.
The rule removes one chr19 false call with no truth-base or TP-comp loss, but on
chr20 it removes two false calls at the cost of one truth-base and TP-comp match
and one location-aware truth match. Thus the apparent chr19 gain is small and
not cleanly reproduced: chr20 shows an explicit recall loss. No Manta comparison
was rerun for this one-call screen.

The rebench commands used `scripts/benchmark-real-svs.sh` with the existing
whole-chromosome truth, BED and reference, then `scripts/sv-funnel.py` on each
new bench. Temporary filtered VCFs and bench outputs were written under `/tmp`.

This screen does not establish that calls vetoed by the rule are artifacts:
genuine deletions in copy-number gains or complex regions can have atypical
depth and pair support. The underlying deletion depth/pair idea is already in
`docs/real-data-experiments.md`; this whole-chromosome rebench is a small
extension, not a distinct validation or production change. The caller's existing
`FlatDepth` filter is for insertions with unexpectedly flat depth across a
claimed tandem duplication, so it does not implement this deletion rule.
