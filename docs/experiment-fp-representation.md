# Chr19 strict false calls: repeat placement and a compound-allele diagnostic

## Scope and labels

This is a read-only post hoc analysis of the cached whole-chromosome
`mergedseed-v1` chr19 raw GIAB evaluation. The strict lane requires Truvari's
position, size and sequence criteria. The location-aware lane gives insertions
credit at truth loci regardless of length; deletions remain strict. The
baseline has 205 TP-base, 189 TP-comp, 20 FP (90.43% strict precision), and
216 location-found truth events with 18 location-aware FPs (91.39% precision).
Manta on the same slice has 138 TP-base, 130 TP-comp, 16 FP (89.04% strict
precision), and 191 location-found with 9 FPs (94.48% location precision).

## What the strict FPs look like

All 20 strict FP records were inspected against the same GIAB truth VCF and
indexed chr19 gnomAD sites. The funnel rescues two of the strict insertion FPs
as location-correct insertions; a third nearby insertion is within the window
of a 46 bp truth event, below the 50 bp benchmark scope. Among the 17 strict
FP deletions, 10 fall inside a same-type GIAB event's tandem-repeat window
when restricting to the benchmark's >=50 bp truth events, though their
individual alleles fail strict size/sequence matching. The remaining seven
have no eligible nearby GIAB deletion window. Many have a
nearby gnomAD deletion site, which indicates a polymorphic/repetitive locus,
not that the HG002 call is true. These locations include both oversize and
undersize repeat alleles, plus multiple calls at a single repeat neighborhood.

The strict FPs therefore mix at least two patterns: insertions at truth loci
with imprecise lengths, and deletion candidates in hard repeat loci, often with
wrong size or competing repeat placements. A nearby GIAB or gnomAD record alone
cannot distinguish an HG002 event from a false local assembly path.

## Canonicalization screen

I normalized the entire PASS call VCF with `bcftools norm -f hs38DH.fa -m -any`
and re-ran the same raw GIAB bench and funnel. Normalization changed/realigned
109 of 209 records, but scores did not change: TP-base 205, TP-comp 189, FP 20;
location-found 216, location FP 18. This agrees with Truvari's repeat-aware
matching: routine left alignment alone does not rescue the strict misses.

## One compound deletion reconstruction

A diagnostic review found two PASS deletion calls at one 236 bp-period repeat:

- 30,462,795: DEL 157 bp, SUPPORT 9, GT 0/1
- 30,462,987: DEL 80 bp, SUPPORT 9, GT 0/1

Both records carry `TR`. Applying their observed REF/ALT edits together to the
reference, on one alternate haplotype, yields a 273 bp REF / 36 bp ALT compound
allele: net DEL 237 bp. Normalizing that compound allele moves it to 30,462,802
with SVLEN -237. GIAB has a 237 bp DEL at 30,462,830 in the same repeat span
(period 236 bp). The candidate compound allele passes strict Truvari matching
after normalization, although neither component call passes by itself. This is
a plausible assembly-fragmentation mechanism: one repeat-spanning event was
reported as two partial deletion alleles whose combined haplotype recovers the
truth allele.

For a diagnostic rebench only, I replaced those two records with their
sequence-composed allele and normalized it. No coordinates, truth alleles or
thresholds were added to production code. On the full chr19 callset:

| Measure | Baseline | Compound diagnostic |
|---|---:|---:|
| Strict TP-base | 205 / 982 | 206 / 982 |
| Strict TP-comp / FP | 189 / 20 | 190 / 18 |
| Strict precision | 90.43% | 91.35% |
| Location-found truth | 216 / 986 | 217 / 986 |
| Location-aware FP | 18 | 16 |
| Location precision | 91.39% | 92.31% |

The result shows that a sequence-supported compound correction can recover one
strict event and remove one extra record in this particular case. It is a
single post hoc example selected from the FP audit, so it does **not** establish
a general merge rule. The calls are both heterozygous and unphased in VCF; the
composition assumes they occur on one haplotype. A production method would
need independent read/fragment phasing and support for the composed junction,
then a frozen test across all eligible neighboring DEL pairs. Blindly merging
nearby deletions can combine independent variants or invent a junction, and the
other chr19 FP clusters show that proximity alone is not sufficient.

Even this diagnostic correction leaves location-aware precision (92.31%) below
Manta's 94.48% on the same slice. The two-record transformation is evidence for
a research direction, not an adopted result.

## Reproduction and limits

The strict and location-aware baseline reports are produced by
`scripts/benchmark-real-svs.sh` and `scripts/sv-funnel.py`. Canonicalization
used `bcftools norm -f /media/brentp/transcend/workspace/hg002-30x/hs38DH.fa
-m -any`; compound test VCFs and bench outputs were kept under `/tmp`. The
sequence-composition check read only the indexed reference interval and the two
candidate alleles. The GIAB and gnomAD records were used for retrospective
labeling only. No production source was changed.
