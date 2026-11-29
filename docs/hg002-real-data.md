# Real HG002 30× benchmark

## Data and frozen caller

The current production checkpoint is 41a1536. Its release `sv-caller` SHA256 is
`ca780b140f5d5030db4097ffbea5ecf094e14e9b5e7a2d996c61a529b39614ce`.
Neither the coherent-background nor unknown-insertion experimental patch is used.

Input: public Google Brain PCR-free NovaSeq HG002 30× BAM,
[HG002.novaseq.pcr-free.30x.dedup.grch38.bam](https://storage.googleapis.com/brain-genomics-public/research/sequencing/grch38/bam/novaseq/wgs_pcr_free/30x/HG002.novaseq.pcr-free.30x.dedup.grch38.bam).
Bucket metadata: 43,667,905,004 bytes, MD5 (base64)
`c3jie6mmI8y16xpDU6rr2Q==`. The header records BWA-MEM 0.7.17-r1194-dirty on
hs38DH, Picard MarkDuplicates 4.1.2.0, sample HG002, one PCR-free read group.
Reads were aligned against the whole reference, not a chromosome-limited index.
The complete BAM is being acquired into
`/media/brentp/elements/workspace/hg002-30x/input/`; complete indexed chr19 and
chr20 slices have already passed `samtools quickcheck`. Slices retain their
original alignments, flags, auxiliary tags, supplementary alignments and full
reference dictionary. No truth-locus windows are used to select input reads.

The exact hs38DH reference comes from [the reference author's download list](https://github.com/lh3/ref-gen/blob/master/URL.txt),
`GRCh38_full_analysis_set_plus_decoy_hla.fa` at the 1000 Genomes FTP endpoint.
The completed reference was indexed locally; Manta's input validation accepted
the reference and BAM dictionaries.

## Library measurements

Primary, mapped, proper same-contig pairs, MAPQ ≥30, excluding duplicates,
supplementaries, secondaries and QC failures. Depth counts CIGAR M/= /X bases
from both mates divided by full chromosome length, including gaps in the denominator.
Read1 insert sizes use a seeded reservoir of 100,000 fragments (seed 7).

| Chromosome | Depth | Qualifying read1 fragments | Insert median | MAD |
|---|---:|---:|---:|---:|
| chr19 | 31.86× | 6,258,278 | 380 bp | 111 bp |
| chr20 | 31.49× | 6,776,344 | 380 bp | 113 bp |

The 5 Mb pilot uses an earlier 100,000-fragment MAPQ ≥20 sample from chr19:
median 378 bp, robust sigma 163.086 bp, read length 151 bp. Larger runs will use
the complete chr19 measurement, sigma = 1.4826 × MAD = 164.5686 bp, frozen
before held-out evaluation. This is library calibration, not threshold fitting.
The records have MC/SA/XA but no MQ mate-MAPQ tag, and **`sv-caller call` now rejects
BAMs where most reads lack `MQ` or `MC`** (see
[Input requirements](index.md#input-requirements)). The as-is results below came from
the frozen 41a1536 binary, which predates that check, so reproducing them requires that
binary (`bin/sv-caller-41a1536` under the data root). In those runs, paired evidence
requiring MQ was unavailable. Recovering measured mate tags is a separate lane, not an
assumption that an unreported mate MAPQ is high.

## Benchmark method

Truth is the paired local GIAB v5.0q GRCh38 `stvar` VCF and confidence BED.
Follow the supplied GIAB README: remove `ALT=*` from the raw benchmark lane,
Truvari 5.5.0 `bench --pick ac --passonly -r 2000 -C 5000`, then `refine`.
Use `--dup-to-ins` consistently so reference-resolved tandem copies can match
sequence insertions, and disable BND matching (there is no BND truth lane here).
Default size scope is ≥50 bp truth, ≥30 bp comparison, up to 50 kb, with default
0.7 sequence and size similarity. Keep original bench and refined results separate.
`--pick ac` can match different numbers of truth and comparison records.

`scripts/benchmark-real-svs.sh` records versions, input digests, the confidence
BED, every PASS call in scope, and both result summaries. Unknown-length INS/BND
calls cannot earn a size/sequence match in this primary lane; report their counts
separately. A primary-lane precision estimate must not be presented as precision
of every unresolved breakpoint call. Raw `tp-base` set differences identify events
found by Manta and missed by this caller; refine changes allele representations,
so refined TP records are not directly interchangeable with original event IDs.

## Fixed-coordinate pilot (chr19:0–5,000,000)

Input extends to 5,250,000 for context. The evaluation confidence BED is the GIAB
BED intersected with the 5 Mb core. Coordinates were selected independently of
truth and results. Both callers use the same complete pilot alignment slice and
reference. Manta 1.6.0 runs germline WGS mode, without `--exome`.

Manta raw bench: 21/203 truth alleles, 20 TP comparison records, 4 FP; recall
10.34%, precision 83.33%. After refinement: 21/203, 21 TP comparison records,
3 FP, recall 10.34%, precision 87.50%. Its resumed workflow took 33 seconds
(after a preliminary 3 GB resource declaration was below its 4 GB task minimum).

Frozen caller on the unmodified BAM (no `MQ` tags), same BED and method. Both
caller runs used the pilot library model above; refinement changed nothing for
either, so one row covers both lanes:

| Run | TP-base | TP-comp | FP | FN | Recall | Precision | Lane calls | PASS unknown-length INS | Wall |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Unsplit | 15 | 15 | 59 | 188 | 7.39% | 20.27% | 74 | 779 | 5,207 s |
| Tiled (1 Mb + 250 kb pad, one worker) | 13 | 13 | 58 | 190 | 6.40% | 18.31% | 71 | 780 | 6,510 s |
| Manta, raw | 21 | 20 | 4 | 182 | 10.34% | 83.33% | 24 | 2 INS, 2 BND | 33 s, resumed |

Of the truth alleles, Manta found 12 that the unsplit caller missed, the caller
found 6 that Manta missed, and 9 were shared.

This is one 5 Mb window with few events, so it shows direction and not an
estimate for the chromosome. Three things stand out:

- **Unknown-length insertions dominate the output.** The unsplit run makes 849
  PASS `<INS>` records in the whole pilot, 779 of them inside the BED, against
  203 truth records there. Only 42 of the 779 lie within 500 bp of a truth SV, and
  88 within 2 kb. Truvari cannot match or penalize them, so the precision above
  excludes them; counted by that 500 bp proximity, about 5% have a nearby truth SV.
- **Most scored false positives are long deletions far from any truth SV.** 43 of
  the 59 FPs are 1–10 kb deletions, and 49 of the 59 are more than 2 kb from truth.
- **Tiling lost two true events.** A 141 bp deletion at 2,033,042 and a 53 bp
  insertion at 643,104 were found unsplit and missed tiled, and tiling found nothing
  new. They are 33 kb and 357 kb from the nearest core edge, and both are well
  inside their tile's padded read window, so the cause is not yet known. Treat tiled
  recall as slightly pessimistic until this is explained.

### Missing MQ disables paired evidence

`MQ` and `MC` are required. The frozen 41a1536 binary did not check for them or warn,
and it never reported the `unresolved_pairs` counter that records the loss, which is
how this run completed without them. Current builds exit with an error on this BAM
after 100,000 eligible reads (1.8 s on the pilot slice).

| Evidence (`crates/sv-caller/src/evidence.rs`) | Needs `MQ` | Needs `MC` | Used for |
|---|---|---|---|
| Discordant long-insert pairs | Yes | No | Deletion support, and joining flanks into one assembly region |
| Outward-facing pairs | Yes | No; falls back to an estimate from read length | Tandem duplication support, and marking reads as signal |
| Fragment spans | Yes | Yes | Repeat-span scoring |
| Rescue of poorly placed reads | No; unknown is accepted | No | Read recruitment |

Losing outward-facing pairs is more than lost support. A tandem candidate at least
median + 4σ long gets an outward count of zero, so it is filtered as `NoOutwardPairs`
unless its depth ratio alone clears the threshold.

The pilot VCF is consistent with this: none of its 2,398 records carry `PE`, and 53
are filtered `NoOutwardPairs`. Every one of the 1,307,661 primary reads with a mapped
mate has `MC`, so `MQ` is the only one of the two missing here. How much recall and
precision this costs has not been measured: no `--mate-tags absent` panel result is
saved, and no real-data lane with `MQ` has been run.

In the pilot slice, 0 of 1,291,703 primary proper-pair records have `MQ`, and about 2,300 primary
same-contig pairs with MAPQ ≥20 have TLEN ≥1,030 bp (median + 4σ, the caller's
discordance threshold). That count is an upper bound on the discordant pairs lost,
because the mate's MAPQ is the missing value. The harness's default profile
(`MateTags::Filled`) gives simulated reads this tag, so these results measure the
caller on BAMs like this one and do not show what it would do with the tag.

The next lane needs a BAM with `MQ`, and has not been run. One option fills only
`MQ` on these slices from the mate's primary MAPQ and verifies that all other fields
are unchanged, which keeps the Manta comparison valid. `samtools fixmate` may not
suit a slice, because it could rewrite reads whose mates are on other contigs; this
has not been tested. The other option is realigning with mate tags added, which
also changes the alignments, so Manta would have to be rerun on the new BAM.

## Scaling and interpretation

The unsplit 5 Mb pilot peaked at 3.02 GB RSS on one CPU. Its current CLI retains
chromosome-scale evidence before calling, so a monolithic whole-genome run is not
yet appropriate on this 16 GB workstation. The fixed-coordinate tiled runner uses
1 Mb cores, 250 kb padding, left-breakpoint ownership and bounded worker memory.
This is an execution limit and an explicit boundary approximation, not a
truth-driven exclusion of hard loci.

Almost all of the unsplit runtime follows evidence extraction: the scan and XA
index finished at 9.9 s of 5,207 s. Tiles took 1,127–1,430 s per Mb. If the first
5 Mb is representative, which has not been checked, chr19 and chr20 (123 Mb) need
about 44 CPU-hours per lane, or about 22 hours with two workers.

These real-data measurements are not comparable to the simulations' recall
percentages: v5.0q includes complex and repeat-associated alleles, both homozygous
and heterozygous genotypes, sample-wide mapping ambiguity and actual background
variation. The draft truth itself also has known representation limitations;
retain raw and refined comparisons and inspect discrepant classes before tuning.


## Commands and artifacts

With Truvari's isolated environment on PATH:

```bash
uv run --no-project scripts/alignment-library-metrics.py HG002.chr19.bam chr19 --out library.json
uv run --no-project scripts/run-sv-caller-tiled.py \
  --bam HG002.chr19.bam --reference hs38DH.fa --caller sv-caller-41a1536 \
  --out chr19/caller-tiles --contig chr19 --insert-median 380 \
  --insert-sigma 164.5686 --read-length 151 --workers 2
bash scripts/benchmark-real-svs.sh hs38DH.fa TRUTH.vcf.gz chr19.confident.bed \
  chr19/caller-tiles/caller.chr.full.sorted.vcf.gz chr19/caller-eval 1
```

Truvari refine makes 2 GB aligned allocations and stalls, retrying, under a 3 GB
`ulimit -v`. A 12 GB address-space limit completed the pilot scoring.

All real-data outputs are under the external `hg002-30x` directory. Per-tile BAM
extractions and raw/owned VCFs are recorded in a resumable manifest; a failed tile
prevents a complete-chromosome VCF from being reported as complete. The runner
must not silently skip slow/failed loci to produce an attractive score. Primary
benchmark inventory and raw/refined summaries are retained for both callers.

## Completed whole-chromosome Manta comparator (2026-11-07 UTC)

The existing sequential WGS workflows completed chr19 in 198 seconds and chr20
in 303 seconds. Each used the full chromosome slice, exact hs38DH reference,
one worker and a 4 GB workflow memory declaration. Scoring used separate
chromosome intersections of the original confidence BED and the unchanged method
above. These are completed comparator results, not completed sv-caller results.

| Scope | Lane | TP-base | TP-comp | FP | FN | Recall | Precision |
|---|---|---:|---:|---:|---:|---:|---:|
| chr19 | raw | 138 | 130 | 16 | 844 | 14.05% | 89.04% |
| chr19 | refined | 140 | 132 | 14 | 842 | 14.26% | 90.41% |
| chr20 | raw | 136 | 123 | 9 | 666 | 16.96% | 93.18% |
| chr20 | refined | 138 | 124 | 8 | 664 | 17.21% | 93.94% |

Artifacts: `results/{chr19,chr20}/manta-eval/bench/summary.json` and
`refine.variant_summary.json` beneath the external data root.
`scripts/summarize-real-svs.py` consumes completed caller and Manta evaluation
directories, reports both lanes, inventories unresolved INS/BND calls and counts
raw Manta-only original truth keys using CHROM/POS/REF/ALT.

A plausible scaling concern from code inspection is merging dense assembly signal
into large regions; this is a hypothesis, not a profile finding. Frozen production
parameters and algorithms are unchanged.

## Whole-chromosome caller status

**Not yet measured.** No whole-chromosome sv-caller run has been started for chr19
or chr20, so there is no caller row to set beside the Manta table above. The 5 Mb
pilot is the only real-data caller result so far.
