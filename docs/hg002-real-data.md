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
The sampled records have MC/SA/XA but no MQ mate-MAPQ tag. The supplied BAM is
first evaluated as-is: paired evidence requiring MQ is unavailable in this caller.
Recovering measured mate tags with fixmate is a separate possible follow-up, not
an assumption that an unreported mate MAPQ is high.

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
The current caller is still running; no incomplete metric is reported.

## Scaling and interpretation

The 5 Mb caller pilot uses about 2.7 GB RSS and one CPU. Its current CLI retains
chromosome-scale evidence before calling, so a monolithic whole-genome run is not
yet appropriate on this 16 GB workstation. A fixed-coordinate tiled runner is
being prepared with 1 Mb cores, 250 kb padding, left-breakpoint ownership and
bounded worker memory. Validate the tiled 5 Mb output against the unsplit pilot
before relying on chromosome-scale results. This is an execution limit and an
explicit boundary approximation, not a truth-driven exclusion of hard loci.

These real-data measurements are not comparable to the simulations' recall
percentages: v5.0q includes complex and repeat-associated alleles, both homozygous
and heterozygous genotypes, sample-wide mapping ambiguity and actual background
variation. The draft truth itself also has known representation limitations;
retain raw and refined comparisons and inspect discrepant classes before tuning.


## Commands and artifacts

With Truvari's isolated environment on PATH:

```bash
python3 scripts/alignment-library-metrics.py HG002.chr19.bam chr19 --out library.json
python3 scripts/run-sv-caller-tiled.py \
  --bam HG002.chr19.bam --reference hs38DH.fa --caller sv-caller-41a1536 \
  --out chr19/caller-tiles --contig chr19 --insert-median 380 \
  --insert-sigma 164.5686 --read-length 151 --workers 2
bash scripts/benchmark-real-svs.sh hs38DH.fa TRUTH.vcf.gz chr19.confident.bed \
  chr19/caller-tiles/caller.chr.full.sorted.vcf.gz chr19/caller-eval 1
```

All real-data outputs are under the external `hg002-30x` directory. Per-tile BAM
extractions and raw/owned VCFs are recorded in a resumable manifest; a failed tile
prevents a complete-chromosome VCF from being reported as complete. The runner
must not silently skip slow/failed loci to produce an attractive score. Primary
benchmark inventory and raw/refined summaries are retained for both callers.
