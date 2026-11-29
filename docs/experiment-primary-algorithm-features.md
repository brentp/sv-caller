# Two primary-paper ideas for repeat sizing and clip-error suppression

## Scope

I compared two algorithmic ideas with the existing svx experiment inventory and
cached chr19 calls. They address different failure modes: repeat-size ambiguity
and false candidates supported mainly by noisy soft clips. No production code or
caller run was changed or launched. Chr20 was not inspected.

## 1. Joint paired-read likelihood over repeat copy counts

[GangSTR](https://academic.oup.com/nar/article/47/15/e90/5518310) models a repeat
with a maximum-likelihood grid over diploid copy counts. It combines read pairs
that enclose the repeat, partially enclose it, or provide fragment-length and
coverage information. [ExpansionHunter](https://genome.cshlp.org/content/27/11/1895)
uses spanning, flanking and in-repeat reads to estimate repeat alleles and size
intervals. This is structurally different from selecting one assembled haplotype
and comparing it only with nearby copy-count alternatives: it asks which *pair*
of repeat lengths explains the several read classes together.

**svx mapping.** `crates/svx/src/scan.rs` already records spans, concordant
fragments, depth, gaps and splits. `crates/svx/src/call.rs::repeat_extent`
identifies local repeat boundaries, and `crates/svx/src/asm.rs` builds and scores
candidate haplotypes. A repeat-genotype model would operate on these existing
per-locus observations and retain alternative copy counts through call
selection. Cached VCF records alone are insufficient: they have aggregate
`SPAN`, `PE`, `REFR` and support counts, but not read-class membership or the
competing copy-count likelihoods.

**chr19 evidence and overlap.** This idea is relevant to the 296 bp deletion at
chr19:410,763, where the call removes eight 37 bp units near a 37 bp truth event.
The cached call has `PE=0`, `SPAN=0` and `REFR=0`; a local 222 bp exact 37 bp
repeat tract was reported in the prior [repeat-size-rescue experiment](experiment-repeat-size-rescue.md).
The existing `SIZEQ` experiment already scored neighboring repeat-copy
alternatives, while earlier screens tested span, insert-size and repeat-depth
evidence. They found no independent evidence that resolves this particular
copy count. The GangSTR-style *joint* likelihood remains algorithmically
distinct, but the chr19 target lacks the independent read classes that would
make it informative. A large new implementation is not justified by this
example; any follow-up should first count informative flanking and paired
fragments on a small set of repeat FPs and TPs, then stop if those classes are
absent.

## 2. Soft-clip quality dispersion as an error signature

Dysgu’s primary paper describes a soft-clip quality-correlation score (SQC).
For clipped bases that can be projected to genomic positions, it compares
base-quality dispersion within each position with dispersion across all
positions. The paper reports unusually low SQC at some one-end anchored,
sequence-context error piles, often near homopolymers. This differs from a
mean soft-clip quality filter: the signal is *where quality dips recur across
multiple clips*.

**svx mapping.** `scan.rs` has the clip sequence and fragment in `Clip`, and
`clip_sides` records the clip position and orientation. These structures do not
retain clipped-base qualities or projected positions. A faithful feature would
need to preserve the quality vector and project each clip locally before
aggregation. It should be evaluated only for one-end candidates; this evidence
does not address copy number and should not be used to filter well-supported
two-ended alleles.

### Bounded chr19 proxy screen

I ran a read-window diagnostic on the cached whole-chr19 BAM and benchmark VCFs:

- 20 strict false-positive calls and all 205 `tp-base` calls;
- one indexed window per event, ±130 bp around the call endpoints;
- primary, nonduplicate reads with MAPQ ≥1; soft clips ≥8 bp whose aligned end
  was within 75 bp of a candidate breakpoint;
- clips were oriented consistently, and qualities were grouped by offset into
  the clip. The SQC equation from Dysgu was then applied to those offset groups.

This is only a **proxy**, not a faithful reimplementation: it does not remap each
soft clip to the reference to assign genomic positions, as the paper’s method
does. It is useful as a feasibility check of the available BAM qualities, not as
a calibrated classifier.

| Class | Events | Events with proxy score | Median score | 25th–75th percentile |
|---|---:|---:|---:|---:|
| FP | 20 | 20 | 0.445 | 0.140–0.727 |
| TP-base | 205 | 205 | 0.223 | 0.100–0.493 |

Treating lower scores as an FP signal gives AUC 0.368. A score ≤0.10 occurs in
4/20 FPs and 51/205 TPs. The score direction and distribution therefore do not
support a simple suppression rule on this proxy. No threshold was selected.

The diagnostic took 2.01 s and 21,044 KiB peak RSS. It needs only `samtools`,
`bcftools` and Python’s standard library. Reproduce from the repository root
with:

```sh
python3 docs/experiment-primary-algorithm-features/sqc_chr19.py
```

The script is intentionally limited to chr19. Its benchmark VCF paths and
window bounds are fixed in the file.

## Decision

These sources suggest useful structural directions, but neither supports a
caller change now. The repeat-genotype model overlaps prior size, span, pair and
depth experiments and the motivating chr19 locus lacks independent evidence.
The clip-quality proxy is weak and not position-faithful; a proper SQC
implementation would first need read-level quality retention and local clip
projection, followed by chr19 evaluation on one-end candidates. No chr20
validation, precision/recall claim, or Manta comparison is made.

## Sources

- Mousavi et al. 2019, [GangSTR: Profiling the genome-wide landscape of tandem
  repeat expansions](https://doi.org/10.1093/nar/gkz501).
- Dolzhenko et al. 2017, [Detection of long repeat expansions from PCR-free
  whole-genome sequence data](https://doi.org/10.1101/Gr.225672.117).
- Cleal et al. 2022, [Dysgu: efficient structural variant calling using short
  or long reads](https://doi.org/10.1093/nar/gkac039).
