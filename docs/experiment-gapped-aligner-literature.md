# Large-indel caller literature and an edge-mismatch screen

## Question

Do published gapped-alignment and large-indel callers suggest a new svx
structure for the cached chr19 failures, beyond mechanisms already in the
experiment log?

## Literature review

Three primary methods are relevant:

- Ye et al. introduced Pindel's pattern-growth method for large deletions and
  medium insertions from paired-end short reads. Its structural idea is to
  extend read-derived patterns from an anchor to identify a breakpoint rather
  than require a mapper to have emitted the exact split. [Paper](https://doi.org/10.1093/bioinformatics/btp394).
- Chen et al.'s Manta constructs a genome-wide breakend graph from pair and
  split evidence, then locally assembles and refines candidate regions. Its
  primary methods also seed *complex regions without proposing a specific
  allele* when a read edge has a long poorly aligned segment. Contig alignment
  uses a jump state between two reference windows, allowing a local affine-gap
  alignment on each side of an SV junction. [Paper](https://doi.org/10.1093/bioinformatics/btv710),
  [published methods](https://github.com/Illumina/manta/blob/master/docs/methods/primary/methods.tex).
- Rimmer et al.'s Platypus combines local de novo assembly with read-to-
  haplotype alignment and a Bayesian haplotype model. This is principally an
  indel/complex-variant method; the paper notes that adding fragment-size and
  coverage evidence could improve large-indel inference. [Paper](https://doi.org/10.1038/ng.3036).

The Pindel-style breakpoint-pattern extension and Manta-style candidate
assembly were checked against this repository's prior work. svx already
assembles clipped/ambiguous evidence and uses junction anchors. A separate
banded affine gapped-read placement experiment (`g1`/`g2`) changed no calls on
the chr19 sets-4 panel or the whole-chromosome panels; the exact-size CIGAR
screen found support in only 2/19 TP controls and 0/20 FP calls. A local
haplotype-likelihood audit also found that most tested FPs already had a
well-supported event-bearing haplotype. Those results make another general
read-placement or simple pattern-extension pass unlikely to address the
current false-allele class. See [svx experiments](svx-experiments.md#deletions-in-tandem-repeats-d1-to-d3-2026-11-07),
[CIGAR screen](experiment-cigar-allele-size-compatibility.md), and
[alignment/background stop](experiment-alignment-background-rescue-stop.md).

The distinct Manta idea worth checking was its *candidate seeding* from a
poorly aligned read edge, not its already familiar local assembly or gapped
alignment. In principle, this could make an active region where the aligner
represented a junction as clustered edge mismatches instead of a split or CIGAR
gap. This is not currently a dedicated svx candidate source.

## Bounded chr19 screen

I used the cached chr19 BAM windows under `/tmp/startdiv-screen/`: 20 calls
previously labeled FP and 19 matched TP-base controls. Their BAMs carry MD tags,
so aligned-base mismatches can be compared with the reference without loading a
separate FASTA. For primary, mapped, nonduplicate reads within 250 bp of each
window's target coordinate, I walked each aligned read edge toward the interior
until five consecutive reference matches or the alignment ended. A read was
flagged when that edge span was at least 8 aligned bases and at least 75% of its
base qualities were Q20 or higher. Flagged mismatch positions were binned in
20 bp reference bins.

This is a deliberately bounded **proxy**, not a faithful Manta implementation:
it does not force soft-clipped bases through local reference alignment, and it
cannot measure Manta's final assembly-evidence noise model. It asks only
whether clustered mismatches already visible inside aligned read sequence are
enriched in one call class.

| Class | Windows | Windows with ≥1 flagged read | Flagged reads | Windows with ≥6 mismatch observations in one 20 bp bin |
|---|---:|---:|---:|---:|
| FP | 20 | 20 | 109 | 0 |
| TP-base | 19 | 16 | 48 | 0 |

The edge signal occurs in both classes. Even in the few windows with six or more
raw terminal mismatches before enforcing the five-match rule, it is present in
both classes (6/20 FP, 3/19 TP); after enforcing the stated edge rule, no
20-bp bin reaches six. This gives no indication that a simple local mismatch
pile is a useful candidate source or precision discriminator. The existing
Manta method may still recover candidates because it locally aligns clipped
sequence and assembles it; this proxy cannot test that workflow.

## Decision and resources

No caller change is justified from this screen. The more promising structural
question—whether genuinely soft-clipped sequence can seed a complex region
without a preselected allele—requires a matching reference FASTA and then
bounded local assembly. The expected gain cannot be evaluated using MD tags
alone. I stopped before any chr20 inspection or aggregate validation; chr20 is
not claimed as a blind holdout.

The diagnostic took 0.29 s wall time and peaked at 27,496 KiB RSS while reading
39 indexed chr19 windows. It used the cached BAMs and Python/pysam only. No
production source or configuration changed, and no recall, precision, or Manta
comparison is claimed.

## References

- Ye K, Schulz MH, Long Q, Apweiler R, Ning Z. 2009. [Pindel: a pattern growth
  approach to detect break points of large deletions and medium sized
  insertions from paired-end short reads](https://doi.org/10.1093/bioinformatics/btp394).
- Chen X et al. 2016. [Manta: rapid detection of structural variants and indels
  for germline and cancer sequencing applications](https://doi.org/10.1093/bioinformatics/btv710).
- Rimmer A et al. 2014. [Integrating mapping-, assembly- and haplotype-based
  approaches for calling variants in clinical sequencing
  applications](https://doi.org/10.1038/ng.3036).
