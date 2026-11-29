# Caller Design And Scope

## Starting Point

Build a single-sample short-read SV caller with one sequential scan of a
coordinate-sorted BAM/CRAM. Extract sparse evidence, cluster it, assign conservative
types, and write a VCF. Run the entire path through one `call` command.

This document defines the architecture and scope. The
[implementation plan](implementation-plan.md) defines the development order;
the other documents provide algorithm details and optional extensions.
The first caller release and the proposed **SVSIG v1 storage format** are separate
things. SVSIG is a deferred draft, not a prerequisite or a frozen contract.

## Execution And Data-Pass Budget

```text
coordinate-sorted BAM/CRAM
    |
    | one sequential scan: library calibration + sparse evidence extraction
    v
compact observations in bounded buffers / temporary sorted runs
    |
    | candidate construction + typing + filters (no alignment-file reads)
    v
discovery VCF + optional candidate debug table + run summary
    |
    | optional: one shared schedule of indexed fetches at candidate windows
    v
refinement / local assembly / reference support -> updated calls and genotypes
```

| Operation | First caller | Full caller |
|---|---|---|
| Library calibration | Bounded bootstrap within the discovery scan | Same; optional supplied model |
| Discovery evidence | One sequential alignment scan | Same; enabled depth counters run in that scan |
| Sorting, clustering, typing, filtering | Compact observations only | Same; optional sidecar queries |
| Local assembly and reference support | Deferred | Share merged, padded candidate-window fetches |
| Cohort follow-up | Deferred | Query retained evidence first; batch unresolved loci by sample |

Temporary-file merges and evidence queries are additional I/O, but do not decode
the source alignments again. Report them separately from alignment scans.
Indexed fetches can still be expensive: record requested windows, merged bases,
records decoded, cache hits, and elapsed time. The first version must not
silently switch to genome-wide rescans when a cache fills or an index is absent.

For full-caller refinement, merge overlapping windows and collect reads once for
assembly and genotyping. Count reference support at the **final** refined
breakpoints using the collected reads. Cap any extra donor-locus or mate rescue
queries; mark incomplete refinement rather than repeatedly expanding windows.
If a targeted workload approaches a whole-genome traversal, report that fact;
an explicit sequential follow-up mode can be evaluated later.

## First Caller Scope

Inputs are one coordinate-sorted BAM/CRAM, its sample/read-group metadata, and a
matching indexed reference FASTA. Require an alignment index only for targeted
follow-up. Validate reference contig names and lengths and record reference
identity, source identity, software version, parameters, and library models.
Reuse existing reference metadata; do not add a full alignment-file checksum scan.
Optional exclude regions must have explicit behavior and be recorded in the run.

Extract:

- discordant paired-end evidence (`pe`)
- explicit split-read junctions (`sr`)
- CIGAR insertions and deletions at least `50 bp` (`indel`)
- terminal soft clips (`clip`)
- anchored reads with an explicitly unmapped mate (`oea`)

Do not require a sequence sketch, repeat/TE database, depth segmentation,
assembly, or persistent index to use these observations. Retain CIGAR insertion
length and, when available, inserted bases; retain clip length and side. Bound
optional sequence payload storage and report omitted payloads.

First emit DEL and sequence-supported INS calls plus supported two-anchor BNDs.
Retain one-sided candidates in the debug output for later refinement. Add
DUP:TANDEM and INV once their topology and representation tests pass; ambiguous
junctions can remain BNDs. A clip/OEA pileup alone does not establish an INS,
its length, or a partner locus. PE-only calls remain imprecise.

Support counts are counts of unique fragments. Start with transparent hard
filters and missing `GT=./.`; `DR`, `GQ`, allele fraction, and calibrated `QUAL`
remain missing until the corresponding evidence/model exists. Discovery output
is useful without claiming accurate diploid genotypes. Report retained calls,
filtered calls, unresolved candidates, and the reasons each was retained or
rejected so benchmarking does not hide failure modes.

The rules in [extraction-rules.md](extraction-rules.md),
[clustering.md](clustering.md), and [classification.md](classification.md) apply
to the same in-process observations and candidates. They are logical operations,
not mandatory separate commands, persisted files, or alignment passes.

## Small Internal Model

Use two observation shapes initially:

1. **Junction:** two oriented breakend intervals, optional inserted length/sequence,
   source kind (`pe`, `sr`, or `indel`), library, fragment identity, and quality.
2. **Breakend:** one oriented interval, clip or OEA source, library, fragment
   identity, quality, and optional sequence summary.

An INS from a CIGAR operation has coincident reference anchors with a nonzero
inserted length. A deletion has two reference anchors separated by the deleted
interval. Keep reference span and query insertion length distinct.

A candidate needs an ID, one or two breakend intervals, a provisional type,
inserted-length summary when known, supporting fragment membership, counts by
source kind, and filter reasons. Sample identity can live at run level. Depth,
repeat class, donor locus, assembly linkage, and cohort membership are optional
attachments. Do not populate fictitious values for unavailable evidence.

Keep observed alignment strand separate from the breakend's retained reference
side. Use 0-based half-open reference intervals internally, define breakpoints
between reference bases, and convert to VCF in one tested writer. Canonicalizing
anchor order must preserve orientation, inserted sequence direction, and BND
mate relationships. Hash the library identity and QNAME for fragment accounting;
both mates and supplementary records must share that identity. A fragment can
support multiple distinct junctions, but counts at most once per candidate.

## Bounded State

Coordinate order does not imply breakpoint order, nor does it bring distant mates
together. Do not keep a whole chromosome's reads or an unbounded mate hash map.

- Bootstrap each library from a bounded number of eligible pairs in the scan.
  Buffer compact summaries that still need its model; spill them if necessary.
  Freeze the model and replay those summaries without rereading BAM/CRAM.
- Use mate tags when sufficient; otherwise reconcile compact candidate-anchor
  summaries through bounded caches and sorted temporary runs. Missing mate MAPQ
  is unknown, never evidence of good or bad mapping. **Status: reconciliation is
  not implemented, so `sv-caller call` fails on BAMs where most reads lack `MQ` or
  `MC`.** See [Input requirements](index.md#input-requirements).
- Sort sparse observations by topology and anchor using bounded runs. Cluster
  local evidence by chromosome and interchromosomal evidence by chromosome pair.
- Store each observation once. In-memory references to either anchor are cheap;
  mirrored disk files are only a later interval-query optimization.
- Keep candidate support membership until merges and fragment de-duplication are
  complete. Aggregated counts alone cannot correctly merge overlapping support.
- Bound noisy-locus work and optional payloads. Report overflow or skipped work
  explicitly; never convert truncated support into a confident call or genotype.

In-stream calibration uses an early sample and may not represent the whole
library. Record its sample size and sampled coordinate range and report later
distribution drift. Do not repeatedly change thresholds after earlier evidence
has been classified. A supplied validated model is the simple alternative for
unusual libraries; no separate full calibration scan is required.

## Extensions To A Full Caller

Add capabilities to the same pipeline, choosing the next one from measured
errors rather than completing every storage feature first.

| Capability | Adds | Data access and prerequisites |
|---|---|---|
| Germline genotyping | Candidate-specific reference fragments, likelihoods, no-call policy | Shared targeted reads; validate callable loci and genotype calibration |
| Insertion refinement | Clip consensus, then bounded local assembly and alignment | Same targeted reads; benchmark insertion recall and sequence recovery |
| Depth/CNV | GC-normalized tiled depth, dosage support, depth-only segments | Accumulate optional tiles in discovery scan; segment summaries afterward |
| Repeat/TE and hidden splits | Repeat-aware filtering, donor/TE resolution, repeat rescue | Candidate annotations and bounded rescue first; broader extraction only if measured benefit |
| Somatic/tumor-normal | Low-count retention, matched-normal evidence, artifact model | Same extractor per sample; batch common candidate windows for follow-up |
| Cohort discovery/genotyping | Candidate merge and weak-support rescue across samples | Start with candidate tables; reuse retained observations or targeted reads |
| Complex events | Group linked breakends, assembly and copy-number constraints | Existing candidates first; breakpoint graph only when simple BNDs are insufficient |
| Persistent evidence store | Restartable queries and reuse across samples/runs | Add when repeated extraction/query costs justify it; see the SVSIG draft |

Depth bins are useful context but cannot substitute for reference-spanning
fragments. A sketch cannot replace actual sequence for consensus or assembly.
Assembly support must retain fragment linkage; an assembled contig is not an
additional independent molecule.

If evidence persistence becomes worthwhile, implement only the needed families,
then add indexes and second-anchor views when query measurements justify them.
Do not promise BAM-free genotyping from sparse variant evidence. A genuinely
self-contained genotyping cache needs an explicit ordinary-read representation
and a storage-cost evaluation.

## Rapid Iteration Harness

Build [testing-harness.md](testing-harness.md) before the first DEL/INS path, and
check it with a null caller and an oracle. It accepts FASTA plus a known site, an
inline event, or a generated event, simulates a heterozygous 30x local sample,
aligns the reads on request with `bwa-mem3-rs`, and runs the production extractor
and caller through their library APIs. Fixed seeds, matching nulls, evidence
summaries, and saved failure replay make it practical for an agent to iterate in
seconds. The index can cover one contig, a contig list, or the whole genome; results
from different scopes are not comparable. Truth is confined to simulation/evaluation
and is never passed as a candidate to the caller.

## How To Decide What To Build Next

Benchmark the first VCF before adding extensions. Record precision/recall by
class and size, breakpoint error, unresolved insertion counts, runtime, peak
memory, temporary disk, and alignment records decoded. Separate repeat-context
results when annotations are available. Use HG002 truth regions for supported
classes and small synthetic fixtures for topology, fragment counting, and classes
not adequately covered by that truth set.

For each extension, compare the same data and parameters with it on and off.
Keep it in the default path only if the accuracy or usability gain warrants its
runtime, storage, dependencies, and extra alignment access. Broad feature coverage
is a development direction, not a reason to block the first useful caller.
