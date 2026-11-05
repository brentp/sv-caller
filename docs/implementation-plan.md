# Implementation Plan

## Goal And Order

Implement [caller-design.md](caller-design.md): a single-sample caller that
produces a useful VCF from one sequential alignment scan. Benchmark that path
before selecting extensions. Do not build a general evidence-storage platform
first.

Logical operations can be ordinary functions in one process. Start with one Rust
package containing a library and a CLI binary, with `extract`, `cluster`, and
`vcf` modules plus shared types. Add modules as working features need them.
The first public command is `sv-caller call`; a debug flag can export candidate
and evidence tables. Separate `extract`, `classify`, `genotype`, and `cohort`
commands are justified later only by real reuse needs.

## Iteration Harness Before The First Milestone

The [site simulation harness](testing-harness.md) is the primary development tool
and is built first, then checked with a null caller and an oracle. Given FASTA plus
a known site, inline event, or generated event, it constructs a heterozygous local
allele, simulates 30x reads, aligns them on request with `bwa-mem3-rs`, supplies
optional fixed library parameters, and runs the production extraction/calling
functions. Every event has a matching reference-only null.

Expose a production record-iterator extraction API and evidence-to-calls function
rather than coupling every test to a CLI/file round-trip. Keep truth parsing,
simulation, and evaluation independent of calling. The caller never receives the
truth site or expected allele. A small saved fixed-seed panel and replayable
failure artifacts provide the agent's default iteration loop.

Build only the DEL/INS simulation needed by the first slice initially. Unsupported
alleles are explicit skips; symbolic insertion length alone does not provide a
valid payload. Heterozygous simulation tests discovery even before GT inference.

## Milestone 1: Minimal DEL/INS Path To VCF

Build a narrow vertical slice rather than all types and storage first:

- coordinate-sorted BAM/CRAM reading and reference dictionary validation
- run/sample/read-group metadata and deterministic fragment identity
- extraction of primary-alignment CIGAR `I` and `D` operations at least `50 bp`
- `SA`/supplementary split junctions, including adjacent query segments
- terminal soft clips
- discordant pairs, using a supplied library model and `MQ` and `MC` for the mate;
  a pair without verifiable mate quality stays an unresolved diagnostic
- normalization into oriented junction and breakend observations
- deterministic clustering and per-candidate unique-fragment counts
- conservative DEL and sequence-supported INS typing
- VCF writer with coordinates, uncertainty, support, explicit filters, and `GT=./.`
- optional evidence/candidate TSV export and a small run summary
- shared extraction/calling functions run through the existing harness for a DEL,
  sequence-resolved INS, and reference-only controls, using a fixed seed/profile

Use 0-based half-open intervals internally. Write coordinate conversions, inserted
sequence orientation, missing values, and BND conventions in one shared place.
A coordinate-sorted alignment scan need not be indexed for discovery; a matching
reference FASTA is required, including for CRAM decoding where applicable.

Acceptance:

- tiny fixtures exercise 49/50 bp indels, reverse-strand reads, contig boundaries,
  overlapping mates, duplicate flags, multiple observations from one fragment,
  adjacent `SA` segments, clip 11/12 bp, and pairs just below/at the z threshold
- the harness reports recall by evidence type, compared with the CIGAR-only baseline
  of 11 of 988 chr19 events in [testing-harness.md](testing-harness.md)
- a harness case runs the same production functions with injected library parameters
  and reports missed truth, extra calls, fragment counts, and evidence diagnostics
- failing cases save enough input/profile/output to replay with one command
- a small BAM round-trip exercises actual file decoding as well as the in-memory API
- a real region produces inspectable calls and VCF that passes a standard validator
- no binary format, depth, assembly, genotype model, or library bootstrap is needed
  to run it; a real region uses a supplied library model

CIGAR indels alone recover almost nothing with a real aligner, so this slice starts
with all four evidence types. It is still incomplete for recall: a clip pileup does
not establish an insertion without sequence evidence, and repeat-context events can
show little signal. It proves extraction, fragment accounting, clustering, and output
together.

## Milestone 2: Complete Initial Discovery Evidence

Add the rules from [extraction-rules.md](extraction-rules.md):

- bounded per-library bootstrap during the same scan, with replayable compact
  summaries and explicit fallback when the sample is insufficient
- mate reconciliation for BAMs without `MQ` and `MC`, with canonical one-fragment
  emission
- anchored-unmapped-mate evidence
- interval-aware PE clusters, precise junction clusters, and one-sided candidates
- attachment of compatible coarse support to precise candidates
- supported two-anchor BND output and unresolved one-sided debug output
- harness miss attribution across split/clip/PE/OEA evidence, separating aligner
  behavior from caller behavior, and separate library-bootstrap tests

Implement a single evidence-to-candidate path; CIGAR and split junctions share
clustering code, while PE and clip/OEA use source-appropriate uncertainty.
Do not count families as independent molecules.

Acceptance:

- early and late read groups, sparse libraries, zero MAD, absent `SA`/mate tags,
  distant/interchromosomal mates, and supplementary duplicates behave explicitly
- mate-cache eviction and spill preserve results rather than silently losing pairs
- ambiguous clips do not become resolved INS calls without insertion evidence
- test independent nearby alleles so chaining or candidate attachment does not
  merge incompatible events or inflate support

## Milestone 3: Bounded Resources And First Benchmark

Add only the storage needed to run the caller at target scale:

- bounded evidence buffers and temporary sorted runs; reuse in-memory records
- global merge by topology/anchor before clustering, including cross-run boundaries
- bounded mate reconciliation for candidate pairs
- deterministic candidate IDs and merge order
- transparent filters and reports of rejected, unresolved, or truncated work
- run summary with model sample/range, counts by family, scan count, elapsed time,
  peak memory, temporary disk, and alignment records decoded

Benchmark HG002 DEL/INS in compatible truth regions; inspect failures by size and
repeat context when annotations are available. Record the reference, truth-set
version, evaluation tool/version, and parameters. Add synthetic BND fixtures;
do not infer whole-genome BND accuracy from a DEL/INS benchmark.

Acceptance:

- discovery uses exactly one sequential alignment scan with no hidden targeted fetch
- results match between in-memory and forced-spill runs, including support counts
- repeated runs and different worker counts produce equivalent calls
- a deterministic FASTA/VCF site panel plus null controls provides a fast regression
  command, with explicit skip/failure reasons and one-to-one truth matching
- whole-genome-index harness runs measure scope-dependent mapping failures without
  blocking the fast loop on a full-genome benchmark
- measurements identify the main accuracy and resource limitations

This is the first release boundary. Memory and disk budgets must be configurable
and measured on ordinary and high-depth data; a nominal 30x assumption is not
sufficient for the high-depth HG002 dataset noted in `notes.md`.

## Extension A: Targeted Germline Genotyping

Choose this next when diploid genotypes are needed. Implement one shared fetch
planner for candidate windows, using the existing alignment index. Merge and pad
windows, fetch each scheduled interval once, deduplicate returned alignments,
and retain reads until refinement and reference counting are finished.

Add:

- class-specific reference-spanning fragments at final candidate breakpoints
- alt/ref assignment with each fragment counted once and ambiguous fragments excluded
- explicit callability and missing-data states
- a simple overdispersed fragment-count likelihood model for validated classes
- GT/GQ/DR and allele fraction only where the evidence supports them

Acceptance:

- absent evidence is never silently converted to `0/0` or `DR=0`
- tests exclude pairs that merely cross one uncertain breakpoint from reference
  support when they do not distinguish the reference and alternate alleles
- report genotype concordance, no-call rate, fetched bases/records, and time
- classes with unvalidated genotype behavior keep missing genotypes

## Extension B: Insertion Refinement And Assembly

Choose this when unresolved insertion evidence is a major recall limitation.
Use the shared targeted reads from Extension A's fetch planner even if genotyping
itself is not enabled. Try clip consensus/local alignment first; introduce local
assembly only for candidates that need it.

Preserve the fuller algorithm direction:

- select clip/OEA/junction candidate windows; bound read recruitment and graph size
- build/prune a local graph and extract candidate contigs
- align contigs to local reference and, when needed, bounded donor/TE hypotheses
- derive breakpoints, insertion sequence/length, microhomology, and optional TE hallmarks
- retain contributing fragment identities and attach refined evidence to the same candidate
- recount support after refinement without treating contigs as new molecules

[implementation-notes.md](implementation-notes.md) lists provisional dependency
choices. No assembler is required for Milestones 1-3.

Acceptance:

- incremental precision/recall and insertion-sequence recovery justify cost
- dense/noisy loci terminate within explicit limits and carry incomplete-work reasons
- extra donor/mate fetches are bounded and reported; no assembly-driven global rescan

## Extension C: Additional Simple Topologies And Depth/CNV

DUP:TANDEM and INV typing can be added independently of depth once topology tests
and representation are sound. Keep one inversion junction as BND unless evidence
supports a complete inversion.

For dosage support and depth-only events:

- enable fixed-bin high-MAPQ and MAPQ0 coverage accumulation in the discovery scan
- compute GC/reference annotations once per reference and bin scheme
- normalize and segment the tiles after extraction
- attach dosage to existing candidates first, then evaluate depth-only CNVs
- add copy-number genotype states only after testing their likelihood model

Acceptance:

- coverage uses matched reference blocks, with an explicit overlapping-mate policy
- balanced junctions do not require depth support; absent depth is unknown
- depth-only events retain coarse intervals and do not claim precise breakpoints
- depth cost and CNV accuracy are measured separately

Enabling depth on an old run without saved tiles requires a new explicit
extraction; the pipeline must not hide that cost.

## Extension D: Somatic, Cohort, Repeat, And Complex Events

These share existing extraction/candidate code; introduce no parallel calling
architecture.

- **Somatic/tumor-normal:** retain single-fragment observations, re-query common
  candidate windows in each sample, model normal/background artifacts, and validate
  dilution-series sensitivity and false positives. Keep genotype and VAF semantics
  separate; a low-count candidate is not automatically a somatic call.
- **Cohort:** merge candidate tables by compatible intervals/topology and insertion
  sequence when available. Start with sparse support rows; retain per-sample
  unknown/callable states. Propagate candidates and batch evidence lookup by sample.
- **Repeat/TE:** annotate candidates first, then evaluate donor/TE consensus alignment,
  polyA/target-site duplication evidence, and optional hidden-split rescue. Broader
  hidden-split collection must demonstrate benefit and state any new scan requirement.
- **Complex:** group linked BNDs and assemblies; add copy-number-aware breakpoint
  graphs only for cases that cannot be represented adequately as simple calls/BNDs.

Acceptance and class-specific algorithms remain in [clustering.md](clustering.md),
[classification.md](classification.md), and [genotyping.md](genotyping.md).
Cohort rescue must not turn absence of retained alt evidence into a reference call.

## Extension E: Persistent Evidence And Restartable Queries

Build persistence when rerunning extraction or querying many samples is a measured
cost. Start with the families a working caller actually consumes and a versioned
metadata file. Keep TSV inspection. Add interval indexes and second-anchor access
only for demonstrated query needs.

[binary-format.md](binary-format.md) retains the SVSIG proposal for this extension,
including depth, assembly, and cohort layouts. Resolve its open contracts before
freezing or implementing all layouts. In particular, preserve CIGAR indels,
support membership, unavailable reference counts, and insertion sequence when
needed. Storage must adapt to the caller's tested model.

Acceptance:

- round-trip and interval queries preserve caller results and fragment membership
- global sort/index invariants hold across spill runs and both query anchors
- partial writes and incompatible references/versions are rejected
- actual query/storage gains justify custom format and optional mirrored files

## Development Rule

For each milestone: implement a thin working path, test meaningful boundaries,
rerun the affected site-harness cases and controls, inspect a small real fixture,
and measure before adding more architecture.
No extension requires every other extension. Features that increase alignment
access must state and measure that cost against the budget in
[caller-design.md](caller-design.md).
