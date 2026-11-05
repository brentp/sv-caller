# Classification, Refinement, And VCF Representation

## Scope And Initial Path

Operate on the same candidates produced by [clustering.md](clustering.md) within
`call`. Classification is a logical step, not another alignment pass, required
binary intermediate, or separate CLI. The first caller uses CIGAR/split geometry,
PE uncertainty, and transparent filters to write a discovery VCF.

Initially emit:

- **DEL:** reference flanks are joined across missing reference sequence; CIGAR D,
  explicit split topology, or compatible long-fragment PE can support it.
- **INS:** CIGAR/query insertion or validated inserted sequence establishes
  non-reference payload at an anchor. Preserve known length/sequence.
- **BND:** a supported two-anchor adjacency that is interchromosomal or cannot
  yet be represented confidently as a simple event.

Retain one-sided clip/OEA groups as unresolved candidates in debug output. A one-sided
pileup alone does not establish INS, its length, or a partner. Opposing clips within
a read length, with bases not on the local reference, do establish an insertion's
anchors and non-reference payload: call it INS, with length and sequence only if the
two sides overlap. Duplication and
inversion typing arrive when their topology tests pass. Depth-only CNVs, TE
subtyping, assembly, and complex-event reconstruction are optional extensions.
No repeat database or class-assignment scoring model is needed for initial calls.

## Conservative Typing Rules

| Class | Required interpretation | Optional corroboration |
|---|---|---|
| DEL | Adjacency of reference flanks omitting intervening bases | Depth loss |
| INS | Non-reference inserted sequence/length with anchored placement | Clips, OEA, assembly, TE/donor matches |
| DUP:TANDEM | Supported tandem-duplication junction/topology | Depth gain |
| INV | Evidence consistent with both junctions of an inversion | Complementary same-strand PE clusters |
| BND | Supported oriented adjacency between two known anchors | Assembly, compatible PE/SR |
| CNV | Validated depth-only gain/loss segment | Breakpoint evidence can upgrade representation |

Normal inward-facing PE orientation alone does not imply a deletion: the expanded
span must exceed the calibrated library expectation. Conversely, short-fragment
PE or clips alone do not prove an insertion. A repeat/donor match can help type
payload but does not establish the insertion location without compatible anchors.

When deletion and insertion occur together, preserve both reference span and
inserted sequence as a replacement allele internally. If the simple representation
would lose that topology, retain it unresolved or use supported BND/sequence
representation. Do not silently relabel every such event as a pure DEL or INS.

A tandem duplication requires compatible junction evidence. Missing depth is
unknown and does not prevent topology-based typing; measured depth loss is a
conflict to report. Dispersed duplication requires both insertion and source
support, otherwise keep INS/BND or unresolved status.

A single inversion-compatible junction stays BND until the complementary topology
supports a complete inversion. Two nearby same-strand observations are not by
themselves proof of a full inversion. Conflicting evidence remains as separate
hypotheses rather than being forced into a simple class.

## Breakpoint Precision

Follow evidence resolution, preserving placement ambiguity:

1. confidently aligned local assembly, when implemented and independently supported
2. explicit CIGAR/split junction consensus
3. clip consensus with validated local realignment
4. PE uncertainty intervals
5. coarse depth-segment boundaries

A source label alone does not guarantee precision; a repeat-ambiguous contig must
not overwrite a confident unambiguous split. Never replace narrow breakpoint
support with the centers of broader PE/depth intervals.

For CIGAR/split clusters, aggregate compatible breakpoint pairs using a modal or
robust median placement. Weight only with known quality; retain conflicting
alleles separately. Keep an observed representative insertion sequence distinct
from a consensus. Multiple fragments showing the same placement improve support,
not necessarily certainty in repetitive reference context.

PE-only calls retain wide confidence intervals and `IMPRECISE`. Clip-only
breakends retain one-sided uncertainty. Depth segments retain coarse boundaries.
Missing inserted length or partner position remains missing; zero has biological
meaning and must not serve as an unknown sentinel.

## Optional Clip Consensus And Assembly

Use the shared targeted reads from [signal-extraction.md](signal-extraction.md)
for clip consensus, local realignment, and assembly. Start with local reference
and candidate-allele hypotheses. Add donor loci, TE consensuses, or repeat decoys
only as bounded refinement hypotheses.

Derive breakends from the contig alignment path. Preserve inserted sequence,
length, microhomology, alignment ambiguity, and contributing fragments. An assembly
with only one reliable anchor remains one-sided. Count its contributing molecules
with the direct evidence, not as independent additional support. Re-evaluate alt
and ref compatibility after refinement at the final breakpoints, using the same
collected reads. Fetch limits and incomplete context must propagate to filters
and missing genotypes.

Optional insertion annotations include novel/repeat/ME/copied-sequence class,
donor match, polyA, and target-site duplication. Start with main SVTYPE=INS and
optional annotations rather than many required classes. Unknown repeat or donor
class does not prevent an ordinary insertion call.

## Microhomology And Equivalent Alleles

Left-normalize simple sequence alleles where equivalence is established. Keep
`HOMLEN`/`HOMSEQ` when computed and widen breakpoint confidence intervals for
unresolved equivalent placements. Do not left-shift a symbolic/BND event through
homology without checking that orientation and allele sequence remain equivalent.

The site harness must compare equivalent alleles or declare a coordinate tolerance
for such cases. Exact coordinate equality is appropriate only for unambiguous
fixtures. Do not emit zero-width confidence intervals solely because the
simulator or one alignment supplied a particular placement.

## Full-Caller Complex Events

Begin by retaining distinct supported BNDs/simple calls. Group related events
when shared fragments or assemblies actually link them. Nearby coordinates alone
do not prove a complex event.

Examples needing richer interpretation include replacement insertions, inverted
or dispersed duplications, and local groups of incompatible simple topologies.
Copy-number transitions can add constraints when depth analysis is enabled.

Only introduce a breakpoint graph when grouping existing calls is insufficient:

- nodes: refined oriented breakends
- edges: supported alternate adjacencies, assembly linkage, shared-fragment
  linkage, and optional copy-number constraints
- outputs: a defensible set of simple calls, or grouped BNDs with unresolved
  alternatives explicitly retained

Emit simple calls with a shared EVENT/cluster annotation when they explain the
evidence adequately; otherwise emit supported BND sets. Do not invent adjacencies
to complete a graph, or claim a resolved complex event from local proximity alone.
A complex-event graph is not a prerequisite for the first BND output.

## VCF Output Contract

Use one writer for internal-to-VCF coordinate and orientation conversion.
Internally use 0-based half-open reference intervals and interbase breakpoints;
VCF POS/REF anchoring, END, SVLEN, and BND orientation are writer responsibilities.
Validate contig-edge and reverse-strand cases with independent fixtures.

Prefer simple symbolic or sequence-resolved alleles when the topology is known.
Use paired BND records for supported two-anchor adjacencies that require them,
with consistent IDs, reciprocal MATEID, orientations, and optional EVENT linkage.
One-sided unresolved groups remain in debug output initially; optional single
breakend VCF output needs its own representation and interoperability tests.
Do not assign a fabricated partner to fit paired BND syntax.

Initial headers/fields:

- sample, contig/reference identity, caller version, and parameter provenance
- `SVTYPE`; END/SVLEN only where meaningful and actually known
- `CIPOS` and, for a meaningful second coordinate, `CIEND`
- `IMPRECISE` when justified; MATEID for paired BNDs
- explicit FILTER reasons
- per-sample `GT=./.`, total unique alt fragments `DV`, and implemented source
  counts such as `PR`, `SR`, `IDV` (CIGAR-indel fragments), clip, and OEA support

Document every custom field's type/number and fragment-count semantics in the VCF
header. Source counts can overlap; their sum is not DV. Retain support membership
in working state/debug links so candidates can be remerged correctly.

Leave GQ, DR, VAF/AF, depth, assembly, repeat, and unimplemented annotations missing
or omit their fields. An unsupported depth/likelihood value must not be emitted
as zero. QUAL remains missing until a call-quality model is validated; GT/GQ and
QUAL have different interpretations. Known-site simulation is heterozygous even
when the initial caller appropriately emits a missing genotype.

## Full-Caller Output Additions

As features are implemented, add:

- GT/GQ/DR and callability from validated reference-fragment counting/models
- depth/copy number for dosage events
- insertion sequence/length provenance, HOMLEN/HOMSEQ, and optional repeat/donor labels
- assembly support with fragment linkage
- EVENT/complex grouping and somatic support fields

No field is required merely because it exists in the full design. Each must be
backed by measured evidence and clear missing-value semantics. Filtering,
genotyping models, and validation are described in [genotyping.md](genotyping.md).
