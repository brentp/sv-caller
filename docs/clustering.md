# Clustering And Candidate Generation

## Scope

Clustering consumes compact observations from the discovery scan and produces
in-process candidates. It performs no source-alignment reads. Use the same code
for [site-harness](testing-harness.md) and real inputs. Persistence, assembly,
depth segments, and cohort support are optional consumers/extensions, not required
input files. See [caller-design.md](caller-design.md) for the shared model.

## Initial Candidate Model

A candidate needs:

- ID and provisional type (`DEL_like`, `INS_like`, `BND_like`, or unresolved)
- one or two oriented breakend uncertainty intervals
- inserted length and optional sequence when actually observed
- supporting fragment membership, source kinds, and quality summaries
- counts by source and a deduplicated unique-fragment count
- filter reasons and refinement status

Keep sample identity at run level initially. DUP/INV types, depth direction,
repeat/partner class, assembly linkage, and cohort IDs attach when implemented.
Unknown annotations do not prevent clustering. Candidate IDs and output order
must be deterministic; IDs must not depend on hash-map traversal or thread timing.

The candidate carries uncertainty rather than a prematurely fixed breakpoint.
Its retained reference side is distinct from read strand. All coordinates use
the common internal convention until VCF conversion.

## Normalize Into Two Initial Shapes

1. **Junction:** CIGAR indels, explicit splits, and PE converted to two breakend
   intervals with compatible orientation. Precise indels/splits have narrow
   intervals; PE has source- and library-dependent uncertainty.
2. **Breakend:** terminal clips and OEA with one anchored interval and side.

Depth segments are a third shape only when CNV is enabled. Assembly can contribute
to either existing shape; it does not need a separate clustering architecture.

Before grouping, remove mechanical duplicates and failed eligibility records as
specified by [extraction-rules.md](extraction-rules.md). Keep single-fragment
observations for inspection and later targeted/cohort rescue. Candidate promotion
and final call filtering are separate from extracting those observations.

## Precise Junction Clustering

CIGAR `indel` and `sr` evidence share a clustering implementation, preserving
source tags. Partition by chromosome pair, retained sides/topology, and event
shape; sort by first anchor then the second anchor.

Initial compatibility checks:

- both breakpoints are within a configurable `10 bp` radius or overlap in an
  explicit microhomology uncertainty interval
- reference span and inserted length are compatible for the allele
- available inserted sequences do not demonstrate different alleles

Use a representative/consensus with a bounded final spread, not unrestricted
single-linkage chaining. A chain of nearby observations must not merge distinct
alleles across a wide region. Matching only the first breakpoint or ignoring
insertion length is insufficient. Unknown sequence must not bridge two clusters
with conflicting known insertion sequences.

Aggregate modal/median breakpoint placements, uncertainty intervals, inserted
length, optional sequence agreement, quality, and fragment membership. Preserve
alternative placements under microhomology. Do not claim a polished consensus
sequence from an arbitrary representative read; mark its provenance.

## Paired-End Clustering

Convert each PE to oriented breakpoint intervals using its library distribution
and mapped anchor spans. Breakpoint-facing inner edges and directions depend on
topology; do not use the outer alignment edges universally. Derive and test FR
DEL, outward-facing tandem-duplication, and same-strand/BND geometries separately.
PE intervals do not provide exact breakpoints or inserted sequence.

Partition by chromosome pair, pair class, and orientation. Sort by first interval
start, maintain an active overlap window, and compare the second interval only
for compatible active candidates. A sweep with interval-aware candidate
accumulation is sufficient initially; a general breakpoint graph is unnecessary.

Require compatibility on **both** anchors. An initial interval-overlap fraction
of `0.3` can be evaluated, with size compatibility for simple same-chromosome
alleles. Treat that as a tuning parameter, not a universal biological threshold.
Bound the final candidate interval spread to avoid chaining unrelated clusters
through broad/noisy pairs. Preserve distinct hypotheses where support conflicts.

Report unique fragments, robust interval-center estimates, interval bounds,
orientation, MAPQ, size summary, and library composition. PE-only candidates are
imprecise. A dense locus must obey a work limit and carry an explicit overflow
reason if comparisons or support accounting are incomplete.

## One-Sided Breakend Clustering

Group clips by chromosome and retained side with an initial `10 bp` anchor radius.
Use quality and read-start diversity to flag likely artifacts; unknown repeat
class is not a rejection reason. Optional sequence summaries may refine grouping
but are not required for initial discovery.

OEA anchors localize a breakpoint only within fragment-scale uncertainty. Do not
pretend their aligned read starts locate the junction within `10-25 bp`. Derive
broader intervals from library/orientation information where available; otherwise
keep a broad unresolved anchor. Attach OEA to compatible narrow clip/junction
candidates, or retain coarse OEA clusters for targeted follow-up. Coarse OEA must
not merge two otherwise distinct precise candidates.

Two unique good-anchor fragments are an initial promotion threshold for a
one-sided candidate, not a resolved insertion call. Retain single-fragment
observations in debug output. Later assembly, TE context, or a strong cohort prior
can prioritize weaker candidates, but each must be distinguished from direct
per-sample support. A weak prior cannot create molecules that were not observed.

## Attach Support Once And Assign A Provisional Type

The initial sequence is:

1. Seed precise candidates from `indel` and `sr` clusters.
2. Attach compatible PE and one-sided observations without moving precise anchors
   to coarse interval centers.
3. Cluster remaining PE into imprecise candidates.
4. Retain remaining clip/OEA groups as unresolved one-sided candidates.
5. Assign a conservative provisional class and apply explicit call filters.

Use the same candidate object through [classification.md](classification.md)
and [genotyping.md](genotyping.md); do not serialize/reload an intermediate class
or require separate processes.

Attachment requires both-anchor/topology compatibility when both anchors exist,
and allele length/sequence compatibility when known. If coarse evidence matches
multiple incompatible candidates, mark it ambiguous or exclude it from exclusive
alt support. Do not attach it fully to every allele or use it to join them.

Union supporting fragment identities when merging candidates. PE+SR, two mates,
CIGAR+SA representations, and assembly-linked reads from one fragment count once
in that candidate's DV. Source counts can overlap and must be labeled as such.
A fragment genuinely crossing multiple distinct junctions may support each; this
is different from assigning ambiguous evidence to competing alleles.

Prefer precise evidence when sources conflict, while keeping incompatible
observations in separate provisional candidates. A local region need not be
explained by a single SV. Candidate promotion does not imply PASS or a genotype.
Initially require at least two unique fragments for ordinary call consideration;
retain weaker candidates separately. Stronger PE-only and artifact filters can
be evaluated in the benchmark rather than invented as a multi-stage quality model.

## Full-Caller Assembly And Repeat Extensions

Assembly contigs can refine or seed two-anchor junctions and one-sided candidates.
Keep contributing fragment linkage so an assembly and its reads do not inflate
support. Assembly-derived junction clustering can use a broader, measured
`20-50 bp` tolerance when placement uncertainty warrants it; precise alignments
need not be deliberately widened.

Clip consensus/local realignment refines existing candidates. Inserted sequence,
donor-locus matches, repeat/TE class, polyA, and target-site duplications help
resolve insertion hypotheses; they do not replace orientation and anchor checks.

Hidden-split evidence is lower-confidence repeat rescue. Initially attach it to
existing repeat-region candidates fetched for follow-up. Evaluate broader
hidden-split seeding separately; require multiple fragments and retain provisional
status until independent evidence/refinement supports a call.

## Full-Caller Depth Segmentation

Depth is accumulated in the discovery scan only when enabled. Normalize tiles
for GC and callable/mappable context, compute robust log ratios or z-scores, and
start with one segmentation method. Select CBS, HMM, or another changepoint method
from benchmarks; implementing several is not a prerequisite.

Each segment has contig/start/end, gain/loss/neutral direction, uncertainty,
normalization quality, and low-mappability/missing fractions. Attach compatible
dosage support to breakpoint candidates first. Seed `CNV_only` candidates only
when size, noise, and reference-context checks pass and independent evaluation
shows value. Segment boundaries are coarse and cannot override precise junctions.
Balanced events and insertions do not require a depth change. Missing depth is
unknown, not neutral and not evidence against a breakpoint.

## Full-Caller Cohort Consolidation

Begin with per-sample candidate tables, not a new set of binary formats. For
simple junctions merge compatible intervals on both anchors, type, and topology.
For insertions, also use known inserted length/sequence or compatible class when
available. Avoid exact-coordinate equality and transitive interval chains that
collapse distinct alleles across samples. Unknown sequence is not proof of
sequence equivalence.

Propagate strong candidates to query weaker evidence in other samples. Query
retained observations where present; batch remaining targeted windows by sample.
Record direct alt fragments, assembly-linked fragments, reference fragments when
measured, and candidate-specific callable/missing states. Missing sidecars or
missing ref evidence are unknown, not 0/0. Reference fragments cannot be recovered
from sparse alt families alone.

Persistent `cand`, `support`, and sample-oriented support indexes can be added
when table/query costs justify them. Cohort recurrence may prioritize a candidate
but does not alone prove it is real in any individual sample.

## Resources And Output

Use bounded sorted runs and a globally merged evidence stream, rather than
requiring all reads/evidence in memory. Keep active local intervals bounded;
shard interchromosomal observations by chromosome pair. Test candidates spanning
run/partition boundaries. A chromosome cannot be finalized solely because the
alignment iterator left it when unresolved cross-chromosome evidence remains.

Start with serial deterministic logic and parallelize independent partitions
only when profiling justifies it. No thread pool or interval index is required
per evidence family. Measure peak memory, temporary disk, dense-locus work,
extraction/clustering time, and spill/overflow behavior at the intended depth.

The output is in-process candidates and optional `candidate_debug.tsv`, followed
by VCF construction. Optional persisted candidate records must retain support
membership or links back to it; aggregated counts alone are insufficient for
future remerging, refinement, or genotyping.
