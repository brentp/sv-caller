# Extraction Rules

## Scope

These are initial caller defaults for
[Milestones 1-3](implementation-plan.md), independent of any persistent format.
Change defaults and matching fixtures together. SVSIG v1 is a separate deferred
storage draft. Optional depth, mapped-mate OEA rescue, assembly, and hidden splits
have explicit extension boundaries below.

## Shared Eligibility And Fragment Identity

Exclude duplicate (`0x400`), QC-fail (`0x200`), and secondary (`0x100`) alignments
from discovery evidence. Unmapped (`0x4`) alignments do not supply mapped anchors.
Their sequence may be recruited later for targeted assembly.

Primary alignments supply CIGAR indels, clips, and paired anchors. Supplementary
alignments (`0x800`) supply split-junction context only initially; they do not
independently emit PE, clip, OEA, or depth observations.

Use the run's read-group/library mapping and QNAME to identify a fragment. Both
mates and all supplementary alignments share that identity. A stable library +
QNAME hash can be used in compact records; read number is separate metadata,
never part of fragment identity. Families are not independent molecules.

Initial MAPQ floors:

| Evidence | Floor |
|---|---|
| `pe` | Both mapped primary anchors >=20, verified from records or adequate mate tags |
| `sr` | Both aligned segments >=20 |
| `indel` | Primary anchor >=20 |
| `clip` | Primary anchor >=20 |
| `oea` | Mapped primary anchor >=20 |
| Optional high-MAPQ depth | Primary alignment >=20 |
| Optional MAPQ0 depth | Primary alignment exactly 0 |

Unknown mate MAPQ does not pass a floor. A format's unavailable-MAPQ sentinel
must be treated as unknown, not as stronger than a measured MAPQ. Preserve that
state in summaries. Alignment flags do not encode the mate's exact MAPQ.

## Library Model In The Discovery Scan

Use high-confidence mapped primary proper pairs from the same library, both
anchors passing MAPQ, and count each pair once. Start with a target of `10,000`
pairs and a minimum of `1,000`. Record sample size and coordinate range.

Estimate:

- dominant pair orientation and its observed fraction
- insert-size median and MAD
- `sigma_robust = 1.4826 * MAD`
- median read length

A supported dominant orientation initially requires >=95% of eligible sampled
pairs to agree. Treat mixed or unsupported library layouts explicitly; do not
silently impose an FR model. Buffer/spill compact summaries requiring a pending
model; freeze and replay them at the target or at EOF if the minimum is met.
Later libraries bootstrap independently. The caller also accepts a supplied
validated model, which is useful for controlled simulation tests.

If a model is unavailable or invalid:

- disable size-based PE for insufficient sample or nonpositive sigma
- disable orientation-based PE when dominant orientation is unknown/unsupported
- keep interchromosomal PE with verified good anchors
- continue CIGAR indels, split reads, clips, and anchored-unmapped-mate OEA
- emit model status/warnings; do not discard buffered records silently

Do not re-estimate thresholds in a way that changes already-classified evidence.
Later counters can report drift. No separate alignment calibration pass is needed.

## CIGAR Insertions And Deletions

Emit `indel` for each primary-alignment `I` or `D` operation of length >=`50 bp`,
with at least `20 bp` of aligned query/reference-matching operations (`M`, `=`,
`X`) immediately flanking each side. This conservative flank rule is configurable
and must be benchmarked; events at poorly anchored read edges stay unresolved.

Walk reference and query coordinates separately:

- `I`: consume query bases; reference anchors are at the same interbase position.
  Retain inserted length and the available inserted bases, oriented consistently
  with the canonical reference-facing junction.
- `D`: consume reference bases; anchors flank the deleted reference interval.
  Retain deletion span; do not call its length an inserted length.
- `N`: a skipped reference region is not a deletion observation by default.
- `S`/`H`: clipping is not a CIGAR insertion.

CIGAR indels normalize into junction evidence alongside explicit splits. Keep
source kind `indel` for inspection and source-specific filtering. Multiple indels
in one read are distinct observations; candidate-level support is deduplicated
by fragment. Do not merge compound indels into a single simple allele merely
because they occur in the same alignment.

## Discordant Paired Ends

For a valid library model:

```text
z = (observed_fragment_span - library_median) / sigma_robust
```

Use a positive, canonical outer fragment span, not signed TLEN as the statistic.
For same-chromosome pairs in the dominant orientation, emit size-based PE at
`z >= 4.0`. Short-fragment outliers are not discovery PE by default. Also emit
interchromosomal pairs or orientation-discordant pairs when the corresponding
model is available. A proper-pair flag alone never overrides an observed anomaly.

Require both anchors to be primary, mapped, nonduplicate, non-QC-fail, and MAPQ
>=20, and reconcile library/read identities. Use sufficient mate tags or join
compact anchor summaries with a bounded cache plus spill. Missing mate quality
is unresolved. Cache eviction is not a reason to lose a candidate pair.
Emit one canonical pair observation, not one from each mate. Initially keep
FR-specific size/topology rules limited to tested library orientations.

## Explicit Split Junctions

Use `SA:Z` entries and observed primary/supplementary records to reconstruct
segments of the **same read**. Normalize to a consistent full-query orientation,
including clipping offsets and reverse-strand transformations. Require each
accepted anchor to have MAPQ >=20 and at least `20 bp` aligned span.

Deduplicate segment descriptions before deriving adjacencies. Order segments in
query coordinates and emit compatible adjacent junctions; do not connect every
SA entry to every other segment. A malformed tag/segment must be counted and
reported without crashing unrelated valid evidence.

Adjacent query segments may have zero gap. Do **not** require a `10 bp` query gap:
that would reject ordinary clean deletion or BND junctions. A positive query gap
may be inserted sequence; a query overlap may be microhomology. Reject redundant
same-placement segments and collinear continuations that imply no SV rather than
blanket-rejecting anchors within a fixed genomic distance. Use the initial `50 bp`
minimum for simple DEL/INS size changes; interchromosomal/topology-changing
junctions are not filtered by a same-chromosome size difference.

If both `SA` and an explicit supplementary record describe the same read/junction,
emit it once. Keep read number to distinguish the mates' split structures, then
use fragment identity to deduplicate support per candidate. Split-junction
reconciliation can use sorted compact summaries without retaining read sequences
or performing targeted BAM reads. Missing or rejected supplementary context must
not suppress an otherwise eligible primary clip.

## Terminal Clips

Emit `clip` from a mapped primary anchor when:

- anchor MAPQ >=20
- terminal soft clip >=`12 bp`
- aligned anchor span >=`20 bp`
- that clipped edge is not already explained by an accepted split junction

Do not emit a clip from internal CIGAR complexity or hard clipping alone. Preserve
anchor side and soft-clip length; optional payloads are subject to a declared byte
budget. Upstream-marked adapter/obvious artifact clips may be excluded with a
reported reason. Unknown repeat class or missing annotations are not filters.

If split acceptance is decided after reconciliation, suppress duplicate clip
edges then. The decision must not depend on supplementary-record input order.

## One-End-Anchored Evidence

The initial `oea` rule is deliberately simple: an eligible primary mapped anchor,
MAPQ >=20, with its mate explicitly flagged unmapped. Emit once from the mapped
anchor. The unmapped mate sequence is optional and usually collected only during
follow-up.

Missing mate tags, a mate-cache miss, or an anchor without a matching record do
not prove OEA. Record these as unknown/unresolved diagnostics. Do not infer
low-MAPQ mate evidence from mate coordinates alone.

A later mapped-mate rescue mode may accept a good anchor and an observed mate
with MAPQ <5 or a validated unusable repetitive placement. That mode must specify
mate reconciliation, prevent PE/OEA double emission for the same interpretation,
and benchmark its incremental recall and artifact rate.

## Multi-Source Precedence And Support

A fragment can contribute PE plus a junction, or an unexplained clip plus PE/OEA.
A read can have distinct CIGAR and split junctions. Keep those distinct geometries
through extraction, then attach only compatible evidence to each candidate.

Do not emit duplicate pair interpretations or duplicate SA/supplementary junctions.
Suppress a clip edge consumed by an accepted split. If CIGAR and split
representations encode the same allele from a fragment, one observation can be
retained with multiple source tags, or they can be deduplicated during candidate
attachment. Either way `DV` is the cardinality of fragment membership, never the
sum of source counts.

## Optional Depth

Count matched reference blocks from mapped primary nonduplicate non-QC-fail
alignments only. `M`, `=`, and `X` contribute, while `D`, `N`, clips, secondary,
and supplementary placements do not. Keep MAPQ >=20 and MAPQ0 coverage separate;
MAPQ 1..19 contributes to neither initial counter. Unknown MAPQ is not MAPQ0.

Use the bin coverage units and overlapping-mate policy in
[signal-extraction.md](signal-extraction.md). Missing/skipped bins and saturated
counters must not masquerade as measured normal coverage or measured zero.

## Deferred Evidence

`asm` comes from bounded candidate-level follow-up, with retained fragment
membership. `hsr` is an opt-in repeat-rescue experiment. Neither is required by
initial discovery or extraction fixtures. There is no separate raw `be` family.

## Required Boundary Fixtures

Exercise these through pure extraction tests and the site simulation harness in
[testing-harness.md](testing-harness.md):

- CIGAR I/D at 49/50 bp; correct reference/query movement and inserted sequence
- reverse-strand operations, compound CIGAR, `N`, hard clipping, and read-edge flanks
- long-fragment PE just below/at z=4; canonical positive spans and one-pair emission
- interchromosomal pairs with unknown vs verified mate MAPQ
- early/late libraries, insufficient calibration, zero MAD, supplied model, and spill
- adjacent SA segments with no query gap; overlap/microhomology and inserted gaps
- SA plus supplementary duplicates; multiple query-adjacent segments; malformed SA
- terminal clip 11/12 bp; anchor MAPQ 19/20 and unavailable MAPQ
- explicit unmapped-mate OEA vs unknown mate state
- clip suppression independent of supplementary ordering
- duplicates rejected and multi-source fragments counted once per candidate

These fixtures accompany each affected feature; they do not block implementing
the earlier CIGAR-only vertical slice on unfinished PE or assembly code.
