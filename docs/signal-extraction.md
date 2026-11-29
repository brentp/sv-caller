# Signal Extraction And Alignment Access

## Scope

Implement the one-scan discovery path in [caller-design.md](caller-design.md).
Extract compact observations for a single sample and feed them to clustering in
the same process. The extractor does not need to publish a stable intermediate
format. A later evidence-store extension can persist the same observations.

The initial observations are `pe`, `sr`, `indel`, `clip`, and anchored-unmapped-mate
`oea`. Depth, assembly, hidden splits, and cohort summaries are optional extensions.
Concrete defaults and eligibility rules are in
[extraction-rules.md](extraction-rules.md).

## One Sequential Discovery Scan

For each alignment:

1. Validate coordinate order and identify its sample/library from header metadata.
2. Apply flag/MAPQ eligibility; parse CIGAR and `SA` only as needed.
3. Emit eligible CIGAR indels, explicit split junctions, and unexplained terminal clips.
4. Collect eligible calibration and candidate-pair summaries; resolve discordance
   when the library model and required mate metadata are available.
5. Emit OEA from an eligible mapped anchor when the mate-unmapped flag is set.
6. If depth is enabled, accumulate matched reference blocks into fixed bins.
7. Send compact observations to bounded buffers or temporary sorted runs.

Do not collect genome-wide mismatch profiles, unmapped read sequences, or ordinary
read summaries by default. They add substantial work/storage and are needed only
by specific refinement or genotyping designs. Do not apply a minimum number of
supporting fragments during extraction: candidate filters operate after grouping.

## In-Stream Library Calibration

Calibrate separately per library, preserving the read-group-to-library mapping.
Use eligible high-confidence proper pairs, counting a fragment once. Estimate
orientation, median insert size, MAD, robust sigma, and read length. Start with a
configurable target of `10,000` calibration fragments per library and a minimum
of `1,000` for a usable model. These are initial engineering defaults to validate,
not a claim of whole-library representativeness.

While a model is pending, retain compact pair summaries that need it, including
potential size outliers. Bound memory and spill these summaries when necessary.
Once the target is reached, freeze the model and replay the buffered summaries
through the same classifier. Other evidence is extracted immediately. Late
libraries get their own bootstrap; do not use the first library's model for them.
At EOF, use a smaller sample only if it meets the minimum and validity checks;
otherwise disable the affected PE rules and report the reason.

Zero MAD, mixed/unsupported orientation, and implausible estimates must not lead
to division by zero or invented thresholds. Size-based PE requires a usable
positive sigma. Orientation-based PE requires a supported dominant model;
interchromosomal PE remains available without either. A supplied library model
can bypass bootstrapping, provided its identity and parameters are recorded.

Record sample count, sampled coordinate range, model status, and basic later
outlier/drift counters. Calibration from early coordinates may be biased; warn
about drift rather than changing the frozen model midway through extraction.
There is no separate full calibration scan or alignment rewind.

## Mate Handling Without Name Sorting

Mate chromosome, position, orientation, and TLEN can identify potential
anomalies. They do not establish the other mate's MAPQ or full CIGAR. Never copy
the current read's MAPQ into the mate field or classify missing mate metadata
as low MAPQ.

**Status: the fallback described below is not implemented, so `sv-caller call`
fails on BAMs where most reads lack `MQ` or `MC`.** See
[Input requirements](index.md#input-requirements).

Use `MQ` and `MC` when present: `MQ` gives the mate's MAPQ, and `MC` gives its
reference end and clips, so a discordant pair can be judged from either record
alone. Otherwise
retain compact anchor summaries for candidate pairs and reconcile both observed
primary anchors through a bounded cache and sorted temporary runs. Bootstrap
summaries use this same reconciliation mechanism. Paired summaries are keyed
by library and fragment identity, retain read number, and become one canonical
observation per pair interpretation. Ordinary concordant pairs need not be
retained after calibration, except in an explicit ordinary-read cache extension.

Distant and interchromosomal mates must survive cache eviction through spill.
Do not impose a genome-wide QNAME sort, store all read sequences, or fetch missing
mates from BAM during discovery. If required mate quality cannot be established,
retain an unresolved diagnostic rather than emit a two-high-MAPQ PE observation.
The initial OEA path only needs a mapped anchor plus an explicitly unmapped mate;
low-MAPQ or repetitive mapped mates are a later, explicitly validated extension.

## Working Evidence And Temporary Storage

Use junction and one-sided breakend observations from
[caller-design.md](caller-design.md). Shared fields are anchor intervals and
retained sides, source kind, fragment/library identity, quality, optional inserted
length/sequence, and uncertainty. Parse alignment strands independently from
breakend sides. Convert CIGAR and split junctions to the same geometry.

Keep inserted bases from CIGAR/explicit splits when available and needed for
allele distinction. Clips initially need only an anchor, side, and length; short
payloads may be retained under a declared byte budget. If payloads are omitted,
mark them absent. A length or sketch cannot reconstruct sequence later.

Use in-memory observations for small runs. For larger runs, write bounded sorted
runs of the same compact records and merge them by the clustering key. Preserve
supporting fragment membership through candidate attachment and merging. The
working spool is temporary and internal; an optional TSV export provides an
inspection path without a public binary schema.

There is no requirement to write separate `pe`, `sr`, `candidate`, or mirrored
files. Breakpoint order can differ from alignment order, so sorting one output
block at a time is insufficient: the merged evidence stream must be globally
ordered. Interchromosomal evidence is partitioned by chromosome pair; an anchor
on a completed chromosome may still need its partner elsewhere in the input.

## Optional Depth During The Same Scan

Enable depth only when dosage/CNV support is being developed or requested.
Accumulate coverage from CIGAR matched blocks (`M`, `=`, `X`), excluding `D`, `N`,
clipped bases, and supplementary/secondary/duplicate/QC-fail alignments.
Use overlap sums or difference arrays for fixed bins; avoid per-base pileups.
Start with `100 bp` bins and separate MAPQ >=20 and MAPQ0 counters.

Define each value as matched reference bases divided by effective bin length,
including the shorter last bin of a contig. For an initial implementation,
overlapping primary mates both contribute; use the same convention for baseline
normalization and document that this is read depth, not unique-fragment depth.
Represent missing/skipped bins separately from measured zero coverage. Detect
counter overflow and high-depth saturation explicitly.

Reference GC, mappability, masks, and repeat annotations can be shared per
reference/bin scheme. They need not be copied into every sample's tiles. Normalize
and segment stored tiles after the scan. Existing runs without tiles need an
explicit new extraction if depth is subsequently requested.

Depth informs dosage and local interrogability. It does not establish that an
individual fragment spans the reference allele, and is not sufficient to derive
`DR`, `GT`, or allele fraction from sparse alt evidence.

## One Shared Targeted Follow-Up Stage

Refinement and genotyping are optional consumers of a common fetch planner:

1. Select candidate windows and pad for fragment uncertainty and local assembly.
2. Merge overlapping windows by contig before issuing indexed BAM/CRAM requests.
3. Deduplicate alignments returned through multiple windows. Retain candidate-to-read
   associations without treating repeated fetches as new support.
4. Use collected reads for clip consensus, local assembly, and alternate-allele
   assessment, then count reference support at final refined coordinates.
5. Bound extra mate/donor-locus requests and reuse a shared cache. Report candidates
   that cannot be resolved within those bounds.

This is a set of local alignment reads, not a second mandatory whole-genome pass.
Record fetch volume and elapsed time: many scattered queries, particularly into
CRAM, can approach a full traversal's cost. An absent index disables this optional
stage with a clear message; it must not trigger an implicit full rescan.

An assembly-only run and a genotype-only run use this same planner. When both are
enabled in a single run, they share the collected reads. If refinement moves a
breakpoint outside the collected context, permit only bounded additional fetches
or leave the affected result unresolved/missing.

## Full-Caller Refinement Evidence

Local insertion assembly begins with existing clip/OEA/junction candidates, not
all reads genome-wide. Try clip consensus and local reference alignment before
graph assembly. Candidate-level read recruitment may include nearby ordinary
reads and unmapped mates, subject to limits on windows, reads, payload bytes,
graph size, and search effort.

Preserve derived contigs, their anchor alignments, inserted length/sequence,
microhomology, contributing fragment identities, and unresolved alternatives.
Evaluate donor-locus mapping, TE consensus matches, repeat class, polyA, and
target-site duplication only as optional refinements. These features must not be
required to extract or cluster ordinary clips.

Hidden-split (`hsr`) rescue is a separate experiment for repeat-rich failures.
Start with reads already fetched near candidates. If broader discovery needs
mismatch-heavy evidence outside those windows, explicitly add that extraction
and measure its storage, runtime, recall, and any new source-alignment scan.
Do not silently add it to the default collector.

## Cohort And Somatic Follow-Up

For tumor/normal and cohort work, retain sample identity and extraction parameters.
Keep subthreshold typed evidence when persistence is enabled; discovery filtering
must not erase the only support available for later candidate propagation.

Merge per-sample candidate tables first. Query retained observations at compatible
anchor windows and topology, using insertion sequence/class only when available.
A sketch is a coarse hint, not an allele identity test. Batch remaining targeted
follow-up windows by sample rather than reopening alignments per candidate.

Sparse alt evidence and tiled depth do not contain ordinary reference-spanning
fragments. Reference support requires the shared targeted stage or a separately
specified ordinary-read cache. Likewise, depth alone cannot certify candidate-specific
callability. Support tables must distinguish not measured, measured zero,
uncallable, and truncated evidence.

## Optional Persistent Sidecars

The [SVSIG proposal](binary-format.md) retains detailed layouts for later evidence
reuse. Its role is to reduce repeated extraction and speed interval queries once
those are measured bottlenecks. It does not change calling semantics.

Start by persisting only required families, library models, contig/reference
identity, parameters, and extraction coverage. Add dense depth, assemblies,
cohort support matrices, and second-anchor access independently. There is no
separate raw `be` family: normalized one-sided observations are represented by
clips/OEA and clustered into candidates.

The draft intentionally omits raw clip/unmapped-read sequences, apart from derived
assembly contigs. Such sidecars cannot support sequence rescue or complete
reference counting without BAM/CRAM. Before freezing them, resolve CIGAR-indel
storage and fragment-membership linkage as described in the format document.

Optional source offsets are provenance only. BAM virtual offsets and CRAM access
have different constraints; correctness must work from source identity plus
coordinates without requiring portable byte-level pointers. Metadata hashing
must not introduce an unaccounted extra full scan of the alignment file.

## Access Contract

Ordinary candidate generation, classification, and filtering consume compact
observations/candidates without rereading the source alignments. Output is VCF,
optional debug tables, and a run summary. Persistent evidence, optional depth,
and targeted read collection are explicit capabilities with reported costs.
