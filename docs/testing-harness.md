# Site Simulation And Iteration Harness

## Purpose

This is the primary development tool for the caller. Given a reference and an SV
or a non-SV, it simulates a 30x heterozygous local sample, aligns the reads on
request with a real aligner, runs the **production evidence extraction and calling
functions**, and reports what happened at each stage. An agent should be able to
change an algorithm, rerun the affected cases, and inspect a failure in seconds.

The harness is development infrastructure, not a separate caller. It measures
discovery, breakpoints, typing, and support accounting on realistic alignments. It
does not establish real-world precision: simulated reads omit most background
variation and have little of the mapping difficulty of real data, so a clean null
result here is necessary but not sufficient.

## Decisions

| Topic | Decision |
|---|---|
| Aligner | `bwa-mem3-rs`, in process, one `align_batch` call per case |
| Alignment timing | On request; no BAM cache in the normal loop |
| Target depth | 30x, relative to the diploid reference baseline |
| Base errors | Uniform substitutions at 1/500 per base, Q27 qualities |
| Background variation | Optional independent heterozygous SNPs and 1–5 bp indels |
| Index scope | One contig, a contig list, each contig in turn, or the whole genome |
| Direct alignment generation | Removed; small hand-written record fixtures remain |

## Cases

A case is one event, or one deliberate absence of an event, in a local context.
Cases come from three sources:

1. **Known sites:** a site ID or deterministic selection rule from a VCF.
2. **Inline events:** an explicit type, position, and length or sequence.
3. **Generated events:** seeded placement of a type and size range within the index
   scope, for rapidly producing many cases without a catalog.

Every event case has a **matching null** with the same context, seed, and profile,
but no SV. With the default zero background-SNP rate both haplotypes equal the
reference. A null can also be requested for any
region. Any call in a null is reported as an extra call.

### Known-Site Rules

Treat the VCF as an allele catalog. Simulate a diploid `0/1` sample for the chosen
alternate allele even if the input sample's genotype differs, and record this
policy. Initially select biallelic DEL and INS sites; require an explicit allele
index for multiallelic records.

Start with explicit REF/ALT alleles and symbolic DEL with a valid END. Respect VCF
anchoring and coordinate conventions when deriving the changed sequence; the anchor
base is not part of the deleted or inserted payload. Symbolic INS requires actual
inserted sequence from a configured INFO field or an explicit sequence mapping;
SVLEN alone is insufficient. Reject REF mismatches, ambiguous sequence policies,
unsupported breakends, or missing insertion payloads with a structured reason. Do
not invent sequence and call it the known allele.

### gnomAD-SV sites

`--sites gnomad.v4.1.sv.sites.chr19.vcf.gz` (or the chr20 or full file) uses
gnomAD-SV records as locations for generated alleles. The records are symbolic
(`REF` is `N`, `ALT` is `<DEL>`, `<DUP>`, `<INS>`, `<INS:ME:ALU>`, ...), so the
harness builds the sequence itself (`crates/sv-harness/src/gnomad.rs`). Only PASS
records are used; genotypes and frequencies are ignored, and each site is
simulated as `0/1`.

| Record | Simulated allele |
|---|---|
| `<DEL>` | delete `[POS, END)` (0-based; `POS` is the anchor) |
| `<DUP>` | tandem duplication: insert a copy of `[POS, END)` at `POS` |
| `<INS:ME:*>` | insert `SVLEN` bases of a repeat copy found in the contig |
| `<INS>` | insert `SVLEN` bases: a reference copy or random bases, by a seeded coin |

`BND`, `CPX`, `INV` and `CNV` are reported as `unsupported_allele` skips; the
load log counts records by type and outcome (usable, not-pass, unsupported,
below the size floor). Non-PASS records are counted but not listed as skips.

**Payload rules.** The payload depends only on the site's ID, the seed and the
reference, so one site's sequence does not change when other sites are selected.
RepeatMasker and family consensus sequences are not available, so a mobile-element
payload is a window of the contig that looks like a high-copy interspersed repeat:
its canonical 12-mers occur at least `max(30, 10 x mean)` times in the contig, it
starts at a repeat edge, at least 60% of it is repeat-like, and it is not low
complexity. It is inserted forward or reverse-complemented by a seeded coin. This
is a real repeat copy of the requested length, but Alu, SVA and L1 are not told
apart beyond length, and there is no poly-A tail. If 20,000 draws find no window,
the site becomes a plain insertion and carries the annotation `mei_fallback`.
Every site records its payload source in `CaseSource::KnownSite::insert`, and its
`type/payload` stratum (`DEL`, `DUP`, `INS:ME:ALU/mei_copy`, `INS/ref_copy`,
`INS/random`, ...) appears under "recall by sequence context".

**Selection.** `--cases N` is stratified by type and size bin. For symbolic
catalogs (`--allocation auto`) every stratum first gets two picks, then picks
follow the catalog's populations (D'Hondt), so the panel is mostly deletions as
gnomAD is, while rare types stay visible. `--allocation balanced` gives every
stratum the same number. A larger `--cases` extends a smaller selection. Choose
`--cases` at least twice the number of strata (about 25), or the first strata in
order take all the picks. `--classes DUP,INS:ME:ALU` restricts types. Use
`--sizes 50-50000` for a panel: larger events need contexts of hundreds of kb.

**Scope.** The full catalog (about 1.7 GB, all chromosomes) loads in one pass
filtered to the scope's contigs, so `--contigs chr19` selects from it directly.
Running every chromosome needs a whole-genome index. `--export-batches` works as
for other sites. Read names are opaque tags, so neither the site ID nor its type
reaches the caller. Simulated payloads remain synthetic: a gnomAD site says
where an SV occurs, not what the inserted sequence is.

### Generated Insertion Payloads

Inline and generated insertions take an explicit sequence, a copy of a reference
interval, or seeded random sequence. Record which one was used and mark the event
synthetic. These sources behave differently: random sequence has no mapping target,
while a reference copy can produce split or supplementary alignments to its donor.

Later add tandem duplication, inversion, BND pairs, and compound or nearby alleles
with explicit sequence and topology construction. Unsupported cases are reported
skips, never passes.

## Simulation

1. Resolve the event against the FASTA and validate its sequence and lengths.
2. Fetch enough flanking context for read length, the fragment-size tail, and
   breakpoint uncertainty. Expand context for a deletion's span. Bound allocation;
   report an unsupported large case rather than truncating the allele.
3. Build reference and alternate haplotypes and an independent haplotype-to-reference
   coordinate map.
4. Sample fragments with equal per-base intensity on the two haplotypes, so that
   30x gives about 15x from each haplotype in unchanged flanks. Different haplotype
   lengths need not yield equal fragment counts. Do not force exactly half of the
   fragments at a breakpoint to be alternate.
5. Sample both read ends using the profile's orientation, then apply base errors.

The default profile is 2x150 bp FR pairs at 30x, with a fragment-size distribution
that has realistic tails. A single fixed TLEN cannot exercise PE boundary behavior.
A 10 kb context at 30x is about 1,000 pairs.

### Optional background SNPs

`--background-snp-rate` selects a per-reference-base probability of an independent
biallelic heterozygous SNP; its default is zero. Sites, alternate bases and phase use
separate, dedicated deterministic streams. The matching event and null share a key,
context and seed, so both have the same phased SNPs in shared reference sequence;
the event payload overrides positions replaced by the SV. Increasing the rate keeps
lower-rate SNPs and their phase unchanged. Fragment placement, sequencing error
draws, SV origin labels, and informative-fragment rules are unchanged. The setting
is saved in reports and replay manifests; older profiles deserialize to zero. An
external caller must use BAMs exported from the same profile and alignment run.

This per-case model lacks linkage, ancestry, complex variation and shared
whole-genome haplotypes; it is a controlled stress test, not a real sample model.

### Optional background indels

`--background-indel-rate` adds independently phased heterozygous 1–5 bp indels
(default zero). Lengths are uniform, with equal insertion/deletion probability;
insertion bases are random. Sites and alleles use dedicated seeded streams.
Event/null pairs share the same edits. Indels overlapping the target reference
footprint or its breakpoint are omitted in both, avoiding ambiguous composition;
indels elsewhere in the flanks are allowed. Edits touching a target boundary
are also omitted. This does not test indels inside an SV payload.

A piecewise haplotype-to-reference origin map tracks reference segments and
inserted bases. Target footprints shift with upstream edits; background junctions
never count as target-SV junction support. At zero rate the original simulation
path remains unchanged. At nonzero rate haplotype length and sampled fragment
positions can change. This is a controlled stress model, not an empirical indel
spectrum or sequencing-indel model.

### Base Errors

Apply independent uniform substitutions at 1/500 per base, separately to each read
of a pair, so overlapping mates can disagree. Every base gets quality Q27, which
corresponds to that error rate. There are no sequencing indels or cycle-dependent
errors yet. The rate is a profile setting; `0` remains available for debugging.

### Randomness

Derive each case's RNG from `hash(case identity, seed)`, never from a shared stream,
so adding or removing a case cannot change another. Use separate substreams for
fragment placement and base errors, so changing the error rate compares the same
fragments.

### Provenance

QNAMEs are opaque, unique IDs. Fragment origin (haplotype, position, whether it is
informative for the event) lives in a side table owned by the harness and keyed by
QNAME. Production code therefore has no route to truth through read names.

## Alignment

`bwa-mem3-rs` lives in a **harness-only crate**. The caller library and shipped
binary must not depend on it, so caller rebuilds do not recompile its vendored C++.
Pin its version, and record the crate version and alignment options in every case.

Align each case with one single-threaded `align_batch` call, in sampling order, and
parallelize across cases. bwa-mem3 breaks ties using read ordinals, so one batch per
case keeps a case's alignments independent of the rest of the panel and of worker
count.

### Insert-Size Model

Never let `align_batch` estimate the model from a case: about 1,000 pairs is small,
the count varies by case, and an SV can skew it. Instead, once per index and profile:

1. Simulate a null pilot from random locations within the index scope.
2. Run `estimate_pestat` on it and keep the result with the index.
3. Pass that model as `pestat_in` for every case.

The aligner's model is separate from the library model given to the caller. Record
both as supplied values. Test the caller's in-stream bootstrap separately.

### Preparing Records For The Caller

The crate returns packed BAM records in pair order. The harness then:

- coordinate-sorts them and builds a header matching the index scope
- adds the read-group information the caller's library mapping requires
- keeps the mate tags, or strips them as a profile setting

The crate emits `NM`, `MD`, `AS`, `XS`, `HN`, `MC`, and `MQ` on every record, and `SA`
on split reads, but no `RG` unless configured. The default profile keeps `MQ` and
`MC`, and the caller should use them: they give a mate's MAPQ and alignment without
reconciling records. A test confirms they match the mate's actual record.
`--mate-tags absent` strips them, to test BAMs that lack them. `sv-caller call` rejects
such BAMs (see [Input requirements](index.md#input-requirements)), but the harness calls
the library directly and skips that check, so this mode still measures what the tags
are worth.

Decode these records with the same code that reads real files. Include a small test
that writes a real BAM and confirms that the file path gives the same calls.

## Index Scope

Scope selects which contigs the aligner can see:

```text
--contigs chr19              one contig (default for fast iteration)
--contigs chr19,chr22        a list, required for interchromosomal cases
--contigs each               each contig in turn, one index in memory at a time
--contigs all                the whole genome
```

Rules:

- A scope contains **whole contigs** with unchanged names, so VCF coordinates need
  no translation.
- Each scope has its own FASTA and index. Include the contigs and a hash in the
  filename, such as `GRCh38.chr19.<hash>.fa`. The hash covers the source `.fai`, the
  FASTA's size, and the contig list, not its bases, which would cost seconds on every
  start for a whole genome. Shared-memory segments are keyed by basename, so two
  different `chr19.fa` files would otherwise collide.
- The caller receives the scope's FASTA as its reference.
- The crate cannot build indexes. `bwa-mem3 index` is an explicit setup step, and
  a missing index is a clear error with the command to run.
- A case outside the scope is a skip with a reason, including a BND whose partner
  contig is not in the scope.
- Before loading, compare the index size with available memory, and report a
  shortfall rather than risking the machine running out of memory.

### What Scope Changes

A contig-limited index gives different alignments from a whole-genome index:

- Reads with paralogs on other contigs look uniquely mapped, which inflates MAPQ
  and makes false-positive rates optimistic.
- An insertion's donor copy may be absent, so split reads become clips or unmapped
  mates, and the evidence mix shifts.
- Interchromosomal events cannot be tested on a single contig.
- Individual contigs are not representative; chr19, for example, is unusually rich
  in Alus and genes.

So scope is part of a case's identity. Never mix scopes in one aggregate, and label
every report with its scope. `each` reports per-contig results, and its total is
still labeled as contig-limited rather than whole-genome. Periodically run the same
panel against the whole genome to measure the difference.

### Keeping The Index Available

Each caller rebuild ends the process, so an index held only in that process does not
survive the edit loop. In order of preference:

1. Reload per run. This is likely fast enough for one contig once its files are in
   the page cache.
2. Stage the index in shared memory, which `BwaIndex::load` attaches to automatically.
3. Build a long-lived alignment service only if measurements justify it.

Report index load time separately from case time.

## Production API Boundary

Extraction and calling are library functions, conceptually:

```text
extract_evidence(alignment_records, reference, extraction_config,
                 optional_library_models) -> observations + diagnostics
call_from_evidence(observations, reference, calling_config) -> calls + diagnostics
run_case(aligner, case, profile, seed) -> case_result
```

The CLI uses the same functions. A supplied library model lets a small case exercise
size-discordance without thousands of calibration pairs; record that it was supplied.

The caller receives alignments, reference, configuration, and optional library
parameters. It does **not** receive the expected breakpoint, SV type, ALT allele,
expected evidence, or a truth-seeded candidate. The harness may restrict the input
to a broad simulated region; production code must still discover the event inside
it. Keep truth interpretation, simulation, and evaluation independent of extraction
and calling, with no shared coordinate-conversion code.

## Evaluation

Return structured results suitable for a script or agent:

- resolved event, requested genotype, source, scope, profile, and seed
- matched truth, missed truth, extra calls, unresolved candidates, and skip reasons
- breakpoint error, type and length agreement, and sequence agreement when applicable
- unique-fragment counts, and time by phase: simulate, align, prepare, extract, call,
  evaluate

### Attributing Each Miss

Real alignment adds a new way to lose evidence, so the report must separate aligner
behavior from caller behavior. Using the side table, track informative fragments
through each stage, and label a miss with the **first stage that lost it**:

```text
simulated -> aligned near origin -> observation emitted -> in the candidate
          -> typed correctly -> passed filters -> matched truth
```

Also report evidence from fragments that cannot support the event: observations from
reference-haplotype fragments, and any observation in a null. A case with no
informative fragments is reported as uninformative, never as a pass or a miss.

### Matching

Use explicit configurable matching rules. Precise DEL/INS cases can require exact
canonical breakpoints and lengths; microhomology and imprecise PE cases need declared
tolerances or allele-equivalent sequence comparison. Match calls to truth one-to-one,
so duplicate calls cannot all count as true positives. Compare inserted sequence when
available. Score extra calls anywhere in the evaluated context, with a declared
exclusion at simulation edges. Distinguish context-boundary truncation from caller
failure.

### Exact Fixtures And Sweeps

Do not require every stochastic case to produce a call. Exact count assertions belong
to informative seeded fixtures; recall curves come from sweeps across seeds, depths,
and sizes. The initial caller's missing GT is expected, not a heterozygous-genotype
failure.

## Agent Iteration Loop

Provide one command, with names provisional:

```text
sv-harness run --reference GRCh38.fa --contigs chr19 --sites known.vcf \
    --site-id example --seed 7 --depth 30 --out case-dir
sv-harness run --reference GRCh38.fa --contigs chr19 \
    --event DEL:chr19:1000000:500 --seed 7 --out case-dir
sv-harness run --reference GRCh38.fa --contigs chr19 \
    --generate DEL,INS --sizes 50-5000 --cases 100 --seed 7 --out panel-dir
```

Each run prints its phase, cases completed, and elapsed time as it goes, then one
screen of results: counts by type and size, misses by stage, and extra calls in
events and nulls. It writes JSON and exits nonzero when an asserted case fails.

The loop is: reproduce a case, inspect its evidence and candidates, change the
production function, rerun the case and its null, then run a small fixed panel.
Broaden to more seeds, sizes, and scopes only when the change warrants it. Keep
representative failures as regression cases, and compare changes on the same saved
profiles and seeds.

Failing cases save their result JSON, exact command and profile, BAM, side table,
calls VCF, and evidence and candidate tables. Replay in two ways: from the saved BAM,
which needs no aligner or index, and from the seed, which regenerates the BAM. An
aligner upgrade can change regenerated alignments, which is why the BAM is saved.

## Fixtures Without The Aligner

An aligner cannot be relied on to produce an exact record, such as a 49 versus 50 bp
CIGAR operation. Keep small hand-written alignment records for those boundaries, as
listed in [extraction-rules.md](extraction-rules.md), plus hand-checked coordinate
fixtures for 1-based VCF anchors, reverse strands, and contig edges. They run with no
index, and they catch convention mistakes shared by the simulator and caller.

## Implementation

The harness is the `sv-harness` library in `crates/sv-harness`, with a thin CLI. The
production caller implements its `Caller` trait; `Harness::materialize` gives a
caller's own tests exactly the input it would receive.

### Setup

The crate cannot build indexes, so the `bwa-mem3` CLI is a setup dependency. Build it
at the version the crate vendors. It needs `libomp-dev`, and clang 18 requires
`ALLOW_UNSUPPORTED_COMPILER=1`. Point `BWA_MEM3_BIN` at it, then:

```text
export CXX=clang++-18 CC=clang-18
cargo build -p sv-harness
sv-harness setup --reference ref.fa --contigs chr19
```

Known sites come from the GIAB HG002 v5.0q GRCh38 `stvar` VCF and its benchmark BED.
It holds 6.2M mostly small records, so extract the SVs once to keep loading fast:

```text
bcftools view -i 'abs(strlen(ALT)-strlen(REF))>=50' -Oz -o stvar.ge50.vcf.gz stvar.vcf.gz
```

### Measured On chr19

Measured on an 8-thread laptop with HG002 sites in benchmark regions, at seed 7.

| Measure | Result |
|---|---|
| Build the chr19 index | 6.5 s, 250 MB on disk |
| One case, from process start | 0.65 s, 230 MB (index 0.33 s, pilot 0.25 s) |
| 988 events plus 988 nulls | about 35 s, 580 MB |
| Oracle calibration | 988 of 988 matched; no extra calls in events or nulls |
| Null caller calibration | 0 of 988 matched |
| CIGAR-only caller (`naive-cigar`) | 11 of 988 matched, all DEL 50-99 bp |

Current caller results are in [experiments.md](experiments.md).

Long CIGAR operations are rare: at most 2.2% of informative fragments in any DEL size
bin, and none for INS. The first caller slice therefore uses clip, split, and
discordant-pair evidence alongside CIGAR indels.

In 216 of the 988 events, fewer than 2 informative fragments show any signal at the
harness's diagnostic thresholds. Of those, 193 are in tandem repeats, which is 27.5%
of tandem-repeat events against 8% of the others.

## Build Order

1. Done: VCF and FASTA event resolution, with hand-checked DEL and INS fixtures.
2. Done: scope FASTA and index handling, `bwa-mem3-rs` integration, and the
   insert-size pilot.
3. Done: fragment sampling, base errors, side table, and record preparation.
4. Done: evaluation and miss attribution, checked with a null caller that emits
   nothing and an oracle that emits the truth.
5. Done: inline and generated cases, matching nulls, and failure replay.
6. Next: the first production caller slice, run through all of the above.
7. Added evidence profiles and SV topologies, and whole-genome comparison runs.

## Deferred

Add these when a measured need appears, not before:

- background SNPs and small indels
- sequencing indels and empirical error profiles
- duplicate, QC-fail, and adapter artifacts
- a persistent BAM cache or alignment service
- germline, somatic, and cohort profiles and metrics

Keep the harness small. Its priority is fast, truthful feedback on the same functions
that process real alignments, not a general read simulator or a workflow engine.

### Initial background-SNP stress result

With the current caller's default settings, seed 7, 30x 2x150 reads, and the
chr19 240-event 20–49 bp panel, `--background-snp-rate 0.001` produced 204
resolved primary matches (198 exact, three equivalent and three tolerance), 26
non-edge extras, 0/240 null windows with calls, and one excluded edge/outside
call. The earlier zero-background panel has 211 resolved matches, 17 extras,
0/240 null windows with calls, and one excluded edge/outside call. These are
separate simulated read inputs, and the aligner's estimated insert model also
changes slightly; a strict same-panel recall comparison correctly rejects their
different profiles. The result is a stress indication, not a caller improvement
or a genome-wide error estimate.

The stress report is under `.sv-harness/reports/recovered-round2-small/chr19/`
in `background-snp-001`. It records harness SHA256
`87e216346d6f91282247f97425dbf281db70511d2bc14e3d9437193521b04b4d`, the SNP
rate, and caller settings; the frozen experimental binary also contains an
unrelated disabled-by-default loop-rejection option. No chr20 tuning or
background-variation generalization is implied.

Manta 1.6.0, run with a 20 bp scoring minimum on the same exported alignments,
has 160 resolved matches (157 exact and three tolerance), four non-edge extras,
and 0/240 null calls. Thus its scored precision is 97.56%, versus 88.70% for
the caller; the caller retains 155/160 Manta primary matches with length.
The reports pass the harness same-panel check. The Manta batch runner verified
the input BAM hashes and its output signatures; the export manifest SHA256 is
`45307d18f806686719918faf0db34ecef85a419586b9e0c48d4b154b020588d5`.
The caller and Manta report hashes are
`69f0f594ba83de5bf73071daf2919d65ae4d375d663c829d83ab99fecb0c7c02` and
`b4f9e861e674411fe253237f4ff89d817a0d848f40f99de9a65df7f7ba66bb52`.
The Manta export and report are under `.sv-harness/manta-small-snp/chr19` and
`.sv-harness/reports/recovered-round2-small/chr19/background-snp-001-manta`.
These are chr19 development simulations only; there is no held-out or real-genome
claim for this background model.
