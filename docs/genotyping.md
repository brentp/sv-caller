# Support, Filtering, Genotyping, And Validation

## Diploid Model

[`genotype.rs`](../crates/sv-caller/src/genotype.rs) now chooses among a locus's alleles and writes `GT`, `GQ`,
`QUAL` and `ALLELE_GQ` for those it scores. These values are not calibrated. Alleles that were never scored,
including insertions of unknown sequence, keep `GT=./.`. See [experiments.md](experiments.md).

## Initial Discovery Output

The first caller in [caller-design.md](caller-design.md) reports fragment support,
explicit filters, uncertainty, and missing genotypes. It does not require a
likelihood model, depth normalization, a learned call score, or cohort priors.
Filtering and output operate on the same candidates as clustering/classification.

Initially report total unique alternate fragments (`DV`) and source-specific
fragment counts. Retain supporting membership until merges finish. Leave `GT=./.`;
`DR`, `GQ`, allele fraction, and calibrated `QUAL` are missing until implemented
and validated. Missing reference support is not `DR=0`; absent alt support is
not `0/0`. A discovery VCF is the first useful output, rather than an implicitly
fully genotyped callset.

The [site simulation harness](testing-harness.md) drives rapid extraction/calling
iteration from heterozygous known sites, with fixed seed/library parameters and
reference-only controls. Simulated heterozygosity does not require genotype
inference in the first caller. Test that separately when genotyping is added.

## Fragment Accounting

Count each fragment once per candidate, using library + QNAME identity. CIGAR
indels, splits, clips, discordant pairs, both mates, and assembly-linked reads can
be different observations from the same molecule. Source counts overlap; DV is
the union of compatible supporting fragment identities, not their sum.

Alt evidence must distinguish the candidate from the reference or competing
alleles. If coarse evidence is compatible with several incompatible nearby
candidates, exclude it from exclusive allele counts or label it ambiguous.
An assembled contig is derived evidence, not an extra independent molecule.
Preserve linkage to its contributing fragments. A table containing only per-family
counts cannot safely reconstruct that union after candidate merges.

## Simple Filters Before Quality Models

Begin with a small transparent set of evaluated filters:

- `LowSupport`: initially fewer than two unique eligible alt fragments
- `LowMapQ`: required anchor quality missing or below the implemented rule
- `ReadPosBias`: support restricted to suspicious identical read-start/end patterns
- `Ambiguous`: incompatible allele assignment, topology, or insufficient resolution
- `ExcludedRegion`: the configured exclusion policy applies
- `IncompleteEvidence`: a resource/fetch cap or missing context prevented required work

Keep single-fragment observations and unresolved candidates in the debug report;
call filtering does not erase them from extraction or optional persistent evidence.
A lone precise observation is useful for debugging or rescue, but is not promoted
automatically to PASS. PE-only calls need stronger evaluated artifact checks than
exact sequence-supported junctions. Low-complexity clip piles alone cannot pass
as resolved insertions.

Additional filters such as `LowCallability`, `RepeatAmbiguous`, `StrandBias`,
`PanelArtifact`, `NormalSupport`, and `ComplexUnresolved` are enabled only with the
relevant evidence/model. Do not require both strands or multiple libraries when
the biology/library layout cannot provide them. Record which filters ran and
which annotations were unavailable. Missing optional repeat/depth data is not
itself a failure of an otherwise supported junction.

Keep filtered calls available for benchmark threshold evaluation. Avoid several
independent class-confidence, quality-tranche, and genotype-scoring systems at
first. A validated call-quality model may later combine fragment count, best
source, mapping/sequence quality, topology, artifact patterns, dosage, and context.
Keep QUAL separate from genotype confidence; leave it missing before calibration.

## Optional Reference Support And Callability

Accurate reference counts require ordinary alignments at the candidate, which
sparse alt evidence and depth tiles do not contain. Use the shared indexed fetch
stage in [signal-extraction.md](signal-extraction.md), or a later explicitly
specified ordinary-read cache. Assembly/refinement and genotyping share fetched
reads. Count support at the final refined breakpoints.

For each fragment assign alt, ref, ambiguous, or uninformative under a
candidate-specific rule. A fragment must not count as both alt and ref for the
same candidate. Require adequate matched flanks and distinguish reference from
alternate allele compatibility; mapping across one coarse candidate window is
not sufficient by itself.

| Class | Candidate-specific reference evidence |
|---|---|
| DEL | Clean reads crossing a reference breakpoint with sufficient retained/deleted-side sequence, or pairs whose placement/span favors the reference allele over the deletion |
| INS | A read truly crossing the insertion anchor with matched reference flanks and no alternate payload; a pair only if its span distinguishes the alleles |
| DUP/INV | Reads/pairs supporting the relevant reference adjacency and incompatible with the alternate topology |
| BND | Each source reference adjacency assessed conservatively; do not apply an untested generic diploid model to every BND |

Pairs need not span an entire large deletion to carry reference information, but
simply being nearby/proper is not enough. Similarly, a pair spanning a small INS
anchor may accommodate both alleles and be uninformative. Do not use all nearby
proper pairs as DR.

Track candidate-specific callable, low-depth, low-MAPQ, masked/repeat-ambiguous,
incomplete-context, and not-measured states. Coverage and mappability inform these
states but cannot alone prove the presence of reference-supporting molecules.
Use missing GT when evidence or a class-specific model is inadequate. A missing
cohort support row is unknown, not a measured absence or a reference genotype.

## Germline Likelihood Extension

Start with validated simple DEL/INS classes and conservative informative-fragment
counts:

```text
A = unique informative alternate fragments
R = unique informative reference fragments
```

Use a binomial with explicit error/overdispersion handling or beta-binomial
likelihood for A out of A+R. A practical genotype set is 0/0, 0/1, 1/1, and missing;
expected alternate fractions are near 0, 0.5, and 1 with a documented error floor.
Mapping bias, fragment selection, and allele length can move these expectations;
validate calibration instead of assuming every SV behaves like a small SNP.

Assign a fragment once. Initially let quality control determine count eligibility.
If class-specific likelihoods or weights are later introduced, model dependence
between PE/SR/assembly observations of the same fragment; do not sum independent
likelihood terms for duplicated molecular evidence. Do not label weighted scores
as integer molecule counts.

Emit GQ only from a tested likelihood/posterior convention and validated no-call
thresholds. PL or posterior fields, if provided, need defined priors and ploidy.
For non-diploid contigs or unsupported complex/BND alleles, retain missing genotype
until the appropriate ploidy/topology model exists. VAF derived from informative
A/(A+R) needs its denominator and limitations documented; it is not necessarily
the true biological allele fraction.

## Optional Dosage Likelihood

For deletion/duplication/CNV genotypes, add depth only after optional tile
extraction, normalization, and noise modeling exist. Use effective bin lengths,
GC/mappability context, size-dependent variance, and matched depth conventions.
Avoid treating dosage and fragment counts as independent without evaluating
calibration. Depth is weak evidence for insertions, balanced inversions, and
most BNDs. Missing depth is not neutral depth.

Begin by annotating breakpoint candidates with compatible gain/loss. Validate
copy-number states separately, then add depth-only calls and extended copy-number
genotypes if worthwhile. Depth segmentation is not required for the initial caller
or for every breakpoint genotype.

## Somatic And Mosaic Extension

Use support/allele fraction and artifact evidence as primary outputs rather than
forcing diploid GT. Preserve low-count typed observations at extraction time.
After merging candidates across tumor and normal, batch common follow-up windows
per sample and count alt/ref/ambiguous fragments separately.

A later beta-binomial or likelihood-ratio model can assess support against local
background, matched-normal evidence, and a panel-of-normals prior. Compatible
normal evidence is not automatically an artifact: distinguish germline variation,
normal contamination, and recurrent mapping noise. Estimate confidence with
coverage/callability and explicit denominator semantics. Do not claim low-VAF
performance from a germline benchmark or direct synthetic alignments alone.

Optional states such as absent, low support, present, or subclonal must retain
unknown/uncallable states. Prior/cohort support can prioritize testing but cannot
supply per-sample molecules. Tumor-normal-specific filters are unavailable in a
single-sample run unless their inputs are actually supplied.

## Reference And Annotation Inputs

Record reference identity, contig dictionary, decoy/alternate-contig policy,
software/configuration, and source identity. Reuse trusted supplied metadata;
avoid adding a full source-file checksum scan to ordinary calling. Validate
FASTA/VCF/BAM compatibility in the harness and caller.

Repeat, TE, mappability, segmental-duplication, and blacklist tracks are optional
initially. Add candidate annotation before requiring genome-wide annotation of
every observation. When used, record track build/version and account for read
length and aligner settings where relevant. Do not silently treat absent tracks
as evidence of unique sequence.

For depth/CNV, compute GC/reference-bin annotations once per reference/bin scheme,
use one evaluated robust normalization method first, and save parameters so
results are reproducible. For TE refinement, add a configured consensus library
and test polyA/target-site-duplication/donor evidence. Exclude-region policies must
be explicit and distinguish skipped extraction from measured zero evidence.

## Validation And Iteration

Start validation with the first VCF, not after assembly/cohort infrastructure.
Use three complementary levels:

1. Hand-checked fixtures for coordinates, orientation, flags, fragment identity,
   spill boundaries, and VCF representation.
2. The [site harness](testing-harness.md): heterozygous cases aligned on request,
   reference-only controls, fixed-seed panels, and whole-genome-index comparisons.
3. Real HG002 or other truth-set-compatible data in declared benchmark regions.

Record reference/truth-set identity, confident regions, evaluation tool/options,
and supported classes. HG002 DEL/INS truth does not validate BND, somatic, or CNV
accuracy. For classes lacking adequate truth, supplement with curated/synthetic
cases and state that limitation. Use sequence-aware matching where possible and
do not tune on the same sites used to report final performance.

Initial metrics:

- precision, recall, duplicate/extra calls, and breakpoint error by DEL/INS size
- unresolved one-sided and filtered candidate counts/reasons
- elapsed time, peak memory, temporary disk, alignment scans and records decoded
- targeted windows/bases/records and time whenever follow-up is enabled

Useful size bins are 50-100 bp, 100-500 bp, 500 bp-1 kb, 1-10 kb, and >10 kb.
Add repeat-context strata when annotations exist. Compare features on/off on the
same inputs/seeds; report failures and skips as well as successes. Choose new
features from measured errors and cost, not maximum implementation breadth.

For full-caller extensions, add:

- insertion-sequence recovery and repeat/TE-specific accuracy
- genotype concordance, GQ calibration, and no-call rate in callable/uncallable loci
- DUP/INV/BND and depth-only CNV evaluations with suitable truth
- cohort rescue gain, incorrect merges, false reference calls, and query/storage cost
- somatic dilution/VAF sweeps, matched-normal false positives, and low-support recall

Comparison candidates include Manta/DELLY/GRIDSS/LUMPY-style short-read workflows
and insertion/repeat-specific tools where appropriate. Pin versions and settings
when actually benchmarking. No single comparator or direct-alignment simulator
establishes performance for every class/context.

The final full-caller output may include refined class, support, genotype or
somatic state, confidence, filters, callability, and explanatory annotations.
Only implemented and validated fields are present in each stage of development.
