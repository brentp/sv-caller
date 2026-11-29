# Audit for a new chr19 precision correction mechanism

## Prior work reviewed

The chr19 false-call investigations already cover the most obvious repeat-allele
corrections:

- `experiment-fp-representation.md` tests canonical VCF normalization (109/209 records
  changed representation, no score changes) and a sequence-composed deletion pair that
  restores one GIAB DEL237 allele. The latter is an isolated post hoc correction, not a
  general merge rule.
- `experiment-repeat-composition-guard.md` tests a repeat-motif and shared-extent guard;
  it rejects the one motivating pair and leaves chr19/chr20 calls unchanged.
- `svx-experiments.md` records the rejected SIZEQ repeat-neighbor likelihood filter,
  repeat-size/read-span studies, candidate generation, and graph path alternatives.
- `experiment-complex-path-junction-support.md` compares constituent-junction evidence
  on selected paths and finds that false focal alleles can still be supported at both
  ends.
- `experiment-multisnp-repeat-phase.md`, `experiment-mate-allele-conflict.md`, and
  `experiment-copybridge.md` test phase/path evidence; the available real-data signals
  are weak or too sparse.
- `experiment-graphstab.md`, `experiment-multik.md`, and
  `experiment-fixed-graph-fragment-resampling.md` test graph stability and fragment
  resampling. Systematic repeat errors can persist across those perturbations.

## Bounded chr19 comparison

I compared cached baseline chr19 FP paths with GIAB truth at several representative
repeat loci and checked the same path features against true call controls. I parsed each
`locus` block separately and retained only a block spanning the target event before
reading its haplotypes and best pair; windows without such a block were unavailable. The
cached concise logs each contain at most one block, so explicit scoping confirms that no
haplotype IDs are pooled across loci. The source was not modified; the logs are from
sequential, indexed 10 kb chr19 windows and the cached mergedseed binary.

| Record | Truth comparison | Path observation | Correction evidence |
|---|---|---|---|
| FP chr19:410,763 DEL296 | Nearby GIAB DEL37 in a 37 bp-period array | Selected paths contain DEL296 with smaller neighboring deletions; other graph paths offer different repeat copy counts | The fragment-span and SIZEQ studies found no independent read evidence to choose a replacement copy count. |
| FP chr19:4,511,363 DEL396 | Nearby GIAB DEL99 and INS99/INS198 | Alternate graph paths include a second DEL396 or DEL792; reported candidate size is a repeat-length alternative | The prior multi-SNP signal depended on SVX likelihood assignment and was absent with independent geometry assignment. No corrected allele is supported. |
| FP chr19:30,462,795 DEL157 and :30,462,987 DEL80 | One GIAB DEL237 at :30,462,830 | Both deletions are present on one selected hap; composing their observed edits gives a matching DEL237 | This is the already reported one-locus correction. The later motif guard rejects it, and wider composition work did not establish a general rule. |
| TP control chr19:2,713,556 DEL748 | Strict GIAB match | The true call's selected carrier path also contains an additional structural edit (the whole path is DEL1100) | This is a counterexample to treating extra path events as evidence that the focal call should be removed or resized. |

These examples have different failure shapes: overexpanded repeat copies, a wrong
repeat-allele representation beside smaller truth events, and one fragmented allele whose
components combine into a true call. A nearby truth event or alternate repeat path does
not by itself identify the correct alternate sequence.

## New correction hypothesis tested: overlapping edit spans

I tested one distinct structural explanation: perhaps the focal wrong allele is generated
by overlapping deletion edits on the selected haplotype, so summing or reporting both
components double counts the shared reference interval. A natural correction would be to
derive one replacement allele from the composite path sequence rather than veto the call.
This is distinct from the already tested adjacent, non-overlapping DEL157+DEL80
composition at 30.46 Mb.

Using the target-containing locus block and the existing same-type, within-150-bp,
size-ratio-at-least-0.75 event assignment, I checked all selected target carrier paths
available in the 20 chr19 strict FPs and 189 `tp-comp` controls. The target event was
represented in a selected pair for 12/20 FPs and 107/189 controls. **No target carrier
path had two SV-sized edits with overlapping reference spans**: 0/12 FP paths and 0/107
TP-comp paths. The proposed double-counting correction therefore has no observed target
case to repair.

## Decision

I found no defensible new cohort-level correction mechanism in these chr19 cases. The
known DEL237 composition remains an isolated supported repair; other sampled false
alleles lack an evidence-based replacement, and true controls can also have extra path
edits. I did not try additional thresholds, rebench a transformed callset, or inspect
chr20 cases. No caller change is recommended.

The overlap scan and parsed rows are under `/tmp/target-locus-overlap-chr19`; the
per-call input logs are under `/tmp/hap-complexity-chr19-calls`. The scan was sequential,
read-only, and bounded to one cached chr19 window at a time.
