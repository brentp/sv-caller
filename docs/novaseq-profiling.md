# NovaSeq profiling and exact correction optimization

2026-11-07: input files are now under
`/media/brentp/transcend/workspace/hg002-30x`. Working artifacts are in
`.sv-harness/novaseq`; see `novaseq-next-evaluation.md` for pilot preparation.

After the user enabled profiling, `perf record -F 99 --call-graph dwarf`
captured 1,489 samples over 15 seconds from the deletion-reduction experiment.
Inclusive cycle shares were assembly 95.47%, `locus_paths` 55.46%, path search
26.26%, and `correct_assembly_reads` 19.47%. These overlap and must not be added.
This is one sample interval during assembly, not a whole-run profile.

Correction searched every singleton 31-mer's substitutions even at bases
protected by a word seen on two fragments. Protected bases can never receive
the resulting edits. Establishing all protected bases before searching edits
lets those searches be skipped exactly, keeping the original word support,
correction votes at unprotected bases, and all read/scoring inputs unchanged.

A cached 80-BAM panel (40 gnomAD chr19 events, 1–5 kb, paired nulls, seed 7,
background SNP rate 0.001, median 380/sigma 164.5686, one caller worker) measured:

| Binary | Wall seconds | Child CPU seconds | VCFs |
|---|---:|---:|---|
| Deletion-reduction experiment before optimization | 92.51 | 92.20 | 80 |
| Same experiment with correction optimization | 72.74 | 72.64 | All 80 byte-identical |

This is a 21.2% CPU reduction and 21.4% wall reduction on that panel, not a
whole-genome runtime claim. The 197-test caller library suite passes.
Both binaries include the same experimental long-deletion reduction; this
comparison isolates the correction optimization. It establishes unchanged
panel calls, not a recall improvement. Matched events remain 37/40, resolved
matches 34/40, event extras 2, null extras 0; scored harness precision is 94.87%.

On the separate real-data chr19 500 kb scored core, the completed original
baseline and broad long-gap experiment both have TP=0, FP=2, FN=33 (0% recall,
0% precision), whereas Manta has TP=1, FP=0, FN=32 (3.03% recall, 100% precision).
There is one Manta-only original truth event. This small screen is not a
chromosome estimate, and these real results do not evaluate the correction
optimization. The original baseline's repeat-expansion output is byte-identical
to its default output. Unresolved insertion calls require a separate inventory.
