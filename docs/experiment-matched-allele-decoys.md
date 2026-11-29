# Matched-size relocated allele decoys (chr19 feasibility)

## Prior art and distinction

`SIZEQ` (documented in `svx-experiments.md`) synthesizes repeat-copy alternatives by
adding or removing repeat units, then scores the chosen allele against the best
neighbor. It tests whether read evidence resolves event size; its alternate lengths are
deliberately different. `localnull` compares allele-support counts with generic nearby
breakpoint-signal piles, and had no effect on the real panel. Graph alternative-size
screens count competing assembled paths without computing a per-fragment likelihood
margin. None of these asks whether reads distinguish the called junction from a
*sequence-distinct, same-type, same-size* allele at a locally shifted breakpoint.

The proposed decoy should be built by moving the junction within the local repeat while
preserving SV type and net length. First discard decoys whose applied alternate sequence
is identical to the target (repeat-equivalent representations). For the target and each
remaining decoy, compare the same read fragments against reference and alternate
haplotypes with the caller's exact per-fragment likelihood, preserving mate grouping.
This would measure placement-specific allele evidence rather than event presence or
repeat-copy count. It is a candidate diagnostic, not a proposed filter: the score must
be calibrated against TP calls before any rule is considered.

## Bounded chr19 feasibility screen

I checked the existing sequential debug windows from the start-diversity screen: 20
selected FPs and 20 selected TPs. The logs include candidate haplotype event coordinates,
lengths, and per-read score vectors. The corresponding tiny BAM windows and VCFs are
under `/tmp/startdiv-screen/`; the verified cached chr19 reference was used only to
compare the resulting deletion sequences. No chr20 data or caller source was used.

The target call was recoverable in 19/20 FP logs and 17/20 TP logs. Among these, the
assembly haplotypes included two same-net-size shifted deletion paths in each class.
Both shifted FP paths produced sequences distinct from their target calls; neither of the
shifted TP paths did after applying the events to the reference. One FP is a clean example:
chr19:50,011,812 DEL 76 has an alternate graph path at 50,011,689 DEL 76 whose deleted
sequence differs, so this is a real allele-placement decoy rather than an equivalent
repeat representation. The other FP path is a same-net-size deletion-plus-insertion
replacement, not a simple relocated deletion, so it does not count as a clean example.

This supports limited feasibility: graph assembly can contain a genuinely different,
nearby same-size allele, and repeat-equivalent shifts can be removed by comparing the
resulting alternate sequences. It does not establish discriminative likelihood. Debug
logs do not retain read names and mate pairing for each score vector; their per-read
vectors cannot be safely recombined into the exact paired-fragment likelihood requested.
The target and alternate paths' `uniquely-best reads` counts are not a substitute for that
comparison. A follow-up needs an isolated diagnostic that carries original fragment IDs,
mate grouping, candidate haplotype sequence, and exact per-fragment score through the
existing placement code; then it can evaluate frozen chr19 FP and TP controls. The
current bounded sample is too small and selected to infer precision gain, and no scoring
threshold or filter is justified.

## Reproduction notes

The screen parsed the 40 selected debug logs and their matching local VCFs, then checked
same-type, exact-net-size path events within 150 bp of the matched call. The 150 bp bound
is inherited from the selected debug locus/event assignment, not a proposed production
threshold. Exact alternate sequence comparison was performed on deletion candidates;
complex replacement paths were flagged separately. All operations were sequential and
limited to the existing 40 small windows. No production code or call output changed.

## Exact scorer diagnostic on the bounded windows

To check whether a systematic generator can extend beyond naturally assembled paths, I
added a temporary `SVX_DECOY_DEBUG`-gated diagnostic in `asm.rs`. For selected deletion
haplotypes only, it enumerated every integer start position for which both breakpoints
remain within their respective local `repeat_extent` spans, preserving the exact deletion
length. It restored all structural edits from the selected haplotype to form that same
haplotype's background, then reapplied every other structural edit and the target deletion
at each shifted position. Candidates were deduplicated by the complete resulting haplotype
sequence, so repeat-equivalent placements were excluded. A candidate was scored only when
reapplying the mapped events exactly reconstructed the selected path; this avoids silently
dropping small-variant background differences. The 150 bp matching condition only scoped
the debug locus to the selected target event, using the pre-existing event assignment
window. This method and its constraints were fixed without using FP/TP group outcomes.

Each generated candidate used the production ungapped read scorer, mismatch costs, MAPQ
mismapping mixture, and diploid pair likelihood. The comparison replaced the called
structural haplotype with a shifted decoy while retaining the selected other haplotype.
Production pair likelihood is additive over individual reads; it does not combine mates into
a joint fragment model. Fragment IDs remain relevant to production support counts, but not
to this likelihood sum. No new call/filter was enabled.

In the same 20 FP and 20 TP selected windows, 5 FP and 2 TP targets yielded one or more
sequence-distinct decoys satisfying the endpoint-repeat condition and exact path
reconstruction. The best-decoy-minus-target margins (target minus decoy, nats) were:

| Group | Target calls with usable decoys | Target-minus-best-decoy margins |
|---|---:|---|
| FP | 5 | 61.3, 74.1, 79.7, 84.3, 92.4 |
| TP-comp | 2 | 34.7, 74.7 |

All measured margins favor the called placement, including the FPs. The ranges overlap,
and the strict endpoint-repeat requirement leaves most selected calls without a decoy.
Thus the generator broadens decoy availability only modestly in this sample and the exact
likelihood does not separate these FPs from TP controls. The caller already has strong
placement evidence for these wrong-truth calls, so this feature does not offer a general
precision remedy. No threshold was selected and no held-out chromosome was used.

Instrumentation was built sequentially (`CARGO_BUILD_JOBS=1`) and run over the 40 tiny
chr19 BAM windows sequentially; each call completed in roughly 0.1 seconds or less. The
largest separately measured local run used 12.8 MiB maximum RSS. `crates/svx/src/asm.rs`
was restored to its original contents afterward; the temporary instrumentation patch is
preserved at `/tmp/matched-allele-decoy-instrumentation.patch` for audit. The release binary
was rebuilt from the restored source. No whole-chromosome run, source feature, or chr20
analysis was done.
