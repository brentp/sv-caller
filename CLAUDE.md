# sv-caller

A single-sample short-read SV caller, developed by hill-climbing against the harness
in `crates/sv-harness`. Start with `docs/index.md`; `docs/testing-harness.md` covers
the harness and `docs/experiments.md` records what has been tried.

## Hill-climbing rules

The goal is a caller that works on genomes it has never seen. A score on the test
panel only matters as evidence of that.

**Never write anything specific to a test SV or a specific genomic region.** This
applies to code, configuration, defaults, filters, and thresholds. In particular:

- Do not branch on, list, or exclude specific coordinates, contigs, site IDs, or
  read names, or anything else that identifies a test case.
- Do not choose a threshold or rule because it flips particular cases. A change needs
  a reason that holds for SVs in general. Inspecting individual failures is how to
  find a *class* of problem, and the fix must address the class.
- Do not read truth, side tables, or case IDs from production code, or pass them to
  it. The `Caller` trait exists to prevent this; do not work around it.
- Do not remove, relabel, or exclude hard cases from a panel to improve its score, or
  loosen the match rules or informative-fragment definition to gain recall. Those
  changes need a reason independent of the score, recorded in the experiment log.

**What is allowed:** using general genomic properties, for all sites alike. That
includes annotations (such as tandem-repeat or RepeatMasker tracks, when supplied as
a general input) and properties computed from the FASTA sequence (such as finding
tandem repeats, homopolymers, low complexity, or microhomology).

## How to iterate

1. Measure a baseline and save it with `--out`.
2. Find the largest class of misses or extra calls, using the funnel in the report and
   saved cases. State a hypothesis about that class.
3. Make one general change to production code.
4. Compare with `sv-harness compare`, and read both what was gained and what was lost.
   Watch extra calls and nulls alongside recall.
5. Add an entry to `docs/experiments.md`, including changes that did not help.

Tune on the development contig (chr19). Before relying on a result, check it on the
held-out contig (chr20), and do not use chr20's individual failures to choose changes.
If a change helps chr19 and not chr20, treat it as overfitting until shown otherwise.

Simulated results do not establish real-world precision: reads have no background
variation, and a contig-limited index removes most mapping difficulty.

## Building

Each checkout must use its own Cargo target directory. Sharing one between
worktrees can silently return a binary built from a different checkout. Use
`scripts/build-isolated.sh` for a debug build; it overrides inherited
`CARGO_TARGET_DIR`, rejects a symlinked target, stops on build failure, and prints
binary SHA256 values. Worktrees must also resolve the local `wfa2lib-rs` path.
Never pipe a build through a command that hides failure before running a benchmark.

This machine has no `g++`:

```text
export CXX=clang++-18 CC=clang-18
export BWA_MEM3_BIN=$PWD/.sv-harness/tools/bin/bwa-mem3
cargo test --workspace
```

The caller crate must not depend on the harness or the aligner, except as a
dev-dependency. Commit only when asked.
