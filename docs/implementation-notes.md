# Implementation Notes

## Initial Code Organization

Start with one Rust package containing a library and a CLI binary. Keep shared
observation/candidate types small; use `extract`, `cluster`, and `vcf` modules and
add modules when implemented features need them. Avoid a crate or CLI command
per logical step before reuse is demonstrated.

The library should expose extraction over alignment-record iterators and calling
over observations. `call` and the [site harness](testing-harness.md) use those same
functions. Accept optional supplied library parameters; this allows small
simulations to exercise PE rules without a calibration-sized dataset. Production
file decoding and in-memory simulation must converge at the same record/API
boundary and have a small round-trip integration test.

Bounded temporary sorted runs are an internal implementation detail. They do not
require implementing the SVSIG headers, per-family indexes, or cohort layouts.
Preserve fragment membership and explicit missing states in whatever working
representation is chosen. Start deterministic and serial; profile before adding
workers or a complex memory-mapped storage layer.

## Crates

`crates/sv-caller` holds the library and the `sv-caller call` binary. It does not depend
on the harness or the aligner. `crates/sv-harness` holds the harness, and its binary runs
the caller only through the `Caller` trait.

`wfa2lib-rs` is a path dependency on a local checkout at `../wfa2lib-rs`, which has a
free-text-start fix. Pin it to a released commit once that fix is published. It is only
used by default for assembled-contig-to-reference alignment. Optional whole-read
WFA allele scoring is controlled by `Config::score_alleles`, which is off by default;
the default read support path uses anchored whole-read fits. See
[experiments.md](experiments.md).

## Local Assembly And Further Alignment Work

The earlier design considered Rust [`debruijn`](https://docs.rs/debruijn/) for
local graph construction and [`COMBINE-lab/wfa2lib-rs`](https://github.com/COMBINE-lab/wfa2lib-rs)
for alignment/refinement. The current caller uses an in-repository bounded de Bruijn
assembler in `assemble.rs`, aligns its contigs to local reference with two-piece
affine WFA, and validates resulting alleles with reads. These are implemented;
the dependency choices and interfaces can still evolve through measured experiments.
See [assembly-iteration.md](assembly-iteration.md) for recruitment, graph and
read-validation experiments.

Try clip consensus/local alignment before graph assembly. Keep the assembly
interface candidate-local and resource-bounded. Preserve derived contigs,
placement uncertainty, and contributing fragments. Reuse the shared targeted
read planner for assembly and genotyping rather than adding independent BAM
fetch loops per module.
