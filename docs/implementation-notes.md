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
used when `Config::score_alleles` is on, which is off by default; see
[experiments.md](experiments.md).

## Deferred Local Assembly And Alignment

The earlier design identified Rust [`debruijn`](https://docs.rs/debruijn/) for local
graph construction and [`COMBINE-lab/wfa2lib-rs`](https://github.com/COMBINE-lab/wfa2lib-rs)
for alignment/refinement as candidates. Treat these as provisional choices to
verify when assembly is implemented, including API, maintenance, licensing, build
requirements, and actual performance on saved insertion cases. No choice here is
a frozen interface or a dependency of initial discovery.

Try clip consensus/local alignment before graph assembly. Keep the assembly
interface candidate-local and resource-bounded. Preserve derived contigs,
placement uncertainty, and contributing fragments. Reuse the shared targeted
read planner for assembly and genotyping rather than adding independent BAM
fetch loops per module.
