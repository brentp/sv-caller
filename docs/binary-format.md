# SVSIG v1 Binary Format

## Status And Scope

This is a **deferred, unimplemented SVSIG v1 draft** for reusable evidence storage,
not the format required by the first caller release. Implement
[caller-design.md](caller-design.md) and its site-tested evidence model first.
Temporary sorted runs need no public format, persistent interval indexes, or
mirrored files. A logical processing step does not require a persisted family.

The detailed layouts below preserve the full-caller storage direction: separate
sparse families, optional dense depth, assembled sequence, candidates, and cohort
support. Implement only the families needed by a measured reuse/query workload.
Within an implemented SVSIG profile, its declared files must obey that profile's
contract; absent optional families remain absent, not measured-zero evidence.

Proposed design choices:

- block-compressed row records, with explicit portable field encodings
- per-family indexes only where repeated interval queries warrant them
- optional second-anchor views for PE/SR; do not store mirrored observations merely
  to run single-sample clustering
- no raw clip/unmapped-read payloads in this draft; derived assembly sequence is
  retained, and exact rescue requires source reads
- simple truncation detection and validated lengths/offsets

### Contracts To Resolve Before Freezing

These are correctness requirements, not optional compression improvements:

1. **CIGAR indels:** add a lossless `indel` family or a tested junction encoding
   with a source discriminator, inserted length, and explicit insertion-sequence
   policy. The current `sr` struct alone is not a frozen encoding for that evidence.
2. **Support membership:** persist links from candidates/assemblies to contributing
   fragments, or queryable raw evidence plus an exact membership rule. Aggregated
   counts cannot deduplicate future merges or recover assembly-linked molecules.
3. **Reference evidence:** sparse variant families and RD bins do not supply
   reference-spanning fragments. Genotyping requires targeted BAM/CRAM reads or
   an additional explicitly specified ordinary-read cache. This draft promises
   neither BAM-free genotyping nor sequence rescue from a sketch.
4. **Missing/overflow states:** define not-measured, measured zero, unknown MAPQ,
   missing depth/sequence, truncated work, and saturated counters. In particular,
   `ref_frag=0` cannot stand for an unperformed reference-support query.
5. **Portable layout:** freeze offsets, widths, enum encodings, padding, family
   identifiers, coordinate conventions, and version/data-index binding. Rust
   `repr(C)` examples alone do not define a portable byte format.
6. **Index geometry:** index actual anchor uncertainty spans, not just record
   start positions, or explicitly restrict the API to point anchors and pad queries
   safely. Queries must find intervals that start before a bin but overlap it.
7. **Limits:** revise narrow sample/contig/count fields or reject unsupported input
   explicitly. Large cohorts, high-depth loci, long contigs, and payload offsets
   must never wrap silently. Cohort candidate keys must retain both anchors'
   uncertainty/orientation and known allele distinctions.

Resolve these against the working caller and harness before publishing a v1
compatibility contract. The structs below are sketches to revise, not code to
transcribe before calling works.

## Goals

The format should be:

- fast enough for interval queries
- simple enough to implement correctly
- stable enough to persist to disk
- compact enough to avoid reopening BAM for normal work

Raw sequence can be recovered from the identified source BAM/CRAM when available,
using the shared targeted fetch stage; this access has an explicit cost.

The exception is `asm`: the assembled contig sequence itself is useful derived evidence and is worth storing.

## Non-Goals

This version does **not** try to:

- do per-column compression
- do partial column decode
- do fancy bitpacking or delta codecs
- include strong integrity checks
- squeeze every last byte out of the files

If we later need more compression, we can add a v2.

## Top-Level Layout

Example full sample profile (not a mandatory initial file set):

```text
sample.svsig/
  manifest.json
  libraries.json # per-library / read-group model metadata
  pe.svb        # discordant paired-end signals
  pe.svi        # index for pe.svb
  pe_rev.svb    # mirrored paired-end signals, keyed by the second anchor
  pe_rev.svi    # index for pe_rev.svb
  sr.svb        # split-read / supplementary-alignment signals
  sr.svi        # index for sr.svb
  sr_rev.svb    # mirrored split-read signals, keyed by the second anchor
  sr_rev.svi    # index for sr_rev.svb
  clip.svb      # soft-clipped breakpoint signals
  clip.svi      # index for clip.svb
  oea.svb       # one-end-anchored / unmapped-mate signals
  oea.svi       # index for oea.svb
  asm.svb       # local breakend / insertion assemblies
  asm.svi       # index for asm.svb
  hsr.svb       # hidden-split-read candidate signals in repeats
  hsr.svi       # index for hsr.svb
  candidate.svb # per-sample clustered SV candidates
  candidate.svi # index for candidate.svb
  rd.svb        # tiled read-depth / callability summaries
  rd.svi        # index for rd.svb
```

Optional cohort files:

```text
cohort.svsig/
  manifest.json
  cand.svb      # cohort-level candidate events / breakends
  cand.svi      # index for cand.svb
  support.svb   # sparse candidate-by-sample support matrix
  support.svi   # index for support.svb
  support_rev.svb # sparse sample-by-candidate support matrix
  support_rev.svi # index for support_rev.svb
```

Naming:

- `.svb` = binary data
- `.svi` = binary index

`manifest.json` stays text.

## `manifest.json`

`manifest.json` is required. It is the control-plane file for the sidecar.

It should answer:

- what kind of sidecar this is
- which sample it belongs to
- which reference build and contig set it expects
- which family files exist
- which mirrored files exist
- which `rd` bin size and reference-bin annotation files are expected
- which per-library models were used during extraction

Keep it intentionally small and explicit.

## Sample manifest schema

Recommended fields:

```json
{
  "format": "SVSIG",
  "version_major": 1,
  "version_minor": 0,
  "kind": "sample",
  "sample_id": 17,
  "sample_name": "HG002",
  "libraries": "libraries.json",
  "reference": {
    "name": "GRCh38",
    "fasta": "GRCh38_full_analysis_set_plus_decoy_hla.fa",
    "contigs": "contigs.json"
  },
  "rd": {
    "default_bin_size": 100,
    "reference_bins": "../reference.svsig/bins_100bp"
  },
  "families": {
    "pe": "pe",
    "pe_rev": "pe_rev",
    "sr": "sr",
    "sr_rev": "sr_rev",
    "clip": "clip",
    "oea": "oea",
    "asm": "asm",
    "hsr": "hsr",
    "candidate": "candidate",
    "rd": "rd"
  }
}
```

Notes:

- values like `"pe": "pe"` mean the family lives in `pe.svb` and `pe.svi`
- omit a family key if the family is absent
- `sample_id` is the numeric id used inside binary files
- `sample_name` is the human-readable sample name
- `libraries` points to per-library metadata used by extraction

## Required manifest fields

- `format`
- `version_major`
- `version_minor`
- `kind`
- `reference`
- `families`

- `sample_id`
- `sample_name`

## `reference` object

The `reference` object should define the contig namespace expected by the binary files.

Recommended fields:

```json
{
  "name": "GRCh38",
  "fasta": "GRCh38.fa"
}
```

## `libraries.json`

Include `libraries.json` whenever evidence uses library IDs, including a
single-library run. Record the read-group mapping and actual model status.

Recommended shape:

```json
[
  {
    "library_id": 0,
    "name": "lib1",
    "read_groups": ["RG1", "RG2"],
    "expected_orientation": "FR",
    "insert_median": 360.0,
    "insert_mad": 37.1,
    "sigma_robust": 55.00446,
    "calibration_fragments": 10000,
    "model_status": "calibrated"
  }
]
```

At minimum:

- `library_id`
- `name`
- `expected_orientation`
- insert-size model fields used during extraction

This is what makes `library_id` in the binary records interpretable.

## `rd` object

For sample sidecars, define `rd` explicitly if `rd.svb` is present.

Recommended fields:

```json
{
  "default_bin_size": 100,
  "reference_bins": "../reference.svsig/bins_100bp"
}
```

Notes:

- `default_bin_size` should match `RdFileHeader.default_bin_size`
- `reference_bins` points to shared reference-level bin annotations if used

## Minimal Draft Manifest Example

```json
{
  "format": "SVSIG",
  "version_major": 1,
  "version_minor": 0,
  "kind": "sample",
  "sample_id": 1,
  "sample_name": "sample1",
  "libraries": "libraries.json",
  "reference": {
    "name": "GRCh38",
    "fasta": "GRCh38.fa",
    "contigs": "contigs.json"
  },
  "families": {
    "clip": "clip"
  }
}
```

Omitted families were not persisted; their absence says nothing about support or
callability. Extraction parameters, queried/skipped regions, and reference/source
identity must also be recorded before this becomes a production contract.

## Core Design

Each `.svb` file is:

- sorted by primary anchor
- divided into blocks
- each block contains:
  - a block header
  - a compressed record array
- for `asm` only, a compressed assembled-sequence blob
- ended by a fixed EOF marker

Each `.svi` file is:

- fixed-layout
- mmap-friendly
- enough to map a genomic interval to a set of blocks

The read path is simple:

1. mmap the `.svi`
2. find candidate blocks
3. read and decompress those blocks from `.svb`
4. scan the records in memory

For `pe` and `sr`, this should support both:

- queries by the first anchor
- queries by the second anchor

If both query directions justify mirrored storage, the proposed approach is:

- `pe.svb` and `sr.svb` are keyed by the first anchor
- `pe_rev.svb` and `sr_rev.svb` are mirrored copies keyed by the second anchor

`rd.svb` is slightly different:

- it is organized as per-contig dense chunks instead of generic sparse-record blocks

## Rust Crates

Possible implementation dependencies, once persistence is warranted:

- [`zerocopy`](https://docs.rs/zerocopy) for fixed headers and index entries
- [`memmap2`](https://docs.rs/memmap2) for reading `.svi`
- [`zstd`](https://docs.rs/zstd) for all compressed blocks

The canonical disk format should be explicit.

## Byte Order And Alignment

Use explicit little-endian field encodings, documented byte offsets/sizes, and
initialized reserved bytes. The `#[repr(C)]` structs illustrate fields; compiler
padding and native integer representation are not a serialization contract.

Prefer safe field decoding. Zero-copy access requires validated sizes, alignment,
endianness, enum representations, and data/index identity. Never blindly cast an
arbitrary decompressed byte buffer into native structs.

## File Header

Every `.svb` starts with a fixed file header.

Suggested layout:

```rust
#[repr(C)]
struct SvbHeader {
    magic: [u8; 8],      // b"SVSIGV1\0"
    version_major: u16,  // 1
    version_minor: u16,  // 0
    flags: u16,          // reserved for future use
    reserved0: u16,
    block_size_hint: u32,
    block_count: u32,
    row_count: u64,
    index_file_size: u64,
    reserved1: [u8; 24],
}
```

Every `.svi` starts with:

```rust
#[repr(C)]
struct SviHeader {
    magic: [u8; 8],      // b"SVSIXV1\0"
    version_major: u16,
    version_minor: u16,
    flags: u16,
    block_count: u32,
    contig_count: u32,
    bin_size: u32,
    reserved0: [u8; 36],
}
```

## EOF Marker

We only keep a simple EOF marker.

At the end of every `.svb`, write:

```rust
#[repr(C)]
struct EofMarker {
    magic: [u8; 16], // b"SVSIG_EOF_V1\0\0\0\0"
}
```

The reader should require this marker. If it is missing, treat the file as truncated.

No block checksums. No file hashes in the binary files.

## Block Layout

Each block is independent.

Suggested block sizes:

- sparse families: `4096` records target
- `asm`: `512-1024` records target
- `rd`: `16384` bins target

Each block has:

1. block header
2. compressed record bytes

Suggested block header:

```rust
#[repr(C)]
struct BlockHeader {
    block_bytes: u32,          // total bytes including header
    record_count: u32,
    record_bytes_raw: u32,
    record_bytes_comp: u32,
    first_tid: u16,
    last_tid: u16,
    first_anchor_bin: u32,
    last_anchor_bin: u32,
    first_pos: u32,
    last_pos: u32,
    reserved0: [u8; 16],
}
```

Block body:

- compressed record buffer

For most families, that is the entire block.

For `asm`, append a small asm-only header immediately after `BlockHeader`, then store:

- compressed record buffer
- compressed contig-sequence blob

Suggested asm-only extension:

```rust
#[repr(C)]
struct AsmExtraHeader {
    seq_bytes_raw: u32,   // uncompressed assembled-sequence blob bytes
    seq_bytes_comp: u32,  // compressed assembled-sequence blob bytes
    reserved0: [u8; 8],
}
```

Only `asm` blocks carry `AsmExtraHeader`. Other families do not pay for those fields.

That is it.

## Compression

Keep compression simple and fixed:

- all compressed blocks use `zstd`
- no per-block codec field

That means the reader logic is trivial:

- compressed record buffer => zstd-decompress
- for `asm` only, compressed sequence blob => zstd-decompress

All current compressed blocks are zstd frames, even if compressed and raw sizes
happen to be equal. An uncompressed-block mode would need an explicit versioned
discriminator; equal byte lengths cannot identify a codec.

## Record Model

Each family gets a fixed record struct.

Rules:

- fixed-width fields only inside the record array
- no embedded variable-length data

The proposed decode path is:

- decompress records
- validate record counts/byte lengths, then decode fixed fields safely

Assembly records reference a derived-sequence blob in the same block. Dense RD
uses a specialized per-contig chunk layout rather than repeated sparse rows.

## Index File

The `.svi` file contains:

1. header
2. contig directory
3. block descriptor array
4. coarse bin table

For `rd`, the same basic idea applies, but the indexed unit is a dense contig chunk range rather than a sparse signal block.

### Contig directory

Suggested layout:

```rust
#[repr(C)]
struct ContigEntry {
    tid: u16,
    reserved0: u16,
    name_off: u32,
    name_len: u32,
    length: u32,
    bin_offset: u64,   // offset in the bin table
    bin_count: u32,
    reserved1: u32,
}
```

Contig names can live in a trailing raw string blob.

### Block descriptor

Suggested layout:

```rust
#[repr(C)]
struct BlockDesc {
    data_offset: u64,     // offset in .svb to BlockHeader
    block_bytes: u32,
    record_count: u32,
    first_tid: u16,
    last_tid: u16,
    first_anchor_bin: u32,
    last_anchor_bin: u32,
    first_pos: u32,
    last_pos: u32,
}
```

### Bin table

Use a fixed-width coarse bin index.

Suggested layout:

```rust
#[repr(C)]
struct BinSpan {
    first_block: u32,
    end_block: u32, // exclusive
}
```

For each contig, the bin table stores one `BinSpan` per genomic bin.

Recommended default bin sizes:

- sparse families: `16,384 bp`
- `rd`: `65,536 bp`

This is very easy to build and query.

## Query Model

### Interval query

1. convert `chr:start-end` into coarse bins
2. use the bin table to find block ranges
3. load those blocks
4. scan decoded records and keep exact overlaps

For `pe` and `sr`, choose the file based on which anchor you are querying:

- use `pe.svb` / `sr.svb` for `tid1,pos1` queries
- use `pe_rev.svb` / `sr_rev.svb` for `tid2,pos2` queries
- if both anchors are constrained, choose the narrower side first and post-filter on the partner anchor

### Candidate follow-up across samples

1. take candidate anchor window
2. query matching bins in each sample file
3. filter on exact anchor, partner class, and repeat class after decode

For BND/translocation follow-up and cohort re-query on `pe`/`sr`, this often means using the mirrored `*_rev` view first.

Test this against long anchor intervals and bin boundaries; a point-start index
alone is not sufficient for general interval-overlap queries.

For `rd`, interval query means:

1. locate the contig chunk
2. compute the bin offset range directly from `bin_size`
3. decompress only the relevant chunk
4. slice the dense depth array

## Per-Family Record Layouts

These structs are intentionally straightforward.

The exact field set can still evolve, but v1 should stay fixed-layout.

## Common enums

Use small enums:

- `u8` where possible
- `u16` only if needed

Examples:

- `pair_class: u8`
- `orient_class: u8`
- `partner_class: u8`
- `repeat_class: u8`
- `callable_state: u8`

## `fragment_hash`

`fragment_hash` must be computed consistently across implementations.

Definition:

- take the BAM/CRAM `QNAME` bytes exactly as stored
- prepend `library_id` as little-endian `u16`
- hash the resulting byte string with `XXH3_64`

So, conceptually:

```text
fragment_hash = xxh3_64(le_u16(library_id) || qname_bytes)
```

Requirements:

- both mates from the same fragment must have the same `fragment_hash`
- supplementary and secondary alignments from the same fragment must have the same `fragment_hash`
- do not include read number, flags, position, or CIGAR

This gives compact stable fragment keys. Keep the read-group/library mapping
consistent and validate QNAME uniqueness assumptions. A candidate/assembly must
retain membership links as well as counts for later support union operations.

## `seq_sketch`

`seq_sketch` must also be computed consistently.

Definition for v1:

- uppercase the sequence
- consider only canonical A/C/G/T kmers
- use `k = 15`
- skip kmers containing non-ACGT bases
- hash each canonical kmer with `XXH3_64`
- `seq_sketch` is the minimum hash value across all valid kmers
- if there is no valid kmer, `seq_sketch = 0`

So, conceptually:

```text
seq_sketch = min( xxh3_64(canonical_kmer_15) )
```

This is intentionally simple. It is not a rich MinHash sketch; it is a single deterministic minimizer-like signature for rough insertion matching across samples.

For records that do not have sequence available at extraction time, set `seq_sketch = 0`
and mark the sequence summary unavailable. Sketch agreement is a coarse hint, not
a sequence-equivalence test; unknown sequence must not bridge distinct alleles.

## `pe` (Discordant Paired-End)

```rust
#[repr(C)]
struct PeRecord {
    tid1: u16,
    tid2: u16,
    pos1: u32,
    pos2: u32,
    end1: u32,
    end2: u32,
    insert_size: i32,
    fragment_hash: u64,
    library_id: u16,
    sample_id: u16,
    pair_class: u8,
    orient_class: u8,
    mapq1: u8,
    mapq2: u8,
    flags: u16,
    reserved0: u16,
}
```

`pe_rev` uses the same record layout. It just swaps the meaning of the two anchors when written:

- forward view: `(tid1, pos1, tid2, pos2)`
- reverse view: `(tid2, pos2, tid1, pos1)`

## `sr` (Split-Read / Supplementary Alignment)

```rust
#[repr(C)]
struct SrRecord {
    tid1: u16,
    tid2: u16,
    pos1: u32,
    pos2: u32,
    fragment_hash: u64,
    qbreak1: u16,
    qbreak2: u16,
    library_id: u16,
    sample_id: u16,
    strand1: u8,
    strand2: u8,
    mapq1: u8,
    mapq2: u8,
    nm1: u8,
    nm2: u8,
    flags: u16,
    ins_len_est: i32,
    microhomology_est: i16,
    reserved0: u16,
}
```

`sr_rev` uses the same record layout and the same mirroring rule.

## `clip` (Soft-Clipped Breakpoint Evidence)

`seq_sketch` in `ClipRecord` is computed from the clipped sequence during extraction, but the raw clipped bases are **not** stored in v1.

That means:

- coarse cross-sample matching can use `seq_sketch`
- exact clip-sequence rescue still requires BAM/CRAM access

This is a proposed storage tradeoff, not a requirement to drop useful payloads
from the initial in-process caller or simulation harness.

```rust
#[repr(C)]
struct ClipRecord {
    tid: u16,
    library_id: u16,
    sample_id: u16,
    side: u8,
    partner_class: u8,
    repeat_class: u8,
    mapq: u8,
    nm: u8,
    flags: u8,
    reserved0: u16,
    pos: u32,
    clip_len: u16,
    aligned_len: u16,
    fragment_hash: u64,
    seq_sketch: u64,
}
```

## `oea` (One-End-Anchored / Unmapped-Mate Evidence)

`seq_sketch` in `OeaRecord` should be computed from the most informative available one-sided sequence:

- clipped anchor sequence if present
- otherwise unmapped-mate sequence if available during extraction

The raw bases are not stored in v1.

```rust
#[repr(C)]
struct OeaRecord {
    tid: u16,
    library_id: u16,
    sample_id: u16,
    side: u8,
    mate_status: u8,
    partner_class: u8,
    repeat_class: u8,
    mapq: u8,
    flags: u8,
    reserved0: u16,
    pos: u32,
    end: u32,
    clip_len: u16,
    reserved1: u16,
    fragment_hash: u64,
    seq_sketch: u64,
}
```

There is no separate persisted `be.svb` family in v1. One-sided breakend evidence stays in `clip` and `oea`, with one-sided `sr` or `asm` observations folded in during clustering when `candidate` records are created.

## `asm` (Local Breakend / Insertion Assemblies)

`asm` is the one family allowed to store sequence in v1.

That is because the assembled contig is derived evidence, not raw read payload, and it can be important for:

- insertion rescue
- donor-locus resolution
- breakpoint refinement
- later debugging without immediately reopening BAM

For `asm`, each block may therefore contain:

- one `AsmExtraHeader`
- compressed `AsmRecord` array
- compressed assembled-sequence blob

Each `AsmRecord` points into the decompressed sequence blob with `seq_off` and `seq_len`.

```rust
#[repr(C)]
struct AsmRecord {
    anchor_tid: u16,
    best_partner_tid: u16,
    sample_id: u16,
    contig_align_class: u8,
    repeat_class: u8,
    flags: u16,
    anchor_pos: u32,
    best_partner_pos: u32,
    contig_len: u32,
    inserted_seq_len_est: u32,
    support_fragments: u16,    // unique fragments contributing to the assembly
    support_reads: u16,        // reads contributing to the assembly
    seq_sketch: u64,
    seq_off: u32,              // offset into the block-local asm sequence blob
    seq_len: u32,              // length of the assembled contig sequence
}
```

Notes:

- `contig_len` and `seq_len` will usually match; keeping both is acceptable because `contig_len` is part of the assembly summary and `seq_len` is the blob reference length
- `support_fragments` is the more important support count
- `support_reads` is useful for debugging and assembly heuristics
- the sequence blob should store ASCII bases for now
- only `asm` gets this exception; `clip`, `oea`, and other families still do not store raw sequence

## `hsr` (Hidden-Split-Read Candidates)

```rust
#[repr(C)]
struct HsrRecord {
    tid: u16,
    library_id: u16,
    sample_id: u16,
    repeat_class: u8,
    mapq: u8,
    nm: u8,
    flags: u8,
    start: u32,
    end: u32,
    mismatch_cluster_score: u16,
    reserved0: u16,
    fragment_hash: u64,
}
```

## `candidate` (Per-Sample Clustered SV Candidates)

This is the per-sample output of clustering, before final refinement/genotyping.

It should store:

- candidate intervals, not final breakpoint coordinates
- provisional event class
- aggregated support counts by evidence family
- repeat/partner annotations
- optional compact summaries such as inserted length or sequence sketch, but not raw sequence

This is where compatible `indel`, `sr`, `pe`, `clip`, `oea`, and optional assembly/
hidden-split evidence becomes a candidate. Resolve indel encoding and membership
links before this layout can persist the working caller losslessly.

```rust
#[repr(C)]
struct CandidateRecord {
    candidate_id: u64,
    chr1: u16,
    chr2: u16,              // 0xffff if one-sided
    sample_id: u16,
    event_seed_class: u8,   // junction, breakend, insertion, cnv_segment, complex
    provisional_class: u8,  // DEL_like, DUP_like, INV_like, BND_like, INS_like, etc.
    partner_class: u8,
    repeat_class: u8,
    strand1: u8,
    strand2: u8,
    flags: u16,
    lo1: u32,
    hi1: u32,
    lo2: u32,
    hi2: u32,
    pe_count: u16,
    sr_count: u16,
    clip_count: u16,
    oea_count: u16,
    asm_count: u16,
    hsr_count: u16,
    unique_fragment_count: u16,
}
```

Notes:

- one-sided candidates use `chr2 = 0xffff` and `lo2 = hi2 = 0`

## `rd` (Read-Depth)

`rd` is a dense family and should use its own layout, not the generic sparse-record layout used by the other families.

`rd.svb` should be organized as:

1. normal `SvbHeader`
2. one `RdFileHeader`
3. one or more contig chunks
4. EOF marker

Each contig chunk should contain:

1. one `RdChunkHeader`
2. one compressed dense value array for that contig segment

The important idea is that `tid`, `sample_id`, and `bin_size` are carried once in headers, not repeated per bin.

### `RdFileHeader`

This stores fields that are constant for the entire `rd.svb` file.

```rust
#[repr(C)]
struct RdFileHeader {
    sample_id: u16,         // the sample this rd file belongs to
    reserved0: u16,
    default_bin_size: u32,  // usually 100
    contig_chunk_count: u32,
    reserved1: [u8; 20],
}
```

Meaning:

- `sample_id`: one per file, not one per bin
- `default_bin_size`: the standard bin size for the file; chunk headers can override if needed
- `contig_chunk_count`: number of `RdChunkHeader + value array` sections in the file

### `RdChunkHeader`

This stores fields that are constant for a dense run of bins on one contig.

```rust
#[repr(C)]
struct RdChunkHeader {
    tid: u16,               // contig id for this chunk
    reserved0: u16,
    bin_size: u32,          // usually same as default_bin_size
    first_bin_start: u32,   // genomic coordinate of bin 0 in this chunk
    n_bins: u32,            // number of bins in this chunk
    reserved1: [u8; 12],
    values_raw_bytes: u32,
    values_comp_bytes: u32,
}
```

Meaning:

- `tid`: which contig this chunk belongs to
- `bin_size`: allows rare exceptions without changing the whole file
- `first_bin_start`: usually `0`, but the field allows chunking subranges if needed
- `n_bins`: number of dense values following this header
- `values_raw_bytes`: uncompressed byte length of the value array
- `values_comp_bytes`: compressed byte length stored on disk

### `RdValue`

This should be the standard v1 per-bin payload.

```rust
#[repr(C)]
struct RdValue {
    depth_high_mapq: u16,   // primary high-MAPQ depth signal
    depth_mapq0: u16,       // MAPQ==0 coverage only
    flags: u8,              // bit flags for callability context
    reserved0: u8,
    reserved1: u16,
}
```

The proposed `RdValue` has an 8-byte payload with reserved space. Explicit byte
layout and depth scaling still need to be defined. Saturation and missing-bin
behavior must be resolved before freezing v1; deep data must not silently clamp
values or interpret missing as measured zero.

The depth fields encode bin-average matched-reference coverage, using the units
and overlap policy in [signal-extraction.md](signal-extraction.md). Specify the
rounding/scaling policy before freezing this integer representation. MAPQ0 is
exactly MAPQ 0, not all low-MAPQ alignments.

Suggested `RdValue.flags` bits:

- bit 0: low_mapq_region
- bit 1: masked_region
- bit 2: assembly_gap_or_N_region
- bit 3: low_depth_region
- bit 4: repetitive_region

These flags provide context; they do not certify candidate-specific callability
or replace informative reference-spanning fragments.

### What to remove from `rd`

These should be removed from per-sample `rd` in v1:

- `tid` per row
- `sample_id` per row
- `bin_size` per row
- `gc_fraction`
- `mappability`
- `clip_count`
- `oea_count`
- `single_breakend_count`
- `anomalous_pair_count`

Reasons:

- `tid`, `sample_id`, and `bin_size` are constant across long runs and belong in headers
- `gc_fraction` and `mappability` are reference annotations, not sample-specific measurements
- the auxiliary counts already exist in the sparse signal families and do not need to be duplicated into every depth bin in v1

I would not keep the auxiliary count fields in `rd` unless they prove necessary in practice.

### Shared reference-bin annotations

If GC and mappability are needed during calling or genotyping, put them in a separate shared reference file, not in every sample's `rd`.

Example:

```text
reference.svsig/
  bins_100bp.svb   # shared per-bin annotations
  bins_100bp.svi
```

Suggested annotation row:

```rust
#[repr(C)]
struct RefBinValue {
    gc_fraction_q8: u8,
    mappability_q8: u8,
    repeat_mask_q8: u8,
    reserved0: u8,
}
```

This keeps reference-invariant data out of every sample sidecar.

### Querying `rd`

The read path for `rd` should be:

1. look up the contig chunk in `rd.svi`
2. convert query coordinates to bin offsets using `bin_size`
3. decompress the matching chunk
4. slice `RdValue` for the requested bin range

This is much simpler and smaller than pretending `rd` is just another sparse record family.

## `cand` (Cohort-Level Candidate Events)

Cohort candidates are created from compatible per-sample candidates, not
immediately upon extraction. This sketch needs both-anchor uncertainty/orientation
and insertion-allele discrimination before it can serve as the full cohort key.

```rust
#[repr(C)]
struct CandRecord {
    candidate_id: u64,
    tid: u16,
    partner_tid: u16,
    discovery_sample_id: u16,
    event_class: u8,
    side: u8,
    partner_class: u8,
    repeat_class: u8,
    anchor_start: u32,
    anchor_end: u32,
    partner_pos: u32,
    discovery_strength: u16,
    supporting_samples: u16,
    seq_sketch: u64,
}
```

## `support` (Candidate-by-Sample Support Matrix)

```rust
#[repr(C)]
struct SupportRecord {
    candidate_id: u64,
    sample_id: u16,
    callable_state: u8,
    support_class: u8,
    alt_frag_direct: u16,
    alt_frag_assembly: u16,
    ref_frag: u16,
    clip_count: u16,
    oea_count: u16,
    split_count: u16,
    pair_count: u16,
    assembly_count: u16,
    reserved0: u16,
}
```

Reference counts must include an availability state: not measured is different
from measured zero. Direct and assembly counts can overlap in fragment membership;
their sum is not total alt support. Use links or deduplicated totals with explicit
semantics before freezing the layout.

`support_rev` uses the same record layout, but is sorted by `(sample_id, candidate_id)` instead of `(candidate_id, sample_id)`.

That means:

- `support`: fast for "show all samples for candidate X"
- `support_rev`: fast for "genotype sample Y across all candidates"

## Sorting Rules

Each family should be sorted by primary anchor.

Recommended sort keys:

- `pe`: `(tid1, pos1, tid2, pos2)`
- `pe_rev`: `(tid1, pos1, tid2, pos2)` after mirroring at write time
- `sr`: `(tid1, pos1, tid2, pos2)`
- `sr_rev`: `(tid1, pos1, tid2, pos2)` after mirroring at write time
- `clip`: `(tid, pos, side)`
- `oea`: `(tid, pos, side)`
- `asm`: `(anchor_tid, anchor_pos)`
- `hsr`: `(tid, start)`
- `candidate`: `(chr1, lo1, chr2, lo2)`
- `rd`: `(tid, bin_start)`
- `cand`: `(tid, anchor_start)`
- `support`: `(candidate_id, sample_id)`
- `support_rev`: `(sample_id, candidate_id)` after mirroring at write time

## Why This Simpler Design Is Still Efficient

It keeps the most important efficiencies:

- block-level random access
- family-specific files
- mmap index
- direct lookup by either anchor for `pe` and `sr`, using mirrored files
- BAM-light normal querying for most evidence families
- direct sample-oriented or candidate-oriented scans for cohort support, using mirrored support files
- stored contig sequence for `asm` when derived assembly evidence needs to be reused

What it gives up:

- partial column decode
- maximal compression
- some coordinate compression tricks
- extra storage for mirrored `pe` and `sr`

For `rd`, it also avoids a lot of obvious waste by using chunk headers instead of repeating constant fields per bin.

That is a good trade for v1.

## Write Path

For each implemented family:

1. Produce bounded sorted runs and globally merge them by the family key. Sorting
   individual blocks does not establish file order, especially for mirrored views.
2. Form blocks from the merged stream and serialize explicitly encoded records.
3. For `asm`, add its derived-sequence blob and validate every `seq_off/seq_len`.
4. Compress with zstd, write headers/payloads, and build descriptors/index ranges.
5. Finish counts and EOF marker; bind and validate the matching data/index metadata.
6. Publish only complete files/manifest. A partial family must not appear complete.

Write mirrored PE/SR or sample-oriented cohort support only when those query
patterns warrant the storage and sorting cost. Mirrored rows are alternate views
of the same observation and must not double support during combined queries.
Dense RD uses its specialized chunks and identical completeness/overflow checks.

## Read Path

1. Validate version, family, reference namespace, and data/index identity.
2. Validate directory bounds and locate matching blocks for the queried anchor spans.
3. Bound compressed/decompressed lengths and row counts before allocation/decoding.
4. Decode fixed fields with explicit byte order; validate enum/range/missing states.
5. For assembly sequence, validate offsets against the decoded sequence blob.
6. Apply exact anchor/partner filters and deduplicate overlapping query/view results.

Choose the first/second-anchor view for PE/SR and candidate/sample orientation for
cohort support according to the query. This choice does not establish biological
allele equivalence or candidate-specific reference support.

## Versioning

Keep versioning simple:

- bump `version_minor` for additive compatible changes
- bump `version_major` for incompatible layout changes

After a format is actually frozen, do not attempt implicit per-family schema
evolution: a fixed layout is part of that published version. Before freezing,
revise these draft layouts to match the tested caller.

After freezing, an incompatible family-layout change requires a new major version.

## What I Would Add Later In V2

If v1 works but files are too large or queries too slow, the next upgrades are obvious:

1. delta encoding for genomic positions
2. smaller integer widths in some families
3. optional per-column layout for the hottest families
4. packed assembly sequence for `asm`
5. optional checksums

But none of those are required to get a fast usable system.

## Implementation Boundary

Keep this proposal available for a full caller that benefits from repeated
queries. Build only measured storage capabilities, resolve the correctness
contracts above, and test round-trips against calls and support membership from
the site harness and real samples. It must not delay the first discovery VCF.
