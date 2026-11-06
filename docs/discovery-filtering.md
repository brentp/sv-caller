# Sensitive discovery with explicit final filters

Discovery and final PASS confidence have separate roles. Reference-repeat discovery
can propose extra read-supported deletion alleles; fragment-span evidence decides
which pass. Weak proposals remain as filtered records with their evidence score.
Repeat discovery is opt-in while its resource cost and real-read calibration remain
under study. Ordinary assembly, XA/MAPQ 0 recruitment and the read-balance check
continue with their normal defaults.

## Operating points

Enable discovery with `--repeat-expansion`. `--repeat-span-min-llr` selects the
minimum ALT-versus-reference fragment-span log likelihood; a candidate must exceed
it to pass. The disabled/default caller is the precision improvement in 18689ed.

| Setting | Minimum span LLR | chr19 resolved / extras | chr20 resolved / extras | Combined resolved / extras |
|---|---:|---:|---:|---:|
| Default, discovery off | — | 518 / 204 | 444 / 181 | 962 / 385 |
| Strict discovery | 10.8 | 519 / 204 | 444 / 181 | 963 / 385 |
| Midpoint | 5.4 | 520 / 204 | 444 / 182 | 964 / 386 |
| Permissive discovery | 0 | 522 / 204 | 445 / 184 | 967 / 388 |

These are 988 chr19 development events and 802 chr20 validation events, with
matching reference-only windows. All modes have zero passing calls in the 1,790
null windows. Matching rules, selected cases, informative fragments and alignments
are unchanged. The three thresholds were fixed as zero, half the existing span
confidence threshold, and the existing threshold before the final validation runs.

The permissive setting gains six resolved loci and loses one existing resolved
chr20 locus: five net resolved gains, paid for with three extras. Strict discovery
removes all of those added extras but retains only one new resolved match, on
chr19. Midpoint preserves every default resolved match, adds two chr19 matches and
adds one chr20 extra. Filtering does not preserve every upstream recall gain.
These measured choices are exposed rather than automatically declaring one optimal.

In the 20–49 bp lane, strict discovery leaves all 419 resolved matches and 46 extras
unchanged. The midpoint has 47 extras and permissive discovery has 48; both retain
the same 419 resolved matches. Every mode has zero calls in 480 null windows.

The baseline before the read-balance improvement (dbb9c00) had 963 resolved matches,
410 extras and 1,045 primary matches. Default now has 962 resolved, 385 extras and
1,061 primary matches. Its 16 new primary matches reflect withheld sizes, not new
resolved alleles; one previously exact insertion now has unknown size.

## Use

For a coordinate-sorted BAM, supply the sample's insert model:

```bash
target/debug/sv-caller call --bam "$BAM" --reference "$REF" --out recall.vcf \
  --insert-median 350 --insert-sigma 50 \
  --repeat-expansion --repeat-span-min-llr 0

target/debug/sv-caller call --bam "$BAM" --reference "$REF" --out strict.vcf \
  --insert-median 350 --insert-sigma 50 \
  --repeat-expansion --repeat-span-min-llr 10.8

bcftools view -f PASS strict.vcf
```

Omit `--repeat-expansion` for normal default calling. A threshold alone does not
activate discovery. `--no-repeat-expansion` explicitly disables it.

The evidence is exported as VCF `INFO/RSPAN_LLR`, candidate TSV `repeat_span_llr`,
and optional JSON `repeat_span_log_likelihood`. Below-threshold proposals carry
`LowRepeatSpanEvidence`. It is a model score, not a calibrated probability. Filtered
proposals cannot seed PASS merge groups, lend supporting fragments to trusted calls,
or explain away contradictory reads in another candidate. Thus speculative discovery
does not silently displace an established passing allele.

Changing the threshold reruns allele selection. Filtering a permissive VCF can
remove low-evidence records but cannot restore an earlier representative already
merged away; use a stricter caller run when that preservation matters.

## Reproduce and replay

Both CLIs accept the same repeat switches. For a harness panel:

```bash
PANEL=(--reference "$REF" --sites "$SITES" --regions "$BED"
       --contigs chr19 --seed 7 --threads 3 --artifacts none)
for threshold in 0 5.4 10.8; do
  target/debug/sv-harness run "${PANEL[@]}" --repeat-expansion \
    --repeat-span-min-llr "$threshold" --out "out/llr-$threshold"
done
```

Reports record `caller_parameters`, including the harness executable SHA256. On Linux,
the hash reads `/proc/self/exe`, so replacing the executable path during a run does not
change its identity. Compare it with the build output and source checkout; a hash alone
does not identify the source. Comparisons print changed settings without
changing input/scoring identity. Saved cases also record caller identity and settings.
Replay restores saved minimum size and repeat settings unless explicitly overridden:

```bash
target/debug/sv-harness replay "$CASE_DIR" --repeat-expansion --repeat-span-min-llr 10.8
```

`--no-repeat-expansion=false` can also re-enable a saved disabled setting during
replay. Legacy artifacts load with default metadata and their saved diagnostic
minimum/current repeat defaults. Malformed finite-number settings are rejected.
The cached-BAM benchmark script forwards and records these repeat switches.

Threshold runs used one frozen algorithm binary. The final CLI adds the explicit
opt-in switch; a real BAM smoke test confirms its enabled VCF records match the
frozen implementation. The source-report and binary hashes are recorded with the
aggregate results. Different thresholds can produce different representatives after
merging, so final record counts need not be identical.

## Limits and next work

Discovery considers whole-copy deletions in reference tandem repeats near confident
signal. Read-supported neighbouring copy counts must be distinguishable; both junction
sides and other local reads must agree. Ambiguous XA/MAPQ 0 sequence remains useful
for assembly but is not treated as a confident repeat anchor. Repeat gains remain
disabled. This does not solve the missing long-insertion interior reads described in
[long-allele-recruitment.md](long-allele-recruitment.md).

The simulations contain one event and no background variants. Null-window cleanliness
and this small threshold grid do not establish real-genome precision or calibrated
likelihood cutoffs. The conservative point has no additional resolved gain on chr20;
it is retained as an opt-in candidate/filter workflow, not a broad sensitivity claim.
