# Optional rejection of looped assembly walks

`sv-caller call --reject-looped-contigs` and `sv-harness run
--reject-looped-contigs` skip an assembled contig if either directional graph
walk encountered a repeated k-mer. The check happens before sequence
deduplication, so the same sequence from a separate non-looped walk remains
eligible. Both variants aligned from the looped walk and its unresolved tails
are skipped. A graph loop can make repeat copy count ambiguous; read support and
a larger k-mer are useful checks but do not prove the copy count.

The default remains to allow looped walks. The optional setting is a sensitivity
and specificity tradeoff, not a guarantee that retained contigs are unambiguous:
a greedy walk can have unresolved branches without setting the loop flag, and a
loop elsewhere in an otherwise useful walk can discard a correct call. It is an
assembly-time option, not a VCF filter: filtering an existing VCF cannot recreate
the alternative calls and merge decisions from a different assembly run. Harness
reports and case manifests record the setting; replay reuses it and accepts
`--allow-looped-contigs` or `--reject-looped-contigs` as explicit overrides.

## Simulated panels

The following compares an unconditional experimental implementation of the same
rejection with the previously measured default; the user-facing option implements
the same check but remains off by default. The experimental harness SHA256 was
`eff41c5cd93536f0706c253d40e1399d29c69f5be0a8319769be55e66d1e4446`.
No matching rules or informative-fragment definition changed.

| >=50 bp panel | Default primary / resolved | Reject loops primary / resolved | Default / reject extras | Null windows with calls |
|---|---:|---:|---:|---:|
| chr19, 988 events | 580 / 518 | 580 / 511 | 204 / 184 | 0 / 988 in both |
| chr20, 802 events | 481 / 444 | 469 / 434 | 181 / 161 | 0 / 802 in both |
| Combined, 1,790 events | 1,061 / 962 | 1,049 / 945 | 385 / 345 | 0 / 1,790 in both |

Scored precision, which counts unknown-length primary matches and excludes
edge/outside calls, changes from 73.37% to 75.25%; Manta has 538 primary matches,
484 resolved, 94 extras and 85.13% scored precision on the same panel. The default
retains 504/538 Manta primary matches and 469/484 with resolved length; loop
rejection retains 503/538 and 468/484. Calls excluded at edges/outside increase
from 254 to 258. In chr19, 14 old primary matches are lost and 14 new ones gained;
in held-out chr20, 24 are lost and 12 gained. These counts expose substitutions
that aggregate matched totals hide.

| 20–49 bp panel | Default primary / resolved | Reject loops primary / resolved | Default / reject extras | Null windows with calls |
|---|---:|---:|---:|---:|
| chr19, 240 events | 211 / 211 | 210 / 209 | 17 / 17 | 0 / 240 in both |
| chr20, 240 events | 208 / 208 | 202 / 202 | 29 / 22 | 0 / 240 in both |
| Combined, 480 events | 419 / 419 | 412 / 411 | 46 / 39 | 0 / 480 in both |

Small-panel scored precision changes from 90.11% to 91.35%; Manta has 323
resolved matches, 13 extras and 96.13% precision. Five edge/outside calls are
excluded in each setting. These are clean, isolated simulations and the null-window
FPR is not a whole-genome false-positive rate. Manta's baseline and individual
chr20 failures were not used to choose this rule.

Reports are under `.sv-harness/reports/assembly-ideas/{chr19,chr20}/looped-reject`
and `.sv-harness/reports/recovered-round2-small/{chr19,chr20}/looped-reject`;
reference reports are the `2026-fresh-baseline` chr19 and `recovered-precision`
chr20 directories, and the small `precision` directories. The frozen main
chr19 default binary hash is
`9be5748c58c4a290e100c7613fbc21edc5df347133cca3f29d6dc36e52140d16`;
older reports predate automatic executable-hash recording. Runs overlapped other
work; wall times do not establish a runtime change.

The final opt-in CLI was rebuilt as harness SHA256
`87e216346d6f91282247f97425dbf281db70511d2bc14e3d9437193521b04b4d`.
On the complete chr19 small panel, its `--reject-looped-contigs` call lists are
identical to the unconditional experimental implementation, and its default
call lists are identical to the previous default. Reports are in the small
`looped-optin-verification` and `default-verification` directories. The large
and held-out measurements above remain those of the earlier frozen experimental
binary, not fresh full-panel measurements of this final binary.
