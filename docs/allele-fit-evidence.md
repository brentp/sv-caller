# Advisory allele-fit evidence

VCF `AFIT_N`, `AFIT_PEN`, and `AFIT_METHOD`, and the harness JSON `alt_fit` object,
expose the existing fit evidence for the selected complete allele. They do not
change filtering. Unknown insertion sequences, including sizes withheld by a
later contradiction check, have no complete-allele fit annotation. The fragment
count is independent of the merged call's total support, which can include
fragments attached from competing candidates.

- `ANCHORED`: ungapped junction-anchored read mismatches. Its penalty sum can
  include both reads of a fragment while its support count deduplicates fragments.
- `ALLELE_WFA`: gapped read-to-ALT versus REF fitting. Each credited read's WFA
  score is integer-divided by the mismatch penalty (four); the current routine
  stops after accepting one read from a fragment.
- `REPEAT_WFA`: the repeat-proposal fitter's WFA score divided by four per
  supporting read; both read ends can contribute penalty for one fragment.

These methods have different semantics and cannot be pooled into a calibrated
quality score. In particular, `AFIT_PEN / AFIT_N` is not generally a per-read or
per-fragment error rate. Reports and saved cases record `score_alleles`; replay
restores a saved scoring mode, while older manifests use the current default.

## Full development-panel audit

The annotation-only chr19 run has the same 580 primary / 518 resolved matches,
204 extras and 0/988 null-window calls as the default. Its report SHA256 is
`4a7fbcf5fd7877b281097a45e40e287ea39cc23148a2b36f7e984e7fd7cb79ba`, under
`.sv-harness/reports/assembly-ideas/chr19/altfit-diagnostic`. All recorded fits
there use ANCHORED. Of the 204 extras, 57 deletions and 107 insertions have fit
information; 40 unresolved insertions do not. The 62 length-unknown matched
insertions likewise lack complete-allele evidence.

For resolved deletions, ALT fragment-support quartiles are 7/10/13, versus
4/6/9 for extra deletions. For resolved insertions they are 11/14/18, versus
5/7/13 for extras. Raw penalties overlap: their medians are 3 for resolved
deletions versus 2 for deletion extras, and 3 for both insertion groups. A small
selected sample had suggested a penalty threshold, but this complete audit does
not justify adopting it. More discriminating ALT-versus-REF evidence and
fragment-level mate consistency are separate calling experiments. No individual
held-out cases were used in this audit.

Reproduce the aggregate audit with `python3 research/afit_audit.py REPORT.json`.
It reports the input hash, scored matches/extras by kind and method, descriptive
support and penalty distributions, and the number of evaluated null windows with
scored extra calls. Raw intermediate candidate lists are not false positives.
