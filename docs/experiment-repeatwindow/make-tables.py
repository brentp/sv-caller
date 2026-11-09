"""Render exact counts from results.json; no benchmark recomputation."""
import json
from pathlib import Path
out=Path(__file__).resolve().parent
r=json.loads((out/'results.json').read_text())
b=json.loads((out/'boundary-summary.json').read_text())
scopes=['chr19.sets4','chr20.wide','whole.chr19','whole.chr20']
labels=['svx-v38','repeatwindow-v1','manta']
lines=[]
def emit(x=''):lines.append(x)
for lane in ['strict','location']:
 emit('### '+('Strict raw GIAB Truvari' if lane=='strict' else 'Unchanged location-aware score'))
 emit();emit('| Scope | Caller | '+('TP-base / truth' if lane=='strict' else 'Truth found / truth')+' | Recall | TP-comp | FP | Precision |');emit('|---|---|---:|---:|---:|---:|---:|')
 for s in scopes:
  for label in labels:
   x=r[f'{label}.{s}']; z=x['strict_bench'] if lane=='strict' else x['location']
   found=z['TP-base'] if lane=='strict' else z['found'];n=z['base cnt'] if lane=='strict' else x['truth']
   emit(f"| {s} | {label} | {found}/{n} | {100*found/n:.2f}% | {z['TP-comp']} | {z['FP'] if lane=='strict' else z['fp']} | {100*z['precision']:.2f}% |")
 emit()
emit('### Paired exact-allele comparisons');emit()
emit('| Scope | Strict truth gained/lost | Location truth gained/lost | Manta strict missed, v38 → candidate | Manta location missed, v38 → candidate | Exact scored caller alleles gained/lost | All PASS alleles gained/lost |');emit('|---|---:|---:|---:|---:|---:|---:|')
for s in scopes:
 d=r['deltas.'+s];a=d['strict'];c=d['location'];raw=r['exact_pass_deltas.'+s];sc=r['exact_scored_call_deltas.'+s]
 emit(f"| {s} | {a['gained']}/{a['lost']} | {c['gained']}/{c['lost']} | {a['v38_manta_missed']} → {a['manta_missed']} | {c['v38_manta_missed']} → {c['manta_missed']} | {sc['gained']}/{sc['lost']} | {raw['gained']}/{raw['lost']} |")
emit();emit('Truth joins use complete `(chrom, POS, REF, ALT)` keys. Caller allele changes include representation replacements; all-PASS includes unscored sizes/regions. These are not truth-event losses. Full keys are represented by allele SHA256 plus coordinates in `paired-truth-alleles.tsv`; `manta-missed.tsv` lists every Manta-found/candidate-missed truth allele under both definitions.');emit()
emit('### Unchanged funnel, v38 → candidate');emit()
emit('| Category | chr19 sets4 | chr20 wide | whole chr19 | whole chr20 |');emit('|---|---:|---:|---:|---:|')
cats=sorted({c for s in scopes for label in labels[:2] for c in r[f'{label}.{s}']['categories']})
for cat in cats:
 vals=[str(r[f'svx-v38.{s}']['categories'].get(cat,0))+' → '+str(r[f'repeatwindow-v1.{s}']['categories'].get(cat,0)) for s in scopes]
 emit('| '+cat+' | '+' | '.join(vals)+' |')
emit();emit('The complete per-filter funnel, including Manta, is in `funnel-counts.tsv`. OneEnd and NoAllele are the `one-end` and `no-allele` rows. `wrong-length` is the unchanged funnel size category.');emit()
emit('### Reference-window containment remeasurement');emit()
emit('| Scope | Breakpoints ±100 bp contained, v38 → candidate | Truth repeat ±100 contained | v38 strict misses without breakpoint containment | Of strict gains, newly breakpoint-contained | Partial TR shortfall median bp, v38 → candidate |');emit('|---|---:|---:|---:|---:|---:|')
for s in scopes:
 x=b[s];sf=x['partial_shortfalls']
 emit(f"| {s} | {x['breakpoint.baseline_contained']} → {x['breakpoint.candidate_contained']} / {x['truth']} | {x['truth_repeat.baseline_contained']} → {x['truth_repeat.candidate_contained']} | {x['missed_strict.breakpoint.baseline_not_contained']} → {x['missed_strict.breakpoint.candidate_not_contained']} | {x.get('gained_strict.breakpoint.newly_contained',0)} | {sf['truth_repeat.baseline.partial_shortfall']['median_bp']} → {sf['truth_repeat.candidate.partial_shortfall']['median_bp']} |")
emit();emit('Partial shortfall is the minimum sum of missing left/right flank bases among overlapping viable windows, conditioned on incomplete containment; the populations change. This is a v38 remeasurement, not a direct reproduction of afun’s v37 selected 749-event cohort. Whole chr19 has 174 v38 strict misses without breakpoint containment, reduced to 113; only 5 of its 12 new strict calls newly gain that containment. Window containment is neither necessary nor sufficient for a strict match.');emit()
emit('### Window and recruitment cost');emit()
emit('| Scope | Baseline windows / skipped | Actual extra windows | Expanded / truncated / over-cap seeds | Split / budget-skipped proposals | Extra windows ≥2800 bp / max bp | Extra selected reads / recruited mates |');emit('|---|---:|---:|---:|---:|---:|---:|')
for s in scopes:
 x=b[s];z=r[f'runtime.repeatwindow-v1.{s}']['repeatwindow_counts']
 emit(f"| {s} | {x['baseline_windows']} / {x['baseline_skipped_over_cap']} | {x['supplement_windows']} | {z['expanded']} / {z['truncated']} / {z['over_cap']} | {z['split']} / {z['budget_skipped']} | {x['supplement.near_max_2800bp']} / {x['supplement.max_length']} | {z['extra_reads']} / {z['extra_recruited']} |")
emit();emit('Read/mate counts are observations across windows, not distinct fragments. The executable’s `added`, `split` and `near_max` proposal counters precede cross-component coordinate deduplication; actual executed windows above come from the audit stream. Near-max means ≥2800 bp. Every executed window remains ≤3000 bp. `window-read-effects.tsv.gz` preserves per-window read effects.');emit()
emit('| Scope | v38 cached caller seconds | Same-binary off seconds | Candidate seconds | Candidate max RSS KiB | Off max RSS KiB |');emit('|---|---:|---:|---:|---:|---:|')
for s in scopes:
 x=r[f'runtime.repeatwindow-v1.{s}']
 if s.startswith('whole'):
  emit(f"| {s} | not directly comparable | not run | {x['wall_s']:.2f} | {x['max_rss_kib']} | not measured |")
 else:
  old=r[f'runtime.svx-v38.{s}'];off=r[f'runtime.repeatwindow-off.{s}']
  emit(f"| {s} | {old['sum_wall_s']:.2f} | {off['sum_wall_s']:.2f} | {x['sum_wall_s']:.2f} | {x['max_rss_kib']} | {off['max_rss_kib']} |")
emit();emit('Panel seconds sum independent slice wall times, max two workers; observed panel driver wall times are in the run logs. Whole chromosomes ran sequentially in 211.64 s and 188.43 s, each below 10 minutes. Cached whole baseline had optional novel accounting (24.7 s chr19, 191.3 s chr20) and lacks `/usr/bin/time -v`, so its total wall/RSS is not a controlled comparison. Its assembly times were 108.5/99.7 s versus candidate 186.3/169.4 s. Same-binary panel off runs provide the cleaner cost comparison.');emit()
(out/'tables.md').write_text('\n'.join(lines).rstrip()+'\n')
