"""Reproduce chainrepair panel diagnostics; run with uv run --no-project.

Reads shared cached outputs only, writes this experiment's files beside the script.
Chr20 event-level tables are exported mechanically and were not used for tuning.
"""
import collections
import csv
import hashlib
import importlib.util
import json
import re
from pathlib import Path

ROOT = Path('/home/brentp/src/sv-caller')
PANEL = ROOT / '.sv-harness/realpanel'
OUT = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('funnel', ROOT / 'scripts/sv-funnel.py')
funnel = importlib.util.module_from_spec(spec)
spec.loader.exec_module(funnel)


def tsv(name, fields, rows):
    with (OUT / name).open('w') as fh:
        writer = csv.writer(fh, delimiter='\t', lineterminator='\n')
        writer.writerow(fields)
        writer.writerows(rows)


def key(f):
    return f[0], int(f[1]), f[3], f[4]


def elapsed(value):
    parts = value.split(':')
    return sum(float(s) * 60 ** i for i, s in enumerate(reversed(parts)))


def paths(scope, label):
    if not scope.startswith('whole.'):
        return (PANEL / 'scores' / f'{label}.{scope}',
                PANEL / 'scores' / f'.{label}.{scope}' / 'calls.vcf.gz')
    chrom = scope.split('.')[1]
    tag = 'unx2-rec' if label == 'svx-v38' else label
    calls = (PANEL / 'whole' / f'manta{chrom[3:]}/results/variants/diploidSV.vcf.gz'
             if label == 'manta' else PANEL / 'whole' / f'{tag}.{chrom}.vcf.gz')
    return PANEL / 'whole' / f'eval-{tag}-{chrom}', calls


SCOPES = ['chr19.sets4', 'chr20.wide']
if (PANEL / 'whole/eval-chainrepair-final-chr20/bench/summary.json').exists():
    SCOPES += ['whole.chr19', 'whole.chr20']
results = {}
all_changed = []
misses, classes, changed, categories, transitions, fp_changes, fp_classes = [], [], [], [], [], [], []
for scope in SCOPES:
    lanes = {}
    for label in ('svx-v38', 'chainrepair-final', 'manta'):
        out, calls = paths(scope, label)
        rows, summary = funnel.funnel(out / 'bench', out / 'truth.no-star.vcf.gz', out / 'confident.bed', calls)
        bench = json.loads((out / 'bench/summary.json').read_text())
        ids = {key(f): (f[2] if f[2] != '.' else f"{f[0]}:{f[1]}:{funnel.size_of(f)[0]}:{funnel.size_of(f)[1]}:{hashlib.sha256((f[3]+'>'+f[4]).encode()).hexdigest()[:16]}") for f in funnel.lines(out / 'truth.no-star.vcf.gz')}
        mapping = {t['key']: (t, cat) for t, cat in rows}
        lanes[label] = mapping
        counts = collections.Counter(c for _, c in rows)
        summary['strict_bench'] = {k: bench[k] for k in ('TP-base', 'TP-comp', 'FP', 'FN', 'base cnt', 'precision', 'recall')}
        summary['location']['TP-comp'] = bench['TP-comp'] + summary['location']['ins_wrong_length_moved'] + summary['location']['unknown_ins_tp']
        summary['categories'] = dict(counts)
        results[f'{label}.{scope}'] = summary
        for cat, n in sorted(counts.items()):
            categories.append((scope, label, cat, n))
    fps = {}
    for label in ('svx-v38', 'chainrepair-final', 'manta'):
        out, _ = paths(scope, label)
        fps[label] = {key(f): f for f in funnel.lines(out / 'bench/fp.vcf.gz')}
        counter = collections.Counter()
        for f in fps[label].values():
            typ, size, _ = funnel.size_of(f)
            bin_ = 'unknown' if size is None else '50-99' if size < 100 else '100-299' if size < 300 else '300-999' if size < 1000 else '1k+'
            counter[(typ, bin_)] += 1
        fp_classes.extend((scope, label, typ, bin_, count) for (typ, bin_), count in sorted(counter.items()))
    for label, other, change in [('svx-v38','chainrepair-final','removed'),('chainrepair-final','svx-v38','added')]:
        for k in sorted(fps[label].keys() - fps[other].keys()):
            f = fps[label][k]
            typ, size, _ = funnel.size_of(f)
            fp_changes.append((scope, change, f[0], f[1], typ, size, hashlib.sha256((f[3]+'>'+f[4]).encode()).hexdigest()[:16]))
    assert set(lanes['svx-v38']) == set(lanes['chainrepair-final']) == set(lanes['manta'])
    baseline_bed = paths(scope, 'svx-v38')[0] / 'confident.bed'
    assert all((paths(scope, label)[0] / 'confident.bed').read_bytes() == baseline_bed.read_bytes()
               for label in ('chainrepair-final', 'manta'))
    base, test, manta = (lanes[l] for l in ('svx-v38', 'chainrepair-final', 'manta'))
    for k in sorted(test):
        if base[k][1] != test[k][1]:
            t, cat = test[k]
            transitions.append((scope, ids[k], t['chrom'], t['pos'], t['type'], t['size'], t['cls'], base[k][1], cat))
    gains = {}
    for lane, accepted in (('strict', {'strict'}), ('location', {'strict', 'ins-location'})):
        b = {k for k, (_, c) in base.items() if c in accepted}
        x = {k for k, (_, c) in test.items() if c in accepted}
        m = {k for k, (_, c) in manta.items() if c in accepted}
        gains[lane] = dict(gained=len(x-b), lost=len(b-x), manta_missed=len(m-x), v38_manta_missed=len(m-b),
                           new_manta_misses=len((m-x)-(m-b)), recovered_manta_misses=len((m-b)-(m-x)))
        for k in sorted(m-x):
            t, cat = test[k]
            misses.append((scope, lane, ids[k], t['chrom'], t['pos'], t['type'], t['size'], t['cls'], base[k][1], cat,
                           'new miss' if k in b else 'unchanged miss'))
        for cls in sorted({t['cls'] for t, _ in test.values()}):
            group = {k for k, (t, _) in test.items() if t['cls'] == cls}
            classes.append((scope, lane, cls, len(group), len(b & group), len(x & group), len((x-b)&group), len((b-x)&group)))
    results[f'deltas.{scope}'] = gains
    raw = {}
    for label in ('svx-v38', 'chainrepair-final'):
        _, path = paths(scope, label)
        raw[label] = {key(f): f for f in funnel.lines(path)}
    b, x = raw['svx-v38'], raw['chainrepair-final']
    nchanged = 0
    for k in sorted(b.keys() | x.keys()):
        old, new = b.get(k), x.get(k)
        if old is not None and new is not None and old[:2] + old[3:] == new[:2] + new[3:]:
            continue
        nchanged += 1
        all_changed.append((scope, k[0], k[1], hashlib.sha256((k[2]+">"+k[3]).encode()).hexdigest()[:16], old[6] if old else "absent", new[6] if new else "absent", json.dumps(old) if old else "null", json.dumps(new) if new else "null"))
        if (old is not None and old[6] == 'PASS') or (new is not None and new[6] == 'PASS'):
            f = new if new is not None else old
            typ, size, _ = funnel.size_of(f)
            changed.append((scope, f[0], f[1], typ, size, hashlib.sha256((f[3]+'>'+f[4]).encode()).hexdigest()[:16],
                            old[6] if old else 'absent', new[6] if new else 'absent',
                            old[7] if old else '', new[7] if new else '',
                            old[5] if old else '', new[5] if new else '',
                            old[9] if old and len(old)>9 else '', new[9] if new and len(new)>9 else ''))
    results[f'call_deltas.{scope}'] = dict(old_records=len(b), new_records=len(x), changed_keys=nchanged,
        added=len(x.keys()-b.keys()), removed=len(b.keys()-x.keys()),
        changed_pass_keys=sum(c[0] == scope for c in changed))
    # Exactly the scope's slice names, avoiding other panel runs sharing a label.
    if scope.startswith('whole.'):
        chrom = scope.split('.')[1]
        log = (PANEL / 'whole' / f'chainrepair-final.{chrom}.log').read_text()
        wall = re.search(r'Elapsed \(wall clock\) time .*: (\S+)', log)
        rss = re.search(r'Maximum resident set size \(kbytes\): (\d+)', log)
        thread = re.search(r'read threading: (\d+) coherent entry/exit checks, (\d+) extensions pruned', log)
        results[f'runtime.chainrepair-final.{scope}'] = dict(wall_s=elapsed(wall[1]), max_rss_kib=int(rss[1]), checks=int(thread[1]), pruned=int(thread[2]))
        continue
    cores = (PANEL / 'scores' / f'.chainrepair-final.{scope}' / 'cores.bed').read_text().splitlines()
    for label in ('chainrepair-final', 'chainrepair-final-off', 'svx-v38'):
        metrics = []
        activity = []
        for row in cores:
            chrom, start, _ = row.split()[:3]
            name = f'{chrom}_{int(start)/1_000_000:04.1f}M'.replace('.0M', 'M')
            path = PANEL / 'calls' / label / f'{name}.log'
            if not path.exists():
                continue
            text = path.read_text()
            repair = re.search(r'chain repair: (\d+) active windows, (\d+) corrected bases, (\d+) bridges, (\d+) absent words, (\d+) singleton words, (\d+) conflicts, (\d+) budget skips', text)
            if repair:
                activity.append(tuple(map(int, repair.groups())))
            wall = re.search(r'Elapsed \(wall clock\) time .*: (\S+)', text)
            rss = re.search(r'Maximum resident set size \(kbytes\): (\d+)', text)
            thread = re.search(r'read threading: (\d+) coherent entry/exit checks, (\d+) extensions pruned', text)
            if wall and rss:
                metrics.append((elapsed(wall[1]), int(rss[1]), int(thread[1]) if thread else 0, int(thread[2]) if thread else 0))
        if activity:
            results[f'repair.{label}.{scope}'] = dict(zip(('active_windows', 'corrected_bases', 'accepted_bridges', 'absent_words', 'singleton_words', 'conflicts', 'budget_skips'), map(sum, zip(*activity))))
        if metrics:
            results[f'runtime.{label}.{scope}'] = dict(windows=len(metrics), sum_wall_s=sum(m[0] for m in metrics),
                max_rss_kib=max(m[1] for m in metrics), checks=sum(m[2] for m in metrics), pruned=sum(m[3] for m in metrics))

tsv('all-changed-calls.tsv', ('scope','chrom','pos','allele_sha256_16','v38_filter','repair_filter','old_record_json','new_record_json'), all_changed)
tsv('fp-changes.tsv', ('scope','change','chrom','pos','type','size','allele_sha256_16'), fp_changes)
tsv('false-call-classes.tsv', ('scope','label','type','size_bin','FP'), fp_classes)
tsv('truth-transitions.tsv', ('scope','truth_id','chrom','pos','type','size','class','v38_category','repair_category'), transitions)
tsv('manta-missed.tsv', ('scope','lane','truth_id','chrom','pos','type','size','class','v38_category','repair_category','change'), misses)
tsv('class-deltas.tsv', ('scope','lane','class','truth','v38_found','repair_found','gained','lost'), classes)
tsv('changed-pass-calls.tsv', ('scope','chrom','pos','type','size','allele_sha256_16','v38_filter','repair_filter','v38_info','repair_info','v38_qual','repair_qual','v38_sample','repair_sample'), changed)
tsv('funnel-counts.tsv', ('scope','label','category','count'), categories)
results['commands'] = {label: json.loads((PANEL / 'calls' / label / 'command.json').read_text()) for label in ('chainrepair-final','chainrepair-final-off','svx-v38') if (PANEL / 'calls' / label / 'command.json').exists()}
results['preserved_binary_sha256'] = hashlib.sha256((PANEL / 'bin/chainrepair-final').read_bytes()).hexdigest()
(OUT / 'results.json').write_text(json.dumps(results, indent=2)+'\n')
for scope in SCOPES:
    for label in ('svx-v38','chainrepair-final','manta'):
        r = results[f'{label}.{scope}']
        print(scope, label, json.dumps(r))
    for prefix in ('deltas','call_deltas','runtime.chainrepair-final','runtime.chainrepair-final-off','runtime.svx-v38'):
        if f'{prefix}.{scope}' in results:
            print(prefix, scope, results[f'{prefix}.{scope}'])
