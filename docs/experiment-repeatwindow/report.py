"""Reproduce repeatwindow panel diagnostics; run with uv run --no-project.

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
        writer.writerows([[v if v is not None and v != '' else '.' for v in row] for row in rows])


def key(f):
    return f[0], int(f[1]), f[3], f[4]


def comparable_record(f, scope):
    out = f[:2] + f[3:]
    if scope.startswith('whole.'):
        # Cached unx2-rec baseline differs from v38 only in optional novel INFO.
        out = out.copy()
        out[6] = ';'.join(v for v in out[6].split(';') if v.split('=')[0] not in ('UNX','EXP','UFRAG'))
    return out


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
if (PANEL / 'whole/eval-repeatwindow-v1-chr20/bench/summary.json').exists():
    SCOPES += ['whole.chr19', 'whole.chr20']
results = {}
paired = []
misses, classes, changed, categories, transitions, fp_changes, fp_classes = [], [], [], [], [], [], []
for scope in SCOPES:
    lanes = {}
    for label in ('svx-v38', 'repeatwindow-v1', 'manta'):
        out, calls = paths(scope, label)
        rows, summary = funnel.funnel(out / 'bench', out / 'truth.no-star.vcf.gz', out / 'confident.bed', calls)
        bench = json.loads((out / 'bench/summary.json').read_text())
        ids = {key(f): (f[2] if f[2] != '.' else f"{f[0]}:{f[1]}:{funnel.size_of(f)[0]}:{funnel.size_of(f)[1]}:{hashlib.sha256((f[3]+'>'+f[4]).encode()).hexdigest()[:16]}") for f in funnel.lines(out / 'truth.no-star.vcf.gz')}
        mapping = {t['key']: (t, cat) for t, cat in rows}
        lanes[label] = mapping
        counts = collections.Counter(c for _, c in rows)
        summary['strict_bench'] = {k: bench[k] for k in ('TP-base', 'TP-comp', 'FP', 'FN', 'base cnt', 'precision', 'recall')}
        summary['strict']['TP-comp'] = bench['TP-comp']
        summary['location']['TP-comp'] = bench['TP-comp'] + summary['location']['ins_wrong_length_moved'] + summary['location']['unknown_ins_tp']
        summary['categories'] = dict(counts)
        results[f'{label}.{scope}'] = summary
        for cat, n in sorted(counts.items()):
            categories.append((scope, label, cat, n))
    fps = {}
    for label in ('svx-v38', 'repeatwindow-v1', 'manta'):
        out, _ = paths(scope, label)
        fps[label] = {key(f): f for f in funnel.lines(out / 'bench/fp.vcf.gz')}
        counter = collections.Counter()
        for f in fps[label].values():
            typ, size, _ = funnel.size_of(f)
            bin_ = 'unknown' if size is None else '50-99' if size < 100 else '100-299' if size < 300 else '300-999' if size < 1000 else '1k+'
            counter[(typ, bin_)] += 1
        fp_classes.extend((scope, label, typ, bin_, count) for (typ, bin_), count in sorted(counter.items()))
    for label, other, change in [('svx-v38','repeatwindow-v1','removed'),('repeatwindow-v1','svx-v38','added')]:
        for k in sorted(fps[label].keys() - fps[other].keys()):
            f = fps[label][k]
            typ, size, _ = funnel.size_of(f)
            fp_changes.append((scope, change, f[0], f[1], typ, size, hashlib.sha256((f[3]+'>'+f[4]).encode()).hexdigest()[:16]))
    assert set(lanes['svx-v38']) == set(lanes['repeatwindow-v1']) == set(lanes['manta'])
    baseline_bed = paths(scope, 'svx-v38')[0] / 'confident.bed'
    assert all((paths(scope, label)[0] / 'confident.bed').read_bytes() == baseline_bed.read_bytes()
               for label in ('repeatwindow-v1', 'manta'))
    base, test, manta = (lanes[l] for l in ('svx-v38', 'repeatwindow-v1', 'manta'))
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
        for change, keys in [('gained', x-b), ('lost', b-x)]:
            for k in sorted(keys):
                t, cat = test[k]
                paired.append((scope, lane, change, ids[k], t['chrom'], t['pos'], t['type'], t['size'], hashlib.sha256((k[2]+'>'+k[3]).encode()).hexdigest(), base[k][1], cat))
        for k in sorted(m-x):
            t, cat = test[k]
            misses.append((scope, lane, ids[k], t['chrom'], t['pos'], t['type'], t['size'], t['cls'], base[k][1], cat,
                           'new miss' if k in b else 'unchanged miss'))
        for cls in sorted({t['cls'] for t, _ in test.values()}):
            group = {k for k, (t, _) in test.items() if t['cls'] == cls}
            classes.append((scope, lane, cls, len(group), len(b & group), len(x & group), len((x-b)&group), len((b-x)&group)))
    results[f'deltas.{scope}'] = gains
    raw = {}
    for label in ('svx-v38', 'repeatwindow-v1'):
        _, path = paths(scope, label)
        raw[label] = {key(f): f for f in funnel.lines(path)}
    b, x = raw['svx-v38'], raw['repeatwindow-v1']
    pass_b = {k for k, f in b.items() if f[6] == 'PASS'}
    pass_x = {k for k, f in x.items() if f[6] == 'PASS'}
    results[f'exact_pass_deltas.{scope}'] = dict(gained=len(pass_x-pass_b), lost=len(pass_b-pass_x))
    scored = {}
    for label in ('svx-v38', 'repeatwindow-v1'):
        dest, _ = paths(scope,label)
        scored[label] = funnel.keys(dest/'bench/tp-comp.vcf.gz') | funnel.keys(dest/'bench/fp.vcf.gz')
    sb,sx = scored['svx-v38'],scored['repeatwindow-v1']
    results[f'exact_scored_call_deltas.{scope}'] = dict(gained=len(sx-sb), lost=len(sb-sx))
    nchanged = 0
    for k in sorted(b.keys() | x.keys()):
        old, new = b.get(k), x.get(k)
        if old is not None and new is not None and comparable_record(old, scope) == comparable_record(new, scope):
            continue
        nchanged += 1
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
        log = (PANEL / 'whole' / f'repeatwindow-v1.{chrom}.log').read_text()
        wall = re.search(r'Elapsed \(wall clock\) time .*: (\S+)', log)
        rss = re.search(r'Maximum resident set size \(kbytes\): (\d+)', log)
        thread = re.search(r'read threading: (\d+) coherent entry/exit checks, (\d+) extensions pruned', log)
        wc = re.search(r'repeatwindow: ([^\n]+)', log)
        results[f'runtime.repeatwindow-v1.{scope}'] = dict(wall_s=elapsed(wall[1]), max_rss_kib=int(rss[1]), checks=int(thread[1]), pruned=int(thread[2]), repeatwindow_counts={k:int(v) for k,v in re.findall(r'(\w+)=(\d+)',wc[1])})
        continue
    cores = (PANEL / 'scores' / f'.repeatwindow-v1.{scope}' / 'cores.bed').read_text().splitlines()
    for label in ('repeatwindow-v1', 'repeatwindow-off', 'svx-v38'):
        metrics = []
        window_counts = collections.Counter()
        for row in cores:
            chrom, start, _ = row.split()[:3]
            name = f'{chrom}_{int(start)/1_000_000:04.1f}M'.replace('.0M', 'M')
            path = PANEL / 'calls' / label / f'{name}.log'
            if not path.exists():
                continue
            text = path.read_text()
            wall = re.search(r'Elapsed \(wall clock\) time .*: (\S+)', text)
            rss = re.search(r'Maximum resident set size \(kbytes\): (\d+)', text)
            thread = re.search(r'read threading: (\d+) coherent entry/exit checks, (\d+) extensions pruned', text)
            summary_line = re.search(r'repeatwindow: ([^\n]+)', text)
            if summary_line:
                window_counts.update({k:int(v) for k,v in re.findall(r'(\w+)=(\d+)', summary_line[1])})
            if wall and rss:
                metrics.append((elapsed(wall[1]), int(rss[1]), int(thread[1]) if thread else 0, int(thread[2]) if thread else 0))
        if metrics:
            results[f'runtime.{label}.{scope}'] = dict(windows=len(metrics), sum_wall_s=sum(m[0] for m in metrics),
                max_rss_kib=max(m[1] for m in metrics), repeatwindow_counts=dict(window_counts), checks=sum(m[2] for m in metrics), pruned=sum(m[3] for m in metrics))

tsv('paired-truth-alleles.tsv', ('scope','lane','change','truth_id','chrom','pos','type','size','allele_sha256','v38_category','repeatwindow_category'), paired)
tsv('fp-changes.tsv', ('scope','change','chrom','pos','type','size','allele_sha256_16'), fp_changes)
tsv('false-call-classes.tsv', ('scope','label','type','size_bin','FP'), fp_classes)
tsv('truth-transitions.tsv', ('scope','truth_id','chrom','pos','type','size','class','v38_category','repeatwindow_category'), transitions)
tsv('manta-missed.tsv', ('scope','lane','truth_id','chrom','pos','type','size','class','v38_category','repeatwindow_category','change'), misses)
tsv('class-deltas.tsv', ('scope','lane','class','truth','v38_found','repeatwindow_found','gained','lost'), classes)
tsv('changed-pass-calls.tsv', ('scope','chrom','pos','type','size','allele_sha256_16','v38_filter','repeatwindow_filter','v38_info','repeatwindow_info','v38_qual','repeatwindow_qual','v38_sample','repeatwindow_sample'), changed)
tsv('funnel-counts.tsv', ('scope','label','category','count'), categories)
results['commands'] = {label: json.loads((PANEL / 'calls' / label / 'command.json').read_text()) for label in ('repeatwindow-v1','repeatwindow-off','svx-v38')}
results['preserved_binary_sha256'] = hashlib.sha256((OUT.parent.parent / 'target-repeatwindow/release/svx').read_bytes()).hexdigest()
(OUT / 'results.json').write_text(json.dumps(results, indent=2)+'\n')
for scope in SCOPES:
    for label in ('svx-v38','repeatwindow-v1','manta'):
        r = results[f'{label}.{scope}']
        print(scope, label, json.dumps(r))
    for prefix in ('deltas','call_deltas','runtime.repeatwindow-v1','runtime.repeatwindow-off','runtime.svx-v38'):
        if f'{prefix}.{scope}' in results:
            print(prefix, scope, results[f'{prefix}.{scope}'])
