"""Reference-window coverage and chr19 causal classes; never feeds production.

This uses exact truth alleles for joins. Coordinates here are diagnostic only.
chr20 coverage is aggregated, without event inspection or algorithm selection.
"""
import collections
import csv
import gzip
import hashlib
import importlib.util
import json
import statistics
from pathlib import Path

PARENT = Path('/home/brentp/src/sv-caller')
PANEL = PARENT / '.sv-harness/realpanel'
OUT = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('sf', PARENT / 'scripts/sv-funnel.py')
sf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sf)

def read_windows(chrom, whole=False):
    baseline, supplemental, events, reads = [], [], [], []
    logs = [PANEL/'whole'/f'repeatwindow-v1.{chrom}.log'] if whole else sorted((PANEL/'calls/repeatwindow-v1').glob(f'{chrom}_*.log'))
    for path in logs:
        for line in path.read_text().splitlines():
            if line.startswith('repeatwindow-window\t'):
                f = line.split('\t')
                if f[4] == 'baseline-skipped':
                    continue
                row = (f[1], int(f[2]), int(f[3]), path.stem, f[4])
                (baseline if f[4] == 'baseline' else supplemental).append(row)
                reads.append((*row, *f[5:]))
            elif line.startswith('repeatwindow-event\t'):
                f = line.split('\t')
                events.append((f[1], int(f[2]), int(f[3]), f[4], int(f[5]), int(f[6]), int(f[7]), path.stem))
    return baseline, supplemental, events, reads

def covered(ws, chrom, lo, hi):
    return any(w[0] == chrom and w[1] <= lo and w[2] >= hi for w in ws)

def load(scope, label):
    if scope.startswith('whole.'):
        chrom=scope.split('.')[1]
        tag='unx2-rec' if label=='svx-v38' else label
        score=PANEL/'whole'/f'eval-{tag}-{chrom}'
        calls=PANEL/'whole'/f'{tag}.{chrom}.vcf.gz'
    else:
        score = PANEL/'scores'/f'{label}.{scope}'
        calls = PANEL/'scores'/f'.{label}.{scope}'/'calls.vcf.gz'
    rows, summary = sf.funnel(score/'bench', score/'truth.no-star.vcf.gz', score/'confident.bed', calls)
    return rows, summary, calls, score

def write(name, header, rows):
    opener = gzip.open if name.endswith('.gz') else open
    with opener(OUT/name, 'wt') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(header); w.writerows([[v if v is not None and v != '' else '.' for v in row] for row in rows])

summary = {}
coverage_rows, causal, call_sources, read_rows = [], [], [], []
scopes=[('chr19','chr19.sets4'),('chr20','chr20.wide')]
if (PANEL/'whole/eval-repeatwindow-v1-chr20/bench/summary.json').exists():
    scopes += [('chr19','whole.chr19'),('chr20','whole.chr20')]
for chrom, scope in scopes:
    whole=scope.startswith('whole.')
    baseline, supplemental, events, reads = read_windows(chrom, whole)
    reads=[(*r[:3], scope+':'+r[3], *r[4:]) for r in reads]
    read_rows.extend(reads)
    old, _, oldcalls, oldscore = load(scope, 'svx-v38')
    new, _, newcalls, newscore = load(scope, 'repeatwindow-v1')
    oldcat = {t['key']:cat for t,cat in old}
    aggregate = collections.Counter()
    shortfalls = collections.defaultdict(list)
    for t, cat in new:
        pos = t['pos']
        end = pos + (t['size'] if t['type'] == 'DEL' else 0)
        # VCF POS is the preceding base, i.e. the zero-based event breakpoint
        # convention used by svx. One-base representation differences are small
        # relative to the required 100 bp flank; TR bounds use unchanged funnel.
        bp = (pos-100, end+100)
        tr = (t['lo'],t['hi'])
        values = []
        for tag,(lo,hi) in [('breakpoint', bp), ('truth_repeat', tr)]:
            for label, ws in [('baseline', baseline), ('candidate', baseline+supplemental)]:
                gaps = [max(0,w[1]-lo)+max(0,hi-w[2]) for w in ws if w[0]==chrom and w[1] <= hi and w[2] >= lo]
                if gaps and min(gaps)>0:
                    shortfalls[f'{tag}.{label}.partial_shortfall'].append(min(gaps))
            b = covered(baseline, chrom, lo, hi)
            x = b or covered(supplemental, chrom, lo, hi)
            aggregate[f'{tag}.baseline_contained'] += b
            aggregate[f'{tag}.candidate_contained'] += x
            aggregate[f'{tag}.newly_contained'] += x and not b
            if oldcat[t['key']] != 'strict':
                aggregate[f'missed_strict.{tag}.baseline_not_contained'] += not b
                aggregate[f'missed_strict.{tag}.candidate_not_contained'] += not x
                aggregate[f'missed_strict.{tag}.newly_contained'] += x and not b
            if oldcat[t['key']] != 'strict' and cat == 'strict':
                aggregate[f'gained_strict.{tag}.newly_contained'] += x and not b
            values.extend([int(b),int(x)])
        aggregate['truth'] += 1
        if oldcat[t['key']] != cat:
            aggregate['changed_category'] += 1
        if chrom == 'chr19':
            digest = hashlib.sha256((t['key'][2]+'>'+t['key'][3]).encode()).hexdigest()
            coverage_rows.append((scope,chrom,pos,t['type'],t['size'],digest,*values,oldcat[t['key']],cat))
            if oldcat[t['key']] != cat:
                causal.append((scope, chrom, pos, t['type'], t['size'], digest, oldcat[t['key']],cat,*values))
    for kind in ('baseline', 'supplement'):
        group = [r for r in reads if r[4] == kind]
        aggregate[f'{kind}.selected_read_observations'] = sum(int(r[5].split('=')[1]) for r in group)
        aggregate[f'{kind}.recruited_observations'] = sum(int(r[6].split('=')[1]) for r in group)
        aggregate[f'{kind}.near_max_2800bp'] = sum(r[2]-r[1] >= 2800 for r in group)
        aggregate[f'{kind}.max_length'] = max((r[2]-r[1] for r in group), default=0)
    skipped = 0
    logs=[PANEL/'whole'/f'repeatwindow-v1.{chrom}.log'] if whole else (PANEL/'calls/repeatwindow-v1').glob(f'{chrom}_*.log')
    for p in logs:
        skipped += sum('\tbaseline-skipped' in line for line in p.read_text().splitlines())
    aggregate['baseline_skipped_over_cap'] = skipped
    aggregate['baseline_windows'] = len(baseline)
    aggregate['supplement_windows'] = len(supplemental)
    summary[scope] = dict(aggregate)
    summary[scope]['partial_shortfalls'] = {k:dict(n=len(v), median_bp=statistics.median(v)) for k,v in shortfalls.items()}
    if chrom != 'chr19':
        continue
    old_pass = {tuple([f[0],int(f[1]),f[3],f[4]]):f for f in sf.lines(oldcalls) if f[6]=='PASS'}
    new_pass = {tuple([f[0],int(f[1]),f[3],f[4]]):f for f in sf.lines(newcalls) if f[6]=='PASS'}
    tp = sf.keys(newscore/'bench/tp-comp.vcf.gz')
    fp = sf.keys(newscore/'bench/fp.vcf.gz')
    for key in sorted(new_pass.keys()-old_pass.keys()):
        f=new_pass[key]; typ,size,d = sf.size_of(f)
        if size is None or size < 50:
            continue
        pos = int(f[1]); end = int(d.get('END',pos))
        matches = [e for e in events if e[0]==chrom and e[3]=='supplement' and abs(e[4]-pos)<=1 and abs(e[6])==size]
        bw = [w for w in baseline if w[0]==chrom and w[1]<=pos<=w[2]]
        for m in matches or [None]:
            call_sources.append((scope,chrom,pos,typ,size,'TP-comp' if key in tp else 'FP' if key in fp else 'unscored',
                hashlib.sha256((f[3]+'>'+f[4]).encode()).hexdigest(),d.get('TR',''),
                ';'.join(f'{w[1]}-{w[2]}' for w in bw), f'{m[1]}-{m[2]}' if m else '',
                covered(baseline,chrom,pos-100,end+100),
                covered(supplemental,chrom,pos-100,end+100)))

write('development-window-coverage.tsv', ['scope','chrom','pos','type','size','truth_allele_sha256','bp_baseline','bp_candidate','tr_baseline','tr_candidate','v38_category','candidate_category'], coverage_rows)
write('development-boundary-transitions.tsv', ['scope','chrom','pos','type','size','truth_allele_sha256','v38_category','candidate_category','bp_baseline','bp_candidate','tr_baseline','tr_candidate'], causal)
write('development-call-sources.tsv', ['scope','chrom','pos','type','size','strict_class','allele_sha256','TR','baseline_windows','supplement_window','bp_baseline','bp_supplement'], call_sources)
write('window-read-effects.tsv.gz', ['chrom','start','end','slice','kind','reads','recruited'], read_rows)
(OUT/'boundary-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
