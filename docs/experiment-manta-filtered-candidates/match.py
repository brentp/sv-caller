import subprocess, sys
BASE='.sv-harness/realpanel/whole'
if len(sys.argv) != 2 or sys.argv[1] not in ('chr19','chr20'):
    raise SystemExit('usage: python3 docs/experiment-manta-filtered-candidates/match.py chr19|chr20')
CHR=sys.argv[1]
EVAL=f'{BASE}/eval-mergedseed-v1-{CHR}'
MANTA=f'{BASE}/manta{CHR[-2:]}/results/variants/diploidSV.vcf.gz'
SVX=f'{EVAL}/calls.pass.vcf.gz'


def q(path, fmt):
    return subprocess.check_output(['bcftools','query','-f',fmt,path],text=True).splitlines()

def pair(s):
    if s in ('.','') or ',' not in s: return (0,0)
    a,b=s.split(',')[:2]
    try: return int(a),int(b)
    except ValueError: return (0,0)

def ci(s):
    if s in ('.',''): return (0,0)
    try: a,b=map(int,s.split(',')[:2]); return (a,b)
    except ValueError: return (0,0)

# Label the baseline svx PASS records from raw truth benchmark output.
tpids=set(x.split('\t')[0] for x in q(f'{EVAL}/bench/tp-comp.vcf.gz','%ID\n'))
fprows=q(f'{EVAL}/bench/fp.vcf.gz','%ID\n')
fids=set(x.split('\t')[0] for x in fprows)
svx=[]
for row in q(SVX,'%ID\t%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%INFO/SVLEN\n'):
    id,chrom,pos,end,typ,slen=row.split('\t')
    pos=int(pos)-1
    end=int(end) if end not in ('.','') else pos+abs(int(slen)) if typ=='DEL' and slen not in ('.','') else pos+1
    label='TP' if id in tpids else 'FP' if id in fids else 'UNLABELED'
    svx.append(dict(id=id,chrom=chrom,start=pos,end=end,typ=typ,label=label))

# Direct strict PASS matches from existing analysis; omit these to examine svx-only calls.
matched_ids=set(q(f'{BASE}/ensemble-concordance/{CHR}-strict/tp-comp.vcf.gz','%ID\n'))
manta=[]
fmt='%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%INFO/SVLEN\t%INFO/CIPOS\t%INFO/CIEND\t%FILTER\t%QUAL\t[%PR]\t[%SR]\t[%GT]\t[%GQ]\n'
for row in q(MANTA,fmt):
    cols=row.split('\t')
    if len(cols)!=13: continue
    chrom,pos,end,typ,slen,cipos,ciend,flt,qual,pr,sr,gt,gq=cols
    if typ not in ('DEL','INS','DUP'): continue
    if slen not in ('.','') and abs(int(slen))<50: continue
    if typ=='INS' and slen in ('.','') and all(x in ('.','') for x in (pr,sr)): continue
    pos=int(pos)-1
    end=int(end) if end not in ('.','') else pos+abs(int(slen)) if typ=='DEL' and slen not in ('.','') else pos+1
    ci_s=ci(cipos); ci_e=ci(ciend)
    # Evidence means any alt PR or SR count. Keep all final Manta candidates, regardless of FILTER.
    pra=pair(pr)[1]; sra=pair(sr)[1]
    manta.append(dict(chrom=chrom,typ=typ,start=pos,end=end,lo_s=pos+ci_s[0]-100,hi_s=pos+ci_s[1]+100,lo_e=end+ci_e[0]-100,hi_e=end+ci_e[1]+100,flt=flt,qual=qual,alt=pra+sra,pr=pra,sr=sra,gt=gt,gq=gq))

# Frozen broad match: same type; DEL start and end each within 100 bp plus candidate CI;
# INS/DUP position within 100 bp plus candidate CI. No sequence or size agreement.

def hit(c,m):
    if c['chrom']!=m['chrom'] or c['typ']!=m['typ']: return False
    if c['typ']=='DEL':
        return m['lo_s']<=c['start']<=m['hi_s'] and m['lo_e']<=c['end']<=m['hi_e']
    return m['lo_s']<=c['start']<=m['hi_s']

counts={label:{'all':0,'filtered_alt':0,'any_alt':0,'none':0,'broad_pass_candidate':0,'strictmatched':0} for label in ('TP','FP','UNLABELED')}
for c in svx:
    d=counts[c['label']]; d['all']+=1
    if c['id'] in matched_ids: d['strictmatched']+=1
    ms=[m for m in manta if hit(c,m)]
    passing=[m for m in ms if m['flt']=='PASS']
    filtered=[m for m in ms if m['flt']!='PASS']
    filtered_alt=[m for m in filtered if m['alt']>0]
    any_alt=[m for m in ms if m['alt']>0]
    if passing: d['broad_pass_candidate']+=1
    if filtered_alt: d['filtered_alt']+=1
    if any_alt: d['any_alt']+=1
    if not ms: d['none']+=1
print('Rule: direct strict PASS match OR same-type non-PASS Manta record with PR_alt+SR_alt > 0; DEL both ends within 100bp + Manta CI; INS/DUP start within 100bp + CI; size >=50 where known')
print('Counts over baseline svx PASS calls labelled by Truvari. This prints aggregates only; no records are listed.')
for lab,d in counts.items():
    print(lab,d)
# The experiment concerns svx-only calls: not direct strict matches to Manta PASS.
print('svx-only (not strict PASS-match):')
for lab in ('TP','FP'):
    cs=[c for c in svx if c['label']==lab and c['id'] not in matched_ids]
    kept=[]
    for c in cs:
        ms=[m for m in manta if hit(c,m)]
        if any(m['alt']>0 for m in ms): kept.append(c)
    print(lab,'total',len(cs),'kept_by_any_Manta_candidate_alt_evidence',len(kept),'removed',len(cs)-len(kept))
# Save the frozen evidence-rule subset for a strict truth benchmark.
selected=[]
for c in svx:
    if c['label'] not in ('TP','FP'): continue
    if c['id'] in matched_ids or any(hit(c,m) and m['flt']!='PASS' and m['alt']>0 for m in manta): selected.append(c['id'])
with open(f'/tmp/manta-filtered-union-{CHR}.ids','w') as out:
    out.write('\n'.join(selected)+'\n')
print('union_strict_or_filtered_alt_ids_written',len(selected),'to',f'/tmp/manta-filtered-union-{CHR}.ids')
# Report filter category counts for kept matches, and PASS-vs-filtered status.
from collections import Counter
for lab in ('TP','FP'):
    cs=[c for c in svx if c['label']==lab and c['id'] not in matched_ids]
    cats=Counter()
    for c in cs:
        ms=[m for m in manta if hit(c,m) and m['flt']!='PASS' and m['alt']>0]
        if ms:
            cats.update(m['flt'] for m in ms)
    print(lab,'filtered_record_filters_with_alt_support',dict(cats))
