"""Development-only FP classes, using truth strictly as diagnostic annotation."""
import csv
import importlib.util
from pathlib import Path
PARENT=Path('/home/brentp/src/sv-caller')
PANEL=PARENT/'.sv-harness/realpanel'
OUT=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('sf',PARENT/'scripts/sv-funnel.py')
sf=importlib.util.module_from_spec(spec);spec.loader.exec_module(sf)
rows=[]
scopes=['chr19.sets4']
if (PANEL/'whole/eval-repeatwindow-v1-chr19/bench/summary.json').exists():
 scopes.append('whole.chr19')
for scope in scopes:
 base=(PANEL/'whole/eval-unx2-rec-chr19' if scope.startswith('whole') else PANEL/'scores/svx-v38.chr19.sets4')/'bench/fp.vcf.gz'
 score=PANEL/('whole/eval-repeatwindow-v1-chr19' if scope.startswith('whole') else 'scores/repeatwindow-v1.chr19.sets4')
 old=sf.keys(base)
 truth=list(sf.lines(score/'truth.no-star.vcf.gz'))
 for f in sf.lines(score/'bench/fp.vcf.gz'):
  k=(f[0],int(f[1]),f[3],f[4])
  if k in old:continue
  typ,size,d=sf.size_of(f);pos=int(f[1])
  near=[]
  for t in truth:
   tt,nn,dd=sf.size_of(t)
   if tt in ('DEL','INS') and nn is not None and nn >= 50 and t[0]==f[0] and abs(int(t[1])-pos)<=500:
    near.append((abs(int(t[1])-pos),t,tt,nn,dd))
  near.sort(key=lambda a:a[0])
  if near:
   _,t,tt,nn,dd=near[0]
   category='wrong-type' if tt!=typ else 'wrong-size' if min(size,nn)<0.7*max(size,nn) else 'other-allele'
   nearest=f'{t[0]}:{t[1]} {tt} {nn}'
  else:category='no-truth-within-500bp';nearest=''
  rows.append([scope,f[0],pos,typ,size,category,nearest,d.get('SUPPORT'),d.get('BRIDGE'),d.get('SPAN'),d.get('UNEXP'),d.get('PctSeqSimilarity'),d.get('PctSizeSimilarity'),d.get('StartDistance')])
with (OUT/'development-fp-classes.tsv').open('w') as fh:
 w=csv.writer(fh,delimiter='\t',lineterminator='\n');w.writerow(['scope','chrom','pos','type','size','diagnostic_class','nearest_truth','support','bridge','span','unexplained','sequence_similarity','size_similarity','start_distance']);w.writerows([[v if v is not None and v != '' else '.' for v in row] for row in rows])
for r in rows:print(*r,sep='\t')
