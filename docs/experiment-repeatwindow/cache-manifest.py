"""Hash the actual immutable inputs/outputs used by this recorded experiment."""
import hashlib
import json
from pathlib import Path
OUT=Path(__file__).resolve().parent
PANEL=Path('/home/brentp/src/sv-caller/.sv-harness/realpanel')
entries=[]
def add(path,role):
 entries.append(dict(path=str(path),role=role,bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
for off in sorted((PANEL/'calls/repeatwindow-off').glob('*.vcf')):
 name=off.name
 for label in ['svx-v38','repeatwindow-v1','repeatwindow-off']:
  add(PANEL/'calls'/label/name, label)
 add(PANEL/'manta'/off.stem/'results/variants/diploidSV.vcf.gz','manta')
for chrom in ['chr19','chr20']:
 for tag in ['unx2-rec','repeatwindow-v1']:
  add(PANEL/'whole'/f'{tag}.{chrom}.vcf.gz',tag)
 add(PANEL/'whole'/f'manta{chrom[3:]}/results/variants/diploidSV.vcf.gz','manta')
 for label in ['unx2-rec','repeatwindow-v1','manta']:
  folder=PANEL/'whole'/f'eval-{label}-{chrom}'
  for name in ['confident.bed','truth.no-star.vcf.gz','bench/summary.json']:
   add(folder/name,label+' whole evaluation')
for scope in ['chr19.sets4','chr20.wide']:
 for label in ['svx-v38','repeatwindow-v1','manta']:
  folder=PANEL/'scores'/f'{label}.{scope}'
  for name in ['confident.bed','truth.no-star.vcf.gz','bench/summary.json']:
   add(folder/name,label+' panel evaluation')
(OUT/'cache-manifest.json').write_text(json.dumps(entries,indent=2)+'\n')
print(f'{len(entries)} cache files hashed')
