import pysam,re,pathlib
ROOT=pathlib.Path('/home/brentp/src/sv-caller'); D=pathlib.Path('/tmp/manta-only-asm/overlap'); out=pathlib.Path('/tmp/manta-only-asm/proposals.vcf')
ref=pysam.FastaFile(str(ROOT/'.sv-harness/realpanel/chr19-chr20-reference.fa'))
contigs={}
with open(D/'contigs.fa') as f:
 name=None; seq=[]
 for line in f:
  line=line.strip()
  if line.startswith('>'):
   if name:contigs[name]=''.join(seq)
   name=line[1:].split()[0];seq=[]
  else:seq.append(line)
 if name:contigs[name]=''.join(seq)
rows={}
f=pysam.AlignmentFile(str(D/'aln.sam'),'r')
for a in f:
 if a.is_unmapped or a.mapping_quality<20:continue
 m=re.match(r'u(\d+)_(\d+)_',a.reference_name)
 if not m:continue
 idx,lo=map(int,m.groups()); rpos=a.reference_start; lead_hard=a.cigartuples[0][1] if a.cigartuples and a.cigartuples[0][0]==5 else 0; qpos=lead_hard; seq=contigs.get(a.query_name,''); qseq=a.query_sequence or seq
 for op,n in a.cigartuples or []:
  if op==1 and n>=30:
   boundary=lo+rpos
   if boundary<=0:break
   pos=boundary; anchor=ref.fetch('chr19',pos-1,pos).upper(); ins=qseq[qpos-lead_hard:qpos-lead_hard+n]
   if len(ins)==n:
    row=(pos,anchor,anchor+ins,'INS',n,boundary)
    rows.setdefault(row,set()).add((idx,a.query_name,a.mapping_quality))
  elif op==2 and n>=30:
   start=lo+rpos
   if start<=0:break
   pos=start; refallele=ref.fetch('chr19',start-1,start+n).upper()
   if len(refallele)==n+1:
    row=(pos,refallele,refallele[0],'DEL',-n,start+n)
    rows.setdefault(row,set()).add((idx,a.query_name,a.mapping_quality))
  if op in (0,1,4,7,8):qpos+=n
  if op in (0,2,3,7,8):rpos+=n
head=pysam.VariantHeader(); head.add_meta('fileformat',value='VCFv4.2'); head.add_meta('source',value='independent_exact_overlap_layout_BWA_contig_candidates'); head.contigs.add('chr19',length=58617616)
for id,num,typ,desc in [('SVTYPE','1','String','Structural variant type'),('SVLEN','1','Integer','Length of structural variant'),('END','1','Integer','End position')]:head.info.add(id,num,typ,desc)
head.formats.add('GT','1','String','Genotype')
head.add_sample('HG002')
with pysam.VariantFile(str(out),'w',header=head) as v:
 for i,(row,evidence) in enumerate(sorted(rows.items())):
  pos,refa,alta,typ,svlen,end=row
  r=v.new_record(contig='chr19',start=pos-1,stop=pos-1+len(refa),id=f'OL{i}',alleles=(refa,alta),filter='PASS')
  r.info['SVTYPE']=typ;r.info['SVLEN']=svlen;r.samples['HG002']['GT']=(None,None)
  v.write(r)
print('rows',len(rows),'vcf',out)
for row,evidence in sorted(rows.items()): print(row[0],row[3],row[4],row[1],row[2],len(evidence),sorted(evidence)[:4])
