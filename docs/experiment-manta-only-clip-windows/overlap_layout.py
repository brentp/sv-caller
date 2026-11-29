import pysam, subprocess, pathlib, collections, re
ROOT=pathlib.Path('/home/brentp/src/sv-caller'); TMP=pathlib.Path('/tmp/manta-only-asm'); WIN=TMP/'windows'; OUT=TMP/'overlap'
OUT.mkdir(exist_ok=True)
ref=pysam.FastaFile(str(ROOT/'.sv-harness/realpanel/chr19-chr20-reference.fa'))
basep=ROOT/'.sv-harness/realpanel/whole/eval-mergedseed-v1-chr19/bench/tp-base.vcf.gz'; mantap=ROOT/'.sv-harness/realpanel/whole/eval-manta-chr19/bench/tp-base.vcf.gz'
def rows(p): return list(pysam.VariantFile(str(p)).fetch('chr19'))
def key(r): return (r.contig,r.pos,r.info.get('SVTYPE'),r.info.get('SVLEN'))
bkeys={key(r) for r in rows(basep)}; targets=[r for r in rows(mantap) if key(r) not in bkeys][:24]
# One cached chr19 strict TP-comp and FP as small specificity controls.
tp=next(r for r in rows(ROOT/'.sv-harness/realpanel/whole/eval-mergedseed-v1-chr19/bench/tp-comp.vcf.gz') if r.pos==620925)
fp=next(r for r in rows(ROOT/'.sv-harness/realpanel/whole/eval-mergedseed-v1-chr19/bench/fp.vcf.gz') if r.pos==544912)
targets += [tp, fp]
# Capture only indexed local ref windows and mapping reads one window at a time.
refs=[]; contigs=[]; stats=[]; rc=str.maketrans('ACGTN','TGCAN')
def rcseq(s): return s.translate(rc)[::-1]
for i,t in enumerate(targets):
 pos=t.pos; end=t.stop; lo=max(0,pos-5000); hi=min(ref.get_reference_length('chr19'),end+5000)
 refs.append((f'w{i}',ref.fetch('chr19',lo,hi).upper(),lo,hi))
 bam=pysam.AlignmentFile(str(ROOT/'.sv-harness/realpanel/whole/chr19.bam'),'rb')
 seqs=[]
 for q in bam.fetch('chr19',lo,hi):
  if q.is_unmapped or q.is_secondary or q.is_supplementary or q.is_duplicate or q.mapping_quality<20 or q.query_sequence is None: continue
  s=q.query_sequence.upper()
  if len(s)>=80 and 'N' not in s: seqs.append(s)
 bam.close()
 counts=collections.Counter(seqs); reads=list(counts)
 # Exact 40-base suffix/prefix overlaps. Each read extends only with the longest
 # available overlap; output maximal deterministic greedy paths (max 5 extensions).
 k=40; prefix=collections.defaultdict(list)
 for j,s in enumerate(reads): prefix[s[:k]].append(j)
 ext={j:[] for j in range(len(reads))}
 for j,s in enumerate(reads):
  cand=prefix.get(s[-k:],[])
  for h in cand:
   if h!=j and reads[h]!=s and len(s)+len(reads[h])-k<=10000: ext[j].append(h)
 # From each unique read, follow the most-supported extension; cap distinct paths and length.
 made=set(); npaths=0
 for seed in range(len(reads)):
  path=[seed]; seen={seed}; seq=reads[seed]
  for _ in range(5):
   choices=[h for h in ext[path[-1]] if h not in seen]
   if not choices: break
   h=max(choices,key=lambda x:(counts[reads[x]],-x)); seq+=reads[h][k:]; path.append(h); seen.add(h)
  if len(path)<2 or seq in made: continue
  made.add(seq); npaths+=1
  contigs.append((f'c{i}_{npaths}',i,seq,len(path)))
 stats.append((i,pos,t.info.get('SVTYPE'),t.info.get('SVLEN'),len(seqs),len(reads),npaths))
print('WINDOWS',*stats,sep='\n')
# Merge overlapping local reference intervals before contig alignment. This avoids
# duplicate reference copies lowering MAPQ at adjacent candidate windows.
merged=[]
for _,_,lo,hi in sorted(refs,key=lambda x:x[2]):
 if merged and lo<=merged[-1][1]: merged[-1]=(merged[-1][0],max(merged[-1][1],hi))
 else: merged.append((lo,hi))
with open(OUT/'ref.fa','w') as f:
 for j,(lo,hi) in enumerate(merged):f.write(f'>u{j}_{lo}_{hi}\n{ref.fetch("chr19",lo,hi).upper()}\n')
with open(OUT/'contigs.fa','w') as f:
 for name,i,s,n in contigs:f.write(f'>{name} window={i} reads={n}\n{s}\n')
# One index of the merged bounded reference intervals; map assembled contigs.
subprocess.run(['bwa','index',str(OUT/'ref.fa')],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
with open(OUT/'aln.sam','w') as f: subprocess.run(['bwa','mem','-a','-T','20',str(OUT/'ref.fa'),str(OUT/'contigs.fa')],check=True,stdout=f,stderr=subprocess.DEVNULL)
with open(OUT/'aln.sam') as f:
 for l in f:
  if l.startswith('@'):continue
  a=l.rstrip().split('\t'); qname,flag,rname,pos,mapq,cigar=a[:6]
  if rname=='*' or int(flag)&4:continue
  w=int(qname.split('_')[0][1:]); target=targets[w]; typ=target.info.get('SVTYPE'); sz=target.info.get('SVLEN'); sz=abs(int((sz[0] if isinstance(sz,tuple) else sz) or 0))
  ops=[(int(n),op) for n,op in re.findall(r'(\d+)([MIDNSHP=X])',cigar)]
  big=[(n,op) for n,op in ops if op in 'ID' and n>=30]
  if big:print('BIG',w,target.pos,typ,sz,qname,rname,pos,mapq,cigar,'indels',big)
