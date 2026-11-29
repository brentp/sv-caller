import gzip, pysam, math, statistics, time, hashlib
from collections import Counter
bam=pysam.AlignmentFile('.sv-harness/realpanel/whole/chr19.bam','rb')
fa=pysam.FastaFile('.sv-harness/realpanel/chr19-chr20-reference.fa')
def kmers(s,k=31):
 s=s.upper(); out=set()
 for i in range(len(s)-k+1):
  kmer=s[i:i+k]
  if set(kmer) <= set('ACGT'):
   rc=kmer.translate(str.maketrans('ACGT','TGCA'))[::-1]
   out.add(min(kmer,rc))
 return out
def records(path,limit=20):
 out=[]
 with gzip.open(path,'rt') as f:
  for line in f:
   if line[0]=='#': continue
   a=line.rstrip().split('\t'); pos=int(a[1])-1; ref=a[3]; alt=a[4]
   if '<' in alt or len(ref)==len(alt) or max(len(ref),len(alt))<50 or max(len(ref),len(alt))>3000: continue
   out.append((hashlib.sha256(line.encode()).hexdigest(), (a[0],pos,ref,alt,a[6],a[7])))
 return [r for _,r in sorted(out)[:limit]]
def count(rec):
 chrom,pos,ref,alt,filt,info=rec; l=max(0,pos-200); r=pos+len(ref)+200
 left=fa.fetch(chrom,l,pos); right=fa.fetch(chrom,pos+len(ref),r)
 if not left or not right:return None
 rh=left+ref+right; ah=left+alt+right
 rk=kmers(rh)-kmers(ah); ak=kmers(ah)-kmers(rh)
 if not rk or not ak:return None
 rc=Counter(); ac=Counter(); n=0
 for read in bam.fetch(chrom,l,r):
  if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate or not read.query_sequence:continue
  seq=read.query_sequence.upper(); ks=kmers(seq)
  rc.update(ks&rk); ac.update(ks&ak);n+=1
 cr=sum(rc.values())/len(rk); ca=sum(ac.values())/len(ak)
 if cr+ca<=0: chi=float('nan')
 else: chi=(cr-ca)**2/(cr+ca)*2
 return n,len(rk),len(ak),cr,ca,chi
groups={}
for label,path in [('TP','.sv-harness/realpanel/whole/eval-mergedseed-v1-chr19/bench/tp-comp.vcf.gz'),('FP','.sv-harness/realpanel/whole/eval-mergedseed-v1-chr19/bench/fp.vcf.gz')]:
 vals=[]; t=time.time()
 for rec in records(path):
  x=count(rec)
  if x: vals.append(x)
 print(label,'n=',len(vals),'seconds=',round(time.time()-t,2),'altcov_med=',round(statistics.median(x[4] for x in vals),2),'chi_med=',round(statistics.median(x[5] for x in vals if math.isfinite(x[5])),2))
 print('refcov_med=',round(statistics.median(x[3] for x in vals),2),'altcov_med=',round(statistics.median(x[4] for x in vals),2),'chi_med=',round(statistics.median(x[5] for x in vals if math.isfinite(x[5])),2))
 groups[label]=vals
tp=groups['TP']; fp=groups['FP']
for idx,name,invert in [(4,'alt-kmer-coverage',False),(5,'chi-square',True)]:
 pairs=[(a[idx],b[idx]) for a in tp for b in fp if math.isfinite(a[idx]) and math.isfinite(b[idx])]
 auc=sum((a < b if invert else a > b)+.5*(a==b) for a,b in pairs)/len(pairs)
 print(name,'AUC=',round(auc,3),'n_pairs=',len(pairs))
