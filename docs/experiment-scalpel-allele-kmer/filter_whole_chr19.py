import gzip, pysam, hashlib, argparse
from collections import Counter
parser=argparse.ArgumentParser()
parser.add_argument('--input',default='.sv-harness/realpanel/whole/mergedseed-v1.chr19.vcf.gz')
parser.add_argument('--output',default='/tmp/mergedseed-kmer20.chr19.vcf')
args=parser.parse_args()
FA='.sv-harness/realpanel/chr19-chr20-reference.fa'; BAM='.sv-harness/realpanel/whole/chr19.bam'
IN=args.input; OUT=args.output
fa=pysam.FastaFile(FA); bam=pysam.AlignmentFile(BAM,'rb')
def kmers(s,k=31):
 s=s.upper(); out=set(); tab=str.maketrans('ACGT','TGCA')
 for i in range(len(s)-k+1):
  x=s[i:i+k]
  if set(x)<=set('ACGT'): out.add(min(x,x.translate(tab)[::-1]))
 return out
def chisq(chrom,pos,ref,alt):
 p=pos-1; l=max(0,p-200); r=p+len(ref)+200
 left=fa.fetch(chrom,l,p);right=fa.fetch(chrom,p+len(ref),r)
 if not left or not right:return None
 rk=kmers(left+ref+right)-kmers(left+alt+right); ak=kmers(left+alt+right)-kmers(left+ref+right)
 if not rk or not ak:return None
 rc=Counter();ac=Counter()
 for read in bam.fetch(chrom,l,r):
  if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate or not read.query_sequence:continue
  ks=kmers(read.query_sequence);rc.update(ks&rk);ac.update(ks&ak)
 cr=sum(rc.values())/len(rk); ca=sum(ac.values())/len(ak)
 if cr+ca==0:return None
 return 2*(cr-ca)**2/(cr+ca)
filtered=[]; considered=0; missing=0
with gzip.open(IN,'rt') as src, open(OUT,'w') as dst:
 for line in src:
  if line.startswith('##'):
   dst.write(line);continue
  if line.startswith('#CHROM'):
   dst.write('##FILTER=<ID=KmerChi2gt20,Description="Scalpel published k-mer allele balance chi-square proxy exceeds 20">\n')
   dst.write(line);continue
  f=line.rstrip('\n').split('\t')
  if f[6]=='PASS':
   info=dict(x.split('=',1) for x in f[7].split(';') if '=' in x)
   svt=info.get('SVTYPE'); size=abs(int(float(info.get('SVLEN','0').split(',')[0]))) if info.get('SVLEN') else abs(len(f[4])-len(f[3]))
   if svt in ('INS','DEL') and 50<=size<=3000 and not f[4].startswith('<'):
    considered+=1; x=chisq(f[0],int(f[1]),f[3],f[4])
    if x is None:missing+=1
    elif x>20:
     f[6]='KmerChi2gt20'; filtered.append((f[0],f[1],svt,size,round(x,3)))
     line='\t'.join(f)+'\n'
  dst.write(line)
print('eligible',considered,'missing',missing,'filtered',len(filtered))
print('\n'.join(map(str,filtered)))
