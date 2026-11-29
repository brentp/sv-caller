import subprocess, re, statistics, time
from collections import defaultdict

base='.sv-harness/realpanel/whole'
bam=f'{base}/chr19.bam'
bench=f'{base}/eval-mergedseed-v1-chr19/bench'
CIGAR_RE=re.compile(r'(\d+)([MIDNSHP=X])')

def read_events(path, label):
    cmd=['bcftools','query','-f','%CHROM\t%POS\t%INFO/SVTYPE\t%INFO/SVLEN\n',path]
    rows=subprocess.check_output(cmd,text=True).splitlines()
    events=[]
    for row in rows:
        chrom,pos,typ,slen=row.split('\t')
        pos=int(pos)-1
        svlen=int(slen) if slen not in ('.','') else 0
        end=pos+abs(svlen) if typ=='DEL' else pos+1
        events.append((label,chrom,pos,end,typ,svlen))
    return events

def sqc(qual_by_offset):
    vals=[q for qs in qual_by_offset.values() for q in qs]
    if len(vals)<2: return None
    local=[]
    for qs in qual_by_offset.values():
        mu=sum(qs)/len(qs)
        local.extend(abs(q-mu) for q in qs)
    vl=sum(local)
    if not local: return None
    m=vl/len(local)
    vg=sum(abs(q-m) for q in vals)
    return vl/vg if vg else None

def get_event(event):
    label,chrom,start,end,typ,slen=event
    # Query one bounded window around the event and keep local soft clips at either boundary.
    qstart=max(0,start-130)
    qend=end+131
    cmd=['samtools','view',bam,f'{chrom}:{qstart+1}-{qend}']
    proc=subprocess.run(cmd,text=True,capture_output=True,check=True)
    q_by_offset=defaultdict(list)
    supports=set()
    clips=0
    for line in proc.stdout.splitlines():
        cols=line.split('\t')
        if len(cols)<11: continue
        name,flag_s,rname,pos_s,mapq_s,cigar=cols[:6]
        flag=int(flag_s); pos=int(pos_s)-1; mapq=int(mapq_s)
        if flag & (0x4|0x100|0x400|0x800) or mapq<1: continue
        ops=CIGAR_RE.findall(cigar)
        if not ops: continue
        seq,qual=cols[9],cols[10]
        if qual=='*' or len(seq)!=len(qual): continue
        refpos=pos
        for n_s,op in ops:
            n=int(n_s)
            if op in 'M=X':
                refpos+=n
            elif op in 'DN':
                refpos+=n
        aligned_end=refpos
        # event boundaries: DEL uses both ends, INS uses the anchor position
        endpoints=(start,end) if typ=='DEL' else (start,)
        for side,opdata in [('left',ops[0]),('right',ops[-1])]:
            n_s,op=opdata
            if op!='S': continue
            n=int(n_s)
            anchor=pos if side=='left' else aligned_end
            target=min(endpoints,key=lambda x:abs(x-anchor))
            if abs(target-anchor)>75 or n<8: continue
            qrange=range(0,n) if side=='left' else range(len(qual)-n,len(qual))
            # Fold query orientation so same offsets represent same clip direction.
            qindices=list(qrange)
            if flag & 0x10: qindices.reverse()
            for offset,qi in enumerate(qindices):
                q=ord(qual[qi])-33
                q_by_offset[offset].append(q)
            supports.add(name); clips+=1
    return sqc(q_by_offset), len(supports), clips, sum(len(v) for v in q_by_offset.values())

start=time.monotonic()
all_values={}
for name, path in [('FP',f'{bench}/fp.vcf.gz'),('TP',f'{bench}/tp-base.vcf.gz')]:
    vals=[]; n_reads=0; n_clips=0; n_bases=0; n_none=0
    events=read_events(path,name)
    for ev in events:
        val,nr,nc,nb=get_event(ev)
        if val is None: n_none+=1
        else: vals.append(val)
        n_reads+=nr; n_clips+=nc; n_bases+=nb
    all_values[name]=vals
    print(name, 'events',len(events),'with_sqc',len(vals),'missing',n_none,'median_sqc',statistics.median(vals) if vals else 'NA','mean_sqc',sum(vals)/len(vals) if vals else 'NA','median_clipreads',n_reads/max(1,len(events)),'clip_records',n_clips,'clip_bases',n_bases)
    print(' quartiles:', [round(statistics.quantiles(vals, n=4)[i],3) for i in range(3)] if len(vals)>1 else [])
fp=all_values['FP']; tp=all_values['TP']
auc=sum(1 for f in fp for t in tp if f<t)+0.5*sum(1 for f in fp for t in tp if f==t)
print('AUC_for_low_SQC_as_FP_signal',round(auc/(len(fp)*len(tp)),3))
print('FP<=0.10',sum(v<=0.10 for v in fp),'of',len(fp),'TP<=0.10',sum(v<=0.10 for v in tp),'of',len(tp))
print('elapsed_seconds',round(time.monotonic()-start,3))
