"""QNAME-split overlap-layout candidates with local REF-vs-ALT read scoring.

This is a diagnostic, not production calling. It uses the same 24 Manta-only
windows plus one chr19 TP-comp and one FP control as overlap_layout.py.
"""
import collections, hashlib, pathlib, re, subprocess
import pysam

ROOT = pathlib.Path('/home/brentp/src/sv-caller')
TMP = pathlib.Path('/tmp/manta-only-asm/heldout-all')
TMP.mkdir(parents=True, exist_ok=True)
REF_PATH = ROOT / '.sv-harness/realpanel/chr19-chr20-reference.fa'
BAM_PATH = ROOT / '.sv-harness/realpanel/whole/chr19.bam'
EVAL = ROOT / '.sv-harness/realpanel/whole'
fa = pysam.FastaFile(str(REF_PATH))

def rows(path):
    return list(pysam.VariantFile(str(path)).fetch('chr19'))

def key(r):
    return (r.contig, r.pos, r.info.get('SVTYPE'), r.info.get('SVLEN'))

baseline = rows(EVAL / 'eval-mergedseed-v1-chr19/bench/tp-base.vcf.gz')
manta = rows(EVAL / 'eval-manta-chr19/bench/tp-base.vcf.gz')
bkeys = {key(r) for r in baseline}
targets = [r for r in manta if key(r) not in bkeys][:24]
tp = next(r for r in rows(EVAL / 'eval-mergedseed-v1-chr19/bench/tp-comp.vcf.gz') if r.pos == 620925)
fp = next(r for r in rows(EVAL / 'eval-mergedseed-v1-chr19/bench/fp.vcf.gz') if r.pos == 544912)
targets.extend([tp, fp])

# Fixed, predeclared split: same QNAME always goes to the same partition.
def is_holdout(qname):
    return int(hashlib.sha1(qname.encode()).hexdigest()[-1], 16) % 2 == 1

windows = []
train_reads = []
holdout_reads = []
contigs = []
rc_table = str.maketrans('ACGTN', 'TGCAN')
rc = lambda s: s.translate(rc_table)[::-1]
for wi, target in enumerate(targets):
    lo = max(0, target.pos - 5001)
    hi = min(fa.get_reference_length('chr19'), target.stop + 5000)
    windows.append((wi, lo, hi))
    train = []
    test = []
    with pysam.AlignmentFile(str(BAM_PATH), 'rb') as bam:
        for read in bam.fetch('chr19', lo, hi):
            if (read.is_unmapped or read.is_secondary or read.is_supplementary or
                    read.is_duplicate or read.mapping_quality < 20 or not read.query_sequence):
                continue
            # SAM SEQ in BAM is already stored in alignment orientation.
            seq = read.query_sequence.upper()
            if len(seq) < 80 or 'N' in seq:
                continue
            item = (read.query_name, seq)
            (test if is_holdout(read.query_name) else train).append(item)
    train_reads.extend((wi, q, s) for q, s in train)
    holdout_reads.extend((wi, q, s) for q, s in test)
    counts = collections.Counter(s for _, s in train)
    reads = list(counts)
    k = 40
    prefixes = collections.defaultdict(list)
    for j, seq in enumerate(reads):
        prefixes[seq[:k]].append(j)
    edges = {}
    for j, seq in enumerate(reads):
        edges[j] = [h for h in prefixes.get(seq[-k:], []) if h != j and reads[h] != seq]
    made = set()
    npaths = 0
    for seed, seq in enumerate(reads):
        path = [seed]
        seen = {seed}
        assembled = seq
        for _ in range(5):
            choices = [h for h in edges[path[-1]] if h not in seen and len(assembled) + len(reads[h]) - k <= 10000]
            if not choices:
                break
            nxt = max(choices, key=lambda x: (counts[reads[x]], -x))
            assembled += reads[nxt][k:]
            path.append(nxt)
            seen.add(nxt)
        if len(path) < 2 or assembled in made:
            continue
        made.add(assembled)
        npaths += 1
        contigs.append((f'c{wi}_{npaths}', wi, assembled, len(path)))
    print('WINDOW', wi, target.pos, target.info.get('SVTYPE'), target.info.get('SVLEN'),
          'train_unique', len(reads), 'holdout_fragments', len({q for q, _ in test}), 'paths', npaths)

# Build a union reference so overlapping candidate windows cannot create
# duplicate loci and artificially depress contig MAPQ.
merged = []
for _, lo, hi in sorted(windows, key=lambda x: x[1]):
    if merged and lo <= merged[-1][1]:
        merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
    else:
        merged.append((lo, hi))
with open(TMP / 'ref.fa', 'w') as out:
    for j, (lo, hi) in enumerate(merged):
        out.write(f'>u{j}_{lo}_{hi}\n{fa.fetch("chr19", lo, hi).upper()}\n')
with open(TMP / 'contigs.fa', 'w') as out:
    for name, wi, seq, n in contigs:
        out.write(f'>{name} window={wi} reads={n}\n{seq}\n')
with open(TMP / 'holdout.fq', 'w') as out:
    for wi, qname, seq in holdout_reads:
        out.write(f'@{wi}_{qname}\n{seq}\n+\n{"I" * len(seq)}\n')
subprocess.run(['bwa', 'index', str(TMP / 'ref.fa')], check=True,
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
subprocess.run(['bwa', 'index', str(TMP / 'contigs.fa')], check=True,
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
with open(TMP / 'contig-ref.sam', 'w') as out:
    subprocess.run(['bwa', 'mem', '-a', '-T', '20', str(TMP / 'ref.fa'), str(TMP / 'contigs.fa')],
                   check=True, stdout=out, stderr=subprocess.DEVNULL)
with open(TMP / 'holdout-ref.sam', 'w') as out:
    subprocess.run(['bwa', 'mem', '-a', '-T', '20', str(TMP / 'ref.fa'), str(TMP / 'holdout.fq')],
                   check=True, stdout=out, stderr=subprocess.DEVNULL)
with open(TMP / 'holdout-alt.sam', 'w') as out:
    subprocess.run(['bwa', 'mem', '-a', '-T', '20', str(TMP / 'contigs.fa'), str(TMP / 'holdout.fq')],
                   check=True, stdout=out, stderr=subprocess.DEVNULL)

# Collect training-derived literal variants from primary, high-MAPQ contig alignments.
contig_by_name = {n: (wi, seq, nreads) for n, wi, seq, nreads in contigs}
candidate_map = collections.defaultdict(list)
for aln in pysam.AlignmentFile(str(TMP / 'contig-ref.sam'), 'r'):
    if aln.is_unmapped or aln.mapping_quality < 20 or aln.is_secondary or aln.is_supplementary:
        continue
    m = re.match(r'u(\d+)_([0-9]+)_', aln.reference_name)
    if not m:
        continue
    ref_lo = int(m.group(2))
    cwi = int(aln.query_name.split('_')[0][1:])
    _, cseq, _ = contig_by_name[aln.query_name]
    qseq = aln.query_sequence or (rc(cseq) if aln.is_reverse else cseq)
    rpos = aln.reference_start
    lead_hard = aln.cigartuples[0][1] if aln.cigartuples and aln.cigartuples[0][0] == 5 else 0
    qpos = lead_hard
    for op, n in aln.cigartuples or []:
        if op in (1, 2) and n >= 30:
            typ = 'INS' if op == 1 else 'DEL'
            if op == 1:
                boundary = ref_lo + rpos
                if boundary > 0:
                    pos = boundary
                    anchor = fa.fetch('chr19', pos - 1, pos).upper()
                    ins = qseq[qpos - lead_hard:qpos - lead_hard + n]
                    if len(ins) == n:
                        vkey = (cwi, pos, anchor, anchor + ins, typ, n)
                        juncs = (len(cseq) - qpos - n, len(cseq) - qpos) if aln.is_reverse else (qpos, qpos + n)
                        candidate_map[vkey].append((aln.query_name, cseq, juncs))
            else:
                start = ref_lo + rpos
                if start > 0:
                    pos = start
                    refallele = fa.fetch('chr19', start - 1, start + n).upper()
                    if len(refallele) == n + 1:
                        vkey = (cwi, pos, refallele, refallele[0], typ, -n)
                        junc = len(cseq) - qpos if aln.is_reverse else qpos
                        candidate_map[vkey].append((aln.query_name, cseq, (junc,)))
        if op in (0, 1, 4, 7, 8):
            qpos += n
        if op in (0, 2, 3, 7, 8):
            rpos += n

# Best local-reference AS per held-out QNAME; alt alignments are evaluated
# against the same source window's merged reference contig.
ref_as = collections.defaultdict(lambda: -10**9)
for aln in pysam.AlignmentFile(str(TMP / 'holdout-ref.sam'), 'r'):
    if aln.is_unmapped:
        continue
    m = re.match(r'(\d+)_', aln.query_name)
    if not m:
        continue
    wi = int(m.group(1))
    rname = aln.reference_name
    union = re.match(r'u\d+_(\d+)_([0-9]+)', rname)
    if not union:
        continue
    lo, hi = map(int, union.groups())
    wlo, whi = next((a, b) for j, a, b in windows if j == wi)
    if lo <= wlo < hi and aln.has_tag('AS'):
        ref_as[(wi, aln.query_name.split('_', 1)[1])] = max(
            ref_as[(wi, aln.query_name.split('_', 1)[1])], aln.get_tag('AS'))

# Candidate-specific held-out fragments must span every contig junction, map
# with MAPQ >=20, come from the same source window, and score better than local REF.
support = collections.defaultdict(lambda: collections.defaultdict(set))
alt_names = {}
for aln in pysam.AlignmentFile(str(TMP / 'holdout-alt.sam'), 'r'):
    if aln.is_unmapped or aln.mapping_quality < 20 or not aln.has_tag('AS'):
        continue
    m = re.match(r'(\d+)_', aln.query_name)
    qci = re.match(r'c(\d+)_', aln.reference_name)
    if not m or not qci:
        continue
    wi = int(m.group(1))
    if wi != int(qci.group(1)):
        continue
    qname = aln.query_name.split('_', 1)[1]
    candidates_for_contig = [(k, v) for k, v in candidate_map.items()
                             if k[0] == wi and any(cname == aln.reference_name for cname, _, _ in v)]
    rscore = ref_as.get((wi, qname), -10**9)
    if aln.get_tag('AS') <= rscore:
        continue
    rpos = aln.reference_start
    aligned = []
    for op, n in aln.cigartuples or []:
        if op in (0, 7, 8):
            aligned.append((rpos, rpos + n))
        if op in (0, 2, 3, 7, 8):
            rpos += n
    for vkey, paths in candidates_for_contig:
        for cname, _, junctions in paths:
            if cname != aln.reference_name:
                continue
            for ix, junc in enumerate(junctions):
                left = sum(max(0, min(b, junc) - max(a, junc - 10)) for a, b in aligned)
                right = sum(max(0, min(b, junc + 10) - max(a, junc)) for a, b in aligned)
                if left >= 10 and right >= 10:
                    support[vkey][ix].add(qname)

print('PROPOSALS', len(candidate_map))
accepted = []
for vkey, paths in sorted(candidate_map.items()):
    counts = [len(support[vkey][ix]) for ix in range(len(paths[0][2]))]
    print('CANDIDATE', vkey, 'train_paths', len(paths), 'heldout_alt_gt_ref_by_junction', counts)
    if abs(vkey[5]) >= 50 and counts and all(n >= 2 for n in counts):
        accepted.append(vkey)

# Synthetic heterozygous GT is only to let Truvari score sequence alleles.
# It does not assert a genotype; all supporting-fragment counts are independent.
hdr = pysam.VariantHeader()
hdr.add_meta('fileformat', value='VCFv4.2')
hdr.add_meta('source', value='QNAME-split-overlap-layout-heldout-ALT-vs-REF-diagnostic')
hdr.contigs.add('chr19', length=58617616)
hdr.info.add('SVTYPE', 1, 'String', 'Structural variant type')
hdr.info.add('SVLEN', 1, 'Integer', 'Length of structural variant')
hdr.formats.add('GT', 1, 'String', 'Placeholder genotype for allele-only Truvari scoring')
hdr.add_sample('HG002')
out_vcf = TMP / 'heldout-supported.vcf'
with pysam.VariantFile(str(out_vcf), 'w', header=hdr) as out:
    for i, (wi, pos, ref_allele, alt_allele, typ, svlen) in enumerate(sorted(accepted)):
        rec = out.new_record(contig='chr19', start=pos - 1, stop=pos - 1 + len(ref_allele),
                             id=f'QH{i}', alleles=(ref_allele, alt_allele), filter='PASS')
        rec.info['SVTYPE'] = typ
        rec.info['SVLEN'] = svlen
        rec.samples['HG002']['GT'] = (0, 1)
        out.write(rec)
print('ACCEPTED_AT_LEAST_50BP_AND_2_ALT_GT_REF_FRAGMENTS_EACH_JUNCTION', len(accepted), out_vcf)
