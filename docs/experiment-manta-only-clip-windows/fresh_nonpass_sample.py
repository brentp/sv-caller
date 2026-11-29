"""Fresh chr19 non-PASS svx-window screen for the frozen overlap-layout idea.

Selection uses only the cached svx VCF and fixed seed. Candidate output uses
all >=30 bp CIGAR-indel contigs; genotypes are placeholders for allele-only
Truvari scoring. This is a diagnostic, not production calling.
"""
import argparse, collections, pathlib, random, re, subprocess
import pysam

ROOT = pathlib.Path('/home/brentp/src/sv-caller')
BAM = ROOT / '.sv-harness/realpanel/whole/chr19.bam'
REF = ROOT / '.sv-harness/realpanel/chr19-chr20-reference.fa'
SVX = ROOT / '.sv-harness/realpanel/whole/mergedseed-v1.chr19.vcf.gz'
CONF = ROOT / 'data/giab/HG002_GRCh38_v5.0q_stvar.benchmark.bed'
SEED = 20261111
K = 40
MAX_EXTENSIONS = 5
MAX_CONTIG = 10000
MIN_GAP = 30
MIN_MAPQ = 20

ap = argparse.ArgumentParser()
ap.add_argument('--n', type=int, default=100, help='first N sites from the frozen 100-site seeded sample')
ap.add_argument('--out', default='/tmp/svx-nonpass-overlap')
args = ap.parse_args()
if args.n < 1 or args.n > 100:
    raise SystemExit('--n must be 1..100')
OUT = pathlib.Path(args.out) / f'n{args.n}'
OUT.mkdir(parents=True, exist_ok=True)
fa = pysam.FastaFile(str(REF))

# Select distinct non-PASS POS values from svx alone. No GIAB or Manta fields
# enter the selection. Use the first record at a sampled position only to set a
# deterministic window center; assembly is not seeded with its allele.
v = pysam.VariantFile(str(SVX))
by_pos = collections.defaultdict(list)
for r in v.fetch('chr19'):
    if tuple(r.filter.keys()) != ('PASS',):
        by_pos[r.pos].append(r)
positions = sorted(by_pos)
rng = random.Random(SEED)
sample100 = rng.sample(positions, 100)
selected = sample100[:args.n]
targets = [by_pos[pos][0] for pos in selected]
with open(OUT / 'selection.tsv', 'w') as f:
    f.write('chr19\tPOS\tEND\tSVTYPE\tFILTER\tID\n')
    for r in targets:
        f.write(f'chr19\t{r.pos}\t{r.stop}\t{r.info.get("SVTYPE", ".")}\t{",".join(r.filter.keys())}\t{r.id}\n')

# Bounded POS-centered +/-5 kb windows, merged on overlap for assembly, local
# reference alignment and scoring. Merge before extracting reads to avoid
# duplicate molecules/alignments from overlapping candidate windows.
raw = [(max(0, r.pos - 5000), min(fa.get_reference_length('chr19'), r.pos + 5000)) for r in targets]
windows = []
for lo, hi in sorted(raw):
    if windows and lo <= windows[-1][1]:
        windows[-1] = (windows[-1][0], max(windows[-1][1], hi))
    else:
        windows.append((lo, hi))
print('sample_seed', SEED, 'sampled_sites', len(selected), 'merged_windows', len(windows))

# Build read-overlap paths independently inside each merged interval. BAM SEQ
# is already stored in SAM alignment orientation; do not reverse-complement it.
contigs = []
for wi, (lo, hi) in enumerate(windows):
    seqs = []
    with pysam.AlignmentFile(str(BAM), 'rb') as bam:
        for q in bam.fetch('chr19', lo, hi):
            if (q.is_unmapped or q.is_secondary or q.is_supplementary or q.is_duplicate or
                    q.mapping_quality < MIN_MAPQ or not q.query_sequence):
                continue
            s = q.query_sequence.upper()
            if len(s) >= 80 and 'N' not in s:
                seqs.append(s)
    counts = collections.Counter(seqs)
    reads = list(counts)
    prefixes = collections.defaultdict(list)
    for j, s in enumerate(reads):
        prefixes[s[:K]].append(j)
    edges = {j: [h for h in prefixes.get(s[-K:], []) if h != j and reads[h] != s]
             for j, s in enumerate(reads)}
    seen = set()
    paths = 0
    for seed, s in enumerate(reads):
        path = [seed]
        used = {seed}
        assembled = s
        for _ in range(MAX_EXTENSIONS):
            opts = [h for h in edges[path[-1]] if h not in used and
                    len(assembled) + len(reads[h]) - K <= MAX_CONTIG]
            if not opts:
                break
            nxt = max(opts, key=lambda h: (counts[reads[h]], -h))
            assembled += reads[nxt][K:]
            path.append(nxt)
            used.add(nxt)
        if len(path) < 2 or assembled in seen:
            continue
        seen.add(assembled)
        paths += 1
        contigs.append((f'c{wi}_{paths}', wi, assembled, len(path)))
    print('window', wi, lo, hi, 'unique_reads', len(reads), 'paths', paths)

with open(OUT / 'ref.fa', 'w') as f:
    for wi, (lo, hi) in enumerate(windows):
        f.write(f'>u{wi}_{lo}_{hi}\n{fa.fetch("chr19", lo, hi).upper()}\n')
with open(OUT / 'contigs.fa', 'w') as f:
    for name, wi, seq, n in contigs:
        f.write(f'>{name} window={wi} pathsupport={n}\n{seq}\n')
subprocess.run(['bwa', 'index', str(OUT / 'ref.fa')], check=True,
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
with open(OUT / 'contigs.sam', 'w') as f:
    subprocess.run(['bwa', 'mem', '-a', '-T', '20', str(OUT / 'ref.fa'), str(OUT / 'contigs.fa')],
                   check=True, stdout=f, stderr=subprocess.DEVNULL)

# Convert every primary, high-MAPQ >=30 bp CIGAR indel into a literal VCF
# allele. Keep sequence-distinct proposals; no target truth is used here.
contig_by_name = {n: seq for n, _, seq, _ in contigs}
proposals = {}
for a in pysam.AlignmentFile(str(OUT / 'contigs.sam'), 'r'):
    if a.is_unmapped or a.mapping_quality < MIN_MAPQ or a.is_secondary or a.is_supplementary:
        continue
    m = re.match(r'u(\d+)_([0-9]+)_', a.reference_name)
    if not m:
        continue
    wi, ref_lo = map(int, m.groups())
    cseq = contig_by_name[a.query_name]
    qseq = a.query_sequence or cseq
    rpos = a.reference_start
    lead_hard = a.cigartuples[0][1] if a.cigartuples and a.cigartuples[0][0] == 5 else 0
    qpos = lead_hard
    for op, n in a.cigartuples or []:
        if op == 1 and n >= MIN_GAP:
            boundary = ref_lo + rpos
            if boundary > 0:
                pos = boundary
                anchor = fa.fetch('chr19', pos - 1, pos).upper()
                ins = qseq[qpos - lead_hard:qpos - lead_hard + n]
                if len(ins) == n:
                    key = (pos, anchor, anchor + ins, 'INS', n)
                    proposals.setdefault(key, set()).add((wi, a.query_name))
        elif op == 2 and n >= MIN_GAP:
            start = ref_lo + rpos
            if start > 0:
                pos = start
                ref_allele = fa.fetch('chr19', start - 1, start + n).upper()
                if len(ref_allele) == n + 1:
                    key = (pos, ref_allele, ref_allele[0], 'DEL', -n)
                    proposals.setdefault(key, set()).add((wi, a.query_name))
        if op in (0, 1, 4, 7, 8):
            qpos += n
        if op in (0, 2, 3, 7, 8):
            rpos += n

header = pysam.VariantHeader()
header.add_meta('fileformat', value='VCFv4.2')
header.add_meta('source', value='frozen_exact_overlap_layout_BWA_contig_candidates')
header.contigs.add('chr19', length=58617616)
header.info.add('SVTYPE', 1, 'String', 'Structural variant type')
header.info.add('SVLEN', 1, 'Integer', 'Length of structural variant')
header.formats.add('GT', 1, 'String', 'Placeholder genotype for allele-only scoring')
header.add_sample('HG002')
with pysam.VariantFile(str(OUT / 'candidates.vcf'), 'w', header=header) as out:
    for i, key in enumerate(sorted(proposals)):
        pos, ref_allele, alt, typ, svlen = key
        rec = out.new_record(contig='chr19', start=pos - 1, stop=pos - 1 + len(ref_allele),
                             id=f'OL{i}', alleles=(ref_allele, alt), filter='PASS')
        rec.info['SVTYPE'] = typ
        rec.info['SVLEN'] = svlen
        rec.samples['HG002']['GT'] = (0, 1)  # allele-only Truvari placeholder
        out.write(rec)
print('literal_proposals_ge30', len(proposals))
subprocess.run(['bcftools', 'sort', '-Oz', '-o', str(OUT / 'candidates.vcf.gz'),
                str(OUT / 'candidates.vcf')], check=True)
subprocess.run(['bcftools', 'index', '-t', str(OUT / 'candidates.vcf.gz')], check=True)

# Exact allele-aware duplicate cleanup: left-normalize candidates and baseline;
# drop a proposal only if the same normalized allele already has a baseline PASS
# record. Non-PASS baseline records do not suppress a new PASS candidate.
subprocess.run(['bcftools', 'view', '-r', 'chr19', '-Oz', '-o', str(OUT / 'svx.chr19.vcf.gz'), str(SVX)], check=True)
subprocess.run(['bcftools', 'index', '-t', str(OUT / 'svx.chr19.vcf.gz')], check=True)
subprocess.run(['bcftools', 'norm', '-f', str(REF), '-Oz', '-o', str(OUT / 'svx.norm.vcf.gz'), str(OUT / 'svx.chr19.vcf.gz')], check=True)
subprocess.run(['bcftools', 'index', '-t', str(OUT / 'svx.norm.vcf.gz')], check=True)
subprocess.run(['bcftools', 'norm', '-f', str(REF), '-Oz', '-o', str(OUT / 'candidate.norm.vcf.gz'), str(OUT / 'candidates.vcf')], check=True)
subprocess.run(['bcftools', 'index', '-t', str(OUT / 'candidate.norm.vcf.gz')], check=True)
base = pysam.VariantFile(str(OUT / 'svx.norm.vcf.gz'))
can = pysam.VariantFile(str(OUT / 'candidate.norm.vcf.gz'))
h = base.header.copy()
records = []
pass_keys = set()
for r in base:
    records.append(r.copy())
    if tuple(r.filter.keys()) == ('PASS',):
        pass_keys.add((r.contig, r.pos, r.ref, tuple(r.alts or ())))
kept, dropped = [], []
for i, r in enumerate(can):
    k = (r.contig, r.pos, r.ref, tuple(r.alts or ()))
    if k in pass_keys:
        dropped.append((r.pos, r.info.get('SVTYPE'), r.info.get('SVLEN')))
        continue
    n = h.new_record(contig=r.contig, start=r.start, stop=r.stop, id=f'OL_DEDUP_{i}',
                     alleles=r.alleles, qual=r.qual)
    n.filter.add('PASS')
    for name, value in r.info.items():
        if name in h.info and name != 'END':
            n.info[name] = value
    n.samples['HG002']['GT'] = (0, 1)
    records.append(n)
    kept.append((r.pos, r.info.get('SVTYPE'), r.info.get('SVLEN')))
records.sort(key=lambda r: (r.contig, r.start, r.id or ''))
with pysam.VariantFile(str(OUT / 'svx-plus-dedup.vcf'), 'w', header=h) as out:
    for r in records:
        if r.header is not h:
            r.translate(h)
        out.write(r)
print('dropped_exact_duplicates_of_baseline_PASS', dropped)
print('candidate_alleles_kept_after_dedup', kept)
subprocess.run(['bcftools', 'sort', '-Oz', '-o', str(OUT / 'svx-plus-dedup.vcf.gz'), str(OUT / 'svx-plus-dedup.vcf')], check=True)
subprocess.run(['bcftools', 'index', '-t', str(OUT / 'svx-plus-dedup.vcf.gz')], check=True)

# Exact union of these bounded windows with GIAB confident regions. Truth/BED is
# used only for evaluation after sample selection and calling are frozen.
merged_windows = []
for lo, hi in sorted(raw):
    if merged_windows and lo <= merged_windows[-1][1]:
        merged_windows[-1] = (merged_windows[-1][0], max(merged_windows[-1][1], hi))
    else:
        merged_windows.append((lo, hi))
conf = []
for line in CONF.open():
    c, s, e = line.split()[:3]
    if c != 'chr19':
        continue
    s, e = int(s), int(e)
    for lo, hi in merged_windows:
        if s < hi and lo < e:
            conf.append((max(s, lo), min(e, hi)))
conf.sort()
bed = []
for lo, hi in conf:
    if bed and lo <= bed[-1][1]:
        bed[-1] = (bed[-1][0], max(bed[-1][1], hi))
    else:
        bed.append((lo, hi))
with open(OUT / 'confident.bed', 'w') as f:
    for lo, hi in bed:
        f.write(f'chr19\t{lo}\t{hi}\n')
print('evaluation_union_windows', len(merged_windows), 'confident_bp', sum(b-a for a,b in bed))
print('output_dir', OUT)
