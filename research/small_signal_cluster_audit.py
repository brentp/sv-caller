#!/usr/bin/env python3
"""Truth-localized development-only signal audit; never used by the caller.

For selected chr19 events and their null BAMs, find non-reference base alleles
supported by distinct primary, nonduplicate, MAPQ>=20 fragments within 75 bp
of the known event start. Require base quality>=20, unambiguous bases, and a
query/reference aligned CIGAR position. Count fragment names once per allele.

The truth-centered window is an oracle diagnostic. It does not measure scanning
specificity or imply an actionable calling threshold. Nulls have no background
variants, so their mismatch rates are optimistic for real genomes.
"""
import argparse
import collections
import hashlib
import json
import os
import statistics
import sys
import pysam


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1048576), b''):
            h.update(chunk)
    return h.hexdigest()


def scan(path, chrom, pos, reference):
    lo = max(0, pos - 75)
    hi = min(reference.get_reference_length(chrom), pos + 76)
    ref = reference.fetch(chrom, lo, hi).upper()
    alleles = collections.defaultdict(set)
    with pysam.AlignmentFile(path, 'rb', check_sq=False) as bam:
        for read in bam.fetch(until_eof=True):
            if (read.is_unmapped or read.is_secondary or read.is_supplementary
                or read.is_duplicate or read.is_qcfail or read.mapping_quality < 20
                or read.reference_name != chrom or read.reference_end is None
                or read.reference_start >= hi or read.reference_end <= lo
                or read.query_sequence is None or read.query_qualities is None):
                continue
            for q, r in read.get_aligned_pairs(matches_only=True):
                if r < lo or r >= hi or read.query_qualities[q] < 20:
                    continue
                base = read.query_sequence[q].upper()
                reference_base = ref[r-lo]
                if base in 'ACGT' and reference_base in 'ACGT' and base != reference_base:
                    alleles[(r, base)].add(read.query_name)
    counts = [len(frags) for frags in alleles.values()]
    return {'sites2':sum(n>=2 for n in counts), 'sites3':sum(n>=3 for n in counts),
            'max_support':max(counts, default=0)}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--report', required=True, help='chr19 panel report JSON')
    ap.add_argument('--export', required=True, help='matched chr19 BAM export directory')
    ap.add_argument('--reference', required=True, help='indexed chr19 scoped reference FASTA')
    ap.add_argument('--all-events', action='store_true', help='include all evaluated event cases, not only no_aligner_signal misses')
    args=ap.parse_args()
    report=json.load(open(args.report)); paths={}
    tsv=os.path.join(args.export, 'batches.tsv')
    with open(tsv) as f:
        for line in f:
            if line.startswith('#'): continue
            batch,tag,case_id,bam,digest=line.rstrip('\n').split('\t')
            paths[case_id]=(os.path.join(args.export,bam),digest)
    selected=[]
    for result in report['results']:
        status=result['status']; kind=result['case']['kind']
        if status.get('status') != 'evaluated' or 'event' not in kind: continue
        if not args.all_events and status.get('outcome') != 'no_aligner_signal': continue
        event=kind['event']
        if event['contig']!='chr19': raise ValueError('Only chr19 development cases permitted')
        selected.append((result['case']['id'],event['contig'],event['start'],status.get('outcome')))
    print('report_sha256',sha256(args.report),'export_manifest_sha256',sha256(tsv),
          'reference_sha256',sha256(args.reference),'pysam',pysam.__version__)
    print('cases',len(selected),'outcomes',dict(collections.Counter(x[3] for x in selected)))
    pairs=[]
    with pysam.FastaFile(args.reference) as reference:
        for case_id,chrom,pos,outcome in selected:
            for id in (case_id,case_id+'.null'):
                path,expected=paths[id]
                if sha256(path)!=expected: raise ValueError('BAM checksum mismatch for '+id)
            a=scan(paths[case_id][0],chrom,pos,reference)
            b=scan(paths[case_id+'.null'][0],chrom,pos,reference)
            pairs.append((a,b))
    for label,index in [('event',0),('matched_null',1)]:
        vals=[row[index] for row in pairs]
        print(label,'one_allele_ge2',sum(v['sites2']>=1 for v in vals),
              'two_alleles_ge2',sum(v['sites2']>=2 for v in vals),
              'one_allele_ge3',sum(v['sites3']>=1 for v in vals),
              'max_support_median',statistics.median(v['max_support'] for v in vals) if vals else None)
if __name__ == '__main__': main()
