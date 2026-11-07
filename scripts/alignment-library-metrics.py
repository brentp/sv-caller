#!/usr/bin/env python3
"""Summarize high-MAPQ proper primary HG002 fragments and aligned-base depth."""
import argparse
import json
import random
import statistics
import pysam


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('bam')
    ap.add_argument('contig')
    ap.add_argument('--seed', type=int, default=7)
    ap.add_argument('--sample-size', type=int, default=100_000)
    ap.add_argument('--mapq', type=int, default=30)
    ap.add_argument('--out', required=True)
    ap.add_argument('--source-url', help='Optional input provenance; not inferred from BAM name')
    args = ap.parse_args()
    rng = random.Random(args.seed)
    n_records = n_read1 = covered_bases = read_len_sum = 0
    insert_sample = []
    with pysam.AlignmentFile(args.bam, 'rb') as bam:
        if args.contig not in bam.references:
            raise SystemExit(f'{args.contig} not in BAM header')
        length = bam.lengths[bam.references.index(args.contig)]
        # Sequential reading works on a complete slice even before its index is built.
        for rec in bam.fetch(until_eof=True):
            if rec.reference_name != args.contig:
                continue
            if (rec.is_unmapped or rec.is_secondary or rec.is_supplementary or
                rec.is_qcfail or rec.is_duplicate or rec.mapping_quality < args.mapq):
                continue
            if not (rec.is_paired and rec.is_proper_pair and
                    rec.next_reference_id == rec.reference_id and not rec.mate_is_unmapped):
                continue
            n_records += 1
            aligned = sum(n for op, n in (rec.cigartuples or []) if op in (0, 7, 8))
            covered_bases += aligned
            if rec.is_read1:
                n_read1 += 1
                read_len_sum += aligned
                tlen = abs(rec.template_length)
                if tlen:
                    if len(insert_sample) < args.sample_size:
                        insert_sample.append(tlen)
                    else:
                        j = rng.randrange(n_read1)
                        if j < args.sample_size:
                            insert_sample[j] = tlen
    if not insert_sample or not n_read1:
        raise SystemExit('No qualifying fragments found')
    median = statistics.median(insert_sample)
    mad = statistics.median(abs(x - median) for x in insert_sample)
    result = {
        'source_url': args.source_url,
        'input_bam': args.bam,
        'contig': args.contig,
        'contig_length': length,
        'filters': f'primary, mapped, nonduplicate, non-QC-fail, MAPQ>={args.mapq}, paired, proper-pair, mate mapped to same contig',
        'qualifying_primary_records': n_records,
        'qualifying_read1_fragments': n_read1,
        'coverage_aligned_bases_per_contig_base': covered_bases / length,
        'read1_mean_aligned_length': read_len_sum / n_read1,
        'insert_size_sample_n': len(insert_sample),
        'insert_median_bp': median,
        'insert_mad_bp': mad,
        'insert_sigma_mad_bp': 1.4826 * mad,
        'reservoir_seed': args.seed,
        'coverage_definition': f'sum CIGAR M/= /X aligned bases over qualifying read1+read2 records divided by {args.contig} length',
    }
    with open(args.out, 'w') as fh:
        json.dump(result, fh, indent=2)
        fh.write('\n')
    print(json.dumps(result, indent=2))
    print(f'metrics_json={args.out}')

if __name__ == '__main__':
    main()
