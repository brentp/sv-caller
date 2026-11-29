#!/usr/bin/env python3
"""Time a caller on exported BAMs without simulation/alignment; preserve VCF hashes."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import time


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--caller', type=Path, required=True)
    p.add_argument('--export', dest='export_dir', type=Path, required=True)
    p.add_argument('--reference', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--jobs', type=int, default=4)
    p.add_argument('--assembly-background-balance', action='store_true')
    p.add_argument('--retain-graph-alleles', action='store_true')
    p.add_argument('--require-deletion-support', action='store_true')
    p.add_argument('--validate-unknown-insertions', action='store_true')
    p.add_argument('--require-allele-confidence', action='store_true')
    p.add_argument('--insert-median', type=float, default=350)
    p.add_argument('--insert-sigma', type=float, default=50)
    p.add_argument('--read-length', type=int, default=150)
    p.add_argument('--min-sv-len', type=int, help='override the caller default, for example 20')
    p.add_argument('--repeat-span-min-llr', type=float, help='override the repeat span threshold (0 is permissive)')
    repeat_switches = p.add_mutually_exclusive_group()
    repeat_switches.add_argument('--repeat-expansion', action='store_true', help='enable experimental repeat-copy discovery')
    repeat_switches.add_argument('--no-repeat-expansion', action='store_true')
    multi_context_switches = p.add_mutually_exclusive_group()
    multi_context_switches.add_argument('--multi-context', action='store_true', help='enable multi-context assembly (the default)')
    multi_context_switches.add_argument('--fixed-k-only', action='store_true', help='use only the original independent fixed-k assembly passes')
    loop_switches = p.add_mutually_exclusive_group()
    loop_switches.add_argument('--reject-looped-contigs', action='store_true')
    loop_switches.add_argument('--allow-looped-contigs', action='store_true')
    args = p.parse_args()
    if args.jobs < 1:
        p.error('--jobs must be positive')
    if args.min_sv_len is not None and args.min_sv_len < 1:
        p.error('--min-sv-len must be positive')
    if args.repeat_span_min_llr is not None and not math.isfinite(args.repeat_span_min_llr):
        p.error('--repeat-span-min-llr must be finite')
    with (args.export_dir / 'batches.tsv').open() as f:
        entries = list(csv.DictReader(f, delimiter='\t'))
    if not entries:
        p.error('the export has no cases')
    args.out.mkdir(parents=True, exist_ok=True)
    args.caller = args.caller.resolve()
    usage0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.monotonic()

    def run(entry):
        bam = args.export_dir / entry['bam']
        if hashlib.sha256(bam.read_bytes()).hexdigest() != entry['sha256']:
            raise ValueError(f'BAM checksum mismatch: {bam}')
        out = args.out / (entry['tag'] + '.vcf')
        command = [str(args.caller), 'call', '--bam', str(bam),
                   '--reference', str(args.reference), '--out', str(out),
                   '--insert-median', str(args.insert_median),
                   '--insert-sigma', str(args.insert_sigma),
                   '--read-length', str(args.read_length)]
        if args.min_sv_len is not None:
            command += ['--min-sv-len', str(args.min_sv_len)]
        if args.assembly_background_balance:
            command += ['--assembly-background-balance']
        if args.retain_graph_alleles:
            command += ['--retain-graph-alleles']
        if args.require_deletion_support:
            command += ['--require-deletion-support']
        if args.validate_unknown_insertions:
            command += ['--validate-unknown-insertions']
        if args.require_allele_confidence:
            command += ['--require-allele-confidence']
        if args.repeat_span_min_llr is not None:
            command += ['--repeat-span-min-llr', str(args.repeat_span_min_llr)]
        if args.repeat_expansion:
            command += ['--repeat-expansion']
        if args.no_repeat_expansion:
            command += ['--no-repeat-expansion']
        if args.reject_looped_contigs:
            command += ['--reject-looped-contigs']
        if args.allow_looped_contigs:
            command += ['--allow-looped-contigs']
        if args.fixed_k_only:
            command += ['--fixed-k-only']
        else:
            command += ['--multi-context']
        before = time.monotonic()
        result = subprocess.run(command, capture_output=True, text=True)
        elapsed = time.monotonic() - before
        if result.returncode:
            raise RuntimeError(f"{entry['case_id']}: {result.stderr}")
        data = out.read_bytes()
        records = [line.split(b'\t') for line in data.splitlines()
                   if line and not line.startswith(b'#')]
        return {'case_id': entry['case_id'], 'seconds': elapsed,
                'calls': len(records), 'passing': sum(r[6] == b'PASS' for r in records),
                'vcf_sha256': hashlib.sha256(data).hexdigest()}

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as executor:
        cases = list(executor.map(run, entries))
    usage1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    report = {'caller': str(args.caller), 'caller_sha256': hashlib.sha256(args.caller.read_bytes()).hexdigest(),
              'reference': str(args.reference.resolve()),
              'manifest_sha256': hashlib.sha256((args.export_dir / 'batches.tsv').read_bytes()).hexdigest(),
              'jobs': args.jobs, 'insert_median': args.insert_median,
              'assembly_background_balance': args.assembly_background_balance,
              'retain_graph_alleles': args.retain_graph_alleles,
              'require_deletion_support': args.require_deletion_support,
              'validate_unknown_insertions': args.validate_unknown_insertions,
              'require_allele_confidence': args.require_allele_confidence,
              'insert_sigma': args.insert_sigma, 'read_length': args.read_length,
              'min_sv_len': args.min_sv_len,
              'repeat_span_min_llr': args.repeat_span_min_llr,
              'repeat_expansion': args.repeat_expansion,
              'no_repeat_expansion': args.no_repeat_expansion,
              'reject_looped_contigs': args.reject_looped_contigs,
              'allow_looped_contigs': args.allow_looped_contigs,
              'multi_context': not args.fixed_k_only,
              'wall_seconds': time.monotonic() - start,
              'child_cpu_seconds': usage1.ru_utime + usage1.ru_stime - usage0.ru_utime - usage0.ru_stime,
              'peak_child_maxrss': usage1.ru_maxrss,
              'peak_child_maxrss_unit': 'bytes' if sys.platform == 'darwin' else 'KiB',
              'case_count': len(cases), 'passing_calls': sum(c['passing'] for c in cases),
              'cases': cases}
    (args.out / 'benchmark.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({k: v for k, v in report.items() if k != 'cases'}, indent=2))


if __name__ == '__main__':
    main()
