#!/usr/bin/env python3
"""Summarize completed matching lanes and original truth-event differences."""
import argparse
import collections
import gzip
import json
from pathlib import Path


def events(path):
    with gzip.open(path, 'rt') as stream:
        return {tuple(f[i] for i in (0, 1, 3, 4)) for line in stream
                if not line.startswith('#') and (f := line.rstrip().split('\t'))}


def summary(directory):
    result = {}
    for lane, filename in [('raw', 'summary.json'), ('refined', 'refine.variant_summary.json')]:
        path = directory / 'bench' / filename
        if lane == 'refined' and not path.exists():
            # Truvari 5.5.0 exits successfully without a summary when phab has
            # no regions to refine. Preserve that distinction from a failed run.
            log = (directory / 'bench' / 'refine.log.txt').read_text()
            if '0 regions to be refined' in log and 'No regions to be refined. Exiting' in log:
                result[lane] = None
                result['refinement_status'] = 'not_applicable_no_regions'
                continue
        result[lane] = json.loads(path.read_text())
    inventory = collections.Counter()
    unresolved = 0
    for line in (directory / 'pass.inventory.tsv').read_text().splitlines():
        chrom, pos, ident, kind, size, ref, alt = line.split('\t')
        inventory[kind] += 1
        if kind == 'BND' or (kind == 'INS' and size in ('.', '0')):
            unresolved += 1
    result['PASS_inventory_by_type'] = dict(inventory)
    result['unresolved_INS_or_BND'] = unresolved
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('caller_eval', type=Path)
    parser.add_argument('manta_eval', type=Path)
    args = parser.parse_args()
    caller = events(args.caller_eval / 'bench/tp-base.vcf.gz')
    manta = events(args.manta_eval / 'bench/tp-base.vcf.gz')
    print(json.dumps({'caller': summary(args.caller_eval), 'manta': summary(args.manta_eval),
                      'raw_Manta_found_caller_missed': len(manta - caller),
                      'raw_caller_found_Manta_missed': len(caller - manta)}, indent=2))


if __name__ == '__main__':
    main()
