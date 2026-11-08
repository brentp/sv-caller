#!/usr/bin/env python3
"""Copy a fixed BAM interval, recovering only missing MQ/MC from actual primary mates.

No flags, coordinates, CIGARs, or existing tags are changed. Mates outside the
interval, ambiguous primary identities and nonreciprocal alignments stay unknown.
"""
import argparse
import collections
import json
from pathlib import Path

import pysam


def key(read):
    return (read.get_tag('RG') if read.has_tag('RG') else '', read.query_name,
            bool(read.is_read1))


def ident_of_key(k, hashed):
    return hash(k) if hashed else k


def eligible(read):
    return (read.is_paired and not read.is_unmapped and not read.mate_is_unmapped
            and not read.is_secondary and not read.is_supplementary
            and read.is_read1 != read.is_read2)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('bam')
    ap.add_argument('region', help='samtools-style, 1-based closed interval')
    ap.add_argument('out', type=Path)
    ap.add_argument('--mq-only', action='store_true',
                    help='recover only MQ, keeping mates by a hash of their identity, which '
                         'needs far less memory on a whole chromosome; the reciprocal '
                         'coordinate check still guards every tag added')
    args = ap.parse_args()
    ident_of = (lambda read: hash(key(read))) if args.mq_only else key
    if args.out.exists():
        ap.error('output already exists')
    mates = {}
    counts = collections.Counter()
    with pysam.AlignmentFile(args.bam, 'rb') as bam:
        for read in bam.fetch(region=args.region):
            if eligible(read):
                ident = ident_of(read)
                info = (read.reference_id, read.reference_start,
                        read.next_reference_id, read.next_reference_start,
                        read.mapping_quality, None if args.mq_only else read.cigarstring)
                mates[ident] = None if ident in mates else info
        with pysam.AlignmentFile(str(args.out), 'wb', template=bam) as out:
            for read in bam.fetch(region=args.region):
                counts['records'] += 1
                if eligible(read):
                    rg, name, first = key(read)
                    mate = mates.get(ident_of_key((rg, name, not first), args.mq_only))
                    own = mates.get(ident_of_key((rg, name, first), args.mq_only))
                    if (own is not None and mate is not None
                            and mate[:4] == (read.next_reference_id,
                                            read.next_reference_start,
                                            read.reference_id, read.reference_start)):
                        for tag, value, kind in [('MQ', mate[4], 'i'), ('MC', mate[5], 'Z')]:
                            if not read.has_tag(tag) and value is not None:
                                read.set_tag(tag, value, value_type=kind)
                                counts['added_' + tag] += 1
                    else:
                        counts['unresolved_primary'] += 1
                out.write(read)
    pysam.index(str(args.out))
    args.out.with_suffix('.mate-tags.json').write_text(json.dumps({
        'source': str(Path(args.bam).resolve()), 'region': args.region,
        'counts': dict(counts)}, indent=2) + '\n')


if __name__ == '__main__':
    main()
