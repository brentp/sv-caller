"""Audit complete VCF bytes (including headers), using only 51 fixed cached slices."""
import csv
import hashlib
import json
from pathlib import Path

PANEL = Path('/home/brentp/src/sv-caller/.sv-harness/realpanel')
OUT = Path(__file__).resolve().parent
rows = []
rebuild_equal = 0
for chrom, sets in [('chr19', 4), ('chr20', 2)]:
    scope = f'{chrom}.sets4' if sets == 4 else f'{chrom}.wide'
    cores = (PANEL / 'scores' / f'.chainrepair-final.{scope}' / 'cores.bed').read_text().splitlines()
    for line in cores:
        c, start, _ = line.split()
        name = f'{c}_{int(start)/1_000_000:04.1f}M'.replace('.0M', 'M') + '.vcf'
        data = [(PANEL / 'calls' / label / name).read_bytes()
                for label in ('svx-v38', 'chainrepair-final-off', 'chainrepair-final')]
        draft = (PANEL / 'calls/chainrepair-v2' / name).read_bytes()
        rebuild_equal += data[2] == draft
        rows.append((scope, name, *(hashlib.sha256(d).hexdigest() for d in data),
                     data[0] == data[1], data[0] == data[2]))
assert len(rows) == 51
with (OUT / 'byte-parity.tsv').open('w') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n')
    w.writerow(('scope', 'slice', 'v38_sha256', 'off_sha256', 'on_sha256', 'off_byte_equal', 'on_byte_equal'))
    w.writerows(rows)
summary = dict(test_only_rebuild_equal=rebuild_equal, slices=len(rows), off_byte_equal=sum(r[-2] for r in rows), on_byte_equal=sum(r[-1] for r in rows))
(OUT / 'byte-parity.json').write_text(json.dumps(summary, indent=2)+'\n')
print(summary)
assert summary['off_byte_equal'] == 51
assert rebuild_equal == 51
