"""Audit complete disabled VCF parity against cached v38; run with uv."""
import csv
import hashlib
from pathlib import Path

root = Path('/home/brentp/src/sv-caller')
calls = root / '.sv-harness/realpanel/calls'
rows = []
for label in ('mergedseed-off19', 'mergedseed-off20'):
    for path in sorted((calls / label).glob('*.vcf')):
        baseline = calls / 'svx-v38' / path.name
        body = path.read_bytes()
        expected = baseline.read_bytes()
        rows.append((label, path.name, body == expected, hashlib.sha256(body).hexdigest(), hashlib.sha256(expected).hexdigest()))
with Path(__file__).with_name('byte-parity.tsv').open('w') as fh:
    writer = csv.writer(fh, delimiter='\t', lineterminator='\n')
    writer.writerow(('label', 'slice', 'identical', 'disabled_sha256', 'baseline_sha256'))
    writer.writerows(rows)
assert len(rows) == 51 and all(row[2] for row in rows), 'disabled VCF parity failed'
print('51/51 complete VCFs byte-identical to v38')
