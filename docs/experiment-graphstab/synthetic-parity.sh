#!/usr/bin/env bash
set -euo pipefail
# Run from checkout root after building. Uses an isolated, disposable output directory.
D=${1:-.graphstab/parity}
B=${2:-.graphstab/target/release/svx}
T=/home/brentp/src/sv-caller/.sv-harness/realpanel/bin/thread-v1
mkdir -p "$D"
python3 - "$D" <<'PY'
import random, sys
from pathlib import Path
p = Path(sys.argv[1]); random.seed(42)
seq = ''.join(random.choices('ACGT', k=3000))
(p/'ref.fa').write_text('>chr1\n'+seq+'\n')
with (p/'reads.sam').open('w') as f:
    f.write('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:3000\n')
    for i in range(30):
        pos=700+i*5; s=seq[pos:pos+151]
        f.write(f'ref{i}\t0\tchr1\t{pos+1}\t60\t151M\t*\t0\t0\t{s}\t{"I"*len(s)}\n')
    for i in range(15):
        pos=950; s=seq[pos:pos+50]+seq[pos+110:pos+211]
        f.write(f'alt{i}\t0\tchr1\t{pos+1}\t60\t50M60D101M\t*\t0\t0\t{s}\t{"I"*len(s)}\n')
PY
samtools faidx "$D/ref.fa"
samtools sort -o "$D/reads.bam" "$D/reads.sam"
samtools index "$D/reads.bam"
args=(call --bam "$D/reads.bam" --reference "$D/ref.fa" --insert-median 380 --insert-sigma 164.5686 --read-length 151 --sample HG002)
"$T" "${args[@]}" --out "$D/thread.vcf" 2> "$D/thread.log"
"$B" "${args[@]}" --out "$D/off.vcf" --no-graphstab 2> "$D/off.log"
cmp "$D/thread.vcf" "$D/off.vcf"
for mode in stable pool; do
  flags=(); if [[ $mode == pool ]]; then flags=(--graphstab-pool-only); fi
  /usr/bin/time -v -o "$D/$mode.time" "$B" "${args[@]}" --out "$D/$mode.vcf" "${flags[@]}" 2> "$D/$mode.log"
done
sha256sum "$D/thread.vcf" "$D/off.vcf"
