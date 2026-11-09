"""Development-only changed-call diagnostics. No held-out event inspection."""
import os
import subprocess
from pathlib import Path
ROOT = Path('/home/brentp/src/sv-caller')
PANEL = ROOT / '.sv-harness/realpanel'
CHECKOUT = Path(__file__).resolve().parents[2]
OUT = CHECKOUT / '.sv-harness/chainrepair-debug'
OUT.mkdir(parents=True, exist_ok=True)
for pos, slice_ in [(12210772, 'chr19_11.5M'), (16967884, 'chr19_15M'), (31548021, 'chr19_30.8M'), (45011796, 'chr19_44.8M')]:
    # 12.21 Mb is in the core beginning at 11.5 Mb? Use actual containing fixed core.
    for line in (PANEL/'scores/.chainrepair-v2.chr19.sets4/cores.bed').read_text().splitlines():
        chrom, start, end = line.split()
        if int(start) <= pos < int(end):
            slice_ = f'{chrom}_{int(start)/1_000_000:04.1f}M'.replace('.0M','M')
            break
    for label in ('svx-v38', 'chainrepair-v2'):
        dest = OUT / f'{pos}.{label}'
        cmd = [str(PANEL/'bin'/label), 'call', '--bam', str(PANEL/'slices'/f'{slice_}.bam'),
               '--reference', '/media/brentp/transcend/workspace/hg002-30x/hs38DH.fa',
               '--out', str(dest)+'.vcf', '--insert-median','380','--insert-sigma','164.5686',
               '--read-length','151','--sample','HG002']
        with open(str(dest)+'.log', 'w') as f:
            subprocess.run(cmd, check=True, env=dict(os.environ, SVX_DEBUG=str(pos)), stdout=f, stderr=subprocess.STDOUT)
print(OUT)
