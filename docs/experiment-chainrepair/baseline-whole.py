"""Read-only verification of supplied whole-chromosome comparator caches."""
import hashlib
import importlib.util
import json
from pathlib import Path
ROOT = Path('/home/brentp/src/sv-caller')
PANEL = ROOT / '.sv-harness/realpanel/whole'
OUT = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('funnel', ROOT/'scripts/sv-funnel.py')
funnel = importlib.util.module_from_spec(spec); spec.loader.exec_module(funnel)
result = {}
for chrom in ('chr19','chr20'):
    bed = None
    truth = None
    for label in ('unx2-rec','manta'):
        eval_ = PANEL/f'eval-{label}-{chrom}'
        calls = PANEL/f'{label}.{chrom}.vcf.gz' if label != 'manta' else PANEL/f'manta{chrom[3:]}/results/variants/diploidSV.vcf.gz'
        raw = json.loads((eval_/'bench/summary.json').read_text())
        _, s = funnel.funnel(eval_/'bench', eval_/'truth.no-star.vcf.gz', eval_/'confident.bed', calls)
        s['location']['TP-comp'] = raw['TP-comp'] + s['location']['ins_wrong_length_moved'] + s['location']['unknown_ins_tp']
        s['strict_bench'] = {k: raw[k] for k in ('base cnt','TP-base','TP-comp','FP','precision','recall')}
        s['bed_sha256'] = hashlib.sha256((eval_/'confident.bed').read_bytes()).hexdigest()
        truth_keys = funnel.keys(eval_/'truth.no-star.vcf.gz')
        if bed is not None:
            assert s['bed_sha256'] == bed
            assert truth == truth_keys
        bed = s['bed_sha256']; truth = truth_keys
        result[f'{label}.{chrom}'] = s
(OUT/'baseline-whole.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))
