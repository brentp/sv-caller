# Genotype-aware allele balance and independent pair screen

## Question

Can allele-specific support consistency distinguish false calls without
requiring breakpoint evidence that is absent for many real SVs? I compared the
called GT with the alternate fraction in FORMAT/AD. This is a distinct
genotyping check: a heterozygous call expects an alternate fraction near 0.5,
while a homozygous alternate call expects a fraction near 1.0.

This is a retrospective screen of the cached `mergedseed-v1` whole-chromosome
HG002 calls. The rule was selected on chr19 and then scored on chr20 using only
aggregate metrics. No production source or caller configuration changed.

## Frozen rule and scores

For PASS records with valid biallelic AD and GT, calculate
`AF = AD_alt / (AD_ref + AD_alt)`. Retain a 0/1 call when `abs(AF - 0.5) <=
0.2`, and a 1/1 call when `abs(AF - 1.0) <= 0.2`. Missing or unsupported
genotypes are unchanged. This threshold was frozen after the chr19 screen.

| Contig | Caller | Strict found / truth | Strict FP | Strict precision | Location found / truth | Location FP | Location precision | Manta-only strict events |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| chr19 | mergedseed-v1 | 205 / 986 | 20 | 90.43% | 216 / 986 | 18 | 91.39% | 28 |
| chr19 | allele-balance rule | 192 / 986 | 15 | 92.11% | 204 / 986 | 13 | 93.16% | 37 |
| chr19 | Manta | 138 / 986 | 16 | 89.04% | 191 / 986 | 9 | 94.48% | — |
| chr20 | mergedseed-v1 | 180 / 804 | 22 | 88.54% | 188 / 804 | 14 | 92.71% | 31 |
| chr20 | allele-balance rule | 169 / 804 | 19 | 89.33% | 177 / 804 | 11 | 93.82% | 36 |
| chr20 | Manta | 136 / 804 | 9 | 93.18% | 170 / 804 | 3 | 97.95% | — |

The rule filters 19 PASS calls per contig. On chr19 it removes 14 strict
TP-comp calls and 5 FPs, raising strict precision 1.68 percentage points; on
chr20 it removes 11 TP-comp calls and 3 FPs, raising precision 0.79 points.
Location-aware precision rises 1.77 points on chr19 and 1.11 points on chr20.
It still falls short of Manta's location-aware precision by 1.32 and 4.13
points, respectively. Manta-only strict events increase from 28 to 37 on chr19
and 31 to 36 on chr20; these counts are Manta `tp-base` truth keys absent from
the corresponding caller `tp-base` set. The small precision gains and recall
loss do not support adding this as a hard filter.

## Independent pair corroboration

I also checked whether discordant-pair support (`PE`) provides an independent
validation signal for the assembly-supported strict matches. It is sparse:
chr19 has PE on 18/189 TP-comp calls and 5/20 FPs; chr20 has PE on 14/170
TP-comp calls and 0/22 FPs. Requiring PE for every call would therefore retain
only 18 and 14 true matches. For deletions of at least 300 bp, 4/5 chr19 FPs
have PE, but so do only 18/53 TP-comp calls; chr20 has 0/2 FPs and 13/43
TP-comp calls with PE. This support does not transfer across contigs and is
too sparse for a useful general veto. Depth ratios were present for all scored
deletions of at least 300 bp on both contigs, so PE is not filling a general
absence of independent deletion evidence in this lane.

## Reproduction and resources

Input calls are `.sv-harness/realpanel/whole/mergedseed-v1.chr19.vcf.gz` and
`mergedseed-v1.chr20.vcf.gz`. The benchmark uses `scripts/benchmark-real-svs.sh`
with the same GIAB truth and BEDs as the baseline and Manta lanes; the location
scores use `scripts/sv-funnel.py`.

For each call record, add a FILTER when it was PASS and had a supported GT/AD
pair outside the rule above, then run the standard benchmark and funnel:

```sh
python3 - <<'PY'
import gzip
for chrom in ("19", "20"):
    src = f".sv-harness/realpanel/whole/mergedseed-v1.chr{chrom}.vcf.gz"
    dst = f"/tmp/balance.chr{chrom}.vcf"
    with gzip.open(src, "rt") as inp, open(dst, "w") as out:
        for line in inp:
            if line.startswith("#CHROM"):
                out.write('##FILTER=<ID=AlleleBalance,Description="GT and AD allele balance differ by >0.2">\n')
            if line.startswith("#"):
                out.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            if f[6] == "PASS":
                fmt = dict(zip(f[8].split(":"), f[9].split(":")))
                expected = {"0/1": .5, "1/0": .5, "0|1": .5,
                            "1|0": .5, "1/1": 1., "1|1": 1.}.get(fmt.get("GT"))
                try:
                    ref, alt = map(int, fmt["AD"].split(",")[:2])
                    af = alt / (ref + alt)
                except (KeyError, ValueError, ZeroDivisionError):
                    expected = None
                if expected is not None and abs(af - expected) > .2:
                    f[6] = "AlleleBalance"
            out.write("\t".join(f) + "\n")
PY
for c in 19 20; do
  bgzip -f /tmp/balance.chr$c.vcf
  tabix -f -p vcf /tmp/balance.chr$c.vcf.gz
done
for c in 19 20; do
PATH="$PWD/.sv-harness/novaseq/venv/bin:$PATH" SKIP_REFINE=1 \
  bash scripts/benchmark-real-svs.sh \
    .sv-harness/realpanel/chr19-chr20-reference.fa \
    data/giab/HG002_GRCh38_v5.0q_stvar.vcf.gz \
    .sv-harness/realpanel/whole/bench$c.bed \
    /tmp/balance.chr$c.vcf.gz /tmp/balance-eval$c 1
python3 scripts/sv-funnel.py --bench /tmp/balance-eval$c/bench \
  --truth /tmp/balance-eval$c/truth.no-star.vcf.gz \
  --bed /tmp/balance-eval$c/confident.bed \
  --calls /tmp/balance.chr$c.vcf.gz
done
```

The exact raw evaluations and funnel summaries are retained under
`/tmp/allele-balance-eval/` for this session. The chr19 benchmark completed in
16.01 seconds wall time and peaked at 147,920 KiB RSS, with no swaps. Chr20 ran
sequentially and completed in about 3 seconds. No caller build or test suite
was run.
