# Unexplained read evidence filter screen

## Question

Does read alignment consistency provide a general precision signal for PASS
calls? The caller records `UNEXP`, the number of solid novel 31-mers near an
assembled event that do not fit any selected haplotype, and `SUPPORT`, the
number of fragments supporting the event. A large unexplained count relative
to event support suggests that the local reads disagree with the chosen allele.

This is a retrospective call-level screen on the cached whole-chromosome
HG002 real-data lanes. It does not modify production code. Chr19 was used to
choose the rule; chr20 was scored only as an aggregate holdout.

## Frozen rule

For every PASS record with both INFO fields, change FILTER to
`UnexplainedHigh` when `UNEXP > SUPPORT`. Leave records with either field
missing unchanged. This keeps the existing numerical evidence and tests a
single interpretable relationship between unexplained alignment evidence and
support. The rule is applied to all SV types, not only tandem repeats.

The comparison is against cached `mergedseed-v1` whole-chromosome calls,
scored with the unchanged raw GIAB Truvari lane and location-aware funnel.
Manta is scored on the same truth and confident BED slices.

## Results

| Contig | Caller | Strict found / truth | Strict FP | Strict precision | Location found / truth | Location FP | Location precision | Manta-only strict events |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| chr19 | mergedseed-v1 | 205 / 986 | 20 | 90.43% | 216 / 986 | 18 | 91.39% | 28 |
| chr19 | `UNEXP > SUPPORT` | 152 / 986 | 10 | 93.29% | 157 / 986 | 9 | 93.96% | 46 |
| chr19 | Manta | 138 / 986 | 16 | 89.04% | 191 / 986 | 9 | 94.48% | — |
| chr20 | mergedseed-v1 | 180 / 804 | 22 | 88.54% | 188 / 804 | 14 | 92.71% | 31 |
| chr20 | `UNEXP > SUPPORT` | 135 / 804 | 10 | 92.96% | 138 / 804 | 7 | 95.07% | 53 |
| chr20 | Manta | 136 / 804 | 9 | 93.18% | 170 / 804 | 3 | 97.95% | — |

The rule filters 67 chr19 and 60 chr20 PASS records. Strict TP-comp / FP
changes from 189 / 20 to 139 / 10 on chr19, and from 170 / 22 to 132 / 10 on
chr20. Strict truth found drops by 53 and 45 events, respectively. The
location-aware score loses 59 and 50 truth events. Manta-only strict event
counts compare each Manta `tp-base` set with the filtered caller `tp-base` set.

The strict precision gain is repeatable, but the loss in recall is large. On
chr19 the filtered caller has higher strict precision than Manta, but lower
location-aware precision (93.96% vs 94.48%). On chr20 it remains below Manta
for both strict and location-aware precision (92.96% vs 93.18%; 95.07% vs
97.95%). It therefore does not meet the specificity goal and should not be
adopted as a hard filter. It may be useful as one input to a calibrated
multi-evidence score, with separate validation on additional samples.

## Reproduction

The source calls, truth, bed, reference, Truvari outputs, and Manta summaries
are the retained files below. The current run used `scripts/benchmark-real-svs.sh`
with `SKIP_REFINE=1`; the raw bench lane is the reported strict lane.

```sh
mkdir -p /tmp/unexp-screen
python3 - <<'PY'
import gzip
for chrom in ("19", "20"):
    src = f".sv-harness/realpanel/whole/mergedseed-v1.chr{chrom}.vcf.gz"
    dst = f"/tmp/unexp-screen/calls.chr{chrom}.vcf"
    with gzip.open(src, "rt") as inp, open(dst, "w") as out:
        for line in inp:
            if line.startswith("#CHROM"):
                out.write('##FILTER=<ID=UnexplainedHigh,Description="UNEXP exceeds SUPPORT">\n')
            if line.startswith("#"):
                out.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            info = dict(x.split("=", 1) if "=" in x else (x, "1")
                        for x in fields[7].split(";"))
            if (fields[6] == "PASS" and "UNEXP" in info and "SUPPORT" in info
                    and float(info["UNEXP"]) > float(info["SUPPORT"])):
                fields[6] = "UnexplainedHigh"
            out.write("\t".join(fields) + "\n")
PY
for c in 19 20; do
  bgzip -f /tmp/unexp-screen/calls.chr$c.vcf
  tabix -f -p vcf /tmp/unexp-screen/calls.chr$c.vcf.gz
done
for c in 19 20; do
  PATH="$PWD/.sv-harness/novaseq/venv/bin:$PATH" SKIP_REFINE=1 \
    bash scripts/benchmark-real-svs.sh \
      .sv-harness/realpanel/chr19-chr20-reference.fa \
      data/giab/HG002_GRCh38_v5.0q_stvar.vcf.gz \
      .sv-harness/realpanel/whole/bench$c.bed \
      /tmp/unexp-screen/calls.chr$c.vcf.gz /tmp/unexp-screen/eval$c 1
done
python3 scripts/sv-funnel.py --bench /tmp/unexp-screen/eval19/bench \
  --truth /tmp/unexp-screen/eval19/truth.no-star.vcf.gz \
  --bed /tmp/unexp-screen/eval19/confident.bed \
  --calls /tmp/unexp-screen/calls.chr19.vcf.gz
python3 scripts/sv-funnel.py --bench /tmp/unexp-screen/eval20/bench \
  --truth /tmp/unexp-screen/eval20/truth.no-star.vcf.gz \
  --bed /tmp/unexp-screen/eval20/confident.bed \
  --calls /tmp/unexp-screen/calls.chr20.vcf.gz
```

Baseline and Manta raw summaries are under
`.sv-harness/realpanel/whole/eval-{mergedseed-v1,manta}-chr{19,20}/bench/summary.json`;
their location-aware summaries are in the matching `funnel.json`. Filtered
results and Manta-only set comparisons were computed from the same retained
`tp-base.vcf.gz` truth keys and the row-level funnel output. Both Truvari runs
completed in under ten seconds.
