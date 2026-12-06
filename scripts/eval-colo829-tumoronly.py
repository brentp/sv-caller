#!/usr/bin/env python3
"""Score a COLO829T tumor-only callset on chr19+20 against the long-read truth.

Truth (GRCh37, Zenodo 4716169, in $E/workspace/colo829/truth/):
  recall     2-technology consensus: PacBio pbsv DEL/INS >= 50 bp, PASS, non-reference in the
             tumor or the normal column, with a Sniffles (tumor or normal) call of the same type
             within --dist bp. Tumor-only calling finds germline and somatic SVs alike, so both
             count.
  precision  union of pbsv (either sample), both Sniffles sets and the somatic truth set,
             DEL/INS >= 30 bp. A call is false if no union event of its type is within --dist.

Calls: PASS DEL, INS and DUP (scored as INS) of at least 50 bp, plus unknown-length insertions.
A call matches by location when type and position (within --dist) agree; it matches strictly
when the sizes also agree (smaller >= 0.7 x larger). Unknown-length insertions match only by
location. Recall matches truth to calls one to one, nearest first.

usage: eval-colo829-tumoronly.py --calls A.vcf[.gz] [B.vcf ...] [--label NAME]
"""
import argparse
import collections
import gzip
import os

TRUTH = os.path.join(os.environ.get("E", "/media/brentp/elements"), "workspace/colo829/truth")
CHROMS = ["19", "20"]


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def info(field):
    return dict(x.split("=", 1) if "=" in x else (x, "1") for x in field.split(";"))


def records(path, samples=None, pass_only=True):
    """(chrom, pos, type, size or None) for DEL/INS/DUP records; DUP becomes INS."""
    hdr = None
    for line in opener(path):
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            hdr = f
            continue
        c = f[0].removeprefix("chr")
        if c not in CHROMS:
            continue
        if pass_only and f[6] not in ("PASS", "."):
            continue
        d = info(f[7])
        t = d.get("SVTYPE", "")
        if t.startswith("DUP"):
            t = "INS"
        if t not in ("DEL", "INS"):
            continue
        if samples:
            gts = [f[hdr.index(s)].split(":")[0] for s in samples]
            if all(g in ("0/0", "0|0", "./.", ".") for g in gts):
                continue
        if "SVLEN" in d:
            n = abs(int(float(d["SVLEN"].split(",")[0])))
        elif not f[4].startswith("<"):
            n = abs(len(f[4]) - len(f[3]))
        else:
            n = None
        if n == 0:
            n = None
        yield c, int(f[1]), t, n


def near(a, b, dist):
    return a[0] == b[0] and a[2] == b[2] and abs(a[1] - b[1]) <= dist


def same_size(a, b):
    return a[3] is not None and b[3] is not None and min(a[3], b[3]) >= 0.7 * max(a[3], b[3])


def index(events):
    by = collections.defaultdict(list)
    for e in events:
        by[(e[0], e[2])].append(e)
    for v in by.values():
        v.sort(key=lambda e: e[1])
    return by


def candidates(idx, e, dist):
    return [x for x in idx.get((e[0], e[2]), ()) if abs(x[1] - e[1]) <= dist]


def truth_sets(dist):
    pb = f"{TRUTH}/longread_grch37/COLO829_COLO829BL.pacbio.pbsv.vcf"
    snt = f"{TRUTH}/longread_grch37/COLO829.nanopore.sniffles.vcf"
    snn = f"{TRUTH}/longread_grch37/COLO829BL.nanopore.sniffles.vcf"
    som = f"{TRUTH}/truthset_somaticSVs_COLO829.vcf"
    pbsv = list(records(pb, ["COLO_829N", "COLO_829T"]))
    sniff = list(records(snt, ["COLO829T_Sniffles"])) + list(records(snn, ["COLO829R_Sniffles"]))
    sidx = index(sniff)
    consensus = [e for e in pbsv if e[3] and e[3] >= 50 and candidates(sidx, e, dist)]
    union = [e for e in pbsv + sniff + list(records(som, pass_only=False)) if e[3] is None or e[3] >= 30]
    return consensus, union


def score(calls, consensus, union, dist):
    uidx = index(union)
    out = {}
    for scope in ("DEL+INS", "DEL", "INS"):
        types = ("DEL", "INS") if scope == "DEL+INS" else (scope,)
        cs = [c for c in calls if c[2] in types]
        ts = [t for t in consensus if t[2] in types]
        loc_tp = sum(1 for c in cs if candidates(uidx, c, dist))
        st_tp = sum(1 for c in cs if any(same_size(c, u) for u in candidates(uidx, c, dist)))
        cidx = index(cs)
        found = {}
        for strict in (False, True):
            used = set()
            pairs = sorted(
                (abs(c[1] - t[1]), ti, id(c))
                for ti, t in enumerate(ts)
                for c in candidates(cidx, t, dist)
                if not strict or same_size(c, t)
            )
            hit = set()
            for _, ti, ci in pairs:
                if ti in hit or ci in used:
                    continue
                hit.add(ti)
                used.add(ci)
            found[strict] = len(hit)
        n = len(cs)
        out[scope] = dict(
            calls=n,
            truth=len(ts),
            st_p=st_tp / n if n else 0,
            st_r=found[True] / len(ts) if ts else 0,
            loc_p=loc_tp / n if n else 0,
            loc_r=found[False] / len(ts) if ts else 0,
            loc_fp=n - loc_tp,
        )
    return out


def f1(p, r):
    return 2 * p * r / (p + r) if p + r else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--calls", nargs="+", required=True, help="VCF(s) whose records are combined (e.g. one per chromosome)")
    ap.add_argument("--label", default=None)
    ap.add_argument("--dist", type=int, default=500)
    ap.add_argument("--chroms", default="19,20", help="comma-separated chromosomes to score")
    a = ap.parse_args()
    CHROMS[:] = a.chroms.split(",")
    consensus, union = truth_sets(a.dist)
    calls = [c for p in a.calls for c in records(p) if c[3] is None or c[3] >= 50]
    res = score(calls, consensus, union, a.dist)
    label = a.label or os.path.basename(a.calls[0])
    for scope, r in res.items():
        print(
            f"{label}\t{scope}\tcalls={r['calls']}\ttruth={r['truth']}"
            f"\tstrict P={100 * r['st_p']:.1f}% R={100 * r['st_r']:.1f}% F1={100 * f1(r['st_p'], r['st_r']):.1f}%"
            f"\tloc P={100 * r['loc_p']:.1f}% R={100 * r['loc_r']:.1f}% F1={100 * f1(r['loc_p'], r['loc_r']):.1f}%"
            f"\tloc FP={r['loc_fp']}"
        )


if __name__ == "__main__":
    main()
