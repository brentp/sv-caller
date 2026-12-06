#!/usr/bin/env python3
"""Where each truth SV was lost, and a location-aware score for insertions.

Inputs are a Truvari bench directory (GIAB settings, as scripts/benchmark-real-svs.sh
writes), the truth VCF and BED it used, and the caller's full VCF (all records, any
FILTER, including svx's `<BRK>` breakpoint records).

Each truth event of at least 50 bp is put in the first category that applies, looking
for caller records near it: within the truth's tandem repeat (TRFstart..TRFend) plus
--window bp (default 10) if it is in one, otherwise within that of its reference span.

  strict          matched by Truvari (size, sequence and position)
  ins-location    an insertion called at the right place, length wrong or unknown
  wrong-length    a PASS call of the right type, size similarity below 0.7
  wrong-type      a PASS call of the other type
  filtered:NAME   a non-PASS call of the right type (NAME is its first filter)
  one-end         svx breakpoint evidence on one side only (FILTER OneEnd)
  no-allele       svx breakpoint evidence on both sides, no allele (FILTER NoAllele)
  none            nothing

Location-aware accuracy counts an insertion as found when a PASS insertion of any length
(including unknown length) lies in its window. A PASS insertion counts as false only if no
truth insertion's window contains it. Deletions keep Truvari's strict matching.
"""
import argparse
import collections
import gzip
import json
import sys
from pathlib import Path


def lines(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if not line.startswith("#"):
                yield line.rstrip("\n").split("\t")


def info(field):
    return dict(x.split("=", 1) if "=" in x else (x, "1") for x in field.split(";"))


def size_of(f):
    """(type, signed size or None for unknown length) of a VCF record."""
    d = info(f[7])
    t = d.get("SVTYPE", "")
    alt = f[4]
    if t in ("DEL", "INS", "DUP") and "SVLEN" in d:
        n = abs(int(float(d["SVLEN"].split(",")[0])))
    elif not alt.startswith("<"):
        n = abs(len(alt) - len(f[3]))
        t = t or ("INS" if len(alt) > len(f[3]) else "DEL")
    else:
        n = None
    if t == "DUP":
        t = "INS"
    return t, n, d


def keys(path):
    return {(f[0], int(f[1]), f[3], f[4]) for f in lines(path)} if Path(path).exists() else set()


def bed_intervals(path):
    out = collections.defaultdict(list)
    for line in open(path):
        c, s, e = line.split()[:3]
        out[c].append((int(s), int(e)))
    for v in out.values():
        v.sort()
    return out


def in_bed(bed, c, p):
    return any(s <= p < e for s, e in bed.get(c, ()))


def truth_class(t, n, d):
    tr = "TR" if ("TRF" in d or "TRFperiod" in d) else "nonTR"
    b = "50-99" if n < 100 else "100-299" if n < 300 else "300-999" if n < 1000 else "1k+"
    return f"{t} {b:>7} {tr:>5}"


def funnel(bench, truth_vcf, bed_path, calls_vcf, window=10):
    bed = bed_intervals(bed_path)
    strict = keys(Path(bench) / "tp-base.vcf.gz")
    fp_keys = keys(Path(bench) / "fp.vcf.gz")
    truth = []
    for f in lines(truth_vcf):
        t, n, d = size_of(f)
        if t not in ("DEL", "INS") or n is None or n < 50:
            continue
        pos = int(f[1])
        end = pos + (n if t == "DEL" else 0)
        if "TRFstart" in d:
            lo, hi = min(pos, int(d["TRFstart"])), max(end, int(d["TRFend"]))
        else:
            lo, hi = pos, end
        truth.append(dict(key=(f[0], pos, f[3], f[4]), chrom=f[0], pos=pos, type=t, size=n,
                          lo=lo - window, hi=hi + window, cls=truth_class(t, n, d)))
    calls = collections.defaultdict(list)
    for f in lines(calls_vcf):
        t, n, d = size_of(f)
        pos = int(f[1])
        calls[f[0]].append(dict(key=(f[0], pos, f[3], f[4]), pos=pos, type=t, size=n,
                                filt=f[6], end=int(d.get("END", pos))))
    for v in calls.values():
        v.sort(key=lambda c: c["pos"])

    def near(t):
        for c in calls.get(t["chrom"], ()):
            if c["pos"] > t["hi"]:
                break
            if c["end"] >= t["lo"] and c["pos"] <= t["hi"]:
                yield c

    def similar(a, b):
        return a is not None and min(a, b) >= 0.7 * max(a, b)

    rows = []
    for t in truth:
        cat = "none"
        found = list(near(t))
        passing = [c for c in found if c["filt"] == "PASS" and c["type"] in ("DEL", "INS")]
        if t["key"] in strict:
            cat = "strict"
        elif t["type"] == "INS" and any(c["type"] == "INS" for c in passing):
            cat = "ins-location"
        elif any(c["type"] == t["type"] and not similar(c["size"], t["size"]) for c in passing):
            cat = "wrong-length"
        elif passing:
            cat = "wrong-type"
        else:
            filt = [c for c in found if c["type"] == t["type"] and c["filt"] != "PASS"]
            brk = [c["filt"] for c in found if c["type"] == "BRK"]
            if filt:
                cat = "filtered:" + filt[0]["filt"].split(";")[0]
            elif "OneEnd" in brk:
                cat = "one-end"
            elif "NoAllele" in brk:
                cat = "no-allele"
        rows.append((t, cat))

    # Location-aware precision: Truvari's comparison calls plus unknown-length PASS
    # insertions in scope; a false insertion is one no truth insertion window contains.
    def at_truth_ins(chrom, pos):
        return any(t["type"] == "INS" and t["chrom"] == chrom and t["lo"] <= pos <= t["hi"] for t in truth)

    strict_tp_comp = len(keys(Path(bench) / "tp-comp.vcf.gz"))
    loc_fp = 0
    moved = 0
    for k in fp_keys:
        c = next((c for c in calls.get(k[0], ()) if c["key"] == k), None)
        if c is not None and c["type"] == "INS" and at_truth_ins(k[0], k[1]):
            moved += 1
        else:
            loc_fp += 1
    unknown_tp = unknown_fp = 0
    for chrom, cs in calls.items():
        for c in cs:
            if c["filt"] == "PASS" and c["type"] == "INS" and c["size"] is None and in_bed(bed, chrom, c["pos"]):
                if at_truth_ins(chrom, c["pos"]):
                    unknown_tp += 1
                else:
                    unknown_fp += 1
    n = len(truth)
    strict_found = sum(cat == "strict" for _, cat in rows)
    loc_found = sum(cat in ("strict", "ins-location") for _, cat in rows)
    loc_tp_comp = strict_tp_comp + moved + unknown_tp
    loc_fp += unknown_fp
    summary = dict(
        truth=n,
        strict=dict(found=strict_found, fp=len(fp_keys), recall=strict_found / n,
                    precision=strict_tp_comp / max(1, strict_tp_comp + len(fp_keys))),
        location=dict(found=loc_found, fp=loc_fp, recall=loc_found / n,
                      precision=loc_tp_comp / max(1, loc_tp_comp + loc_fp),
                      ins_wrong_length_moved=moved, unknown_ins_tp=unknown_tp, unknown_ins_fp=unknown_fp),
    )
    return rows, summary


def report(rows, summary, out=sys.stdout):
    s, l = summary["strict"], summary["location"]
    print(f"truth events: {summary['truth']}", file=out)
    print(f"strict (Truvari):   found {s['found']:4d}  FP {s['fp']:3d}  recall {s['recall']:.4f}  precision {s['precision']:.4f}", file=out)
    print(f"location-aware:     found {l['found']:4d}  FP {l['fp']:3d}  recall {l['recall']:.4f}  precision {l['precision']:.4f}"
          f"  (INS FP at a truth INS: {l['ins_wrong_length_moved']}; unknown-length INS: {l['unknown_ins_tp']} at truth, {l['unknown_ins_fp']} not)", file=out)
    cats = collections.Counter(cat for _, cat in rows)
    print("\nwhere each truth event ended up:", file=out)
    for cat, k in cats.most_common():
        print(f"  {cat:<28} {k:4d}", file=out)
    by = collections.defaultdict(collections.Counter)
    for t, cat in rows:
        by[t["cls"]][cat.split(":")[0]] += 1
    order = ["strict", "ins-location", "wrong-length", "wrong-type", "filtered", "one-end", "no-allele", "none"]
    print(f"\n{'truth class':<22}{'n':>5}" + "".join(f"{c[:9]:>10}" for c in order), file=out)
    for cls in sorted(by):
        c = by[cls]
        print(f"{cls:<22}{sum(c.values()):>5}" + "".join(f"{c[o]:>10}" for o in order), file=out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bench", required=True, help="Truvari bench directory")
    ap.add_argument("--truth", required=True, help="truth VCF given to Truvari")
    ap.add_argument("--bed", required=True)
    ap.add_argument("--calls", required=True, help="caller VCF with all records")
    ap.add_argument("--json", help="write the summary here")
    ap.add_argument("--rows", help="write one line per truth event here")
    ap.add_argument("--window", type=int, default=10,
                    help="bp added around the repeat or reference span (100 before 877e9b8)")
    a = ap.parse_args()
    rows, summary = funnel(a.bench, a.truth, a.bed, a.calls, a.window)
    report(rows, summary)
    if a.json:
        Path(a.json).write_text(json.dumps(summary, indent=2) + "\n")
    if a.rows:
        with open(a.rows, "w") as fh:
            for t, cat in rows:
                fh.write(f"{t['chrom']}\t{t['pos']}\t{t['type']}\t{t['size']}\t{t['cls']}\t{cat}\n")


if __name__ == "__main__":
    main()
