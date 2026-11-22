#!/usr/bin/env python3
"""Evaluate somatic SV calls against the COLO829 truth set (Valle-Inclan et al. 2022).

Handles both standard SV representations (`DEL`, `DUP`, `INV`, `INS`, `BND` pairs)
and BND-only VCFs (such as the COLO829 truth set and GRIDSS 2.10.2).
"""
import argparse, gzip, re, sys
from collections import defaultdict


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def load_bed(path):
    if not path:
        return None
    ivs = defaultdict(list)
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.split("\t")
            ivs[p[0]].append((int(p[1]), int(p[2])))
    return ivs


def in_bed(ivs, ch, pos):
    if ivs is None:
        return True
    for s, e in ivs.get(ch, ()):
        if s <= pos <= e:
            return True
    return False


BND_RE = re.compile(r"([\[\]])([^:\[\]]+):(\d+)([\[\]])")


def parse_info(info_str):
    out = {}
    for item in info_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
        elif item:
            out[item] = True
    return out


def canonical_pair(c1, p1, c2, p2):
    return (c1, p1, c2, p2) if (c1, p1) <= (c2, p2) else (c2, p2, c1, p1)


def load_truth(path):
    """Parse truthset_somaticSVs_COLO829.vcf into unique events."""
    by_eid = defaultdict(list)
    with open_text(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            ch, pos, vid, ref, alt, _, flt, info_s = p[:8]
            pos = int(pos)
            info = parse_info(info_s)
            svtype = info.get("SVTYPE", "")
            svlen = abs(int(float(info.get("SVLEN", 0))))
            eid = "_".join(vid.split("_")[:2])  # truthset_1
            by_eid[eid].append((ch, pos, svtype, svlen, alt, info))

    events = []
    for eid in sorted(by_eid.keys(), key=lambda x: int(x.split("_")[1])):
        recs = by_eid[eid]
        ch1, pos1, svtype, svlen, alt1, info1 = recs[0]
        if len(recs) >= 2:
            ch2, pos2 = recs[1][0], recs[1][1]
            c1, p1, c2, p2 = canonical_pair(ch1, pos1, ch2, pos2)
        else:
            m = BND_RE.search(alt1)
            if m:
                c1, p1, c2, p2 = canonical_pair(ch1, pos1, m.group(2), int(m.group(3)))
            else:
                c1, p1, c2, p2 = ch1, pos1, ch1, pos1
        events.append({
            "id": eid,
            "svtype": svtype,
            "svlen": svlen,
            "c1": c1, "p1": p1,
            "c2": c2, "p2": p2,
            "supp_seq": info1.get("SUPP_SEQ", ""),
        })
    return events


def load_calls(path, bed, pass_only=True):
    """Parse caller VCF into unique events (pairing BND records by EVENT or MATEID or coords)."""
    events = []
    seen_bnd = set()
    with open_text(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            ch, pos, vid, ref, alt, qual, flt, info_s = p[:8]
            if pass_only and flt not in ("PASS", "."):
                continue
            pos = int(pos)
            info = parse_info(info_s)
            svtype = info.get("SVTYPE", "")
            m = BND_RE.search(alt)
            if svtype == "BND" or m:
                if not m:
                    continue
                mch, mpos = m.group(2), int(m.group(3))
                if not (in_bed(bed, ch, pos) and in_bed(bed, mch, mpos)):
                    continue
                c1, p1, c2, p2 = canonical_pair(ch, pos, mch, mpos)
                # Deduplicate partner breakend lines
                key = info.get("EVENT") or (c1, p1 // 10, c2, p2 // 10)
                if key in seen_bnd:
                    continue
                seen_bnd.add(key)
                # Infer orientation type for intrachromosomal BNDs (e.g. GRIDSS emits DEL/DUP/INV as BND)
                if c1 == c2:
                    br = m.group(1)
                    left_side = alt.startswith(ref)
                    mate_left = br == "]"
                    # Adjust if (ch, pos) > (mch, mpos)
                    if (ch, pos) > (mch, mpos):
                        left_side, mate_left = mate_left, left_side
                    if left_side and not mate_left:
                        inferred = "DEL"
                    elif not left_side and mate_left:
                        inferred = "DUP"
                    else:
                        inferred = "INV"
                    svlen = abs(p2 - p1)
                else:
                    inferred = "BND"
                    svlen = 0
                events.append({
                    "id": vid, "svtype": inferred, "raw_type": svtype,
                    "svlen": svlen, "c1": c1, "p1": p1, "c2": c2, "p2": p2,
                    "flt": flt, "info": info_s,
                })
            else:
                end = int(info.get("END", pos))
                if svtype == "DEL" and end == pos and len(ref) > len(alt):
                    end = pos + len(ref) - len(alt)
                svlen = abs(int(float(info.get("SVLEN", 0))))
                if svlen == 0:
                    if svtype in ("DEL", "DUP", "INV") and end > pos:
                        svlen = end - pos
                    elif svtype == "INS" and not alt.startswith("<") and len(alt) > len(ref):
                        svlen = len(alt) - len(ref)
                c1, p1, c2, p2 = ch, pos, ch, (end if svtype in ("DEL", "DUP", "INV") else pos)
                if not (in_bed(bed, c1, p1) and in_bed(bed, c2, p2)):
                    continue
                events.append({
                    "id": vid, "svtype": svtype, "raw_type": svtype,
                    "svlen": svlen, "c1": c1, "p1": p1, "c2": c2, "p2": p2,
                    "flt": flt, "info": info_s,
                })
    return events


def match_event(t, c, max_dist=500):
    if t["c1"] != c["c1"] or t["c2"] != c["c2"]:
        return False
    # Allow small tandem DUPs called as INS (and vice versa) when breakpoints match!
    t_ty, c_ty = t["svtype"], c["svtype"]
    if t_ty == "INS":
        return c_ty in ("INS", "DUP") and abs(t["p1"] - c["p1"]) <= max_dist
    if t_ty == "DUP" and t["svlen"] < 500 and c_ty == "INS":
        return abs(t["p1"] - c["p1"]) <= max_dist and (c["svlen"] == 0 or abs(c["svlen"] - t["svlen"]) <= max(50, 0.3 * t["svlen"]))
    if t_ty != c_ty:
        return False
    return abs(t["p1"] - c["p1"]) <= max_dist and abs(t["p2"] - c["p2"]) <= max_dist


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--bed", default=None)
    ap.add_argument("--min-len", type=int, default=0, help="Filter truth DEL/DUP/INV/INS < min_len (BND always kept)")
    ap.add_argument("--max-dist", type=int, default=500)
    ap.add_argument("--label", default="calls")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()

    bed = load_bed(args.bed)
    truth = load_truth(args.truth)
    if args.min_len > 0:
        truth = [t for t in truth if t["svtype"] == "BND" or t["svlen"] >= args.min_len]
    if bed is not None:
        truth = [t for t in truth if in_bed(bed, t["c1"], t["p1"]) and in_bed(bed, t["c2"], t["p2"])]

    calls = load_calls(args.calls, bed, pass_only=True)
    all_calls = load_calls(args.calls, bed, pass_only=False)
    if args.min_len > 0:
        calls = [c for c in calls if c["svtype"] == "BND" or c["svlen"] == 0 or c["svlen"] >= args.min_len]
        all_calls = [c for c in all_calls if c["svtype"] == "BND" or c["svlen"] == 0 or c["svlen"] >= args.min_len]

    matched_t = set()
    matched_c = set()
    for ti, t in enumerate(truth):
        for ci, c in enumerate(calls):
            if ci in matched_c:
                continue
            if match_event(t, c, args.max_dist):
                matched_t.add(ti)
                matched_c.add(ci)
                break

    tp = len(matched_t)
    fn = len(truth) - tp
    fp = len(calls) - len(matched_c)
    rec = tp / len(truth) if truth else 0.0
    prec = tp / len(calls) if calls else 0.0
    f1 = 2 * prec * rec / (prec + rec) if (prec + rec) else 0.0

    print(f"=== {args.label} (min_len={args.min_len}, max_dist={args.max_dist} bp) ===")
    print(f"Overall: TP={tp}/{len(truth)} ({100*rec:.1f}% recall) | FP={fp} | Precision={100*prec:.1f}% | F1={100*f1:.1f}%")
    types = ["DEL", "DUP", "INS", "INV", "BND"]
    print(f"{'Type':<6} {'Truth':>5} {'TP':>4} {'Recall':>8} {'Calls':>6} {'FP':>4} {'Prec':>8}")
    for ty in types:
        t_idx = [i for i, t in enumerate(truth) if t["svtype"] == ty]
        c_idx = [i for i, c in enumerate(calls) if c["svtype"] == ty]
        t_tp = sum(1 for i in t_idx if i in matched_t)
        # Count calls matched to truth (note: INS matching small DUP counts as TP)
        c_fp = sum(1 for i in c_idx if i not in matched_c)
        c_tp = len(c_idx) - c_fp
        r = 100 * t_tp / len(t_idx) if t_idx else 0.0
        pr = 100 * c_tp / len(c_idx) if c_idx else 100.0
        print(f"{ty:<6} {len(t_idx):>5} {t_tp:>4} {r:>7.1f}% {len(c_idx):>6} {c_fp:>4} {pr:>7.1f}%")

    if args.verbose:
        print("\n--- Missed truth events ---")
        for ti, t in enumerate(truth):
            if ti not in matched_t:
                # Check if present in non-PASS calls
                flt_hits = [c["flt"] for c in all_calls if match_event(t, c, args.max_dist) and c["flt"] != "PASS"]
                status = f"FILTERED({','.join(flt_hits[:2])})" if flt_hits else "MISSED"
                print(f"  {t['id']:<12} {t['svtype']:<4} len={t['svlen']:<8} {t['c1']}:{t['p1']} -> {t['c2']}:{t['p2']} [{t['supp_seq']}] {status}")
        print(f"\n--- False positive PASS calls ({fp}) ---")
        for ci, c in enumerate(calls):
            if ci not in matched_c:
                print(f"  {c['id']:<16} {c['svtype']:<4} len={c['svlen']:<8} {c['c1']}:{c['p1']} -> {c['c2']}:{c['p2']} | {c['info'][:90]}")


if __name__ == "__main__":
    main()
