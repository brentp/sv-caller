#!/usr/bin/env python3
"""Fixed-window real-data panel: slice, recover mate tags, call, and score.

Windows are 1 Mb cores at a fixed spacing along each contig, chosen without
reference to truth. Each slice adds padding on both sides; only calls whose POS
lies in a core are scored, against the GIAB benchmark BED intersected with the
cores. Slices and Manta results are cached; caller runs are keyed by a label.

    real-panel.py prepare             # slices with recovered MQ, cached
    real-panel.py manta               # Manta on each slice, cached
    real-panel.py call LABEL BINARY [-- caller flags]
    real-panel.py score LABEL         # LABEL may be 'manta'
    real-panel.py compare A B         # per-class TP/FP/FN and events found by only one
    real-panel.py funnel LABEL        # where each truth event was lost; location-aware accuracy

Set SVX_PANEL_REFERENCE to use a different indexed FASTA. Comparisons with cached
calls require verifying that it reproduces the reference used to create them.
"""
import argparse
import concurrent.futures as cf
import gzip
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = Path("/media/brentp/transcend/workspace/hg002-30x")
REF = Path(os.environ.get("SVX_PANEL_REFERENCE", str(DATA / "hs38DH.fa")))
TRUTH = ROOT / "data/giab/HG002_GRCh38_v5.0q_stvar.vcf.gz"
BENCH_BED = ROOT / "data/giab/HG002_GRCh38_v5.0q_stvar.benchmark.bed"
PANEL = ROOT / ".sv-harness/realpanel"
CORE = 1_000_000
SPACING = 7_000_000
FIRST = 1_000_000
PAD = 50_000
LENGTHS = {"chr19": 58_617_616, "chr20": 64_444_167}
LIBRARY = ["--insert-median", "380", "--insert-sigma", "164.5686", "--read-length", "151"]
MANTA_IMAGE = "quay.io/biocontainers/manta:1.6.0--h9ee0642_2"
T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:7.1f}s] {msg}", flush=True)


# --sets N uses N sets of cores, evenly offset within the spacing and chosen the same way;
# --wide is --sets 2.
SETS = 1


def windows(contig):
    out = []
    for first in [FIRST + i * SPACING // SETS for i in range(SETS)]:
        start = first
        while start + CORE <= LENGTHS[contig]:
            out.append((contig, start, start + CORE))
            start += SPACING
    return sorted(out)


ONLY = None


def all_windows(contigs):
    return [w for c in contigs for w in windows(c) if ONLY is None or name(w) in ONLY]


def scope(contigs):
    return "+".join(contigs) + {1: "", 2: ".wide"}.get(SETS, f".sets{SETS}") + ("." + "-".join(sorted(ONLY)) if ONLY else "")


def name(w):
    return f"{w[0]}_{w[1] / 1_000_000:04.1f}M".replace(".0M", "M")


def slice_path(w):
    return PANEL / "slices" / f"{name(w)}.bam"


def run(cmd, **kw):
    return subprocess.run(cmd, check=True, **kw)


def prepare_one(w):
    out = slice_path(w)
    if out.with_suffix(".bam.bai").exists():
        return f"{name(w)} cached"
    contig, start, end = w
    src = DATA / f"HG002.{contig}.bam"
    region = f"{contig}:{max(1, start - PAD + 1)}-{end + PAD}"
    tmp = out.with_suffix(".tmp.bam")
    tmp.unlink(missing_ok=True)
    with open(out.with_suffix(".mate-tags.log"), "w") as fh:
        run(["uv", "run", "--no-project", "--with", "pysam", "python",
             str(ROOT / "scripts/recover-mate-tags.py"), str(src), region, str(tmp)],
            stdout=fh, stderr=subprocess.STDOUT)
    run(["samtools", "index", str(tmp)])
    tmp.rename(out)
    Path(str(tmp) + ".bai").rename(out.with_suffix(".bam.bai"))
    return f"{name(w)} sliced"


def manta_one(w):
    out = PANEL / "manta" / name(w)
    vcf = out / "results/variants/diploidSV.vcf.gz"
    if vcf.exists():
        return f"{name(w)} cached"
    run(["rm", "-rf", str(out)])
    out.parent.mkdir(parents=True, exist_ok=True)
    contig, start, end = w
    # Manta fails on a slice without reads, such as one inside a centromere gap.
    if subprocess.check_output(["samtools", "view", "-c", str(slice_path(w))], text=True).strip() == "0":
        vcf.parent.mkdir(parents=True)
        header = f"##fileformat=VCFv4.1\n##contig=<ID={contig},length={LENGTHS[contig]}>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
        subprocess.run(["bgzip", "-c"], input=header.encode(), stdout=open(vcf, "wb"), check=True)
        return f"{name(w)} has no reads; empty VCF"
    region = f"{contig}:{max(1, start - PAD + 1)}-{end + PAD}"
    bam = slice_path(w)
    cmd = ["docker", "run", "--rm", "-u", f"{os.getuid()}:{os.getgid()}",
           "-v", f"{PANEL}:{PANEL}", "-v", f"{DATA}:{DATA}:ro", MANTA_IMAGE, "bash", "-euo",
           "pipefail", "-c",
           f"configManta.py --bam {bam} --referenceFasta {REF} --region {region} "
           f"--runDir {out} > {out}.config.log 2>&1 && "
           f"{out}/runWorkflow.py -m local -j 1 -g 4 > {out}.run.log 2>&1"]
    t = time.time()
    run(cmd)
    run(["rm", "-rf", str(out / "workspace")])
    return f"{name(w)} manta {time.time() - t:.0f}s"


def call_one(label, binary, flags, w):
    out = PANEL / "calls" / label
    vcf = out / f"{name(w)}.vcf"
    if vcf.exists():
        return f"{name(w)} cached", 0.0
    cmd = [binary, "call", "--bam", str(slice_path(w)), "--reference", str(REF),
           "--out", str(vcf) + ".tmp", *LIBRARY, "--sample", "HG002", *flags]
    t = time.time()
    with open(out / f"{name(w)}.log", "w") as fh:
        res = subprocess.run(["/usr/bin/time", "-v", *cmd], stdout=fh, stderr=subprocess.STDOUT)
    if res.returncode:
        raise RuntimeError(f"{name(w)} failed; see {out / (name(w) + '.log')}")
    os.rename(str(vcf) + ".tmp", vcf)
    return f"{name(w)} {time.time() - t:.0f}s", time.time() - t


def pool(fn, items, workers):
    results = []
    with cf.ThreadPoolExecutor(workers) as ex:
        futs = {ex.submit(fn, w): w for w in items}
        for i, f in enumerate(cf.as_completed(futs), 1):
            r = f.result()
            results.append(r)
            log(f"{i}/{len(items)} {r[0] if isinstance(r, tuple) else r}")
    return results


def records(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            yield line


def merged_vcf(label, ws, dest):
    """Core-only records of every window, sorted and indexed."""
    header, body = [], []
    for w in ws:
        if label == "manta":
            path = PANEL / "manta" / name(w) / "results/variants/diploidSV.vcf.gz"
        else:
            path = PANEL / "calls" / label / f"{name(w)}.vcf"
        for line in records(path):
            if line.startswith("#"):
                if not body and w == ws[0]:
                    header.append(line)
                continue
            f = line.split("\t", 2)
            if f[0] == w[0] and w[1] < int(f[1]) <= w[2]:
                body.append(line)
    raw = dest.with_suffix("")
    raw.write_text("".join(header) + "".join(body))
    run(["bcftools", "sort", "-Oz", "-o", str(dest), str(raw)], stderr=subprocess.DEVNULL)
    run(["bcftools", "index", "-ft", str(dest)])
    raw.unlink()


def score(label, contigs):
    out = PANEL / "scores" / f"{label}.{scope(contigs)}"
    if (out / "bench/summary.json").exists():
        return out
    run(["rm", "-rf", str(out)])
    out.parent.mkdir(parents=True, exist_ok=True)
    ws = all_windows(contigs)
    tmp = PANEL / "scores" / f".{label}.{scope(contigs)}"
    tmp.mkdir(exist_ok=True)
    vcf = tmp / "calls.vcf.gz"
    merged_vcf(label, ws, vcf)
    cores = tmp / "cores.bed"
    cores.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in ws))
    bed = tmp / "confident.bed"
    with open(bed, "w") as fh:
        for line in open(BENCH_BED):
            c, s, e = line.split("\t")[:3]
            for wc, ws_, we in ws:
                lo, hi = max(int(s), ws_), min(int(e), we)
                if c == wc and lo < hi:
                    fh.write(f"{c}\t{lo}\t{hi}\n")
    env = dict(os.environ, SKIP_REFINE="1", PATH=f"{ROOT}/.sv-harness/novaseq/venv/bin:" + os.environ["PATH"])
    with open(tmp / "eval.log", "w") as fh:
        run(["bash", str(ROOT / "scripts/benchmark-real-svs.sh"), str(REF), str(TRUTH),
             str(bed), str(vcf), str(out), "1"], env=env, stdout=fh, stderr=subprocess.STDOUT)
    return out


def truth_class(info):
    d = dict(x.split("=", 1) if "=" in x else (x, "1") for x in info.split(";"))
    size = abs(int(float(d.get("SVLEN", "0").split(",")[0])))
    tr = "TR" if ("TRF" in d or "TRFperiod" in d) else "nonTR"
    b = "50-99" if size < 100 else "100-299" if size < 300 else "300-999" if size < 1000 else "1k+"
    return f"{d.get('SVTYPE', '?')} {b:>7} {tr:>5}"


def keyed(path):
    out = {}
    for line in records(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        out[(f[0], f[1], f[3], f[4])] = truth_class(f[7])
    return out


def summarize(label, contigs):
    out = score(label, contigs)
    s = json.loads((out / "bench/summary.json").read_text())
    unknown = 0
    for line in records(out / "calls.pass.vcf.gz"):
        if not line.startswith("#") and "\t<INS>\t" in line and "SVLEN=" not in line:
            unknown += 1
    return out, s, unknown


def cmd_compare(a, b, contigs):
    rows = []
    sets = {}
    for label in (a, b):
        out, s, unknown = summarize(label, contigs)
        tp = keyed(out / "bench/tp-base.vcf.gz")
        fn = keyed(out / "bench/fn.vcf.gz")
        sets[label] = (tp, fn)
        rows.append((label, s["TP-base"], s["TP-comp"], s["FP"], s["FN"], s["recall"],
                     s["precision"], s["f1"], unknown))
    print(f"{'label':<28} {'TPb':>5} {'TPc':>5} {'FP':>5} {'FN':>5} {'recall':>7} {'prec':>7} {'f1':>7} {'unkINS':>6}")
    for r in rows:
        print(f"{r[0]:<28} {r[1]:>5} {r[2]:>5} {r[3]:>5} {r[4]:>5} {r[5] or 0:>7.4f} {r[6] or 0:>7.4f} {r[7] or 0:>7.4f} {r[8]:>6}")
    ta, fa = sets[a]
    tb, fb = sets[b]
    classes = sorted(set(ta.values()) | set(fa.values()))
    print(f"\n{'truth class':<22} {'n':>5} {a[:12]:>12} {b[:12]:>12}")
    for c in classes:
        n = sum(v == c for v in ta.values()) + sum(v == c for v in fa.values())
        print(f"{c:<22} {n:>5} {sum(v == c for v in ta.values()):>12} {sum(v == c for v in tb.values()):>12}")
    only_a = sorted(set(ta) - set(tb))
    only_b = sorted(set(tb) - set(ta))
    print(f"\nfound by {a} only: {len(only_a)}; by {b} only: {len(only_b)}")
    for k in only_a:
        print(f"  {a} only: {k[0]}:{k[1]} {ta[k]}")
    for k in only_b:
        print(f"  {b} only: {k[0]}:{k[1]} {tb[k]}")


def raw_calls(label, contigs):
    out = {}
    for w in all_windows(contigs):
        path = (PANEL / "manta" / name(w) / "results/variants/diploidSV.vcf.gz" if label == "manta"
                else PANEL / "calls" / label / f"{name(w)}.vcf")
        for line in records(path):
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            d = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
            out.setdefault(f[0], []).append((int(f[1]), f[6], d.get("SVTYPE"), d.get("SVLEN"),
                                             ";".join(f"{k}={d[k]}" for k in ("SUPPORT", "GAPR", "SR", "PE", "REFR") if k in d), f[9] if len(f) > 9 else ""))
    for v in out.values():
        v.sort()
    return out


def cmd_misses(label, contigs, radius=300, fps=False):
    out = score(label, contigs)
    raw = raw_calls(label, contigs)
    which = "fp" if fps else "fn"
    for line in records(out / f"bench/{which}.vcf.gz"):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        pos = int(f[1])
        cls = truth_class(f[7]) if not fps else ""
        d = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
        near = [c for c in raw.get(f[0], []) if abs(c[0] - pos) <= radius]
        print(f"{f[0]}:{pos} {cls} {d.get('SVTYPE')} {d.get('SVLEN')} -> " +
              ("; ".join(f"{c[0] - pos:+d} {c[2]} {c[3]} {c[1]} {c[4]} {c[5]}" for c in near[:4]) or "none"))


def cmd_funnel(label, contigs):
    """Where each truth event was lost, and location-aware accuracy (scripts/sv-funnel.py)."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("sv_funnel", ROOT / "scripts/sv-funnel.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    out = score(label, contigs)
    tmp = PANEL / "scores" / f".{label}.{scope(contigs)}"
    rows, summary = mod.funnel(out / "bench", out / "truth.no-star.vcf.gz", out / "confident.bed",
                               tmp / "calls.vcf.gz")
    print(f"== {label} {scope(contigs)}")
    mod.report(rows, summary)
    (out / "funnel.json").write_text(json.dumps(summary, indent=2) + "\n")
    with open(out / "funnel.tsv", "w") as fh:
        for t, cat in rows:
            fh.write(f"{t['chrom']}\t{t['pos']}\t{t['type']}\t{t['size']}\t{t['cls']}\t{cat}\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("action", choices=["windows", "prepare", "manta", "call", "score", "compare", "misses", "fps", "funnel"])
    ap.add_argument("args", nargs="*")
    ap.add_argument("--contigs", default="chr19", help="comma-separated: chr19 (development) or chr20 (held out)")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--only", help="comma-separated window names, such as chr19_01M")
    ap.add_argument("--wide", action="store_true", help="two sets of cores (--sets 2)")
    ap.add_argument("--sets", type=int, default=1, help="sets of cores, evenly offset")
    ns, flags = ap.parse_known_args()
    contigs = ns.contigs.split(",")
    global ONLY, SETS
    SETS = 2 if ns.wide else ns.sets
    ONLY = set(ns.only.split(",")) if ns.only else None
    ws = all_windows(contigs)
    (PANEL / "slices").mkdir(parents=True, exist_ok=True)
    if ns.action == "windows":
        for w in ws:
            print(name(w), *w)
    elif ns.action == "prepare":
        pool(prepare_one, ws, ns.workers)
    elif ns.action == "manta":
        pool(manta_one, ws, ns.workers)
    elif ns.action == "call":
        label, binary = ns.args[0], str(Path(ns.args[1]).resolve())
        flags = [f for f in flags if f != "--"]
        out = PANEL / "calls" / label
        out.mkdir(parents=True, exist_ok=True)
        (out / "command.json").write_text(json.dumps({"binary": binary, "flags": flags,
            "sha256": subprocess.check_output(["sha256sum", binary], text=True).split()[0]}) + "\n")
        res = pool(lambda w: call_one(label, binary, flags, w), ws, ns.workers)
        log(f"total caller seconds {sum(r[1] for r in res):.0f}")
    elif ns.action == "score":
        out, s, unknown = summarize(ns.args[0], contigs)
        print(json.dumps({k: s[k] for k in ("TP-base", "TP-comp", "FP", "FN", "precision", "recall", "f1")}),
              "unknown_INS", unknown)
    elif ns.action == "funnel":
        cmd_funnel(ns.args[0], contigs)
    elif ns.action == "misses":
        cmd_misses(ns.args[0], contigs)
    elif ns.action == "fps":
        cmd_misses(ns.args[0], contigs, fps=True)
    elif ns.action == "compare":
        cmd_compare(ns.args[0], ns.args[1], contigs)


if __name__ == "__main__":
    sys.exit(main())
