"""Build the svx precision/recall history charts. See "Version history chart" in AGENTS.md.

Usage: uv run --no-project scripts/history-chart/make_chart.py [out.html]

Writes the combined dashboard (default: .sv-harness/early/plots/svx_pr_chart.html)
and one standalone HTML file per plot in the same directory:
  - strict_accuracy.html
  - location_accuracy.html
  - germline_pr_strict.html
  - germline_pr_location.html
  - tumor_only_pr_strict.html
  - tumor_only_pr_location.html
  - somatic_benchmarks.html
  - cram_germline.html

Versions come from versions.tsv. For each one the germline line charts read
.sv-harness/early/{chr}_{tag}.funnel.json (sv-funnel --window 100, to stay comparable with
v1-v25) and eval_{chr}_{tag}/bench/summary.json (raw Truvari, no refine) on the 30x NovaSeq
BAM. A version missing any chromosome of a slice is left out of that slice. The CRAM panel
reads $E/hg002-bwamem2-eval/svx.{chr}.{cram_tag}.funnel.json, and the latest
somatic bars read .sv-harness/generalize/{tag}_*. Versions before v26 are kept as recorded
in template_v26.html.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
ROOT = f"{REPO}/.sv-harness/early"
GEN = f"{REPO}/.sv-harness/generalize"
CRAM_DIR = "/media/brentp/external4tb/hg002-bwamem2-eval"
CHRS = ["chr18", "chr19", "chr20", "chr21", "chr22"]

# (label on chart, result tag on disk, CRAM result tag or "-", note)
NEW = [tuple(l.rstrip("\n").split("\t", 3)) for l in open(f"{HERE}/versions.tsv")
       if l.strip() and not l.startswith("#")]

SLICES = {"chr20": ["chr20"], "dev": ["chr19", "chr20"], "blind2": ["chr21", "chr22"],
          "blind3": ["chr18", "chr21", "chr22"]}


def one(tag, c):
    d = json.load(open(f"{ROOT}/{c}_{tag}.funnel.json"))
    sm = json.load(open(f"{ROOT}/eval_{c}_{tag}/bench/summary.json"))
    loc = d["location"]
    lc_tpc = round(loc["fp"] * loc["precision"] / (1 - loc["precision"])) if loc["fp"] else loc["found"]
    return dict(st_tp=sm["TP-base"], st_n=sm["base cnt"], st_tpc=sm["TP-comp"], st_fp=sm["FP"],
                lc_tp=loc["found"], lc_n=d["truth"], lc_tpc=lc_tpc, lc_fp=loc["fp"])


def agg(tag, chrs):
    xs = [one(tag, c) for c in chrs]
    t = {k: sum(x[k] for x in xs) for k in xs[0]}
    return (f'{{ stR: {100 * t["st_tp"] / t["st_n"]:.2f}, stP: {100 * t["st_tpc"] / (t["st_tpc"] + t["st_fp"]):.2f}, '
            f'lcR: {100 * t["lc_tp"] / t["lc_n"]:.2f}, lcP: {100 * t["lc_tpc"] / (t["lc_tpc"] + t["lc_fp"]):.2f}, '
            f'stTP: "{t["st_tp"]}/{t["st_n"]}", stFP: {t["st_fp"]}, lcTP: "{t["lc_tp"]}/{t["lc_n"]}", lcFP: {t["lc_fp"]} }}')


def rows(slice_id):
    out = []
    for label, tag, _, _ in NEW:
        try:
            out.append(f'      "{label}":  {agg(tag, SLICES[slice_id])}')
        except FileNotFoundError:
            pass
    return out


def labels_present():
    return [label for label, tag, _, _ in NEW if all(
        os.path.exists(f"{ROOT}/{c}_{tag}.funnel.json") for c in SLICES["dev"])]


s = open(f"{HERE}/template_v26.html").read()


def rep(a, b):
    global s
    assert s.count(a) == 1, (a[:80], s.count(a))
    s = s.replace(a, b)


present = labels_present()
last = present[-1]
rep("<title>svx v1–v26 Precision &amp; Recall</title>", f"<title>svx v1–{last} Precision &amp; Recall</title>")
rep("v1–v4 on chr20:1–5M · v25 = 100×/somatic (30× unchanged) · v26 on dev chr19+20",
    f"v1–v4 on chr20:1–5M · v25 = 100×/somatic (30× unchanged) · v26–{last} on all 5 chromosomes")
rep('"v22","v23*","v24","v25","v26"\n', '"v22","v23*","v24","v25",' + ",".join(f'"{v}"' for v in present) + "\n")
notes = ",\n".join(f'  "{label}": {json.dumps(note)}' for label, _, _, note in NEW if label in present)
a = s.index('  "v26": "Discordant-mate')
b = s.index("\n", a)
s = s[:a] + notes + s[b:]

# Replace the recorded dev-only v26 points and append new versions to each slice.
for slice_id, old in [
    ("chr20", '      "v26":  { stR: 29.55, stP: 92.44, lcR: 45.27, lcP: 96.39, stTP: "237/802", stFP: 18, lcTP: "364/804", lcFP: 11 }'),
    ("dev", '      "v26":  { stR: 28.48, stP: 92.66, lcR: 44.25, lcP: 94.88, stTP: "508/1784", stFP: 37, lcTP: "792/1790", lcFP: 34 }'),
]:
    rep(old, ",\n".join(rows(slice_id)))
for slice_id, old in [
    ("blind2", '      "v24":  { stR: 27.15, stP: 91.22, lcR: 38.43, lcP: 94.15, stTP: "312/1149", stFP: 28, lcTP: "442/1150", lcFP: 23 }'),
    ("blind3", '      "v24":  { stR: 27.32, stP: 90.52, lcR: 40.15, lcP: 94.01, stTP: "542/1984", stFP: 53, lcTP: "797/1985", lcFP: 41 }'),
]:
    rep(old, old + ",\n" + ",\n".join(rows(slice_id)))

# Thin x tick labels whenever they would collide, not only on narrow screens.
rep("    } else if (W < 640) {", "    } else if (W < 640 || plotW / (VERSIONS.length - 1) < 22) {")

# Highlight the latest version instead of a hard-coded v26.
rep('"font-weight": v === "v26" ? 700 : 400', '"font-weight": v === LATEST ? 700 : 400')
rep('const isV26 = p.v === "v26";', 'const isV26 = p.v === LATEST;')
rep('const REVERTED = new Set(["v17*","v23*"]);',
    'const REVERTED = new Set(["v17*","v23*"]);\nconst LATEST = VERSIONS[VERSIONS.length - 1];')

# Support responsive height on standalone single-plot pages and add Precision (%) Y-axis label on PR plots.
rep('  const H = 282;',
    '  const H = host.dataset.responsive ? Math.round(Math.min(360, Math.max(282, W * 0.36))) : 282;\n  if (host.dataset.responsive) host.style.height = `${H}px`;')
rep('  const H = 205;',
    '  const H = host.dataset.responsive ? Math.round(Math.min(380, Math.max(240, W * 0.45))) : 205;\n  if (host.dataset.responsive) host.style.height = `${H}px`;')
rep('  const xl = el("text", { x: padL + plotW / 2, y: H - 2, "text-anchor": "middle", class: "axis-title" }, svg);\n  xl.textContent = "Recall (%)";',
    '  const xl = el("text", { x: padL + plotW / 2, y: H - 2, "text-anchor": "middle", class: "axis-title" }, svg);\n  xl.textContent = "Recall (%)";\n  const yl = el("text", { x: padL, y: padT - 5, class: "axis-title" }, svg);\n  yl.textContent = "Precision (%)";')

# ---- Bar panels: somatic benchmarks + second germline library ----
LEGEND = '''    <div class="somatic-legend">
      <span><i class="bar-sq" style="background:var(--chart-1)"></i>svx Location</span>
      <span><i class="bar-sq" style="background:var(--chart-2)"></i>svx Strict</span>
      <span><i class="bar-sq" style="background:var(--chart-1);opacity:0.4"></i>Earlier svx version</span>
      <span><i class="bar-sq" style="background:var(--muted-foreground);opacity:0.45"></i>Manta / GRIDSS Location</span>
      <span><i class="bar-sq" style="background:var(--muted-foreground);opacity:0.8"></i>Manta / GRIDSS Strict</span>
    </div>'''
a = s.index('  <div class="panel">\n    <div class="panel-head">\n      <span class="panel-title">v25 100× Germline')
b = s.index('<div class="chart-wrap" id="v25Chart" style="height: 170px;"></div>') + len(
    '<div class="chart-wrap" id="v25Chart" style="height: 170px;"></div>')
s = s[:a] + f'''  <div class="pr-grid">
    <div class="panel">
      <div class="panel-head">
        <span class="panel-title">Tumor-Only Precision–Recall Path (Strict)</span>
        <span class="panel-sub">COLO829T chr19+20 (1,049 LR SVs) vs Manta 1.6.0 --tumorBam</span>
      </div>
      <div class="chart-wrap" id="toPrStrictChart" style="height: 205px;"></div>
    </div>
    <div class="panel">
      <div class="panel-head">
        <span class="panel-title">Tumor-Only Precision–Recall Path (Location-Aware)</span>
        <span class="panel-sub">COLO829T chr19+20 (1,049 LR SVs) vs Manta 1.6.0 --tumorBam</span>
      </div>
      <div class="chart-wrap" id="toPrLocChart" style="height: 205px;"></div>
    </div>
  </div>

  <div class="panel">
    <div class="panel-head">
      <span class="panel-title">Somatic Benchmarks</span>
      <span class="panel-sub">Bars = Recall % (Strict / Location) · labels show Precision % · 100× rows on chr20:30M–35M vs Manta 1.6.0 · COLO829 T+N panel (≥50 bp, ±500 bp breakends) vs GRIDSS 2.10.2 · COLO829 tumor-only on full chr19+20 vs long-read truth, all SV types · v29–26780d9 report T+100×N and T+30×N 74/90 location-aware with 0 FP, same as v28</span>
    </div>
{LEGEND}
    <div class="chart-wrap" id="v25Chart"></div>
  </div>

  <div class="panel">
    <div class="panel-head">
      <span class="panel-title">Second Germline Library: HG002 30× BWA-MEM2 CRAM (chr18–22, 3,775 SVs)</span>
      <span class="panel-sub">2×159 bp, insert 421±98 bp, GRCh38 no-alt reference · same Truvari + sv-funnel scoring · wall time on chr18–22 at 8 threads: Manta 1,998 s · svx v32+cleanup 941 s · e266bd5 423 s · 53b0e22+ 333 s · CRAM location scored at the 100 bp window</span>
    </div>
{LEGEND}
    <div class="chart-wrap" id="cramChart"></div>''' + s[b:]

# ---- Computed bars: latest somatic run and the CRAM library ----
def bar(tag, d, latest):
    lt = "latest: true, " if latest else ""
    return (f'      {{ tag: "{tag}", kind: "svx", {lt}stR: {d["stR"]:.2f}, stP: {d["stP"]:.1f}, '
            f'lcR: {d["lcR"]:.2f}, lcP: {d["lcP"]:.1f} }},')


def funnel_bar(path):
    d = json.load(open(path))
    st, lc = d["strict"], d["location"]
    return dict(stR=100 * st["recall"], stP=100 * st["precision"], lcR=100 * lc["recall"], lcP=100 * lc["precision"])


def colo829_bar(path):
    import re
    m = re.search(r"Overall: TP=(\d+)/(\d+) .*Precision=([\d.]+)%", open(path).read())
    r = 100 * int(m.group(1)) / int(m.group(2))
    return dict(stR=r, stP=float(m.group(3)), lcR=r, lcP=float(m.group(3)))


def parse_colo829_to(path):
    import re
    out = {}
    for line in open(path):
        m = re.match(
            r"^\S+\t(DEL\+INS|DEL|INS)\tcalls=(\d+)\ttruth=(\d+)\t"
            r"strict P=([\d.]+)% R=([\d.]+)% F1=([\d.]+)%\t"
            r"loc P=([\d.]+)% R=([\d.]+)% F1=([\d.]+)%\tloc FP=(\d+)",
            line.strip(),
        )
        if m:
            out[m.group(1)] = dict(
                calls=int(m.group(2)), truth=int(m.group(3)),
                stP=float(m.group(4)), stR=float(m.group(5)), stF1=float(m.group(6)),
                lcP=float(m.group(7)), lcR=float(m.group(8)), lcF1=float(m.group(9)),
                lcFP=int(m.group(10)),
            )
    return out


TO_VERSIONS = []
for label, tag, _, _ in NEW:
    p = f"{GEN}/{tag}_colo829_to.eval.txt"
    if os.path.exists(p):
        parsed = parse_colo829_to(p)
        if "DEL+INS" in parsed:
            d = parsed["DEL+INS"]
            d_del = parsed.get("DEL", {})
            d_ins = parsed.get("INS", {})
            TO_VERSIONS.append(dict(
                v=label,
                calls=d["calls"], truth=d["truth"],
                stR=d["stR"], stP=d["stP"], stF1=d["stF1"],
                lcR=d["lcR"], lcP=d["lcP"], lcF1=d["lcF1"],
                lcFP=d["lcFP"],
                delStP=d_del.get("stP"), delStR=d_del.get("stR"),
                delLcP=d_del.get("lcP"), delLcR=d_del.get("lcR"),
                insStP=d_ins.get("stP"), insStR=d_ins.get("stR"),
                insLcP=d_ins.get("lcP"), insLcR=d_ins.get("lcR"),
            ))
TO_MANTA_PATH = f"{GEN}/manta_colo829_to.eval.txt"
TO_MANTA = (parse_colo829_to(TO_MANTA_PATH)["DEL+INS"]
            if os.path.exists(TO_MANTA_PATH)
            else dict(calls=852, truth=1049, stR=32.1, stP=48.8, stF1=38.8, lcR=37.4, lcP=57.7, lcF1=45.4, lcFP=360))
TO_BAR_ROWS = []
for lbl in ("v28", "v32"):
    hit = next((x for x in TO_VERSIONS if x["v"] == lbl), None)
    if hit:
        TO_BAR_ROWS.append(bar(lbl, hit, False))
if TO_VERSIONS:
    TO_BAR_ROWS.append(bar(TO_VERSIONS[-1]["v"], TO_VERSIONS[-1], True))
TO_BAR_ROWS.append(
    f'      {{ tag: "Manta", kind: "ref", stR: {TO_MANTA["stR"]:.1f}, stP: {TO_MANTA["stP"]:.1f}, '
    f'lcR: {TO_MANTA["lcR"]:.1f}, lcP: {TO_MANTA["lcP"]:.1f} }}'
)
TO_BAR_JS = "\n".join(TO_BAR_ROWS)


SOM_FILES = {"germ100": "{t}_germ100.funnel.json", "tn30": "{t}_tn30.funnel.json",
             "tn100": "{t}_tn100.funnel.json", "colo829": "{t}_colo829.eval.txt"}
som_ver = [(label, tag) for label, tag, _, _ in NEW
           if all(os.path.exists(f"{GEN}/" + f.format(t=tag)) for f in SOM_FILES.values())]
SOM = {}
for k, f in SOM_FILES.items():
    if not som_ver:
        SOM[k] = ""
        continue
    label, tag = som_ver[-1]
    path = f"{GEN}/" + f.format(t=tag)
    SOM[k] = bar(label, colo829_bar(path) if k == "colo829" else funnel_bar(path), True)


def cram_bar(ctag):
    t = dict(n=0, stp=0, stc=0, sfp=0, ltp=0, ltc=0, lfp=0)
    for c in CHRS:
        name = f"svx.{c}.{ctag}.funnel.json" if ctag else f"svx.{c}.funnel.json"
        d = json.load(open(f"{CRAM_DIR}/{name}"))
        st, lc = d["strict"], d["location"]
        t["n"] += d["truth"]
        for pre, x in (("s", st), ("l", lc)):
            t[pre + "tp"] += x["found"]
            t[pre + "fp"] += x["fp"]
            t[pre + "tc"] += round(x["fp"] * x["precision"] / (1 - x["precision"])) if x["fp"] else x["found"]
    return dict(stR=100 * t["stp"] / t["n"], stP=100 * t["stc"] / (t["stc"] + t["sfp"]),
                lcR=100 * t["ltp"] / t["n"], lcP=100 * t["ltc"] / (t["ltc"] + t["lfp"]))


cram_ver = [(label, ctag) for label, _, ctag, _ in NEW if ctag != "-"]
CRAM_ROWS = "\n".join(
    ['  { name: "All SVs (3,775)", bars: [', bar("v32+cleanup", cram_bar(""), False)]
    + [bar(label, cram_bar(ctag), i == len(cram_ver) - 1) for i, (label, ctag) in enumerate(cram_ver)]
    + ['      { tag: "Manta", kind: "ref", stR: 16.26, stP: 90.11, lcR: 20.87, lcP: 95.78 } ] }'])

a = s.index("const V25_100X = [")
b = s.index("];", a) + 2
s = s[:a] + '''// Each row: bars in display order. kind "svx" (latest = full color) or "ref" (comparator).
// COLO829 panel is scored by breakend matching only, so strict = location there.
const SOMATIC = [
  { name: "100× Germline (32 SVs)", bars: [
      { tag: "v25", kind: "svx", stR: 50.00, stP: 100.0, lcR: 78.12, lcP: 100.0 },
''' + SOM['germ100'] + '''\n      { tag: "Manta", kind: "ref", stR: 40.62, stP: 100.0, lcR: 40.62, lcP: 100.0 } ] },
  { name: "100× Tumor-Only (122 SVs)", bars: [
      { tag: "v25", kind: "svx", latest: true, stR: 68.85, stP: 97.6, lcR: 73.77, lcP: 97.8 },
      { tag: "Manta", kind: "ref", stR: 50.82, stP: 96.9, lcR: 54.92, lcP: 98.5 } ] },
  { name: "100× T + 30× N (90 somatic)", bars: [
      { tag: "v25", kind: "svx", stR: 75.56, stP: 98.6, lcR: 77.78, lcP: 98.6 },
      { tag: "v28", kind: "svx", stR: 78.89, stP: 100.0, lcR: 82.22, lcP: 100.0 },
''' + SOM['tn30'] + '''\n      { tag: "Manta", kind: "ref", stR: 40.00, stP: 100.0, lcR: 42.22, lcP: 100.0 } ] },
  { name: "100× T + 100× N (90 somatic)", bars: [
      { tag: "v25", kind: "svx", stR: 75.56, stP: 98.6, lcR: 77.78, lcP: 98.6 },
      { tag: "v28", kind: "svx", stR: 78.89, stP: 100.0, lcR: 82.22, lcP: 100.0 },
''' + SOM['tn100'] + '''\n      { tag: "Manta", kind: "ref", stR: 48.89, stP: 100.0, lcR: 52.22, lcP: 100.0 } ] },
  { name: "COLO829 T + N panel (62 SVs)", bars: [
      { tag: "v27", kind: "svx", stR: 96.77, stP: 90.9, lcR: 96.77, lcP: 90.9 },
      { tag: "v28", kind: "svx", stR: 96.77, stP: 100.0, lcR: 96.77, lcP: 100.0 },
''' + SOM['colo829'] + '''\n      { tag: "GRIDSS", kind: "ref", stR: 93.55, stP: 100.0, lcR: 93.55, lcP: 100.0 } ] },
  { name: "COLO829 tumor-only chr19+20", bars: [
''' + TO_BAR_JS + ''' ] }
];

const TO_PR_PATH = ''' + json.dumps(TO_VERSIONS) + ''';
const TO_PR_MANTA = ''' + json.dumps(TO_MANTA) + ''';

const CRAM = [
''' + CRAM_ROWS + '''
];''' + s[b:]

a = s.index("function drawV25Chart() {")
b = s.index("const tt = document.getElementById")
s = s[:a] + r'''function drawBarPanel(hostId, DATA) {
  const host = document.getElementById(hostId);
  host.innerHTML = "";
  const W = Math.max(host.clientWidth || 680, 320);
  const narrow = W < 480;
  const bh = 8, gap = 3, rowPad = 10;
  const padL = narrow ? 112 : 186;
  const padR = narrow ? 128 : 170;
  const padT = 6, padB = 24;
  const rowHs = DATA.map(r => r.bars.length * (bh + gap) - gap + rowPad * 2);
  const plotH = rowHs.reduce((a, b) => a + b, 0);
  const H = plotH + padT + padB;
  host.style.height = `${H}px`;
  const plotW = W - padL - padR;

  const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H }, host);
  const xFn = v => padL + (v / 100) * plotW;

  [0, 25, 50, 75, 100].forEach(t => {
    const x = xFn(t);
    el("line", { x1: x, y1: padT, x2: x, y2: padT + plotH, class: "grid-line" }, svg);
    const tx = el("text", { x, y: padT + plotH + 14, "text-anchor": "middle", class: "tick-label" }, svg);
    tx.textContent = `${t}%`;
  });
  el("line", { x1: padL, y1: padT, x2: padL, y2: padT + plotH, class: "axis-line" }, svg);
  el("line", { x1: padL, y1: padT + plotH, x2: padL + plotW, y2: padT + plotH, class: "axis-line" }, svg);

  let y0 = padT;
  DATA.forEach((row, i) => {
    const rh = rowHs[i];
    if (i > 0) el("line", { x1: 4, y1: y0, x2: padL + plotW, y2: y0, class: "grid-line", opacity: 0.6 }, svg);
    const lbl = el("text", {
      x: padL - 8, y: y0 + rh / 2 + 3.5, "text-anchor": "end",
      class: "tick-label", fill: "var(--foreground)"
    }, svg);
    lbl.textContent = narrow ? row.name.replace(/ \(.*\)$/, "") : row.name;

    row.bars.forEach((b, j) => {
      const y = y0 + rowPad + j * (bh + gap);
      const isRef = b.kind === "ref";
      const op = b.latest ? 1 : 0.4;
      el("rect", {
        x: padL, y, width: xFn(b.lcR) - padL, height: bh, rx: 2,
        fill: isRef ? "var(--muted-foreground)" : "var(--chart-1)", opacity: isRef ? 0.42 : op
      }, svg);
      el("rect", {
        x: padL, y, width: xFn(b.stR) - padL, height: bh, rx: 2,
        fill: isRef ? "var(--muted-foreground)" : "var(--chart-2)", opacity: isRef ? 0.8 : op
      }, svg);
      const same = Math.abs(b.stR - b.lcR) < 0.01;
      const rTxt = same ? `${b.lcR.toFixed(0)}%` : `${b.stR.toFixed(0)}/${b.lcR.toFixed(0)}%`;
      const pTxt = Math.abs(b.stP - b.lcP) < 0.01 ? `P ${b.lcP.toFixed(1)}%` : `P ${b.stP.toFixed(1)}/${b.lcP.toFixed(1)}%`;
      const t = el("text", {
        x: xFn(b.lcR) + 5, y: y + bh - 0.5, class: "tick-label",
        fill: isRef || !b.latest ? "var(--muted-foreground)" : "var(--foreground)",
        "font-weight": b.latest ? 600 : 400
      }, svg);
      t.textContent = `${b.tag} ${rTxt} (${pTxt})`;

      const hit = el("rect", {
        x: padL, y: y - 1, width: Math.max(1, W - padL), height: bh + 2,
        fill: "transparent", style: "cursor: pointer;"
      }, svg);
      hit.addEventListener("mouseenter", ev => {
        const note = (typeof NOTES !== "undefined" && NOTES[b.tag]) ? NOTES[b.tag] : "";
        const cLoc = isRef ? "var(--muted-foreground)" : "var(--chart-1)";
        const cSt = isRef ? "var(--muted-foreground)" : "var(--chart-2)";
        tt.innerHTML = `
          <div class="tt-ver">${b.tag} · ${row.name}</div>
          ${note ? `<div class="tt-desc">${note}</div>` : ""}
          <div class="tt-row"><span class="swatch" style="background:${cSt}"></span><span class="tt-name">Strict</span><span class="tt-val">R ${b.stR.toFixed(2)}% · P ${b.stP.toFixed(1)}%</span></div>
          <div class="tt-row"><span class="swatch" style="background:${cLoc}"></span><span class="tt-name">Location-Aware</span><span class="tt-val">R ${b.lcR.toFixed(2)}% · P ${b.lcP.toFixed(1)}%</span></div>
        `;
        tt.style.opacity = "1";
        moveTooltip(ev);
      });
      hit.addEventListener("mousemove", ev => moveTooltip(ev));
      hit.addEventListener("mouseleave", hideTooltip);
    });
    y0 += rh;
  });
}

function drawTumorOnlyPR(containerId, mode) {
  const host = document.getElementById(containerId);
  if (!host || !TO_PR_PATH.length) return;
  host.innerHTML = "";
  const W = Math.max(host.clientWidth || 320, 260);
  const H = host.dataset.responsive ? Math.round(Math.min(380, Math.max(240, W * 0.45))) : 205;
  if (host.dataset.responsive) host.style.height = `${H}px`;
  const padL = 42, padR = 18, padT = 18, padB = 30;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;

  const rKey = mode === "strict" ? "stR" : "lcR";
  const pKey = mode === "strict" ? "stP" : "lcP";
  const color = "var(--chart-1)";

  const pts = TO_PR_PATH.map(d => ({ v: d.v, r: d[rKey], p: d[pKey], d }));
  const m = { r: TO_PR_MANTA[rKey], p: TO_PR_MANTA[pKey] };

  const allR = [...pts.map(x => x.r), m.r];
  const allP = [...pts.map(x => x.p), m.p];
  const rMin = Math.max(0, Math.floor((Math.min(...allR) - 3) / 5) * 5);
  const rMax = Math.min(100, Math.ceil((Math.max(...allR) + 4) / 5) * 5);
  const pMin = Math.max(0, Math.floor((Math.min(...allP) - 5) / 5) * 5);
  const pMax = Math.min(100, Math.ceil((Math.max(...allP) + 5) / 5) * 5);

  const xFn = r => padL + ((r - rMin) / (rMax - rMin)) * plotW;
  const yFn = p => padT + plotH - ((p - pMin) / (pMax - pMin)) * plotH;

  const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H }, host);

  const rStep = (rMax - rMin) > 25 ? 10 : 5;
  for (let r = Math.ceil(rMin / rStep) * rStep; r <= rMax; r += rStep) {
    const x = xFn(r);
    el("line", { x1: x, y1: padT, x2: x, y2: padT + plotH, class: "grid-line" }, svg);
    const tx = el("text", { x, y: padT + plotH + 14, "text-anchor": "middle", class: "tick-label" }, svg);
    tx.textContent = `${r}%`;
  }
  const pStep = (pMax - pMin) > 25 ? 10 : 5;
  for (let p = Math.ceil(pMin / pStep) * pStep; p <= pMax; p += pStep) {
    const y = yFn(p);
    el("line", { x1: padL, y1: y, x2: padL + plotW, y2: y, class: "grid-line" }, svg);
    const tx = el("text", { x: padL - 6, y: y + 3.5, "text-anchor": "end", class: "tick-label" }, svg);
    tx.textContent = `${p}%`;
  }

  el("line", { x1: padL, y1: padT + plotH, x2: padL + plotW, y2: padT + plotH, class: "axis-line" }, svg);
  el("line", { x1: padL, y1: padT, x2: padL, y2: padT + plotH, class: "axis-line" }, svg);
  const xl = el("text", { x: padL + plotW / 2, y: H - 2, "text-anchor": "middle", class: "axis-title" }, svg);
  xl.textContent = "Recall (%)";
  const yl = el("text", { x: padL, y: padT - 5, class: "axis-title" }, svg);
  yl.textContent = "Precision (%)";

  const mx = xFn(m.r), my = yFn(m.p);
  el("line", { x1: mx, y1: padT, x2: mx, y2: padT + plotH, stroke: "var(--muted-foreground)", "stroke-dasharray": "4 3", opacity: 0.45 }, svg);
  el("line", { x1: padL, y1: my, x2: padL + plotW, y2: my, stroke: "var(--muted-foreground)", "stroke-dasharray": "4 3", opacity: 0.45 }, svg);
  el("rect", {
    x: mx, y: padT, width: Math.max(0, padL + plotW - mx), height: Math.max(0, my - padT),
    fill: "var(--success)", opacity: 0.07
  }, svg);

  if (pts.length > 1) {
    const dStr = pts.map((p, i) => `${i === 0 ? "M" : "L"}${xFn(p.r).toFixed(1)},${yFn(p.p).toFixed(1)}`).join(" ");
    el("path", { d: dStr, stroke: color, "stroke-width": 1.8, opacity: 0.85, class: "series-path" }, svg);
  }

  el("polygon", {
    points: `${mx},${my-5.5} ${mx+5.5},${my} ${mx},${my+5.5} ${mx-5.5},${my}`,
    fill: "var(--foreground)", stroke: "var(--card)", "stroke-width": 1.3
  }, svg);
  const ml = el("text", { x: mx + 7, y: my + 3.5, class: "tick-label", fill: "var(--foreground)", "font-weight": 600 }, svg);
  ml.textContent = "Manta";

  const firstV = pts[0].v;
  const lastV = pts[pts.length - 1].v;
  const keyVersions = new Set([firstV, "v29", "v30", "v32", "adce9", lastV]);

  pts.forEach(pt => {
    const cx = xFn(pt.r), cy = yFn(pt.p);
    const isLast = pt.v === lastV;
    const c = el("circle", {
      cx, cy, r: isLast ? 4.8 : 3.2,
      fill: color, stroke: "var(--card)", "stroke-width": isLast ? 1.8 : 1.15,
      style: "cursor: pointer;"
    }, svg);
    c.addEventListener("mouseenter", ev => {
      const d = pt.d;
      const note = NOTES[pt.v] || "";
      const f1 = mode === "strict" ? d.stF1 : d.lcF1;
      const delTxt = d.delStP != null
        ? (mode === "strict" ? `P ${d.delStP.toFixed(1)}% · R ${d.delStR.toFixed(1)}%` : `P ${d.delLcP.toFixed(1)}% · R ${d.delLcR.toFixed(1)}%`)
        : "";
      const insTxt = d.insStP != null
        ? (mode === "strict" ? `P ${d.insStP.toFixed(1)}% · R ${d.insStR.toFixed(1)}%` : `P ${d.insLcP.toFixed(1)}% · R ${d.insLcR.toFixed(1)}%`)
        : "";
      tt.innerHTML = `
        <div class="tt-ver">${pt.v} · COLO829T Tumor-Only (${mode === "strict" ? "Strict" : "Location-Aware"})</div>
        ${note ? `<div class="tt-desc">${note}</div>` : ""}
        <div class="tt-row"><span class="swatch" style="background:${color}"></span><span class="tt-name">DEL+INS (${d.calls} calls)</span><span class="tt-val">P ${pt.p.toFixed(1)}% · R ${pt.r.toFixed(1)}% · F1 ${f1.toFixed(1)}%</span></div>
        <div class="tt-row"><span class="swatch" style="visibility:hidden"></span><span class="tt-name">Location FP</span><span class="tt-val">${d.lcFP}</span></div>
        ${delTxt ? `<div class="tt-row"><span class="swatch" style="visibility:hidden"></span><span class="tt-name">DEL (449)</span><span class="tt-val">${delTxt}</span></div>` : ""}
        ${insTxt ? `<div class="tt-row"><span class="swatch" style="visibility:hidden"></span><span class="tt-name">INS (600)</span><span class="tt-val">${insTxt}</span></div>` : ""}
      `;
      tt.style.opacity = "1";
      moveTooltip(ev);
    });
    c.addEventListener("mousemove", ev => moveTooltip(ev));
    c.addEventListener("mouseleave", hideTooltip);

    if (keyVersions.has(pt.v)) {
      let dx = 7, dy = 3.5, anchor = "start";
      if (pt.v === "v29" || pt.v === "v32") { dx = -7; anchor = "end"; }
      else if (isLast) { dx = 0; dy = -9; anchor = "middle"; }
      let lx = cx + dx, ly = cy + dy;
      if (lx > padL + plotW - 12 && anchor === "start") { lx = cx - 7; anchor = "end"; }
      if (lx > padL + plotW - 10 && anchor === "middle") { lx = padL + plotW - 14; }
      if (ly < 10) ly = cy + 14;
      if (ly > padT + plotH - 4) ly = cy - 9;
      const tl = el("text", {
        x: lx, y: ly, "text-anchor": anchor, class: "pr-label",
        fill: isLast ? color : "var(--muted-foreground)",
        "font-weight": isLast ? 700 : 500
      }, svg);
      tl.textContent = pt.v;
    }
  });
}

function drawV25Chart() {
  drawTumorOnlyPR("toPrStrictChart", "strict");
  drawTumorOnlyPR("toPrLocChart", "loc");
  drawBarPanel("v25Chart", SOMATIC);
  drawBarPanel("cramChart", CRAM);
}

''' + s[b:]

a = s.index('  if (v === "v25") {')
b = s.index("  tt.innerHTML", a)
s = s[:a] + '''  const somRows = SOMATIC.flatMap(r => r.bars.filter(b => b.tag === v).map(b => ({ r, b })));
  if (somRows.length) {
    rows += `<div class="tt-desc" style="margin-top:4px">Somatic / 100× benchmarks</div>` + somRows.map(({ r, b }) => `
      <div class="tt-row">
        <span class="swatch" style="background:var(--chart-1)"></span>
        <span class="tt-name">${r.name.split(" (")[0]}</span>
        <span class="tt-val">R ${(mode === "strict" ? b.stR : b.lcR).toFixed(1)}% · P ${(mode === "strict" ? b.stP : b.lcP).toFixed(1)}%</span>
      </div>
    `).join("");
  }

''' + s[b:]
assert "V25_100X" not in s

out = sys.argv[1] if len(sys.argv) > 1 else f"{ROOT}/plots/svx_pr_chart.html"
os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
open(out, "w").write(s)

# ---- Standalone single-plot HTML files (one file per plot) ----
def between(text, start_marker, end_marker, include_end=False):
    i = text.index(start_marker)
    j = text.index(end_marker, i)
    return text[i:j + len(end_marker)] if include_end else text[i:j]


STYLE_BLOCK = between(s, "<style>", "</style>", include_end=True)
JS_VERSIONS_NOTES = between(s, "const VERSIONS = [", "const SLICES = [")
JS_SLICES = between(s, "const SLICES = [", "// Each row: bars in display order.")
JS_SOMATIC = between(s, "// Each row: bars in display order.", "const TO_PR_PATH = ")
JS_TO_PR = between(s, "const TO_PR_PATH = ", "const CRAM = [")
JS_CRAM = between(s, "const CRAM = [", 'let activeSlice = "all";')
JS_CORE = between(s, 'const SVG_NS = "http://www.w3.org/2000/svg";', "function renderKPIs()")
JS_DUAL_FN = between(s, "function drawDualTimeline(", "function drawPR(")
JS_PR_FN = between(s, "function drawPR(", "function drawBarPanel(")
JS_BAR_FN = between(s, "function drawBarPanel(", "function drawTumorOnlyPR(")
JS_TO_PR_FN = between(s, "function drawTumorOnlyPR(", "function drawV25Chart()")
JS_TOOLTIP_FN = between(s, 'const tt = document.getElementById("tooltip");', "function renderAll()")

CONTROLS_TIMELINE = '''  <div class="controls">
    <div class="pill-group" id="slicePills"></div>
    <div class="note-inline">
      <span class="legend-sym">
        <svg width="16" height="8"><line x1="0" y1="4" x2="16" y2="4" stroke="currentColor" stroke-width="1.3" stroke-dasharray="4 3"/></svg>
        Manta 1.6.0
      </span>
      <span class="legend-sym">
        <svg width="10" height="10"><circle cx="5" cy="5" r="3.2" fill="var(--card)" stroke="currentColor" stroke-width="1.6"/></svg>
        Reverted (v17*, v23*)
      </span>
    </div>
  </div>'''

CONTROLS_PR = '''  <div class="controls">
    <div class="pill-group" id="slicePills"></div>
    <div class="note-inline">
      <span class="legend-sym">
        <svg width="12" height="12"><polygon points="6,1 11,6 6,11 1,6" fill="currentColor"/></svg>
        Manta 1.6.0
      </span>
      <span class="legend-sym">
        <svg width="10" height="10"><circle cx="5" cy="5" r="3.2" fill="var(--card)" stroke="currentColor" stroke-width="1.6"/></svg>
        Reverted (v17*, v23*)
      </span>
    </div>
  </div>'''

JS_RENDER_PILLS_ALL = '''function renderPills(onChange) {
  const wrap = document.getElementById("slicePills");
  const opts = [{ id: "all", label: "All slices", color: null }, ...SLICES];
  wrap.innerHTML = opts.map(o => `
    <button class="pill ${activeSlice === o.id ? "active" : ""}" data-id="${o.id}">
      ${o.color ? `<span class="swatch" style="background:${o.color}"></span>` : ""}
      ${o.label}
    </button>
  `).join("");
  wrap.querySelectorAll(".pill").forEach(btn => {
    btn.addEventListener("click", () => {
      activeSlice = btn.dataset.id;
      onChange();
    });
  });
}'''

JS_RENDER_PILLS_PR = '''function renderPills(onChange) {
  const wrap = document.getElementById("slicePills");
  const opts = SLICES.filter(s => s.id !== "m5");
  wrap.innerHTML = opts.map(o => `
    <button class="pill ${activeSlice === o.id ? "active" : ""}" data-id="${o.id}">
      <span class="swatch" style="background:${o.color}"></span>
      ${o.label}
    </button>
  `).join("");
  wrap.querySelectorAll(".pill").forEach(btn => {
    btn.addEventListener("click", () => {
      activeSlice = btn.dataset.id;
      onChange();
    });
  });
}'''

JS_TOOLTIP_SIMPLE = '''const tt = document.getElementById("tooltip");
function moveTooltip(ev) {
  const pad = 12;
  const w = tt.offsetWidth || 240;
  const h = tt.offsetHeight || 100;
  let left = ev.clientX + pad;
  let top = ev.clientY - h / 2;
  if (left + w > window.innerWidth - 8) left = ev.clientX - w - pad;
  if (top < 8) top = 8;
  if (top + h > window.innerHeight - 8) top = window.innerHeight - h - 8;
  tt.style.left = `${left}px`;
  tt.style.top = `${top}px`;
}
function hideTooltip() {
  tt.style.opacity = "0";
}'''


def standalone_html(title, body_html, script_js):
    return (
        '<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8" />\n'
        '<meta name="viewport" content="width=device-width, initial-scale=1" />\n'
        f"<title>{title}</title>\n{STYLE_BLOCK}\n</head>\n<body>\n"
        f'<div class="root">\n{body_html}\n</div>\n'
        '<div class="tooltip" id="tooltip"></div>\n'
        f"<script>\n{script_js}\n</script>\n</body>\n</html>\n"
    )


PLOT_DIR = os.path.dirname(os.path.abspath(out))
SINGLE_PLOTS = [
    (
        "strict_accuracy.html",
        f"svx v1–{last} — Strict Accuracy (GIAB Truvari)",
        f'''{CONTROLS_TIMELINE}
  <div class="panel">
    <div class="panel-head">
      <span class="panel-title">Strict Accuracy (GIAB Truvari — size, sequence &amp; position)</span>
      <span class="panel-sub">v1–v4 on chr20:1–5M · v25 = 100×/somatic (30× unchanged) · v26–{last} on all 5 chromosomes</span>
    </div>
    <div class="chart-wrap" id="strictChart" data-responsive="1"></div>
  </div>''',
        f'''{JS_VERSIONS_NOTES}{JS_SLICES}{JS_SOMATIC}
let activeSlice = "all";
{JS_CORE}{JS_RENDER_PILLS_ALL}
{JS_DUAL_FN}{JS_TOOLTIP_FN}
function render() {{ renderPills(render); drawDualTimeline("strictChart", "strict"); }}
render();
window.addEventListener("resize", () => drawDualTimeline("strictChart", "strict"));''',
    ),
    (
        "location_accuracy.html",
        f"svx v1–{last} — Location-Aware Accuracy",
        f'''{CONTROLS_TIMELINE}
  <div class="panel">
    <div class="panel-head">
      <span class="panel-title">Location-Aware Accuracy (INS by repeat/locus ±100 bp, DEL strict)</span>
      <span class="panel-sub">Includes verified symbolic &lt;INS&gt; (overhangs, SVA, and v26 discordant-mate INS)</span>
    </div>
    <div class="chart-wrap" id="locChart" data-responsive="1"></div>
  </div>''',
        f'''{JS_VERSIONS_NOTES}{JS_SLICES}{JS_SOMATIC}
let activeSlice = "all";
{JS_CORE}{JS_RENDER_PILLS_ALL}
{JS_DUAL_FN}{JS_TOOLTIP_FN}
function render() {{ renderPills(render); drawDualTimeline("locChart", "loc"); }}
render();
window.addEventListener("resize", () => drawDualTimeline("locChart", "loc"));''',
    ),
    (
        "germline_pr_strict.html",
        f"svx v1–{last} — Germline Precision–Recall Path (Strict)",
        f'''{CONTROLS_PR}
  <div class="panel">
    <div class="panel-head">
      <span class="panel-title">Precision–Recall Path (Strict)</span>
      <span class="panel-sub" id="prStrictSub"></span>
    </div>
    <div class="chart-wrap" id="prStrictChart" data-responsive="1"></div>
  </div>''',
        f'''{JS_VERSIONS_NOTES}{JS_SLICES}{JS_SOMATIC}
let activeSlice = "chr20";
{JS_CORE}{JS_RENDER_PILLS_PR}
{JS_PR_FN}{JS_TOOLTIP_FN}
function render() {{ renderPills(render); drawPR("prStrictChart", "prStrictSub", "strict"); }}
render();
window.addEventListener("resize", () => drawPR("prStrictChart", "prStrictSub", "strict"));''',
    ),
    (
        "germline_pr_location.html",
        f"svx v1–{last} — Germline Precision–Recall Path (Location-Aware)",
        f'''{CONTROLS_PR}
  <div class="panel">
    <div class="panel-head">
      <span class="panel-title">Precision–Recall Path (Location-Aware)</span>
      <span class="panel-sub" id="prLocSub"></span>
    </div>
    <div class="chart-wrap" id="prLocChart" data-responsive="1"></div>
  </div>''',
        f'''{JS_VERSIONS_NOTES}{JS_SLICES}{JS_SOMATIC}
let activeSlice = "chr20";
{JS_CORE}{JS_RENDER_PILLS_PR}
{JS_PR_FN}{JS_TOOLTIP_FN}
function render() {{ renderPills(render); drawPR("prLocChart", "prLocSub", "loc"); }}
render();
window.addEventListener("resize", () => drawPR("prLocChart", "prLocSub", "loc"));''',
    ),
    (
        "tumor_only_pr_strict.html",
        f"svx v1–{last} — Tumor-Only Precision–Recall Path (Strict)",
        '''  <div class="panel">
    <div class="panel-head">
      <span class="panel-title">Tumor-Only Precision–Recall Path (Strict)</span>
      <span class="panel-sub">COLO829T chr19+20 (1,049 LR SVs) vs Manta 1.6.0 --tumorBam</span>
    </div>
    <div class="chart-wrap" id="toPrStrictChart" data-responsive="1"></div>
  </div>''',
        f'''{JS_VERSIONS_NOTES}{JS_TO_PR}
const SVG_NS = "http://www.w3.org/2000/svg";
function el(tag, attrs = {{}}, parent = null) {{
  const n = document.createElementNS(SVG_NS, tag);
  for (const [k, v] of Object.entries(attrs)) {{
    if (v !== null && v !== undefined) n.setAttribute(k, String(v));
  }}
  if (parent) parent.appendChild(n);
  return n;
}}
{JS_TOOLTIP_SIMPLE}
{JS_TO_PR_FN}
drawTumorOnlyPR("toPrStrictChart", "strict");
window.addEventListener("resize", () => drawTumorOnlyPR("toPrStrictChart", "strict"));''',
    ),
    (
        "tumor_only_pr_location.html",
        f"svx v1–{last} — Tumor-Only Precision–Recall Path (Location-Aware)",
        '''  <div class="panel">
    <div class="panel-head">
      <span class="panel-title">Tumor-Only Precision–Recall Path (Location-Aware)</span>
      <span class="panel-sub">COLO829T chr19+20 (1,049 LR SVs) vs Manta 1.6.0 --tumorBam</span>
    </div>
    <div class="chart-wrap" id="toPrLocChart" data-responsive="1"></div>
  </div>''',
        f'''{JS_VERSIONS_NOTES}{JS_TO_PR}
const SVG_NS = "http://www.w3.org/2000/svg";
function el(tag, attrs = {{}}, parent = null) {{
  const n = document.createElementNS(SVG_NS, tag);
  for (const [k, v] of Object.entries(attrs)) {{
    if (v !== null && v !== undefined) n.setAttribute(k, String(v));
  }}
  if (parent) parent.appendChild(n);
  return n;
}}
{JS_TOOLTIP_SIMPLE}
{JS_TO_PR_FN}
drawTumorOnlyPR("toPrLocChart", "loc");
window.addEventListener("resize", () => drawTumorOnlyPR("toPrLocChart", "loc"));''',
    ),
    (
        "somatic_benchmarks.html",
        f"svx v1–{last} — Somatic Benchmarks",
        f'''  <div class="panel">
    <div class="panel-head">
      <span class="panel-title">Somatic Benchmarks</span>
      <span class="panel-sub">Bars = Recall % (Strict / Location) · labels show Precision % · 100× rows on chr20:30M–35M vs Manta 1.6.0 · COLO829 T+N panel (≥50 bp, ±500 bp breakends) vs GRIDSS 2.10.2 · COLO829 tumor-only on full chr19+20 vs long-read truth, all SV types · v29–26780d9 report T+100×N and T+30×N 74/90 location-aware with 0 FP, same as v28</span>
    </div>
{LEGEND}
    <div class="chart-wrap" id="v25Chart"></div>
  </div>''',
        f'''{JS_VERSIONS_NOTES}{JS_SOMATIC}
const SVG_NS = "http://www.w3.org/2000/svg";
function el(tag, attrs = {{}}, parent = null) {{
  const n = document.createElementNS(SVG_NS, tag);
  for (const [k, v] of Object.entries(attrs)) {{
    if (v !== null && v !== undefined) n.setAttribute(k, String(v));
  }}
  if (parent) parent.appendChild(n);
  return n;
}}
{JS_TOOLTIP_SIMPLE}
{JS_BAR_FN}
drawBarPanel("v25Chart", SOMATIC);
window.addEventListener("resize", () => drawBarPanel("v25Chart", SOMATIC));''',
    ),
    (
        "cram_germline.html",
        f"svx v1–{last} — HG002 30× BWA-MEM2 CRAM Germline",
        f'''  <div class="panel">
    <div class="panel-head">
      <span class="panel-title">Second Germline Library: HG002 30× BWA-MEM2 CRAM (chr18–22, 3,775 SVs)</span>
      <span class="panel-sub">2×159 bp, insert 421±98 bp, GRCh38 no-alt reference · same Truvari + sv-funnel scoring · wall time on chr18–22 at 8 threads: Manta 1,998 s · svx v32+cleanup 941 s · e266bd5 423 s · 53b0e22+ 333 s · CRAM location scored at the 100 bp window</span>
    </div>
{LEGEND}
    <div class="chart-wrap" id="cramChart"></div>
  </div>''',
        f'''{JS_VERSIONS_NOTES}{JS_CRAM}
const SVG_NS = "http://www.w3.org/2000/svg";
function el(tag, attrs = {{}}, parent = null) {{
  const n = document.createElementNS(SVG_NS, tag);
  for (const [k, v] of Object.entries(attrs)) {{
    if (v !== null && v !== undefined) n.setAttribute(k, String(v));
  }}
  if (parent) parent.appendChild(n);
  return n;
}}
{JS_TOOLTIP_SIMPLE}
{JS_BAR_FN}
drawBarPanel("cramChart", CRAM);
window.addEventListener("resize", () => drawBarPanel("cramChart", CRAM));''',
    ),
]

written = [out]
for fname, title, body_html, script_js in SINGLE_PLOTS:
    fpath = os.path.join(PLOT_DIR, fname)
    open(fpath, "w").write(standalone_html(title, body_html, script_js))
    written.append(fpath)

print("wrote", len(written), "files in", PLOT_DIR, "versions:", " ".join(present))
for p in written:
    print(" ", p)
for sid in SLICES:
    for r in rows(sid):
        print(sid, r.strip())
