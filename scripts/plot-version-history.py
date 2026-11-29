#!/usr/bin/env python3
"""Plot svx precision and recall across all recorded versions (Era 1 v1-v38 -> Era 2 v4-v32).

Data sources:
  - docs/svx-experiments.md (Era 1: evidence-first svx v1-v38+rescue)
  - docs/experiment-early-assembly.md & .sv-harness/early/*.funnel.json (Era 2: early-assembly v4-v28)
  - docs/somatic-benchmark.md & COLO829T uniform GRCh37 LR eval (Era 2: v28-v32)
"""

from __future__ import annotations

import os
import shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D

# ---------------------------------------------------------------------------
# Color palette & style (clean publication aesthetics)
# ---------------------------------------------------------------------------
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})

C_STRICT = "#1f5aa6"       # Deep blue (Strict)
C_STRICT_E1 = "#6ba3e8"    # Lighter blue (Era 1 Strict)
C_LOC = "#0d8a72"          # Deep teal/emerald (Location-aware)
C_LOC_E1 = "#5bc4ae"       # Lighter teal (Era 1 Location-aware)
C_MANTA_S = "#d97706"      # Amber/orange (Manta Strict)
C_MANTA_L = "#c0392b"      # Crimson (Manta Location-aware)
C_DIV = "#6b7280"          # Neutral slate divider

# ---------------------------------------------------------------------------
# 1. HG002 Whole chr19 + chr20 (n = 1,790 truth SVs, official GIAB Truvari + sv-funnel.py)
#    Precision computed from Truvari TP-comp/(TP-comp+FP) as recorded in docs & funnel JSONs.
# ---------------------------------------------------------------------------
# Era 1 (docs/svx-experiments.md): (label, s_rec, s_prec, l_rec, l_prec)
E1_WHOLE_19_20 = [
    ("e1-v26",   293/1790*100, 84.99, None,          None),
    ("e1-v32",   321/1790*100, 83.85, None,          None),
    ("e1-v33",   321/1790*100, 84.30, None,          None),
    ("e1-v34",   320/1790*100, 85.48, None,          None),
    ("e1-v35",   320/1790*100, 85.48, 343/1790*100,  88.24),
    ("e1-v36",   326/1790*100, 86.21, 353/1790*100,  89.58),
    ("e1-v37",   365/1790*100, 87.28, 389/1790*100,  90.05),
    ("e1-v38",   383/1790*100, 89.51, 402/1790*100,  91.99),
    ("e1-v38+r", 385/1790*100, 89.54, 404/1790*100,  92.00),
]

# Era 2 early chr20-only milestones (v4-v8, n = 804 truth SVs, docs/experiment-early-assembly.md)
E2_CHR20_EARLY = [
    ("v4*", 25.00, 79.83, 27.49, 83.61),
    ("v5*", 25.25, 85.53, 27.74, 89.47),
    ("v6*", 26.87, 85.29, 29.98, 89.92),
    ("v7*", 26.87, 89.04, 29.48, 92.54),
    ("v8*", 25.87, 95.15, 27.49, 98.06),
]

# Era 2 whole chr19 + chr20 (v9-v28 from .sv-harness/early/*.funnel.json & docs/experiment-early-assembly.md;
# v32 from docs/somatic-benchmark.md Section 10)
E2_WHOLE_19_20 = [
    ("v9",  25.25, 91.43, 27.15, 94.29),
    ("v11", 25.14, 92.00, 32.74, 94.95),
    ("v13", 25.53, 91.74, 33.24, 94.86),
    ("v15", 26.09, 91.31, 35.36, 94.17),
    ("v16", 25.81, 94.46, 34.92, 96.69),
    ("v18", 25.81, 94.46, 36.54, 96.96),
    ("v19", 26.42, 94.58, 37.71, 96.86),
    ("v20", 27.26, 93.15, 39.39, 96.17),
    ("v21", 27.93, 93.87, 40.06, 96.38),
    ("v22", 28.27, 93.37, 40.67, 96.59),
    ("v24", 28.32, 92.83, 42.23, 96.04),
    ("v26", 28.32, 92.83, 43.69, 95.86),
    ("v27", 28.21, 90.10, 43.63, 94.40),
    ("v28", 28.21, 90.98, 43.52, 94.82),
    ("v32", 28.10, 92.10, 43.58, 96.15),
]

MANTA_19_20 = {
    "s_rec": 15.31, "s_prec": 91.01,
    "l_rec": 20.17, "l_prec": 96.12,
}

# ---------------------------------------------------------------------------
# 2. Era 1 Early Development Panels (docs/svx-experiments.md)
# ---------------------------------------------------------------------------
# chr19 9-window panel (n = 200 truth SVs): v1-v14
E1_PANEL_9WIN = [
    ("v1",  17/200*100, 85.0),
    ("v2",  24/200*100, 40.7),
    ("v3",  24/200*100, 42.1),
    ("v4",  24/200*100, 58.5),
    ("v5",  24/200*100, 72.7),
    ("v6",  25/200*100, 75.8),
    ("v7",  24/200*100, 77.4),
    ("v8",  30/200*100, 66.7),
    ("v9",  29/200*100, 78.4),
    ("v10", 32/200*100, 80.0),
    ("v11", 37/200*100, 63.6),
    ("v12", 36/200*100, 79.1),
    ("v13", 36/200*100, 79.1),
    ("v14", 35/200*100, 92.1),
]
MANTA_9WIN = {"s_rec": 31/200*100, "s_prec": 93.8}

# chr19 sets-4 panel (n = 566 truth SVs): adopted versions v15-v38
E1_PANEL_SETS4 = [
    ("v15",  84/566*100, 85.7, None,          None),
    ("v18",  81/566*100, 88.1, None,          None),
    ("v21",  83/566*100, 88.4, None,          None),
    ("v24",  89/566*100, 86.2, None,          None),
    ("v26",  90/566*100, 88.2, None,          None),
    ("v30",  91/566*100, 88.3, None,          None),
    ("v31", 104/566*100, 86.7, None,          None),
    ("v33", 104/566*100, 88.4, None,          None),
    ("v34", 104/566*100, 90.1, 113/570*100,   93.1),
    ("v36", 106/566*100, 90.3, 117/570*100,   93.2),
    ("v37", 117/566*100, 93.75, 125/570*100,  94.64),
    ("v38", 120/566*100, 95.58, 129/570*100,  96.46),
]
MANTA_SETS4 = {"s_rec": 77/566*100, "s_prec": 90.0, "l_rec": 104/570*100, "l_prec": 96.8}

# ---------------------------------------------------------------------------
# 3. Blind Held-Out HG002 (chr21+22 for v16-v19; chr18+21+22 for v20-v28)
#    From docs/experiment-early-assembly.md & .sv-harness/early/*.funnel.json
# ---------------------------------------------------------------------------
BLIND_21_22 = [
    ("v16†", 25.15, 90.27, 33.83, 94.25),
    ("v18†", 25.15, 90.27, 35.13, 93.89),
    ("v19†", 25.67, 90.46, 35.65, 93.99),
]
BLIND_18_21_22 = [
    ("v20", 26.55, 88.67, 39.24, 92.79),
    ("v21", 26.90, 90.89, 39.50, 93.91),
    ("v22", 27.15, 90.48, 39.35, 94.07),
    ("v24", 27.30, 90.52, 40.15, 94.01),
    ("v26", 27.30, 90.52, 41.01, 93.56),
    ("v27", 27.30, 89.10, 41.06, 92.75),
    ("v28", 27.25, 89.24, 41.01, 92.74),
]
MANTA_BLIND_3 = {"s_rec": 17.93, "s_prec": 89.78, "l_rec": 21.31, "l_prec": 94.32}

# ---------------------------------------------------------------------------
# 4. COLO829T Tumor-Only Somatic (chr19+20, 122.2 Mb, ALL_SV >=50 bp, uniform LR truth)
#    Verified against docs/somatic-benchmark.md Sections 7-10 saved VCFs
# ---------------------------------------------------------------------------
COLO_TO = [
    ("v28", 50.1, 27.0, 68.3, 40.9),
    ("v29", 49.7, 38.2, 68.0, 58.2),
    ("v30", 49.6, 42.3, 67.6, 63.6),
    ("v31", 49.6, 44.0, 67.8, 66.2),
    ("v32", 49.8, 44.2, 67.8, 66.0),
]
MANTA_COLO_TO = {"s_rec": 35.7, "s_prec": 43.5, "l_rec": 40.8, "l_prec": 50.7}


def build_figure(out_png: str, out_svg: str) -> None:
    fig = plt.figure(figsize=(18.5, 11.8), facecolor="white")
    gs = gridspec.GridSpec(
        2, 6,
        height_ratios=[1.25, 1.0],
        hspace=0.34,
        wspace=0.45,
        left=0.055, right=0.975, top=0.905, bottom=0.085,
    )

    fig.suptitle(
        "svx Structural Variant Caller — Precision & Recall Progression Across Versions (v1 → v32)",
        fontsize=15.5, fontweight="bold", y=0.968, color="#111827",
    )
    fig.text(
        0.5, 0.935,
        "Era 1: Evidence-first local assembly (v1–v38+rescue)  |  "
        "Era 2: Early-assembly multi-k tile caller (v4–v25 → unified svx call v26–v32 HEAD)  |  "
        "Comparator: Manta 1.6.0",
        ha="center", fontsize=9.8, color="#4b5563",
    )

    # =======================================================================
    # PANEL A: Precision vs Recall Trajectory (HG002 Whole chr19+chr20)
    # =======================================================================
    axA = fig.add_subplot(gs[0, 0:3])
    axA.set_title("A. HG002 Whole chr19+chr20 — Precision vs. Recall Trajectory (n = 1,790)", pad=10)

    # Iso-F1 curves
    r_grid = np.linspace(11, 47, 400)
    f1_label_pos = {
        0.25: (14.8, 97.6),
        0.30: (18.2, 97.6),
        0.35: (21.9, 97.6),
        0.40: (25.8, 97.6),
        0.45: (29.9, 97.6),
        0.50: (34.4, 97.6),
        0.55: (39.2, 97.6),
        0.60: (45.2, 90.2),
    }
    for f1 in [0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60]:
        denom = 2 * (r_grid / 100.0) - f1
        valid = denom > 0.01
        p_curve = (f1 * (r_grid[valid] / 100.0) / denom[valid]) * 100.0
        mask = (p_curve >= 81.6) & (p_curve <= 99.1)
        if np.any(mask):
            axA.plot(r_grid[valid][mask], p_curve[mask], color="#9ca3af", lw=0.75, ls=":", alpha=0.55, zorder=1)
            lx, ly = f1_label_pos[f1]
            axA.text(lx, ly, f"F1={f1:.2f}", fontsize=6.9, color="#6b7280",
                     ha="center", va="bottom", alpha=0.85,
                     bbox=dict(boxstyle="square,pad=0.05", facecolor="white", edgecolor="none", alpha=0.7))

    # Manta reference crosshairs
    axA.axhline(MANTA_19_20["s_prec"], color=C_MANTA_S, ls="--", lw=0.9, alpha=0.55, zorder=2)
    axA.axvline(MANTA_19_20["s_rec"],  color=C_MANTA_S, ls="--", lw=0.9, alpha=0.55, zorder=2)
    axA.axhline(MANTA_19_20["l_prec"], color=C_MANTA_L, ls="--", lw=0.9, alpha=0.55, zorder=2)
    axA.axvline(MANTA_19_20["l_rec"],  color=C_MANTA_L, ls="--", lw=0.9, alpha=0.55, zorder=2)

    # Era 1 Strict & Location
    e1_sr = [x[1] for x in E1_WHOLE_19_20]
    e1_sp = [x[2] for x in E1_WHOLE_19_20]
    axA.plot(e1_sr, e1_sp, color=C_STRICT_E1, ls="--", lw=1.6, marker="o", ms=5.0,
             mfc="white", mec=C_STRICT_E1, mew=1.4, label="Era 1 Strict (e1-v26→v38+r)", zorder=4)

    e1_lr = [x[3] for x in E1_WHOLE_19_20 if x[3] is not None]
    e1_lp = [x[4] for x in E1_WHOLE_19_20 if x[4] is not None]
    axA.plot(e1_lr, e1_lp, color=C_LOC_E1, ls="--", lw=1.6, marker="s", ms=4.8,
             mfc="white", mec=C_LOC_E1, mew=1.4, label="Era 1 Location (e1-v35→v38+r)", zorder=4)

    # Era 2 Strict & Location
    e2_sr = [x[1] for x in E2_WHOLE_19_20]
    e2_sp = [x[2] for x in E2_WHOLE_19_20]
    e2_lr = [x[3] for x in E2_WHOLE_19_20]
    e2_lp = [x[4] for x in E2_WHOLE_19_20]

    # Connect Era 1 end -> Era 2 start with subtle rewrite arrow
    axA.annotate("", xy=(e2_sr[0], e2_sp[0]), xytext=(e1_sr[-1], e1_sp[-1]),
                 arrowprops=dict(arrowstyle="->", color=C_STRICT_E1, lw=1.1, ls=":", alpha=0.8), zorder=3)
    axA.annotate("", xy=(e2_lr[0], e2_lp[0]), xytext=(e1_lr[-1], e1_lp[-1]),
                 arrowprops=dict(arrowstyle="->", color=C_LOC_E1, lw=1.1, ls=":", alpha=0.8), zorder=3)

    axA.plot(e2_sr, e2_sp, color=C_STRICT, ls="-", lw=2.2, marker="o", ms=5.8,
             label="Era 2 Strict (v9→v32)", zorder=5)
    axA.plot(e2_lr, e2_lp, color=C_LOC, ls="-", lw=2.2, marker="s", ms=5.5,
             label="Era 2 Location (v9→v32)", zorder=5)

    # Highlight v32 HEAD
    axA.scatter([e2_sr[-1]], [e2_sp[-1]], s=155, marker="o", facecolors="none", edgecolors="#111827", lw=1.8, zorder=7)
    axA.scatter([e2_lr[-1]], [e2_lp[-1]], s=155, marker="s", facecolors="none", edgecolors="#111827", lw=1.8, zorder=7)

    # Manta stars
    axA.scatter([MANTA_19_20["s_rec"]], [MANTA_19_20["s_prec"]], s=180, marker="*",
                color=C_MANTA_S, edgecolors="#78350f", lw=0.9, label="Manta 1.6.0 Strict", zorder=8)
    axA.scatter([MANTA_19_20["l_rec"]], [MANTA_19_20["l_prec"]], s=180, marker="*",
                color=C_MANTA_L, edgecolors="#7f1d1d", lw=0.9, label="Manta 1.6.0 Location", zorder=8)

    # Carefully placed non-overlapping annotations on Panel A
    ann_A = [
        # Era 1 Strict
        ("e1-v26",   e1_sr[0],  e1_sp[0],  (-32, -2),  C_STRICT_E1),
        ("e1-v32",   e1_sr[1],  e1_sp[1],  (4, -12),   C_STRICT_E1),
        ("e1-v36",   e1_sr[5],  e1_sp[5],  (7, -8),    C_STRICT_E1),
        ("e1-v38+r", e1_sr[-1], e1_sp[-1], (7, -9),    C_STRICT_E1),
        # Era 1 Loc
        ("e1-v35",   e1_lr[0],  e1_lp[0],  (-33, 0),   C_LOC_E1),
        ("e1-v38+r", e1_lr[-1], e1_lp[-1], (-24, 9),   C_LOC_E1),
        # Era 2 Strict
        ("v9",       e2_sr[0],  e2_sp[0],  (-16, -12), C_STRICT),
        ("v15",      e2_sr[3],  e2_sp[3],  (4, -12),   C_STRICT),
        ("v16",      e2_sr[4],  e2_sp[4],  (-21, 5),   C_STRICT),
        ("v19",      e2_sr[6],  e2_sp[6],  (-8, 10),   C_STRICT),
        ("v21",      e2_sr[8],  e2_sp[8],  (7, 3),     C_STRICT),
        ("v27*",     e2_sr[12], e2_sp[12], (6, -9),    C_STRICT),
        ("v32\n(HEAD)", e2_sr[-1], e2_sp[-1], (11, -3), "#111827"),
        # Era 2 Loc
        ("v9",       e2_lr[0],  e2_lp[0],  (8, 7),     C_LOC),
        ("v11",      e2_lr[1],  e2_lp[1],  (-8, -13),  C_LOC),
        ("v15",      e2_lr[3],  e2_lp[3],  (5, -11),   C_LOC),
        ("v16",      e2_lr[4],  e2_lp[4],  (-19, 6),   C_LOC),
        ("v18",      e2_lr[5],  e2_lp[5],  (-4, 7),    C_LOC),
        ("v20",      e2_lr[7],  e2_lp[7],  (-9, -13),  C_LOC),
        ("v22",      e2_lr[9],  e2_lp[9],  (-6, 7),    C_LOC),
        ("v24",      e2_lr[10], e2_lp[10], (-8, -13),  C_LOC),
        ("v26",      e2_lr[11], e2_lp[11], (6, -6),    C_LOC),
        ("v27*",     e2_lr[12], e2_lp[12], (-10, -14), C_LOC),
        ("v32 (HEAD)", e2_lr[-1], e2_lp[-1], (-24, 13), "#111827"),
        # Manta
        ("Manta\nStrict", MANTA_19_20["s_rec"], MANTA_19_20["s_prec"], (-28, 7), C_MANTA_S),
        ("Manta\nLoc",    MANTA_19_20["l_rec"], MANTA_19_20["l_prec"], (-32, 6), C_MANTA_L),
    ]
    for txt, x, y, (dx, dy), col in ann_A:
        weight = "bold" if "HEAD" in txt or "Manta" in txt else "normal"
        axA.annotate(
            txt, xy=(x, y), xytext=(dx, dy), textcoords="offset points",
            fontsize=7.6 if weight == "normal" else 8.1, fontweight=weight, color=col,
            arrowprops=dict(arrowstyle="-", color=col, lw=0.6, alpha=0.6) if abs(dx) > 15 or abs(dy) > 12 else None,
            zorder=9,
        )

    axA.set_xlim(12.5, 47.0)
    axA.set_ylim(81.5, 99.3)
    axA.set_xlabel("Recall (%)")
    axA.set_ylabel("Precision (%)")
    axA.legend(loc="lower right", frameon=True, framealpha=0.92, ncol=2, fontsize=7.6)

    # =======================================================================
    # PANEL B: Precision & Recall by Version (Chronological, HG002)
    # =======================================================================
    axB = fig.add_subplot(gs[0, 3:6])
    axB.set_title("B. HG002 Whole chr19+chr20 — Precision & Recall Across Versions", pad=10)

    all_labels = (
        [x[0] for x in E1_WHOLE_19_20]
        + [x[0] for x in E2_CHR20_EARLY]
        + [x[0] for x in E2_WHOLE_19_20]
    )
    n_e1 = len(E1_WHOLE_19_20)
    n_c20 = len(E2_CHR20_EARLY)
    n_e2 = len(E2_WHOLE_19_20)
    xs_e1 = np.arange(0, n_e1)
    xs_c20 = np.arange(n_e1, n_e1 + n_c20)
    xs_e2 = np.arange(n_e1 + n_c20, n_e1 + n_c20 + n_e2)

    # Shaded regions for eras
    axB.axvspan(-0.5, n_e1 - 0.5, color="#f3f4f6", alpha=0.55, zorder=0)
    axB.axvspan(n_e1 - 0.5, n_e1 + n_c20 - 0.5, color="#fef3c7", alpha=0.35, zorder=0)
    axB.axvline(n_e1 - 0.5, color=C_DIV, ls="--", lw=1.2, zorder=2)
    axB.axvline(n_e1 + n_c20 - 0.5, color="#d97706", ls=":", lw=1.0, zorder=2)

    # Band labels
    axB.text(n_e1 / 2 - 0.5, 102.2, "Era 1 (chr19+20)", ha="center", va="bottom", fontsize=7.8, color="#4b5563", fontweight="bold")
    axB.text(n_e1 + n_c20 / 2 - 0.5, 102.2, "chr20*\n(v4–v8)", ha="center", va="bottom", fontsize=7.5, color="#b45309", fontweight="bold")
    axB.text(n_e1 + n_c20 + n_e2 / 2 - 0.5, 102.2, "Era 2: Early-Assembly svx (chr19+20)", ha="center", va="bottom", fontsize=7.8, color="#1f2937", fontweight="bold")

    # Manta horizontal reference lines
    axB.axhline(MANTA_19_20["l_prec"], color=C_MANTA_L, ls="--", lw=1.0, alpha=0.65, zorder=2)
    axB.axhline(MANTA_19_20["s_prec"], color=C_MANTA_S, ls="--", lw=1.0, alpha=0.65, zorder=2)
    axB.axhline(MANTA_19_20["l_rec"],  color=C_MANTA_L, ls="--", lw=1.0, alpha=0.65, zorder=2)
    axB.axhline(MANTA_19_20["s_rec"],  color=C_MANTA_S, ls="--", lw=1.0, alpha=0.65, zorder=2)

    # Plot Era 1
    axB.plot(xs_e1, [x[2] for x in E1_WHOLE_19_20], color=C_STRICT_E1, lw=1.7, marker="o", ms=4.5, mfc="white", mew=1.3, zorder=4)
    axB.plot(xs_e1, [x[1] for x in E1_WHOLE_19_20], color=C_STRICT_E1, lw=1.7, ls="-", marker="o", ms=4.5, mfc="white", mew=1.3, zorder=4)
    e1_loc_x = [xs_e1[i] for i, x in enumerate(E1_WHOLE_19_20) if x[3] is not None]
    axB.plot(e1_loc_x, [x[4] for x in E1_WHOLE_19_20 if x[4] is not None], color=C_LOC_E1, lw=1.7, marker="s", ms=4.3, mfc="white", mew=1.3, zorder=4)
    axB.plot(e1_loc_x, [x[3] for x in E1_WHOLE_19_20 if x[3] is not None], color=C_LOC_E1, lw=1.7, marker="s", ms=4.3, mfc="white", mew=1.3, zorder=4)

    # Plot Era 2 chr20-only v4-v8 (dotted open markers)
    axB.plot(xs_c20, [x[2] for x in E2_CHR20_EARLY], color=C_STRICT, ls=":", lw=1.5, marker="o", ms=4.5, mfc="white", mew=1.3, zorder=4)
    axB.plot(xs_c20, [x[1] for x in E2_CHR20_EARLY], color=C_STRICT, ls=":", lw=1.5, marker="o", ms=4.5, mfc="white", mew=1.3, zorder=4)
    axB.plot(xs_c20, [x[4] for x in E2_CHR20_EARLY], color=C_LOC,    ls=":", lw=1.5, marker="s", ms=4.3, mfc="white", mew=1.3, zorder=4)
    axB.plot(xs_c20, [x[3] for x in E2_CHR20_EARLY], color=C_LOC,    ls=":", lw=1.5, marker="s", ms=4.3, mfc="white", mew=1.3, zorder=4)

    # Plot Era 2 chr19+20 v9-v32 (solid)
    axB.plot(xs_e2, [x[2] for x in E2_WHOLE_19_20], color=C_STRICT, lw=2.1, marker="o", ms=5.0, label="Strict (Precision top / Recall bottom)", zorder=5)
    axB.plot(xs_e2, [x[1] for x in E2_WHOLE_19_20], color=C_STRICT, lw=2.1, marker="o", ms=5.0, zorder=5)
    axB.plot(xs_e2, [x[4] for x in E2_WHOLE_19_20], color=C_LOC,    lw=2.1, marker="s", ms=4.8, label="Location-Aware (Precision top / Recall bottom)", zorder=5)
    axB.plot(xs_e2, [x[3] for x in E2_WHOLE_19_20], color=C_LOC,    lw=2.1, marker="s", ms=4.8, zorder=5)

    # Highlight v32 HEAD endpoints with values
    x_last = xs_e2[-1]
    axB.text(x_last + 0.38, 97.4,  "96.2%", va="center", fontsize=7.6, fontweight="bold", color=C_LOC)
    axB.text(x_last + 0.38, 91.2,  "92.1%", va="center", fontsize=7.6, fontweight="bold", color=C_STRICT)
    axB.text(x_last + 0.38, 43.58, "43.6%", va="center", fontsize=7.6, fontweight="bold", color=C_LOC)
    axB.text(x_last + 0.38, 28.10, "28.1%", va="center", fontsize=7.6, fontweight="bold", color=C_STRICT)

    # Band side labels
    axB.text(0.15, 72.0, "PRECISION (upper band)", fontsize=8.0, fontweight="bold", color="#374151", alpha=0.8)
    axB.text(0.15, 52.0, "RECALL (lower band)",    fontsize=8.0, fontweight="bold", color="#374151", alpha=0.8)
    axB.axhline(60.0, color="#d1d5db", lw=0.8, ls="-", zorder=1)

    # Manta labels inside Panel B
    axB.text(-0.25, MANTA_19_20["l_prec"] + 1.2, "Manta Loc P (96.1%)", fontsize=7.1, color=C_MANTA_L)
    axB.text(-0.25, 87.3,                         "Manta Strict P (91.0%)", fontsize=7.1, color=C_MANTA_S)
    axB.text(-0.25, MANTA_19_20["l_rec"] + 1.4,  "Manta Loc R (20.2%)", fontsize=7.1, color=C_MANTA_L)
    axB.text(-0.25, MANTA_19_20["s_rec"] - 4.0,  "Manta Strict R (15.3%)", fontsize=7.1, color=C_MANTA_S)

    axB.set_xticks(np.arange(len(all_labels)))
    axB.set_xticklabels(all_labels, rotation=55, ha="right", fontsize=7.4)
    axB.set_xlim(-0.7, len(all_labels) + 1.6)
    axB.set_ylim(8, 107)
    axB.set_ylabel("Percentage (%)")
    axB.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), frameon=True, framealpha=0.92, fontsize=7.6)

    # =======================================================================
    # PANEL C: Era 1 Early Development Panels (svx v1 -> v38, chr19)
    # =======================================================================
    axC = fig.add_subplot(gs[1, 0:2])
    axC.set_title("C. Era 1 Early Panels (svx v1 → v38, chr19)", pad=8)

    n9 = len(E1_PANEL_9WIN)
    ns4 = len(E1_PANEL_SETS4)
    x9 = np.arange(0, n9)
    xs4 = np.arange(n9, n9 + ns4)
    c_labels = [x[0] for x in E1_PANEL_9WIN] + [x[0] for x in E1_PANEL_SETS4]

    axC.axvspan(-0.5, n9 - 0.5, color="#f3f4f6", alpha=0.55, zorder=0)
    axC.axvline(n9 - 0.5, color=C_DIV, ls="--", lw=1.1, zorder=2)
    axC.text(n9 / 2 - 0.5, 101.5, "9-win (n=200)", ha="center", fontsize=7.6, color="#4b5563", fontweight="bold")
    axC.text(n9 + ns4 / 2 - 0.5, 101.5, "sets-4 (n=566)", ha="center", fontsize=7.6, color="#1f2937", fontweight="bold")

    # Manta baselines per half
    axC.hlines(MANTA_9WIN["s_prec"], -0.4, n9 - 0.6, colors=C_MANTA_S, linestyles="--", lw=1.0, alpha=0.7)
    axC.hlines(MANTA_9WIN["s_rec"],  -0.4, n9 - 0.6, colors=C_MANTA_S, linestyles="--", lw=1.0, alpha=0.7)
    axC.hlines(MANTA_SETS4["s_prec"], n9 - 0.4, n9 + ns4 - 0.6, colors=C_MANTA_S, linestyles="--", lw=1.0, alpha=0.7)
    axC.hlines(MANTA_SETS4["s_rec"],  n9 - 0.4, n9 + ns4 - 0.6, colors=C_MANTA_S, linestyles="--", lw=1.0, alpha=0.7)
    axC.hlines(MANTA_SETS4["l_prec"], n9 - 0.4, n9 + ns4 - 0.6, colors=C_MANTA_L, linestyles="--", lw=0.9, alpha=0.6)
    axC.hlines(MANTA_SETS4["l_rec"],  n9 - 0.4, n9 + ns4 - 0.6, colors=C_MANTA_L, linestyles="--", lw=0.9, alpha=0.6)

    # 9-win strict P & R
    axC.plot(x9, [x[2] for x in E1_PANEL_9WIN], color=C_STRICT_E1, lw=1.7, marker="o", ms=4.2, label="Strict Prec (top)")
    axC.plot(x9, [x[1] for x in E1_PANEL_9WIN], color=C_STRICT_E1, lw=1.7, ls="-", marker="o", ms=4.2, mfc="white", mew=1.3, label="Strict Rec (bot)")

    # sets-4 strict P & R + loc P & R
    axC.plot(xs4, [x[2] for x in E1_PANEL_SETS4], color=C_STRICT, lw=1.9, marker="o", ms=4.5)
    axC.plot(xs4, [x[1] for x in E1_PANEL_SETS4], color=C_STRICT, lw=1.9, marker="o", ms=4.5, mfc="white", mew=1.3)
    s4_lx = [xs4[i] for i, x in enumerate(E1_PANEL_SETS4) if x[3] is not None]
    axC.plot(s4_lx, [x[4] for x in E1_PANEL_SETS4 if x[4] is not None], color=C_LOC, lw=1.9, marker="s", ms=4.3, label="Loc Prec / Rec")
    axC.plot(s4_lx, [x[3] for x in E1_PANEL_SETS4 if x[3] is not None], color=C_LOC, lw=1.9, marker="s", ms=4.3, mfc="white", mew=1.3)

    axC.text(0.4, MANTA_9WIN["s_prec"] + 1.4, "Manta P", fontsize=7.1, color=C_MANTA_S)
    axC.text(0.4, MANTA_9WIN["s_rec"] + 1.8,  "Manta R", fontsize=7.1, color=C_MANTA_S)

    axC.set_xticks(np.arange(len(c_labels)))
    axC.set_xticklabels(c_labels, rotation=60, ha="right", fontsize=7.0)
    axC.set_ylim(4, 107)
    axC.set_ylabel("Percentage (%)")
    axC.legend(loc="center right", bbox_to_anchor=(0.98, 0.50), frameon=True, framealpha=0.92, fontsize=7.2)

    # =======================================================================
    # PANEL D: Blind Held-Out HG002 (chr18+21+22, v16 -> v28)
    # =======================================================================
    axD = fig.add_subplot(gs[1, 2:4])
    axD.set_title("D. Blind Held-Out HG002 (chr18+21+22, n = 1,985)", pad=8)

    nb1 = len(BLIND_21_22)
    nb2 = len(BLIND_18_21_22)
    xb1 = np.arange(0, nb1)
    xb2 = np.arange(nb1, nb1 + nb2)
    b_labels = [x[0] for x in BLIND_21_22] + [x[0] for x in BLIND_18_21_22]

    axD.axvspan(-0.5, nb1 - 0.5, color="#fef3c7", alpha=0.35, zorder=0)
    axD.axvline(nb1 - 0.5, color="#d97706", ls=":", lw=1.1, zorder=2)
    axD.text(nb1 / 2 - 0.5, 101.5, "chr21+22†", ha="center", fontsize=7.5, color="#b45309", fontweight="bold")
    axD.text(nb1 + nb2 / 2 - 0.5, 101.5, "3-Blind chr18+21+22", ha="center", fontsize=7.6, color="#1f2937", fontweight="bold")

    # Manta 3-blind baselines
    axD.axhline(MANTA_BLIND_3["l_prec"], color=C_MANTA_L, ls="--", lw=1.0, alpha=0.65)
    axD.axhline(MANTA_BLIND_3["s_prec"], color=C_MANTA_S, ls="--", lw=1.0, alpha=0.65)
    axD.axhline(MANTA_BLIND_3["l_rec"],  color=C_MANTA_L, ls="--", lw=1.0, alpha=0.65)
    axD.axhline(MANTA_BLIND_3["s_rec"],  color=C_MANTA_S, ls="--", lw=1.0, alpha=0.65)

    # chr21+22 open dotted
    axD.plot(xb1, [x[2] for x in BLIND_21_22], color=C_STRICT, ls=":", lw=1.6, marker="o", ms=4.8, mfc="white", mew=1.3)
    axD.plot(xb1, [x[1] for x in BLIND_21_22], color=C_STRICT, ls=":", lw=1.6, marker="o", ms=4.8, mfc="white", mew=1.3)
    axD.plot(xb1, [x[4] for x in BLIND_21_22], color=C_LOC,    ls=":", lw=1.6, marker="s", ms=4.6, mfc="white", mew=1.3)
    axD.plot(xb1, [x[3] for x in BLIND_21_22], color=C_LOC,    ls=":", lw=1.6, marker="s", ms=4.6, mfc="white", mew=1.3)

    # chr18+21+22 solid
    axD.plot(xb2, [x[2] for x in BLIND_18_21_22], color=C_STRICT, lw=2.1, marker="o", ms=5.2, label="Strict (P top / R bot)")
    axD.plot(xb2, [x[1] for x in BLIND_18_21_22], color=C_STRICT, lw=2.1, marker="o", ms=5.2)
    axD.plot(xb2, [x[4] for x in BLIND_18_21_22], color=C_LOC,    lw=2.1, marker="s", ms=5.0, label="Location (P top / R bot)")
    axD.plot(xb2, [x[3] for x in BLIND_18_21_22], color=C_LOC,    lw=2.1, marker="s", ms=5.0)

    axD.text(nb1 + 0.1, 96.4, "Manta Loc P (94.3%)", fontsize=7.1, color=C_MANTA_L)
    axD.text(nb1 + 0.1, 84.8, "Manta Strict P (89.8%)", fontsize=7.1, color=C_MANTA_S)
    axD.text(nb1 + 0.1, 22.8, "Manta Loc R (21.3%)", fontsize=7.1, color=C_MANTA_L)
    axD.text(nb1 + 0.1, 13.5, "Manta Strict R (17.9%)", fontsize=7.1, color=C_MANTA_S)
    axD.axhline(60.0, color="#d1d5db", lw=0.8, ls="-", zorder=1)

    axD.set_xticks(np.arange(len(b_labels)))
    axD.set_xticklabels(b_labels, rotation=40, ha="right", fontsize=8.0)
    axD.set_ylim(8, 107)
    axD.set_ylabel("Percentage (%)")
    axD.legend(loc="center left", bbox_to_anchor=(0.01, 0.56), frameon=True, framealpha=0.92, fontsize=7.3)

    # =======================================================================
    # PANEL E: COLO829T Tumor-Only Somatic (chr19+20, v28 -> v32)
    # =======================================================================
    axE = fig.add_subplot(gs[1, 4:6])
    axE.set_title("E. COLO829T Tumor-Only (chr19+20, ALL SV, v28 → v32)", pad=8)

    xe = np.arange(len(COLO_TO))
    e_labels = [x[0] for x in COLO_TO]

    # Precision & Recall curves
    axE.plot(xe, [x[4] for x in COLO_TO], color=C_LOC,    lw=2.3, marker="s", ms=5.8, label="Loc Precision")
    axE.plot(xe, [x[3] for x in COLO_TO], color=C_LOC,    lw=2.0, ls="--", marker="s", ms=5.2, mfc="white", mew=1.5, label="Loc Recall")
    axE.plot(xe, [x[2] for x in COLO_TO], color=C_STRICT, lw=2.3, marker="o", ms=5.8, label="Strict Precision")
    axE.plot(xe, [x[1] for x in COLO_TO], color=C_STRICT, lw=2.0, ls="--", marker="o", ms=5.2, mfc="white", mew=1.5, label="Strict Recall")

    # Manta --tumorBam baselines
    axE.axhline(MANTA_COLO_TO["l_prec"], color=C_MANTA_L, ls=":", lw=1.3, alpha=0.8)
    axE.axhline(MANTA_COLO_TO["l_rec"],  color=C_MANTA_L, ls="-.", lw=1.0, alpha=0.65)
    axE.axhline(MANTA_COLO_TO["s_prec"], color=C_MANTA_S, ls=":", lw=1.3, alpha=0.8)
    axE.axhline(MANTA_COLO_TO["s_rec"],  color=C_MANTA_S, ls="-.", lw=1.0, alpha=0.65)

    axE.text(1.35, MANTA_COLO_TO["l_prec"] + 1.2, "Manta Loc P (50.7%)", fontsize=7.1, color=C_MANTA_L)
    axE.text(1.15, MANTA_COLO_TO["s_prec"] + 1.0, "Manta Strict P (43.5%)", fontsize=7.1, color=C_MANTA_S)
    axE.text(2.25, MANTA_COLO_TO["l_rec"] - 2.9,  "Manta Loc R (40.8%)", fontsize=7.0, color=C_MANTA_L)
    axE.text(2.25, MANTA_COLO_TO["s_rec"] - 2.9,  "Manta Strict R (35.7%)", fontsize=7.0, color=C_MANTA_S)

    # Annotate v28 -> v32 precision jump
    axE.annotate("40.9%", xy=(0, 40.9), xytext=(-5, -13), textcoords="offset points", fontsize=7.6, color=C_LOC, fontweight="bold")
    axE.annotate("66.0%", xy=(4, 66.0), xytext=(5, -6),   textcoords="offset points", fontsize=7.8, color=C_LOC, fontweight="bold")
    axE.annotate("67.8%", xy=(4, 67.8), xytext=(5, 4),    textcoords="offset points", fontsize=7.8, color=C_LOC)
    axE.annotate("27.0%", xy=(0, 27.0), xytext=(5, -9),   textcoords="offset points", fontsize=7.6, color=C_STRICT, fontweight="bold")
    axE.annotate("44.2%", xy=(4, 44.2), xytext=(5, -3),   textcoords="offset points", fontsize=7.8, color=C_STRICT, fontweight="bold")
    axE.annotate("49.8%", xy=(4, 49.8), xytext=(5, 2),    textcoords="offset points", fontsize=7.8, color=C_STRICT)

    # Note somatic tumor-normal milestone in corner box
    axE.text(
        0.50, 0.035,
        "Matched T/N COLO829 panel (v28–v32): 60/62 (96.8% R, 100.0% P, 0 FP) vs GRIDSS 58/62",
        transform=axE.transAxes, ha="center", va="bottom", fontsize=7.0,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#ecfdf5", edgecolor="#0d8a72", lw=0.8),
        color="#065f46",
    )

    axE.set_xticks(xe)
    axE.set_xticklabels(e_labels, fontsize=8.5, fontweight="bold")
    axE.set_xlim(-0.35, 4.82)
    axE.set_ylim(17.5, 76)
    axE.set_ylabel("Percentage (%)")
    axE.legend(loc="lower right", bbox_to_anchor=(0.99, 0.14), frameon=True, framealpha=0.92, ncol=2, fontsize=7.1)

    # Wrapped 2-line footnote
    fig.text(
        0.055, 0.012,
        "Notes: *v4–v8 evaluated on whole chr20 only (n=804); *v27 added germline INV/DUP emission (scored as FP by GIAB v5.0q DEL/INS truth; v31 pruned INV FPs and v32 resolved MEI_OhPair).\n"
        "†v16–v19 blind validation covers chr21+22 (n=1,150); v20–v28 covers chr18+21+22 (n=1,985). "
        "Panel E scores saved COLO829T v28–v32 VCFs uniformly against GRCh37 PacBio+ONT truth (887 consensus / 2,376 union).",
        fontsize=7.6, color="#4b5563", linespacing=1.35,
    )

    os.makedirs(os.path.dirname(out_png), exist_ok=True)
    fig.savefig(out_png, dpi=220)
    fig.savefig(out_svg)
    plt.close(fig)
    print(f"Wrote {out_png} and {out_svg}")


if __name__ == "__main__":
    out_png = "docs/version-precision-recall.png"
    out_svg = "docs/version-precision-recall.svg"
    build_figure(out_png, out_svg)
    art_png = "/home/brentp/.gemini/antigravity/brain/a9d49f04-aa2e-455f-a34d-cb0343b30cb2/version-precision-recall.png"
    shutil.copyfile(out_png, art_png)
    print(f"Copied preview to {art_png}")
