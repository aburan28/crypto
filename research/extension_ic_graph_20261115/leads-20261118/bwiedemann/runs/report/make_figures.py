#!/usr/bin/env python3
"""Figures for the bwiedemann F5 report. All values [pcc:unverified].
Reads ../analysis.json and ../raw.jsonl. Deterministic (fixed hashsalt).
PNGs kept < 64 KiB at dpi=110."""
import gzip
import json
import os
import statistics as st

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams["svg.hashsalt"] = "bwiedemann-f5"
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
A = json.load(open(os.path.join(HERE, "..", "analysis.json")))
ROWS = [json.loads(l) for l in gzip.open(os.path.join(HERE, "..", "raw.jsonl.gz"), "rt") if '"schema"' not in l and l.strip()]

GREY = "#6b7280"
RED = "#dc2626"
BLUE = "#2563eb"
GREEN = "#059669"


def rows(n, k):
    return [r for r in ROWS if r["n"] == n and r["k"] == k and r.get("ok")]


def mean_by_m(n, k, field):
    out = {}
    for r in rows(n, k):
        out.setdefault(r["m"], []).append(r[field])
    return {m: st.mean(v) for m, v in out.items()}


# ---- fig1: matrix-BM (generator_mults) vs block size m, with F5 break-even ----
def fig1():
    ms = [1, 2, 3, 4, 6]
    gm = mean_by_m(70, 17, "generator_mults")
    ys = [gm[m] for m in ms]
    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    bars = ax.bar([str(m) for m in ms], ys, color=[GREY if m == 1 else RED for m in ms], width=0.6)
    be = A["primary"]["f5_breakeven_matrix_bm_macs"]
    ax.axhline(be, ls="--", color=BLUE, lw=1.5, label=f"F5 break-even = {be:.0f} macs")
    ax.set_xlabel("left block size m  (n = 1), N = δ = 70")
    ax.set_ylabel("matrix BM (σ-basis) field macs")
    ax.set_title("Matrix-BM cost grows ≈ quadratically in m,\nfar past F5's break-even [pcc:unverified]")
    for b, y in zip(bars, ys):
        ax.text(b.get_x() + b.get_width() / 2, y, f"{y/1e3:.0f}k", ha="center", va="bottom", fontsize=8)
    ax.legend(loc="upper left", fontsize=8)
    ax.margins(y=0.15)
    fig.tight_layout()
    for ext in ("svg", "png"):
        fig.savefig(os.path.join(HERE, f"fig1_matrixbm_vs_m.{ext}"), dpi=110)
    plt.close(fig)


# ---- fig2: per-residual breakdown current(m=1) vs c4(m=6), record units ----
def fig2():
    r = A["primary"]["record_units"]
    rec_krylov = (232_400_000.0 - 11_320_000.0) / 1360.0
    rec_bm = 11_320_000.0 / 1360.0
    g70 = rows(70, 17)
    sc = [x for x in g70 if x["m"] == 1]
    bl = [x for x in g70 if x["m"] == 6]
    proj_share = st.mean(x["projection_mults"] for x in sc) / st.mean(x["sequence_spmv"] * x["nnz"] for x in sc)
    rec_proj = proj_share * rec_krylov
    seq_ratio = r["seq_matvec_ratio_block_over_scalar"]
    proj_ratio = st.mean(x["projection_mults"] for x in bl) / st.mean(x["projection_mults"] for x in sc)
    matbm = A["primary"]["matrix_bm_macs_m6"]
    # Mirror analyze.py exactly: the record folds the m=1 functional reads into
    # Krylov (counted once); the block is charged the EXTRA (proj_ratio-1)x reads.
    cur = [rec_krylov, 0.0, rec_bm]
    c4 = [seq_ratio * rec_krylov, (proj_ratio - 1.0) * rec_proj, matbm]
    labels = ["Krylov (matvec + m=1 reads)", "extra functional reads", "Berlekamp–Massey"]
    cols = [GREY, "#9ca3af", RED]
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    for i, (c, b, lab, col) in enumerate(zip(cur, c4, labels, cols)):
        ax.bar("current\n(scalar m=1)", c, bottom=sum(cur[:i]), color=col, label=lab)
        ax.bar("c4\n(block m=6)", b, bottom=sum(c4[:i]), color=col)
    ax.set_ylabel("macs per residual (record units)")
    ax.set_title("c4 (m=6) ≈ 2.2× current linear stage\n= +42% of the nagao baseline [pcc:unverified]")
    ax.text(0, sum(cur), f"{sum(cur)/1e3:.0f}k", ha="center", va="bottom", fontsize=9)
    ax.text(1, sum(c4), f"{sum(c4)/1e3:.0f}k", ha="center", va="bottom", fontsize=9, color=RED)
    ax.legend(fontsize=8, loc="upper left")
    ax.margins(y=0.15)
    fig.tight_layout()
    for ext in ("svg", "png"):
        fig.savefig(os.path.join(HERE, f"fig2_breakdown.{ext}"), dpi=110)
    plt.close(fig)


# ---- fig3: robustness — R_kb(6,1) across N and k, all > 1 ----
def fig3():
    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    sweep = A["schedule_sweep"]
    pts = []
    for key, e in sweep.items():
        s = e["schedules"]["6x1"]
        pts.append((key.replace("_", " "), s["R_kb_vs_sigma11"], s["ci"]))
    xs = list(range(len(pts)))
    ys = [p[1] for p in pts]
    err = [[p[1] - p[2][0] for p in pts], [p[2][1] - p[1] for p in pts]]
    ax.errorbar(xs, ys, yerr=err, fmt="D", color=RED, ms=7, capsize=4, label="c4 (m=6,n=1)")
    ax.axhline(1.0, ls="--", color=GREY, lw=1.5, label="scalar baseline = 1.00")
    ax.set_xticks(xs)
    ax.set_xticklabels([p[0] for p in pts], fontsize=8)
    ax.set_ylabel("R_kb  (c4 / scalar, Krylov+BM+proj)")
    ax.set_title("c4 is a net loss (R_kb > 1) at every N and density\n[pcc:unverified]")
    ax.set_ylim(0.9, 2.5)
    for x, y in zip(xs, ys):
        ax.text(x, y + 0.05, f"{y:.2f}", ha="center", fontsize=8, color=RED)
    ax.legend(fontsize=8)
    fig.tight_layout()
    for ext in ("svg", "png"):
        fig.savefig(os.path.join(HERE, f"fig3_robustness.{ext}"), dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    for f in ("fig1_matrixbm_vs_m", "fig2_breakdown", "fig3_robustness"):
        p = os.path.join(HERE, f + ".png")
        print(f"{f}.png: {os.path.getsize(p)} bytes")
