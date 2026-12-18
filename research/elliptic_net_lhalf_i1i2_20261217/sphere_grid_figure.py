#!/usr/bin/env python3
"""Visual record for the completed I2 sphere grid (follow-up to PR #8529).

Left panel: the nine-sum sphere grid on the F_47 order-49 toy, all nine
cells complete -- every cell confirms family = direct at S = 1, with the
sum value and the stage-(a) exponent m.
Right panel: per-sum stage-(a) quantities on a log scale (m, deg G against
e_0 and K); every per-cell check in toy/stage_a_report.json passed
(direct_matches, oracle_agrees, m_le_e0, deg_G_le_K).

Writes sphere_grid_complete.svg and sphere_grid_complete.pdf beside this
file.

Interpreter: /usr/bin/python3 (Debian matplotlib 3.10.7+dfsg1).  The toy
scripts run under ~/bin/python3 (3.14) and are frozen evidence; this file
only renders the committed numbers of toy/stage_a_report.json, not
recomputed here.  [pcc:unverified]
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

GREEN = "#2e7d32"
GREEN_BG = "#e8f5e9"
GREY = "#9e9e9e"
INK = "#212121"
ACCENT = "#1565c0"
AMBER = "#e65100"

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "toy", "stage_a_report.json")) as fh:
    REPORT = json.load(fh)

CS = [0, 3, 6]
JS = [0, 1, 2]


def cell(c, j):
    return REPORT["sums"]["%d_%d" % (c, j)]


# ------------------------------------------------------------------ panel 1
def draw_grid(ax):
    ax.set_axis_off()
    ax.set_title("A  ·  Sphere grid (C,J): all nine sums complete", loc="left",
                 fontsize=11, fontweight="bold", color=INK, pad=10)
    cellw = 0.20
    x0, y0 = 0.08, 0.82
    for i, C in enumerate(CS):
        for j, J in enumerate(JS):
            x = x0 + j * cellw
            y = y0 - i * cellw
            d = cell(C, J)
            ax.add_patch(Rectangle((x, y), cellw * 0.92, cellw * 0.92,
                                   facecolor=GREEN_BG, edgecolor=GREEN, lw=1.4))
            ax.text(x + cellw * 0.46, y + cellw * 0.68, f"({C},{J})",
                    ha="center", fontsize=8.4, color=INK)
            ax.text(x + cellw * 0.46, y + cellw * 0.40, str(d["direct"]),
                    ha="center", fontsize=11, fontweight="bold", color=GREEN)
            ax.text(x + cellw * 0.46, y + cellw * 0.20,
                    "fam = dir" if d["direct"] == d["family_at_1"] else "MISMATCH",
                    ha="center", fontsize=6.6,
                    color=GREEN if d["direct"] == d["family_at_1"] else AMBER)
            ax.text(x + cellw * 0.46, y + cellw * 0.05,
                    "m = %d" % d["m"], ha="center", fontsize=6.0, color=GREY)
    ax.text(x0, y0 - 3 * cellw - 0.05,
            "Every cell: family value at S = 1 equals the direct oracle.\n"
            "The answer sphere (3,1) gives 34 (witness 2).  J = 2 cells are\n"
            "trivially 0 (no x with x^2 = 2 mod 3).  m is the stage-(a) exponent.",
            fontsize=7.6, color=INK, va="top")
    ax.text(x0 + 3 * cellw + 0.05, y0 - 1 * cellw, "J = 0, 1, 2\n(sphere index)",
            fontsize=8, color=INK, va="center")


# ------------------------------------------------------------------ panel 2
def draw_bars(ax):
    labels, m_vals, dg_vals, e0_vals, k_vals = [], [], [], [], []
    for i, C in enumerate(CS):
        for j, J in enumerate(JS):
            d = cell(C, J)
            labels.append("%d,%d" % (C, J))
            m_vals.append(max(d["m"], 1))
            dg_vals.append(max(d["deg_G_upper_bound"], 1))
            e0_vals.append(max(d["e0"], 1))
            k_vals.append(max(d["K"], 1))
    xs = range(len(labels))
    w = 0.20
    ax.bar([x - 1.5 * w for x in xs], m_vals, w, color=GREEN, label="m")
    ax.bar([x - 0.5 * w for x in xs], dg_vals, w, color=AMBER,
           label="deg G (upper bd)")
    ax.bar([x + 0.5 * w for x in xs], e0_vals, w, color=ACCENT, label="e_0")
    ax.bar([x + 1.5 * w for x in xs], k_vals, w, color=GREY, label="K")
    ax.set_yscale("log")
    ax.set_xticks(list(xs))
    ax.set_xticklabels(labels, fontsize=7.5)
    ax.set_ylim(1e2, 1e11)
    ax.tick_params(axis="y", labelsize=7.5)
    ax.legend(fontsize=7.2, loc="upper left", framealpha=0.9)
    ax.set_title("B  ·  Stage-(a) quantities per sum (log scale)", loc="left",
                 fontsize=11, fontweight="bold", color=INK, pad=8)
    ax.text(0.99, 0.98,
            "All per-cell checks passed:\ndirect_matches, oracle_agrees,\nm <= e_0, deg G <= K\n(toy/stage_a_report.json)",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.4,
            color=INK, bbox=dict(facecolor="white", alpha=0.85,
                                 edgecolor=GREY, lw=0.6, pad=3))


def main():
    fig = plt.figure(figsize=(13.5, 8.6), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.25],
                          left=0.055, right=0.965, top=0.83, bottom=0.10,
                          wspace=0.12)
    draw_grid(fig.add_subplot(gs[0, 0]))
    draw_bars(fig.add_subplot(gs[0, 1]))
    fig.text(0.055, 0.955,
             "I2 section 5 (nodal degeneration) on the F_47 order-49 toy: "
             "completed sphere grid and stage-(a) bounds",
             fontsize=14, fontweight="bold", color=INK)
    fig.text(0.055, 0.925,
             "Zhang, \u201cElliptic Curve Discrete Logarithms in L[1/2] Time\u201d "
             "(Hexagon 2612.02490v1) · y² = x³ + x + 8 over F_47, "
             "P = (0,14) of order 49",
             fontsize=8.6, color=GREY)
    fig.text(0.055, 0.895,
             "source: toy/stage_a_report.json · OpenCode session "
             "ses_d82e07892ffeNqDKilxH8hLjN5 · [pcc:unverified]",
             fontsize=8.0, color=GREY)
    fig.savefig("sphere_grid_complete.svg")
    fig.savefig("sphere_grid_complete.pdf")
    print("wrote sphere_grid_complete.svg and sphere_grid_complete.pdf")


if __name__ == "__main__":
    main()
