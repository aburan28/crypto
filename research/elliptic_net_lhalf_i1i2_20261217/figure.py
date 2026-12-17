#!/usr/bin/env python3
"""Visual record for the I1/I2 verification study (Zhang elliptic-net L[1/2]
preprint, F_47 order-49 toy).

Panel A: the I2 check matrix -- every check of the section-5 end-to-end
         verification and its result (all exact integer arithmetic).
Panel B: the stage-(a) bounds margins on a log scale (m against e_0,
         deg G against K, with the slack factors).
Panel C: the nine-sum sphere grid status at commit time: the five sums
         confirmed family-vs-direct, the four rerun by the background
         grid job (pending).

Writes verification.svg and verification.pdf beside this file.

Interpreter: /usr/bin/python3 (Debian matplotlib 3.10.7+dfsg1).  The toy
scripts themselves run under ~/bin/python3 (3.14) and are frozen evidence;
this file only renders committed numbers (toy/verify_a_report.json and
toy/reverify_transcript.txt).  Frozen evidence: numbers below are the
values those artifacts record, not recomputed here.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

GREEN = "#2e7d32"
GREEN_BG = "#e8f5e9"
GREY = "#9e9e9e"
GREY_BG = "#f5f5f5"
INK = "#212121"
ACCENT = "#1565c0"

# ---------------------------------------------------------------- Panel A
CHECKS = [
    ("Setup oracles (F_47, y^2 = x^3 + x + 8)", [
        ("ord(P) = 49 for P = (0,14);  Q = [2]P = (25,17)", True),
        ("chain [0,1,4,13,22,49], gaps 1,3,9,9,27", True),
    ]),
    ("Section-5 family over F_47[S] at u = (2,3)", [
        ("xi = (2,36);  deg D(S) = 9", True),
        ("E_0(0) = 36 = 6^2,  E_1(0) = 14 = 22^2  (both QR: two Hensel branches)", True),
    ]),
    ("Sphere sums, family vs direct oracle at S = 1", [
        ("(C,J) = (0,0), (0,1), (0,2), (3,0):  family = direct = 0", True),
        ("answer (C,J) = (3,1):  family = direct = 34, witness = 2", True),
    ]),
    ("Quotient map c_quot, family vs direct", [
        ("28/28 pairs agree  (b in {1,3,9,27}, v = (c,-1), c = -3..3)", True),
    ]),
    ("Tate system eq:tatenet / eq:tatequot (+ branch, coefficientwise)", [
        ("precision 32:  9/9 checks", True),
        ("precision 96:  9/9 checks", True),
        ("precision 256:  9/9 checks", True),
    ]),
    ("Stage (a) bounds and interpolation (verify_a_report.json)", [
        ("m = 39694  <=  e_0 = 11558708", True),
        ("deg G <= 104113067  <=  K = 5918059008", True),
        ("branch interpolation identity at prec 256 and 512", True),
    ]),
]


def draw_panel_a(ax):
    ax.set_axis_off()
    ax.set_title("A  ·  I2 check matrix (all results exact; reverify.py transcript committed)",
                 loc="left", fontsize=11, fontweight="bold", color=INK, pad=10)
    y = 0.985
    for group, rows in CHECKS:
        ax.text(0.0, y, group, fontsize=9.2, fontweight="bold",
                color=ACCENT, transform=ax.transAxes, va="top")
        y -= 0.030
        for text, ok in rows:
            ax.text(0.022, y, "\u2713" if ok else "\u2717", fontsize=10,
                    color=GREEN if ok else "#c62828",
                    transform=ax.transAxes, va="top", fontweight="bold")
            ax.text(0.052, y, text, fontsize=8.8, color=INK,
                    transform=ax.transAxes, va="top")
            y -= 0.0265
        y -= 0.012
    ax.text(0.0, y, "I1 (Lean rebuild of Theorem 1.1):  PASS — 508 modules audited, 0 sorryAx",
            fontsize=9.2, fontweight="bold", color=GREEN,
            transform=ax.transAxes, va="top")


# ---------------------------------------------------------------- Panel B
def draw_panel_b(ax):
    groups = [
        ("m  vs  e_0", ["m", "e_0"], [39694, 11558708],
         "#ef6c00", "#4e342e", "e_0 / m  =  291.2x"),
        ("deg G  vs  K", ["deg G", "K"], [104113067, 5918059008],
         "#7b1fa2", "#283593", "K / deg G  =  56.8x"),
    ]
    ypos = []
    for gi, (title, labs, vals, c1, c2, slack) in enumerate(groups):
        base = gi * 2
        gy = [base, base + 1]
        ypos += gy
        ax.barh(gy, vals, color=[c1, c2], height=0.62, zorder=3)
        for i, v in enumerate(vals):
            ax.text(v * 1.15, gy[i], f"{v:,}", va="center", fontsize=8,
                    color=INK, zorder=4)
        ax.text(2.8e11, (gy[0] + gy[1]) / 2, slack, va="center", ha="right",
                fontsize=8.6, fontweight="bold", color=ACCENT)
        ax.text(-0.02, (gy[0] + gy[1]) / 2, title, va="center", ha="right",
                fontsize=9, fontweight="bold", color=INK,
                transform=ax.get_yaxis_transform())
    ax.set_xscale("log")
    ax.set_xlim(1e4, 3e11)
    ax.set_yticks([])
    ax.set_xlabel("exact integer value (log scale)", fontsize=8.5)
    ax.tick_params(axis="x", labelsize=8)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="x", alpha=0.25, zorder=0)
    ax.set_title("B  ·  Stage-(a) bounds margins (verify_a_report.json)",
                 loc="left", fontsize=11, fontweight="bold", color=INK, pad=8)


# ---------------------------------------------------------------- Panel C
def draw_panel_c(ax):
    ax.set_axis_off()
    ax.set_title("C  ·  Sphere grid (C,J) status at commit time", loc="left",
                 fontsize=11, fontweight="bold", color=INK, pad=10)
    confirmed = {
        (0, 0): "0", (0, 1): "0", (0, 2): "0",
        (3, 0): "0", (3, 1): "34",
    }
    Cs = [0, 3, 6]
    Js = [0, 1, 2]
    cell = 0.20
    x0, y0 = 0.08, 0.80
    for i, C in enumerate(Cs):
        for j, J in enumerate(Js):
            x = x0 + j * cell
            y = y0 - i * cell
            if (C, J) in confirmed:
                ax.add_patch(Rectangle((x, y), cell * 0.92, cell * 0.92,
                                       facecolor=GREEN_BG, edgecolor=GREEN, lw=1.4))
                ax.text(x + cell * 0.46, y + cell * 0.62, f"({C},{J})",
                        ha="center", fontsize=8.4, color=INK)
                ax.text(x + cell * 0.46, y + cell * 0.30, confirmed[(C, J)],
                        ha="center", fontsize=11, fontweight="bold", color=GREEN)
                ax.text(x + cell * 0.46, y + cell * 0.10, "fam = dir",
                        ha="center", fontsize=6.6, color=GREEN)
            else:
                ax.add_patch(Rectangle((x, y), cell * 0.92, cell * 0.92,
                                       facecolor=GREY_BG, edgecolor=GREY,
                                       lw=1.0, hatch="//"))
                ax.text(x + cell * 0.46, y + cell * 0.46, f"({C},{J})\npending",
                        ha="center", va="center", fontsize=7.6, color=GREY)
    ax.text(x0, y0 - 3 * cell - 0.04,
            "confirmed: family = direct (0 for the four cheap sums; 34 for\n"
            "the answer sphere, witness 2).  Pending: the background grid job\n"
            "reruns (3,1) plus the four unconfirmed sums (3,2), (6,0/1/2); the\n"
            "folded stage_a_report.json lands in a follow-up PR.",
            fontsize=7.6, color=INK, va="top")
    ax.text(x0 + 3 * cell + 0.05, y0 - 1 * cell, "J = 0, 1, 2\n(sphere index)",
            fontsize=8, color=INK, va="center")


def main():
    fig = plt.figure(figsize=(13.5, 8.6), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.55, 1.0],
                          left=0.055, right=0.965, top=0.875, bottom=0.075,
                          hspace=0.30, wspace=0.18)
    ax_a = fig.add_subplot(gs[:, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 1])
    draw_panel_a(ax_a)
    draw_panel_b(ax_b)
    draw_panel_c(ax_c)
    fig.text(0.055, 0.955,
             "I2 — section 5 (nodal degeneration) end-to-end on the F_47 order-49 toy: "
             "verification status",
             fontsize=14, fontweight="bold", color=INK)
    fig.text(0.055, 0.925,
             "Zhang, “Elliptic Curve Discrete Logarithms in L[1/2] Time” (Hexagon 2612.02490v1) · "
             "y² = x³ + x + 8 over F_47, P = (0,14) of order 49 · "
             "OpenCode ses_d82e07892ffeNqDKilxH8hLjN5 · [pcc:unverified]",
             fontsize=8.6, color=GREY)
    fig.savefig("verification.svg")
    fig.savefig("verification.pdf")
    print("wrote verification.svg and verification.pdf")


if __name__ == "__main__":
    main()
