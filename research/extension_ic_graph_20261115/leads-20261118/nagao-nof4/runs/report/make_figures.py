#!/usr/bin/env python3
"""nagao-nof4 figures from the committed run files: ../analysis.json (all estimates,
schema nagao-nof4.analysis/v1, "pcc": "unverified") and ../results.tsv (per-target
Nagao-step bitops, columns nagao_A/nagao_B/nagao_C). All numbers are [pcc:unverified].
Usage: python3 make_figures.py   (run from nagao-nof4/runs/report)"""
import csv, json
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.hashsalt"] = "nagao-nof4"
matplotlib.rcParams["font.size"] = 9
import matplotlib.pyplot as plt

rd = lambda f: list(csv.DictReader(open(f), delimiter="\t"))
R = rd("../results.tsv")
an = json.load(open("../analysis.json"))
E = an["estimates"]

C_A, C_B, C_C, C_GRID = "#8a8f98", "#b3443b", "#4a7bb7", "#d8dce0"


def yerr(e):
    return [[e["point"] - e["ci95"][0]], [e["ci95"][1] - e["point"]]]


# --- Figure 1: pooled ratios by arm, both endpoints, A = 1 baseline -----------
fig, ax = plt.subplots(figsize=(6.4, 3.8))
groups = [("R_nagao", "Nagao step"), ("R_descent_window", "descent window")]
x = [0, 1.6]
w = 0.42
for gi, (key, label) in enumerate(groups):
    b, c = E[key + "_B"], E[key + "_C"]
    ax.bar(x[gi] - w / 2, b["point"], w, color=C_B, edgecolor="black", lw=0.6,
           yerr=yerr(b), capsize=4, ecolor="#333",
           label="arm B: row pruning + sound span check" if gi == 0 else None)
    ax.bar(x[gi] + w / 2, c["point"], w, color=C_C, edgecolor="black", lw=0.6,
           yerr=yerr(c), capsize=4, ecolor="#333",
           label="arm C: back-substitution skip (primary)" if gi == 0 else None)
    ax.text(x[gi] - w / 2, b["point"] + 0.004, f"{b['point']:.4f}", ha="center", va="bottom", fontsize=7.5)
    ax.text(x[gi] + w / 2, c["point"] - 0.004, f"{c['point']:.4f}", ha="center", va="top", fontsize=7.5, color="white")
ax.axhline(1.0, color=C_A, lw=1.2, ls="--", label="arm A baseline = 1.000")
ax.set_xticks(x)
ax.set_xticklabels([g[1] for g in groups])
ax.set_ylabel("counted bitops, arm / arm A")
ax.set_ylim(0.90, 1.045)
ax.set_title("nagao-nof4: counted-cost ratio by arm (236 targets, paired)\n"
             "C REDUCES, B INCREASES  [pcc:unverified]", fontsize=9)
ax.legend(fontsize=7, loc="lower center", ncol=1, framealpha=0.95)
ax.grid(axis="y", color=C_GRID, lw=0.6)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig("fig1_arm_ratio.svg")
fig.savefig("fig1_arm_ratio.png", dpi=110)
plt.close(fig)

# --- Figure 2: per-stratum R_nagao_C across the six strata (horizontal) --------
strata = [("ladder-1511", "ladder", "1511"), ("ladder-1009", "ladder", "1009"),
          ("ladder-661", "ladder", "661"), ("ladder-383", "ladder", "383"),
          ("fresh-1009", "fresh", "1009"), ("heldout-1009", "heldout", "1009")]
fig, ax = plt.subplots(figsize=(6.4, 3.8))
for yi, (sk, stratum, p) in enumerate(strata):
    pts = [int(r["nagao_C"]) / int(r["nagao_A"]) for r in R
           if r["stratum"] == stratum and r["p"] == p]
    ax.scatter(pts, [yi + 0.16] * len(pts), s=9, color=C_C, alpha=0.45, zorder=2)
    e = E[f"R_nagao_C@{sk}"]
    ax.errorbar(e["point"], yi - 0.12, xerr=yerr(e), fmt="D", color=C_B, ms=5,
                capsize=3, zorder=3)
    ax.text(e["point"], yi - 0.44, f"{e['point']:.4f}", ha="center", va="top", fontsize=7)
p = E["R_nagao_C"]
ax.axvline(p["point"], color=C_B, lw=1, ls=":",
           label=f"pooled R_nagao_C {p['point']:.4f} (95% {p['ci95'][0]:.4f}-{p['ci95'][1]:.4f})")
ax.axvline(1.0, color=C_A, lw=1.2, ls="--", label="arm A baseline = 1.000")
ax.set_yticks(range(len(strata)))
ax.set_yticklabels([f"{sk}\n(n={sum(1 for r in R if r['stratum']==st and r['p']==pp)})"
                    for sk, st, pp in strata], fontsize=7.5)
ax.set_xlabel("Nagao-step bitops, arm C / arm A")
ax.set_xlim(0.925, 1.005)
ax.set_title("Arm C holds across the six strata, p383 to p1511\n"
             "dots = per target, diamonds = stratum point with 95% CI  [pcc:unverified]", fontsize=9)
ax.legend(fontsize=7, loc="center right", framealpha=0.95)
ax.grid(axis="x", color=C_GRID, lw=0.6)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig("fig2_per_stratum.svg")
fig.savefig("fig2_per_stratum.png", dpi=110)
plt.close(fig)

# --- Figure 3: the span-check tradeoff (why B is a net loss, C pays off) -------
# Waterfall on the Nagao step: A baseline 1.000 -> row pruning saving (dev, v3)
# -> sound span check cost (k=6) -> arm B measured net. Arm C endpoint shown.
fig, ax = plt.subplots(figsize=(6.6, 3.8))
prune_only = 0.805          # v3 pruning, no check (dev t0000-t0011, PROTOCOL sec.1) [dev]
B = E["R_nagao_B"]["point"]  # measured net
C = E["R_nagao_C"]["point"]  # measured
save = 1.0 - prune_only      # ~0.195
cost = B - prune_only        # ~0.219, the span check
steps = [
    ("arm A\nbaseline", 0.0, 1.0, C_A, "1.000"),
    ("row pruning\n(F4_PRUNE=3)\n[dev v3]", 1.0, -save, C_C, f"-{save:.3f}"),
    ("sound span\ncheck, k=6\n(+21% of Nagao)", prune_only, cost, C_B, f"+{cost:.3f}"),
    ("arm B net\n(measured)", 0.0, B, C_B, f"{B:.4f}"),
]
for i, (lab, base, delta, col, tag) in enumerate(steps):
    top = base + delta
    ax.bar(i, delta, 0.62, bottom=base, color=col, edgecolor="black", lw=0.6,
           alpha=0.6 if 0 < i < 3 else 1.0)
    ax.text(i, max(base, top) + 0.006, tag, ha="center", va="bottom", fontsize=7.5)
    if 0 < i < 3:
        ax.plot([i - 0.31, i + 0.31 + 1], [top, top], color="#777", lw=0.7, ls=":")
ax.axhline(1.0, color=C_A, lw=1.0, ls="--")
# arm C measured endpoint
ax.bar(4, C, 0.62, color=C_C, edgecolor="black", lw=0.6)
ax.text(4, C - 0.006, f"{C:.4f}", ha="center", va="top", fontsize=7.5, color="white")
ax.text(4, 1.005, "arm C\n(measured,\nprimary)", ha="center", va="bottom", fontsize=7.5)
ax.set_xticks(range(5))
ax.set_xticklabels([s[0] for s in steps] + [""])
ax.set_ylabel("Nagao-step bitops, arm / arm A")
ax.set_ylim(0.78, 1.07)
ax.set_title("The exact span check costs more than row pruning saves: B is a net loss.\n"
             "Only the back-substitution skip (C) pays off  [pcc:unverified]", fontsize=9)
ax.grid(axis="y", color=C_GRID, lw=0.6)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig("fig3_tradeoff.svg")
fig.savefig("fig3_tradeoff.png", dpi=110)
plt.close(fig)

print("ok")
