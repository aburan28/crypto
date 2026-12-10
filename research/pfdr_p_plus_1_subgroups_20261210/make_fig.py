# Layout only: draws slopes recorded in results/analysis-main.json (delta_hat and ci95 per line).
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
a = json.load(open(os.path.join(here, "results", "analysis-main.json")))
lines = {L["label"]: L for L in a["lines"]}
names = {1: "Dickson, generic u", 4: "torus subgroup (order | p+1)", 5: "split subgroup (order | p-1)"}
cols = {1: "#7f8c8d", 4: "#c0392b", 5: "#2c6fbb"}
fig, ax = plt.subplots(figsize=(7.4, 4.4))
y = 0
ticks, labels = [], []
for th in (0.30, 0.35):
    for d in (1, 4, 5):
        L = lines[f"structured|theta={th:.2f}|d={d}"]
        lo, hi = L["ci95"]
        ax.errorbar(L["delta_hat"], y, xerr=[[L["delta_hat"] - lo], [hi - L["delta_hat"]]], fmt="o", color=cols[d], capsize=3,
                    label=names[d] if th == 0.30 else None)
        ticks.append(y)
        labels.append(f"theta {th:.2f}")
        y += 1
    y += 0.6
for th in (0.30,):
    for g, c in (("1/6", "#e67e22"), ("1/3", "#8e44ad"), ("1/2", "#16a085")):
        L = lines[f"plant|theta={th:.2f}|gamma={g}"]
        lo, hi = L["ci95"]
        ax.errorbar(L["delta_hat"], y, xerr=[[L["delta_hat"] - lo], [hi - L["delta_hat"]]], fmt="s", color=c, capsize=3,
                    label=f"planted growth gamma = {g}")
        ticks.append(y)
        labels.append("plant (control)")
        y += 1
ax.axvline(1 / 3, color="#333", ls="--", lw=1)
ax.text(1 / 3 + 0.005, y - 0.6, "break-even 1/3", fontsize=7.5)
ax.axvline(0, color="#999", lw=0.8)
ax.set_yticks(ticks)
ax.set_yticklabels(labels, fontsize=7.5)
ax.invert_yaxis()
ax.set_xlabel("slope of log2 kappa on log2 N (five rungs, 16-32 bits), 95% interval")
ax.set_title("Odd-order subgroup bases on both sides: slope about 0, planted growth recovered", fontsize=9.5)
ax.legend(fontsize=7, loc="center right", frameon=False)
ax.grid(True, axis="x", alpha=0.2)
fig.text(0.01, 0.01, "Source: results/analysis-main.json (EXP-PFDR-PP1-SUBGROUP-20261210), 20,388 jobs.", fontsize=6.5, color="#444")
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(os.path.join(here, "slopes.svg"))
fig.savefig(os.path.join(here, "slopes.png"), dpi=150)
