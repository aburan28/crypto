#!/usr/bin/env python3
"""Figure for Plan A: python3 plot.py -> fig_planA.svg, fig_planA.png (reads summary.json)."""
import json, os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

H = os.path.dirname(os.path.abspath(__file__))
s = json.load(open(os.path.join(H, "summary.json")))
cells = [f"{pb}:{T}" for pb in (24, 28) for T in (1024, 4096, 16384)]
lab = [f"$2^{{{c.split(':')[0]}}}$\nT={c.split(':')[1]}" for c in cells]
HP = [0, 0.1, 1]; COL = {0: "#2b5d8a", 0.1: "#d08a1f", 1: "#5a9367"}
fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3))
x = np.arange(len(cells)); w = 0.26
for j, h in enumerate(HP):
    med = [s["cells"][c]["counted"][f"cI10:h{h}"]["median"] for c in cells]
    lo = [s["cells"][c]["counted"][f"cI10:h{h}"]["ci95"][0] for c in cells]
    hi = [s["cells"][c]["counted"][f"cI10:h{h}"]["ci95"][1] for c in cells]
    ax[0].bar(x + (j - 1) * w, med, w, color=COL[h], label=f"h = {h}")
    ax[0].errorbar(x + (j - 1) * w, med, yerr=[np.array(med) - np.array(lo), np.array(hi) - np.array(med)],
                   fmt="none", ecolor="#333", capsize=2, lw=1)
    for k, c in enumerate(cells):
        pts = s["cells"][c]["counted"][f"cI10:h{h}"]["ic_over_best_rho"]
        ax[0].plot([x[k] + (j - 1) * w] * len(pts), pts, "o", ms=2.6, color="#111", zorder=3)
ax[0].axhline(1, color="#b02020", lw=1.2, ls="--")
ax[0].set_xticks(x); ax[0].set_xticklabels(lab, fontsize=8)
ax[0].set_ylabel("best IC / best rho  (counted GAE per target, $c_I$=10)")
ax[0].set_title("Row 32 cells: IC against the best of\nrho2xksp, rhodpup, rhodpb", fontsize=10)
ax[0].legend(fontsize=8, title="native price", title_fontsize=8)
for j, h in enumerate(HP):
    med = [np.median(s["cells"][c]["counted"][f"cI10:h{h}"]["rhodpb_over_rho2xksp"]) for c in cells]
    ax[1].bar(x + (j - 1) * w, med, w, color=COL[h], label=f"h = {h}")
ax[1].axhline(1, color="#b02020", lw=1.2, ls="--")
ax[1].set_xticks(x); ax[1].set_xticklabels(lab, fontsize=8)
ax[1].set_ylabel("best rhodpb / best rho2xksp (counted GAE)")
ax[1].set_title("Does batching help rho at $2^{24}$-$2^{28}$?\n(<1 means the batched DP walk wins)", fontsize=10)
ax[1].legend(fontsize=8)
for a in ax: a.grid(axis="y", alpha=.25, lw=.6); a.set_axisbelow(True)
fig.suptitle(f"Plan A rerun of audit row 32 - verdict: {s['verdict']['row32']}", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(H, "fig_planA.svg")); fig.savefig(os.path.join(H, "fig_planA.png"), dpi=170)
print("wrote fig_planA.svg / .png")
