# Layout only: draws geometric-mean R (IC cost over matched rho, w = 0.1) per role and size from result-A.json and result-B.json.
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
cols = {"solinas": "#c0392b", "matched": "#2c6fbb", "generic": "#7f8c8d"}
for ax, d, title in ((axes[0], "A", "Design A: pair-table IC (ic-pair)"), (axes[1], "B", "Design B: PKM Kummer tower (ic-pkm)")):
    r = json.load(open(os.path.join(here, f"result-{d}.json")))
    vm = r["solinas_vs_matched"][1]["sizes"]
    xs = [s["bits"] for s in vm]
    ax.plot(xs, [s["geomean_R_solinas"] for s in vm], "o-", color=cols["solinas"], label="Solinas-type")
    ax.plot(xs, [s["geomean_R_other"] for s in vm], "s-", color=cols["matched"], label="residue-matched" if d == "A" else "Proth, same 2-adicity")
    if d == "A":
        vg = r["solinas_vs_generic"][1]["sizes"]
        ax.plot(xs, [s["geomean_R_other"] for s in vg], "^--", color=cols["generic"], label="generic random")
    p = r["solinas_vs_matched"][1]["p_two_sided"]
    ax.text(0.04, 0.93, f"w = 0.1: exp(T) = {r['solinas_vs_matched'][1]['T_exp']:.3f}, p = {p:.2f}\n(threshold 0.0011)", transform=ax.transAxes, fontsize=8, va="top")
    ax.axhline(1, color="#333", ls="--", lw=1)
    ax.set_yscale("log")
    ax.set_xticks(xs)
    ax.set_xlabel("prime size (bits)")
    ax.set_ylabel("geometric mean of S(IC arm) / S(matched rho)")
    ax.set_title(title, fontsize=10)
    ax.legend(fontsize=8, loc="lower right", frameon=False)
    ax.grid(True, which="both", alpha=0.2)
    ax.set_ylim(0.8, 120)
fig.text(0.01, 0.01, "Counts only (L0), AGENTS.md 5a weight 0.1 GAE per native operation. Source: result-A.json, result-B.json. rho = 1.", fontsize=6.5, color="#444")
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(os.path.join(here, "yield_ratio.svg"))
fig.savefig(os.path.join(here, "yield_ratio.png"), dpi=150)
