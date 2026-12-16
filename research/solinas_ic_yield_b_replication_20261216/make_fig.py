# Layout only: ratio of geometric-mean R (Solinas over matched, w = 0.1) per size, original run and replication,
# from ../solinas_ic_yield_20261210/result-B.json and result-B.json (this directory).
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
orig = json.load(open(os.path.join(here, "..", "solinas_ic_yield_20261210", "result-B.json")))["solinas_vs_matched"][1]
rep = json.load(open(os.path.join(here, "result-B.json")))["solinas_vs_matched"][1]
fig, ax = plt.subplots(figsize=(6.6, 4.0))
for res, label, col, off in ((orig, "first run (17 Solinas primes at 22-26 bits)", "#7f8c8d", -0.35), (rep, "replication, disjoint primes (32 Solinas primes)", "#c0392b", 0.35)):
    pts = [(s["bits"], s["geomean_R_solinas"] / s["geomean_R_other"], s["n_solinas"]) for s in res["sizes"] if s["bits"] in (22, 24, 26)]
    ax.plot([b + off for b, _, _ in pts], [r for _, r, _ in pts], "o", color=col, label=label)
ax.axhline(1, color="#333", ls="--", lw=1)
ax.set_xticks([22, 24, 26])
ax.set_xlabel("prime size (bits)")
ax.set_ylabel("R(Solinas-type) / R(matched Proth), w = 0.1")
ax.set_title("PKM tower: the first run's excess does not replicate", fontsize=10)
ax.text(0.03, 0.05, f"replication: exp(T) = {rep['T_exp']:.3f}, p = {rep['p_two_sided']:.2f} (threshold 0.0033)", transform=ax.transAxes, fontsize=8)
ax.legend(fontsize=7.5, loc="upper right", frameon=False)
ax.grid(True, alpha=0.2)
fig.text(0.01, 0.01, "Counts only (L0). Source: result-B.json files of both studies; per-size ratio of geometric means.", fontsize=6.5, color="#444")
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(os.path.join(here, "replication.svg"))
fig.savefig(os.path.join(here, "replication.png"), dpi=150)
