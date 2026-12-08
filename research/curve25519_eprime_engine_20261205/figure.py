#!/usr/bin/env python3
"""Figure for the E' engine check: coverage ratio E'/E against t per k with L3's census ratio for
comparison, the per-target F4 cost ratio, and the derived cost-per-relation ratio. Reads analysis.json."""
import json, os
import matplotlib
matplotlib.use("Agg"); matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt

H = os.path.dirname(os.path.abspath(__file__))
A = json.load(open(os.path.join(H, "analysis.json")))
L3 = json.load(open(os.path.join(H, "l3_baselines.json")))["cells"]
K, T = (16, 18, 20), (4, 5, 6)
col = {16: "#1f77b4", 18: "#2ca02c", 20: "#d62728"}
fig, ax = plt.subplots(1, 3, figsize=(14, 4.4))
for k in K:
    xs, ys, lo, hi, l3 = [], [], [], [], []
    for t in T:
        row = A["census"].get(f"{k}|{t}", {})
        if "ratio_Ep_E" in row:
            xs.append(t); ys.append(row["ratio_Ep_E"]["pt"]); lo.append(row["ratio_Ep_E"]["lo"]); hi.append(row["ratio_Ep_E"]["hi"])
            l3.append(L3[f"{k}|{t}|Ep.x"]["mean_D"] / L3[f"{k}|{t}|E.x"]["mean_D"])
    if xs:
        ax[0].errorbar([x + (k - 18) * 0.05 for x in xs], ys, yerr=[[y - a for y, a in zip(ys, lo)], [b - y for y, b in zip(ys, hi)]],
                       fmt="o", color=col[k], capsize=3, label=f"k = {k}, this study (200 translation frames)")
        ax[0].plot(xs, l3, "x--", color=col[k], alpha=0.7, label=f"k = {k}, L3 census (2000 Moebius frames)")
    cx, cy, px, py, plo, phi = [], [], [], [], [], []
    for t in T:
        c = A["cost"].get(f"{k}|{t}")
        if c:
            cx.append(t); cy.append(c["ratio"])
            if "cost_per_relation_ratio_Ep_E" in c:
                px.append(t); py.append(c["cost_per_relation_ratio_Ep_E"]["pt"]); plo.append(c["cost_per_relation_ratio_Ep_E"]["lo"]); phi.append(c["cost_per_relation_ratio_Ep_E"]["hi"])
    if cx:
        ax[1].plot(cx, cy, "o-", color=col[k], label=f"k = {k}")
    if px:
        ax[2].errorbar([x + (k - 18) * 0.05 for x in px], py, yerr=[[y - a for y, a in zip(py, plo)], [b - y for y, b in zip(py, phi)]],
                       fmt="s", color=col[k], capsize=3, label=f"k = {k}")
for a, title, yl in ((ax[0], "Exact m = 2 coverage, E' / E", "ratio of mean coverage"),
                     (ax[1], "F4 field_ops per target, E' / E", "ratio"),
                     (ax[2], "Derived cost per relation, E' / E (transport charged)", "ratio")):
    a.axhline(1.0, color="gray", lw=0.8); a.set_xlabel("t (base = 2^t abscissae)"); a.set_ylabel(yl); a.set_title(title, fontsize=10)
    a.set_xticks(T); a.grid(alpha=0.3); a.legend(fontsize=6)
ax[0].fill_between([3.8, 4.2], 1.12, 1.33, color="gray", alpha=0.12); ax[0].fill_between([4.8, 5.2], 1.04, 1.18, color="gray", alpha=0.12)
ax[0].fill_between([5.8, 6.2], 1.01, 1.11, color="gray", alpha=0.12)
fig.suptitle("E' = E/<T0> against E on the Curve25519-family miniatures; shaded = preregistered P2 bands [pcc:unverified]", fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(H, "eprime_engine.svg")); fig.savefig(os.path.join(H, "eprime_engine.png"), dpi=55)
print("wrote eprime_engine.svg/png")
