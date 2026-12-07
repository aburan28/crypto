#!/usr/bin/env python3
"""qsplit round-10 figures from the committed run files (results.tsv, analysis.json) and the
committed L1+C1 descent composition (../../e2e-l1c1/compose.per-target.json). All [pcc:unverified].
Usage: python3 make_figures.py  (run from qsplit/runs/report)"""
import json, statistics
import matplotlib; matplotlib.use("Agg"); matplotlib.rcParams["svg.hashsalt"] = "qsplit-r10"
import matplotlib.pyplot as plt
rows = [l.rstrip("\n").split("\t") for l in open("../results.tsv") if l.strip()]
relA = [int(r[1]) for r in rows]; relB = [int(r[6]) for r in rows]
frontA = [int(r[2]) for r in rows]; frontB = [int(r[7]) for r in rows]
laA = [int(r[12]) for r in rows]
per = {p["index"]: p for p in json.load(open("../../../e2e-l1c1/compose.per-target.json"))}
key = "descent_l1c1"
desc = [float(per[int(r[0])][key]) for r in rows]
an = json.load(open("../analysis.json"))
ratios = [b / a for a, b in zip(relA, relB)]
n = len(rows)

# Figure 1: per-target relations ratio
fig, ax = plt.subplots(figsize=(6.4, 3.6))
ax.hist(ratios, bins=24, color="#4a7bb7", edgecolor="white")
p = an["ratios"]["R_relations"]; ax.axvline(p["point"], color="#b3443b", lw=2, label=f"pooled R_relations {p['point']:.4f} (95% {p['ci95'][0]:.4f}–{p['ci95'][1]:.4f})")
ax.axvline(0.940, color="#555", ls="--", lw=1, label="preregistered prediction 0.940")
ax.set_xlabel("per-target relations bitops, arm B (qsplit) / arm A (fqkara)")
ax.set_ylabel(f"targets (n = {n}, p1009)")
ax.set_title("Round 10 qsplit: relations cost ratio per target [pcc:unverified]", fontsize=10)
ax.legend(fontsize=7, loc="upper left"); fig.tight_layout(); fig.savefig("fig1_relations_ratio.svg"); fig.savefig("fig1_relations_ratio.png", dpi=150)

# Figure 2: end-to-end mean cost by phase, arm A vs arm B
m = lambda v: sum(v) / n
parts = {
  "relations": (m(relA), m(relB)),
  "rest of prepare (factor base, LA, other)": (m(frontA) - m(relA), m(frontB) - m(relB)),
  "L1+C1 descent (composed, unchanged)": (m(desc), m(desc)),
}
fig, ax = plt.subplots(figsize=(6.4, 4.0)); left = [0, 0]; cols = ["#4a7bb7", "#9fb7d6", "#d9a441"]
for (lab, (a, b)), c in zip(parts.items(), cols):
    ax.barh(["fqkara (A)", "qsplit (B)"], [a / 1e12, b / 1e12], left=left, color=c, label=lab); left = [left[0] + a / 1e12, left[1] + b / 1e12]
for y, t in enumerate(left): ax.text(t + 0.01, y, f"{t:.3f}e12", va="center", fontsize=8)
ax.set_xlabel("mean counted bitops per target (×1e12, bitop/v1)"); ax.set_xlim(0, max(left) * 1.18)
ax.set_title(f"End-to-end mean cost, n = {n} p1009 targets [pcc:unverified]", fontsize=10)
ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, frameon=False); fig.tight_layout(); fig.savefig("fig2_e2e_phases.svg"); fig.savefig("fig2_e2e_phases.png", dpi=150)

# Figure 3: diagram of the line-enumeration stages and where the two changes act
fig, ax = plt.subplots(figsize=(7.2, 2.6)); ax.axis("off")
boxes = [("sieve", "#ddd"), ("factor G:\nFrobenius x^p,\ncolumns, DDF", "#f3d9a4"), ("quartic split\nr^(p+1) mod Q", "#f3d9a4"), ("check_equation", "#ddd"), ("row / refusal\noutputs", "#ddd")]
for k, (t, c) in enumerate(boxes):
    ax.add_patch(plt.Rectangle((k * 1.45, 0.35), 1.2, 0.8, color=c, ec="black")); ax.text(k * 1.45 + 0.6, 0.75, t, ha="center", va="center", fontsize=7.5)
    if k: ax.annotate("", xy=(k * 1.45, 0.75), xytext=(k * 1.45 - 0.25, 0.75), arrowprops=dict(arrowstyle="->"))
ax.text(1.45 + 0.6, 0.12, "DEGSKIP: skip when\nno target degree\nis feasible", ha="center", va="top", fontsize=7, color="#7a4b00")
ax.text(2 * 1.45 + 0.75, 0.12, "QSPLIT: power t in\nF_p[T]/(T²−sT+n),\nsame polynomial out", ha="center", va="top", fontsize=7, color="#7a4b00")
ax.text(3.6, 1.35, "Outputs byte-identical (IDENTITY gate pass, 128/128) [pcc:unverified]", ha="center", fontsize=8)
ax.set_xlim(-0.1, 7.2); ax.set_ylim(-0.45, 1.5); fig.tight_layout(); fig.savefig("fig3_stages.svg"); fig.savefig("fig3_stages.png", dpi=150)
print("ratios: min %.4f median %.4f max %.4f" % (min(ratios), statistics.median(ratios), max(ratios)))
print("means A/B front %.4e %.4e desc %.4e" % (m(frontA), m(frontB), m(desc)))
