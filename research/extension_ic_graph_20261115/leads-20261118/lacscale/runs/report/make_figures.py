#!/usr/bin/env python3
"""lacscale round-11 figures from the committed run files: arm B ../results.tsv, arm A
../../../rankskip/runs/results.tsv, and ../analysis.json. All [pcc:unverified].
Usage: python3 make_figures.py  (run from lacscale/runs/report)"""
import csv, json, math
import matplotlib; matplotlib.use("Agg"); matplotlib.rcParams["svg.hashsalt"] = "lacscale-r11"
import matplotlib.pyplot as plt
rd = lambda f: list(csv.DictReader(open(f), delimiter="\t"))
B = rd("../results.tsv"); A = {(r["p"], r["index"]): r for r in rd("../../../rankskip/runs/results.tsv")}
an = json.load(open("../analysis.json")); E = an["estimates"]
sizes = ["383", "661", "1009", "1511"]

# Figure 1: per-target LA ratio by size, with the per-size pooled ratio and 95% interval
fig, ax = plt.subplots(figsize=(6.4, 3.8))
for k, s in enumerate(sizes):
    rs = [int(r["linear_algebra"]) / int(A[(r["p"], r["index"])]["linear_algebra"]) for r in B if r["p"] == s]
    ax.scatter([k + (j % 6 - 2.5) * 0.04 for j in range(len(rs))], rs, s=10, color="#4a7bb7", alpha=0.7)
    e = E[f"R_linear_algebra@{s}"]; ax.errorbar(k + 0.32, e["point"], yerr=[[e["point"] - e["ci95"][0]], [e["ci95"][1] - e["point"]]], fmt="D", color="#b3443b", ms=5, capsize=3)
p = E["R_linear_algebra"]; ax.axhline(p["point"], color="#b3443b", lw=1, ls=":", label=f"pooled R_linear_algebra {p['point']:.4f} (95% {p['ci95'][0]:.4f}–{p['ci95'][1]:.4f})")
ax.axhline(0.90, color="#555", lw=1, ls="--", label="preregistered prediction ≈ 0.90")
ax.set_xticks(range(4)); ax.set_xticklabels([f"p{s}\n(n=24)" for s in sizes]); ax.set_ylabel("linear algebra bitops, B / A")
ax.set_title("Round 11 LACSCALE: linear-algebra ratio per target (dots) and per size (diamonds)\n[pcc:unverified]", fontsize=9)
ax.legend(fontsize=7, loc="upper right"); fig.tight_layout(); fig.savefig("fig1_la_ratio.svg"); fig.savefig("fig1_la_ratio.png", dpi=150)

# Figure 2: mean LA cost vs l (log-log), both arms, with fitted exponents
fig, ax = plt.subplots(figsize=(6.4, 3.8))
for arm, rows, c in (("A (rankskip)", [A[(r["p"], r["index"])] for r in B], "#9fb7d6"), ("B (lacscale)", B, "#4a7bb7")):
    xs, ys = [], []
    for s in sizes:
        g = [r for r in rows if r["p"] == s]; xs.append(sum(float(r["l"]) for r in g) / len(g)); ys.append(sum(int(r["linear_algebra"]) for r in g) / len(g))
    al = E["alpha_linear_algebra_" + arm[0]]
    ax.loglog(xs, ys, "o-", color=c, label=f"arm {arm}: α = {al['point']:.4f} ({al['ci95'][0]:.3f}–{al['ci95'][1]:.3f})")
ax.set_xlabel("l (group order, mean per size)"); ax.set_ylabel("mean linear-algebra bitops per target")
d = E["delta_alpha_linear_algebra"]
ax.set_title(f"Linear algebra vs l, 24 targets per size; Δα = {d['point']:.4f} [pcc:unverified]", fontsize=9)
ax.legend(fontsize=7); fig.tight_layout(); fig.savefig("fig2_la_scaling.svg"); fig.savefig("fig2_la_scaling.png", dpi=150)

# Figure 3: diagram of one Lanczos iteration, plain vs column-scaled
fig, ax = plt.subplots(figsize=(7.2, 2.8)); ax.axis("off")
def row(y, title, steps, hl):
    ax.text(0, y + 0.45, title, fontsize=8, weight="bold")
    for k, t in enumerate(steps):
        c = "#f3d9a4" if k in hl else "#ddd"
        ax.add_patch(plt.Rectangle((k * 1.25, y - 0.35), 1.1, 0.6, color=c, ec="black")); ax.text(k * 1.25 + 0.55, y - 0.05, t, ha="center", va="center", fontsize=7)
row(1.6, "plain (lasmall): products ≈ R + 8n per iteration", ["C·w", "A, D, Aᵀ", "C·(…)", "3 dots", "x update", "w' = …"], {0, 2})
row(0.3, "LACSCALE: track u = C·w; products ≈ R + 7n per iteration", ["(none)", "A, D, Aᵀ", "C²·t", "3 dots", "x' update", "u' = …"], {2})
ax.text(3.9, -0.45, "Same d, α, β, projection and kernel mod l (IDENTITY and STEPS gates pass, 96/96) [pcc:unverified]", ha="center", fontsize=7.5)
ax.set_xlim(-0.1, 7.6); ax.set_ylim(-0.7, 2.3); fig.tight_layout(); fig.savefig("fig3_iteration.svg"); fig.savefig("fig3_iteration.png", dpi=150)
print("ok")
