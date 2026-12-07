#!/usr/bin/env python3
"""Lay out the figures of the CM report from recorded values in data.json.

Document layout only (research-visuals skill): every number plotted here was
computed by PARI/GP (../gp/*.out) or copied from a cited study; nothing is
computed here beyond logarithms for axis placement.
Run:  <venv>/bin/python make_figures.py   (writes SVG and 150-dpi PNG beside data.json)
"""
import json, math, pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

HERE = pathlib.Path(__file__).resolve().parent
D = json.loads((HERE / "data.json").read_text())

# brand-neutral palette (dataviz skill defaults)
C = {"p256": "#2563eb", "c25519": "#d97706", "k1": "#16a34a", "p224": "#7c3aed", "grey": "#6b7280", "ink": "#111827"}

def save(fig, name):
    fig.savefig(HERE / f"{name}.svg", bbox_inches="tight")
    fig.savefig(HERE / f"{name}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

# ---------- Figure 1: Euler-product convergence of the class-number estimate (two panels, own y-ranges) ----------
fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.9))
for ax, key, col, lab in [(axes[0], "p256", C["p256"], "P-256:  $D_K = t^2-4p$  (258 bits)"), (axes[1], "c25519", C["c25519"], "Curve25519:  $D_K = (t^2-4p)/4$  (255 bits)")]:
    pts = D["convergence"][key]
    ax.plot([b for b, _ in pts], [h for _, h in pts], marker="o", ms=4, color=col, label="this study, PARI/GP, $B \\leq 10^8$")
    if key in D.get("convergence_1e10", {}):
        pts2 = D["convergence_1e10"][key]
        ax.plot([b for b, _ in pts2], [h for _, h in pts2], marker="s", ms=3, lw=1, ls="--", color=col, alpha=.7, label="this study, PARI/GP, checkpoints to $10^{10}$")
    if key == "p256":
        ref = D["reference"]["p256_log2h_B1e10_p224_study"]
        ax.axhline(ref, color=C["grey"], ls=":", lw=1, label=f"p224_class_number_20261022, $B=10^{{10}}$: $2^{{{ref:.4f}}}$")
    ax.set_xscale("log"); ax.set_title(lab, fontsize=9.5, color=col); ax.grid(alpha=.3); ax.legend(fontsize=7, loc="best")
    ax.set_xlabel("Euler-product bound $B$ (primes $q \\leq B$)"); ax.set_ylabel("$\\log_2 h_B$,  $h_B = \\sqrt{|D_K|}\\,L_B(1,\\chi)/\\pi$")
fig.suptitle("Class-number ESTIMATE of the CM maximal order $O_K$: truncated Euler product (not an exact value; recorded values from gp/cm_main.out, gp/euler_1e10.out)", fontsize=9)
fig.tight_layout()
save(fig, "fig1_convergence")

# ---------- Figure 2: the order ladder Z[pi] <= End(E) <= O_K for the three curves ----------
fig, ax = plt.subplots(figsize=(13.5, 5.0)); ax.axis("off")
cols = D["ladder"]
x0 = 0.02; w = 0.30; gap = 0.03
for i, c in enumerate(cols):
    x = x0 + i * (w + gap)
    ax.text(x + w/2, 0.97, c["title"], ha="center", va="top", fontsize=10.5, fontweight="bold", color=c["color"])
    ys = [0.74, 0.47, 0.20]
    names = ["$O_K$ (maximal order)", "End$(E)$ (actual ring)", "$\\mathbb{Z}[\\pi]$ (Frobenius order)"]
    vals = [c["OK"], c["End"], c["Zpi"]]
    for y, nm, val in zip(ys, names, vals):
        box = FancyBboxPatch((x, y - 0.085), w, 0.17, boxstyle="round,pad=0.01", fc="#f8fafc", ec=c["color"], lw=1.4)
        ax.add_patch(box)
        ax.text(x + 0.012, y + 0.045, nm, fontsize=8.5, color=C["ink"], va="center")
        ax.text(x + 0.012, y - 0.035, val, fontsize=6.6, color=C["ink"], va="center", family="monospace")
    for (ya, yb, lab) in [(ys[0], ys[1], c["idx_top"]), (ys[1], ys[2], c["idx_bot"])]:
        ax.annotate("", xy=(x + w/2, ya - 0.085), xytext=(x + w/2, yb + 0.085), arrowprops=dict(arrowstyle="-", color=c["color"], lw=1.2))
        ax.text(x + w/2 + 0.01, (ya + yb)/2, lab, fontsize=7.5, color=c["color"], va="center")
    ax.text(x + w/2, 0.04, c["foot"], ha="center", fontsize=6.6, color=C["grey"], wrap=True)
fig.suptitle("Order ladder $\\mathbb{Z}[\\pi] \\subseteq \\mathrm{End}(E) \\subseteq O_K$: discriminants, indices, class numbers (h: exact for $D=-3$, estimates otherwise)", fontsize=9.5, y=1.02)
save(fig, "fig2_order_ladder")

# ---------- Figure 3: small-prime isogeny structure (volcanoes), exactly as computed ----------
fig, axes = plt.subplots(1, 3, figsize=(14, 4.8))
def node(ax, x, y, col, lab, filled=True, size=330, dy=-0.2, fs=7.2):
    ax.scatter([x], [y], s=size, c=col if filled else "white", edgecolors=col, linewidths=1.6, zorder=3)
    ax.text(x, y + dy, lab, ha="center", va="top" if dy < 0 else "bottom", fontsize=fs)
# (a) Curve25519, l = 2, depth 1
ax = axes[0]; ax.set_title("(a) Curve25519, $\\ell=2$: depth-1 volcano (computed)", fontsize=9)
v = D["volcano_c25519"]
node(ax, 0.25, 1.0, C["c25519"], "$j'$: crater, 3 rational 2-isogenies,\nEnd = $O_K$", filled=False, dy=0.18)
node(ax, 1.05, 1.0, C["grey"], v["crater_other_label"], filled=False, size=240, dy=0.18)
ax.plot([0.25, 1.05], [1.0, 1.0], color=C["grey"], lw=1.4)
ax.text(0.65, 0.9, "horizontal edge: 2 ramified in $O_K$,\n$[\\mathfrak{l}]$ of order 2 in Cl$(O_K)$", ha="center", va="top", fontsize=6.8, color=C["grey"])
node(ax, -0.05, 0.25, C["c25519"], "Curve25519 $j$: floor,\n1 rational 2-isogeny,\nEnd = $\\mathbb{Z}[\\pi]$", filled=True)
node(ax, 0.55, 0.25, C["grey"], v["other_floor_label"], filled=False, size=240)
ax.plot([0.25, -0.05], [1.0, 0.25], color=C["c25519"], lw=1.6); ax.plot([0.25, 0.55], [1.0, 0.25], color=C["grey"], lw=1.2)
ax.text(-0.3, 0.62, "Vélu 2-isogeny\nkernel $\\langle(0,0)\\rangle$", fontsize=6.8, color=C["c25519"], ha="center")
ax.set_xlim(-0.6, 1.5); ax.set_ylim(-0.3, 1.5); ax.axis("off")
# (b) P-256 l = 2 inert, l = 3 and 5 ramified depth 0
ax = axes[1]; ax.set_title("(b) P-256: $\\ell=2$ inert; $\\ell=3,5$ ramified, depth 0 (computed)", fontsize=9)
node(ax, 0.15, 1.0, C["p256"], "$\\ell=2$: $j$ isolated\n(0 rational 2-isogenies:\n$t$ odd, $D_K\\equiv 5$ mod 8)")
node(ax, 0.85, 1.0, C["p256"], "$\\ell=3$: $j$", dy=0.17)
node(ax, 1.35, 1.0, C["grey"], "$j_3'$", filled=False, size=240, dy=0.17); ax.plot([0.85, 1.35], [1.0, 1.0], color=C["grey"], lw=1.4)
ax.text(1.1, 0.86, "one horizontal\nramified edge", ha="center", va="top", fontsize=6.8, color=C["grey"])
node(ax, 0.85, 0.25, C["p256"], "$\\ell=5$: $j$", dy=0.17)
node(ax, 1.35, 0.25, C["grey"], "$j_5'$", filled=False, size=240, dy=0.17); ax.plot([0.85, 1.35], [0.25, 0.25], color=C["grey"], lw=1.4)
ax.text(1.1, 0.11, "one horizontal\nramified edge", ha="center", va="top", fontsize=6.8, color=C["grey"])
ax.text(0.15, 0.3, "$f_\\pi = 1$: End$(E) = O_K$,\nno volcano has depth", ha="center", fontsize=7.2, color=C["p256"])
ax.set_xlim(-0.3, 1.7); ax.set_ylim(-0.3, 1.5); ax.axis("off")
# (c) Elkies primes
ax = axes[2]; ax.set_title("(c) Elkies $\\ell$ (both curves): crater cycle, length ord$[\\mathfrak{l}]$ in Cl$(O_K)$", fontsize=9)
import numpy as np
th = np.linspace(0, 2*np.pi, 9)[:-1]
xs, ys = 0.6 + 0.42*np.cos(th), 0.7 + 0.42*np.sin(th)
ax.plot(np.append(xs, xs[0]), np.append(ys, ys[0]), color=C["grey"], lw=1.2, ls="--")
for k, (xx, yy) in enumerate(zip(xs, ys)):
    ax.scatter([xx], [yy], s=90 if k else 200, c=C["p256"] if k == 0 else "white", edgecolors=C["p256"], zorder=3)
ax.text(0.6, 0.7, "cycle length ord$[\\mathfrak{l}]$\n$\\leq h(O_K) \\approx 2^{127}$ (P-256)\n(not walkable)", ha="center", va="center", fontsize=7.2)
ax.text(0.6, 0.05, "P-256: $\\ell=11,13,17,23,29,37,41,43,47$ Elkies (2 rational $\\ell$-isogenies each); $7,19,31$ Atkin\nCurve25519: $\\ell=23,29,31,41,47$ Elkies; $3,5,7,11,13,17,19,37,43$ Atkin", ha="center", fontsize=6.8, color=C["grey"])
ax.set_xlim(-0.1, 1.3); ax.set_ylim(-0.1, 1.3); ax.axis("off")
fig.tight_layout()
save(fig, "fig3_volcanoes")

# ---------- Figure 4: landscape bars ----------
fig, ax = plt.subplots(figsize=(8.4, 4.0))
rows = D["landscape"]
labels = [r["name"] for r in rows]
import numpy as np
xi = np.arange(len(rows)); wdt = 0.26
for off, key, lab, col in [(-wdt, "log2_absDK", "$\\log_2 |D_K|$", "#64748b"), (0, "log2_h", "$\\log_2 h(O_K)$ (exact for $D=-3$; estimate otherwise)", "#0ea5e9"), (wdt, "log2_minnorm", "$\\log_2$ min. degree of a non-integer endomorphism", "#f43f5e")]:
    vals = [r[key] for r in rows]
    bars = ax.bar(xi + off, vals, wdt, label=lab, color=col)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width()/2, v + 3, f"{v:.1f}", ha="center", fontsize=7)
ax.set_xticks(xi); ax.set_xticklabels(labels, fontsize=9); ax.set_ylabel("bits"); ax.set_ylim(0, 300)
ax.set_title("CM landscape: a cheap endomorphism needs a small $|D_K|$; random curves have $|D_K| \\approx 4p$", fontsize=10)
ax.legend(fontsize=7.5, loc="upper left"); ax.grid(axis="y", alpha=.3)
ax.text(0.01, -0.2, "P-224 values from research/p224_class_number_20261022 (same estimator, B = 10^10); the rest from gp/*.out in this study.", transform=ax.transAxes, fontsize=6.5, color=C["grey"])
save(fig, "fig4_landscape")
print("figures written to", HERE)
