#!/usr/bin/env python3
"""Lay out the round-1 figures from recorded values (research-visuals skill).

Layout only: this reads the recorded point counts in ../data/verify_p47.json and
draws them; it computes no research result. The derived quantities it plots
(power sums s_k = p^k + 1 - N_k and the Weil bound 6 p^(k/2)) are labelled as
derived in the captions. Writes, next to this file:

  p1_point_counts.svg / .png   N_k for C and X, and s_k against the Weil bound
  p1_point_counts.data.json    the exact values plotted
  pipeline.svg / .png          status-labelled diagram of the transfer pipeline
"""
import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data", "verify_p47.json")
RUN = "verify_p47 (pure-Python P1 run, 2026-12-02)"

rec = json.load(open(DATA))
p = rec["p"]
NC = {int(k): v for k, v in rec["computed"]["C_counts"].items()}
NX = {int(k): v for k, v in rec["computed"]["X_counts"].items()}
ks = sorted(NC)

s_C = [p ** k + 1 - NC[k] for k in ks]
s_X = [p ** k + 1 - NX[k] for k in ks]
weil = [6 * math.sqrt(p ** k) for k in ks]

json.dump({"source": "data/verify_p47.json", "p": p, "k": ks,
           "N_C": [NC[k] for k in ks], "N_X": [NX[k] for k in ks],
           "s_C_derived": s_C, "s_X_derived": s_X,
           "weil_bound_derived": [round(w, 3) for w in weil],
           "J_order": rec["computed"]["J_order"],
           "JacX_order": rec["computed"]["X_charpoly"]["order"]},
          open(os.path.join(HERE, "p1_point_counts.data.json"), "w"), indent=1)

# ---- Figure 1: point counts -------------------------------------------------
plt.rcParams.update({"font.size": 10, "svg.fonttype": "none"})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.2))
w = 0.36
x = range(len(ks))
a1.bar([i - w / 2 for i in x], [NC[k] for k in ks], w, label="C: $y^2=f(x)$ (hyperelliptic)",
       color="#3b6ea8")
a1.bar([i + w / 2 for i in x], [NX[k] for k in ks], w, label="X: plane quartic",
       color="#e08a2c")
a1.plot(list(x), [p ** k + 1 for k in ks], "k--", lw=1, marker="_", ms=18,
        label="$p^k+1$ (reference)")
a1.set_yscale("log")
a1.set_xticks(list(x), [f"k={k}\nq={p ** k}" for k in ks])
a1.set_ylabel("projective points $N_k$ (log scale)")
a1.set_title("(a) recorded point counts")
for i, k in enumerate(ks):
    a1.annotate(f"{NC[k]}", (i, NC[k]), textcoords="offset points", xytext=(0, 4),
                ha="center", fontsize=8)
a1.legend(fontsize=8, loc="upper left")

a2.fill_between(ks, [-v for v in weil], weil, color="#dddddd",
                label="Weil bound $\\pm 6p^{k/2}$ (derived)")
a2.plot(ks, s_C, "o-", color="#3b6ea8", label="$s_k$ for C (derived)")
a2.plot(ks, s_X, "s--", color="#e08a2c", mfc="none", ms=10, label="$s_k$ for X (derived)")
for k, v in zip(ks, s_C):
    a2.annotate(f"{v}", (k, v), textcoords="offset points", xytext=(8, -3), fontsize=8)
a2.axhline(0, color="k", lw=0.6)
a2.set_xticks(ks, [f"k={k}" for k in ks])
a2.set_ylabel("$s_k = p^k + 1 - N_k$")
a2.set_title("(b) Frobenius power sums, identical for C and X")
a2.legend(fontsize=8, loc="lower left")
fig.suptitle(f"P1 at p = 47: #J(C) = #Jac(X) = {rec['computed']['J_order']} (prime). "
             f"Source: {RUN}; one curve pair, exact counts [pcc:unverified]", fontsize=9)
fig.tight_layout()
for ext, kw in (("svg", {}), ("png", {"dpi": 150})):
    fig.savefig(os.path.join(HERE, f"p1_point_counts.{ext}"), **kw)
plt.close(fig)

# ---- Figure 2: pipeline status diagram ---------------------------------------
STATUS = {
    "verified": ("#d9ead3", "#38761d", "exact computation (P1)"),
    "proved": ("#cfe2f3", "#1c4587", "kernel-checked in Lean"),
    "open": ("#fce5cd", "#b45f06", "open: not done here"),
    "lit": ("#eeeeee", "#555555", "literature"),
}
fig, ax = plt.subplots(figsize=(11, 4.6))
ax.set_xlim(0, 11)
ax.set_ylim(0, 4.6)
ax.axis("off")


def box(xc, yc, wd, ht, text, status, dashed=False):
    face, edge, _ = STATUS[status]
    ax.add_patch(FancyBboxPatch((xc - wd / 2, yc - ht / 2), wd, ht,
                                boxstyle="round,pad=0.04", fc=face, ec=edge, lw=1.6,
                                ls="--" if dashed else "-"))
    ax.text(xc, yc, text, ha="center", va="center", fontsize=8.5)


def arrow(x0, y0, x1, y1, status, label, dashed=False):
    edge = STATUS[status][1]
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=14,
                                 color=edge, lw=1.6, ls="--" if dashed else "-"))
    ax.text((x0 + x1) / 2, (y0 + y1) / 2 + 0.22, label, ha="center", fontsize=8, color=edge)


box(1.55, 3.1, 2.7, 1.3, "C : y² = f(x), genus 3, p = 47\nJ(C)(F₄₇) order 90523, prime\n"
    "(P1: counts N₁,N₂,N₃)", "verified")
box(5.5, 3.1, 2.7, 1.3, "X : smooth plane quartic over F₄₇\nJac(X)(F₄₇) order 90523\n"
    "(P1: P_X = P_J)", "verified")
box(9.45, 3.1, 2.7, 1.3, "Diem line-sieve index calculus\non a plane quartic,\n"
    "heuristic exponent 1", "lit")
arrow(2.95, 3.1, 4.1, 3.1, "open", "Φ on points (P2)", dashed=True)
arrow(6.9, 3.1, 8.05, 3.1, "lit", "DL in Jac(X)")
box(3.5, 1.15, 4.6, 1.25, "Two-point reduction (Prop 1): kernel ⊆ J[2], #G odd ⇒\n"
    "d₂ = k·d₁ ⇔ Φ(d₂) = k·Φ(d₁), and #Φ(G) = #G\n"
    "Lean gate PASS, 7 theorems; claim PCC-20261202-e9c501", "proved")
ax.annotate("", xy=(3.5, 2.42), xytext=(3.5, 1.8),
            arrowprops=dict(arrowstyle="-|>", color=STATUS["proved"][1], lw=1.2, ls=":"))
ax.text(3.62, 2.1, "needs Φ only at d₁, d₂", fontsize=8, color=STATUS["proved"][1])
for i, (key, (face, edge, label)) in enumerate(STATUS.items()):
    ax.add_patch(FancyBboxPatch((6.7 + (i % 2) * 2.2, 1.35 - (i // 2) * 0.55), 0.35, 0.3,
                                boxstyle="round,pad=0.02", fc=face, ec=edge, lw=1.4,
                                ls="--" if key == "open" else "-"))
    ax.text(7.15 + (i % 2) * 2.2, 1.5 - (i // 2) * 0.55, label, va="center", fontsize=8)
ax.text(0.05, 0.12, "Genus-3 affine-(2,2,2) transfer, round 1 (2026-12-02). Dashed = open. "
        "Exponent statements are asymptotic (q ≫ d) and not measured here. [pcc:unverified]",
        fontsize=7.5, color="#444444")
for ext, kw in (("svg", {}), ("png", {"dpi": 150})):
    fig.savefig(os.path.join(HERE, f"pipeline.{ext}"), bbox_inches="tight", **kw)
plt.close(fig)
print("wrote figures")
