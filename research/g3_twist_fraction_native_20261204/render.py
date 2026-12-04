#!/usr/bin/env python3
"""Figure from data/summary.json (layout only, no statistics computed here).

Usage: python3 -I render.py   ->  fig_coverage.svg, fig_coverage.png
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

D = os.path.dirname(os.path.abspath(__file__))
s = json.load(open(os.path.join(D, "data", "summary.json")))
REF = s["reference_coverage"]  # [0.758, lo, hi]
SCALES = {"S1": [97, 107, 101, 103], "S2": [241, 251, 229, 239], "S3": [457, 499, 509, 503]}
COL = {"S1": "#4c72b0", "S2": "#55a868", "S3": "#c44e52"}

fig, ax = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw={"width_ratios": [5, 5, 3]})


def per_prime(a, key, title, band=None, line=None):
    xs, labels = [], []
    i = 0
    for sc, ps in SCALES.items():
        for p in sorted(ps):
            st = s["primes"].get(str(p))
            if st is None:
                continue
            v, lo, hi = st["stats"][key]
            mk = "o" if st["calibrated"] else "x"
            a.errorbar(i, v, yerr=[[v - lo], [hi - v]], fmt=mk, color=COL[sc], capsize=3)
            xs.append(i)
            labels.append(str(p))
            i += 1
        v, lo, hi = s["scales"][sc][key]
        a.errorbar(i, v, yerr=[[v - lo], [hi - v]], fmt="s", color=COL[sc], capsize=4, ms=8)
        xs.append(i)
        labels.append(sc)
        i += 1.5
    v, lo, hi = s["pooled"][key]
    a.errorbar(i, v, yerr=[[v - lo], [hi - v]], fmt="D", color="black", capsize=4, ms=8)
    xs.append(i)
    labels.append("pooled")
    if band:
        a.axhspan(band[1], band[2], color="#f0c040", alpha=0.35, label=f"p <= 47 reference {band[0]:.3f} [{band[1]:.3f}, {band[2]:.3f}]")
        a.legend(loc="lower left", fontsize=8)
    if line is not None:
        a.axhline(line, color="#888", ls="--", lw=1)
    a.set_xticks(xs)
    a.set_xticklabels(labels, rotation=60, fontsize=8)
    a.set_title(title, fontsize=10)
    a.set_ylim(0, 1)
    a.grid(axis="y", color="#eee")


per_prime(ax[0], "coverage", "Coverage: curves with >= 1 Jacobian codomain (Wilson 95%)", band=REF)
per_prime(ax[1], "r", "r: Jacobian share of non-degenerate codomains", line=0.5)
bins = [b for b in s["r_by_N1_bins"] if b["n"] >= 20]
ax[2].bar([f'{b["bin"][0]:.1f}-{b["bin"][1]:.1f}' for b in bins], [b["r"] for b in bins], color="#8172b2")
for k, b in enumerate(bins):
    ax[2].text(k, b["r"] + 0.02, str(b["n"]), ha="center", fontsize=7)
ax[2].axhline(0.5, color="#888", ls="--", lw=1)
ax[2].set_ylim(0, 1)
ax[2].set_title("Exploratory: r against N1/(2p+2) (n >= 20)", fontsize=10)
ax[2].tick_params(axis="x", labelrotation=60, labelsize=8)
fig.suptitle(f'Genus-3 prime-order curves, p = 97..509, native chi_18 label: decision "{s["decision"]}"  {s["standing"]}', fontsize=11)
fig.tight_layout()
for ext in ("svg", "png"):
    fig.savefig(os.path.join(D, f"fig_coverage.{ext}"), dpi=150)
print("wrote fig_coverage.svg, fig_coverage.png")
