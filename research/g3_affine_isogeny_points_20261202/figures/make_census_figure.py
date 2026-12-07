#!/usr/bin/env python3
"""Layout only: plot the recorded per-prime Jacobian fractions r and their Wilson 95% intervals,
parsed from data/chi18_g1.log (p <= 47, earlier study's rows re-labelled natively) and
data/census_analysis.txt (p = 53..97, the frozen census). No statistic is computed here."""
import json, os, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "..", "data")
old, new = [], []
pat_old = re.compile(r"^p=(\d+)\s+jac (\d+)\s+twist (\d+)\s+degenerate (\d+)\s+r ([0-9.]+) wilson95 \[([0-9.]+), ([0-9.]+)\]")
pat_new = re.compile(r"^(\d+)\s+(\d+) \|\s+(\d+)\s+(\d+)\s+(\d+) ([0-9.]+) \[([0-9.]+), ([0-9.]+)\]")
for line in open(os.path.join(D, "chi18_g1.log")):
    m = pat_old.match(line)
    if m:
        p, j, t, d, r, lo, hi = m.groups()
        old.append((int(p), float(r), float(lo), float(hi)))
for line in open(os.path.join(D, "census_analysis.txt")):
    m = pat_new.match(line)
    if m:
        p, n, j, t, d, r, lo, hi = m.groups()
        new.append((int(p), float(r), float(lo), float(hi)))
an = json.load(open(os.path.join(D, "census_analysis.json")))
pool = an["pooled"]
json.dump({"source": ["data/chi18_g1.log", "data/census_analysis.txt", "data/census_analysis.json"],
           "p_le_47": old, "p_53_97": new}, open(os.path.join(HERE, "census_r.data.json"), "w"), indent=1)

plt.rcParams.update({"font.size": 10, "svg.fonttype": "none"})
fig, ax = plt.subplots(figsize=(9, 4.2))
for pts, color, lab in ((old, "#888888", "p <= 47: earlier rows, re-labelled natively (100 curves per prime)"),
                        (new, "#3b6ea8", "p = 53..97: frozen census (100 curves per prime)")):
    ax.errorbar([a[0] for a in pts], [a[1] for a in pts],
                yerr=[[a[1] - a[2] for a in pts], [a[3] - a[1] for a in pts]], fmt="o", color=color,
                capsize=3, label=lab)
ax.axhline(0.5, color="k", lw=0.6, ls=":")
ax.axhspan(pool["r_wilson95"][0], pool["r_wilson95"][1], color="#3b6ea8", alpha=0.12,
           label=f"pooled p = 53..97: {pool['r']:.3f} [{pool['r_wilson95'][0]:.3f}, {pool['r_wilson95'][1]:.3f}]")
ax.set_xlabel("prime p"); ax.set_ylabel("Jacobian fraction r")
ax.set_ylim(0.3, 0.78)
ax.set_title("Affine-type (2,2,2) codomains of prime-order genus-3 Jacobians: Jacobian fraction by prime\n"
             "labels with kappa_p = chi_p(-1) (extrapolated beyond p = 47); Wilson 95% intervals [pcc:unverified]", fontsize=9)
ax.legend(fontsize=8, loc="upper right")
fig.tight_layout()
for ext, kw in (("svg", {}), ("png", {"dpi": 150})):
    fig.savefig(os.path.join(HERE, f"census_r.{ext}"), **kw)
print(len(old), len(new), "points")
