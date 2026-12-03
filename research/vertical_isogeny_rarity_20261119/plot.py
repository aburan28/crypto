#!/usr/bin/env python3
"""Figures for the conductor-rarity study. Reads results.json, computes nothing.
Run in a scratch venv with matplotlib:  python plot.py .
Writes figures/rarity-tail.svg and figures/conductor-cap.svg."""
import json, math, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = sys.argv[1] if len(sys.argv) > 1 else "."
d = json.load(open(os.path.join(root, "results_census.json")))
os.makedirs(os.path.join(root, "figures"), exist_ok=True)
Ls = [10, 20, 50, 100, 200, 500, 1000]

# Figure 1: rarity tail P(lpf >= L), log-log, with c/(L ln L) reference.
fig, ax = plt.subplots(figsize=(6.4, 4.2))
for k, s in d["scales"].items():
    t = s["rarity_tail_P_lpf_ge_L"]
    ys = [t[str(L)] for L in Ls]
    xs = [L for L, y in zip(Ls, ys) if y > 0]
    ys = [y for y in ys if y > 0]
    ax.plot(xs, ys, marker="o", label=f"$2^{{{k}}}$ ({s['n_primes']} primes)")
ref = [0.8 / (L * math.log(L)) for L in Ls]
ax.plot(Ls, ref, "k--", lw=1, label=r"$0.8/(L\ln L)$")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("L (prime threshold)")
ax.set_ylabel(r"$P(\mathrm{largest\ prime\ factor\ of\ }f \geq L)$")
ax.set_title("Rarity of a large-prime vertical direction (Deuring-mass, p-averaged)")
ax.legend(fontsize=8); ax.grid(True, which="both", alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(root, "figures", "rarity-tail.svg"))

# Figure 2: the conductor cap f_max/sqrt(p) vs 2/sqrt(3).
fig, ax = plt.subplots(figsize=(6.4, 3.2))
ks = [int(k) for k in d["scales"]]
fm = [s["f0max_over_sqrtp"] for s in d["scales"].values()]
ax.plot(ks, fm, marker="s", label=r"$\max f/\sqrt{p}$ observed")
ax.axhline(2 / math.sqrt(3), color="k", ls="--", lw=1, label=r"$2/\sqrt{3} = 1.1547$ (Prop. A cap)")
ax.set_xlabel(r"$\log_2 p$"); ax.set_ylabel(r"$f_{\max}/\sqrt{p}$")
ax.set_ylim(1.0, 1.2); ax.set_title("Conductor cap: the vertical obstruction is rho-scale")
ax.legend(fontsize=8); ax.grid(True, alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(root, "figures", "conductor-cap.svg"))

# Figure 3: largest prime carrying a deep (height>=2) volcano vs the p^1/4 ceiling.
fig, ax = plt.subplots(figsize=(6.4, 3.4))
ks = [int(k) for k in d["scales"]]
mdp = [s["max_deep_prime_in_scale"] for s in d["scales"].values()]
ceil = [1.0746 * s["p_quarter_power"] for s in d["scales"].values()]
exist = [s["max_lpf_in_scale"] for s in d["scales"].values()]
ax.plot(ks, exist, marker="o", label=r"max prime $|\,f$ (existence, $\leq p^{1/2}$)")
ax.plot(ks, mdp, marker="s", label=r"max prime with height $\geq 2$ (deep)")
ax.plot(ks, ceil, "k--", lw=1, label=r"$1.0746\,p^{1/4}$ (Cor. A' ceiling)")
ax.set_yscale("log"); ax.set_xlabel(r"$\log_2 p$"); ax.set_ylabel("prime")
ax.set_title("Deep volcanoes are confined to primes below p^(1/4)")
ax.legend(fontsize=8); ax.grid(True, which="both", alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(root, "figures", "deep-ceiling.svg"))
print("wrote figures/rarity-tail.svg, conductor-cap.svg, deep-ceiling.svg")
