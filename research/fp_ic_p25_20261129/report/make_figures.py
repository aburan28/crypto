#!/usr/bin/env python3
"""Figures for the fp_ic_p25 report, from committed rows only (no new measurement).
fig_distance.svg: counted group additions against group order n (log-log): X34 prime ladder (IC, m = 4 pair spectrum),
X5 matched rho panel at 2^31 - 1 (median and range), the negation-rho expectation sqrt(pi n / 4), and reference
slopes 1/2 and 2/5 drawn through the rho expectation (constants of a 2/5 method are unknown: the line shows slope only).
fig_x2_degree.svg (if X2 rows exist): F4 solving degree D against N = m t for the Kummer and isogeny towers at m = 4."""
import gzip, json, math, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["svg.fonttype"] = "none"; plt.rcParams["font.family"] = "DejaVu Sans"
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.dirname(HERE)
TEXT, TEXT2, GRID = "#191919", "#666666", "#dddddd"; IC, RHO, TGT = "#257de0", "#f47230", "#00b894"

rows = [json.loads(l) for l in gzip.open(os.path.join(D, "x34_pair_spectrum/rows.jsonl.gz"), "rt")]
lad = [r for r in rows if r.get("cell") == "c_prime_ladder"]
pts = {}
for r in lad:
    pts.setdefault(int(r["n"]), []).append(r["additions_setup"] + r["additions_probe"])
x5 = [json.loads(l) for l in open(os.path.join(D, "x5_seed_panel_rerun/results/records.jsonl"))]
rho_adds = sorted(r["rho_adds"] for r in x5 if r["arm"] == "rho" and not r["aa"])
n31 = 2147446831

fig, ax = plt.subplots(figsize=(8.6, 5.2))
ns = sorted(pts)
ax.plot(ns, [sum(pts[n]) / len(pts[n]) for n in ns], "o-", color=IC, lw=1.8, label="IC, m = 4 pair spectrum (X34 ladder, counted, mean of 10 targets)")
ax.plot([n31], [10987751], "s", color=IC, ms=7, mfc="white", label="IC on the B677 fixture (X5, identical in 8 runs)")
grid_n = [2 ** (k / 4) for k in range(80, 128)]
ax.plot(grid_n, [math.sqrt(math.pi * n / 4) for n in grid_n], "-", color=RHO, lw=1.5, label="negation rho expectation sqrt(pi n / 4)")
med = rho_adds[len(rho_adds) // 2 - 1: len(rho_adds) // 2 + 1]; med = sum(med) / len(med)
ax.errorbar([n31], [med], yerr=[[med - rho_adds[0]], [rho_adds[-1] - med]], fmt="D", color=RHO, ms=6, capsize=3, label="matched seeded rho, B677 fixture (X5, median and range of 8)")
a = math.sqrt(math.pi * grid_n[0] / 4) / grid_n[0] ** 0.4
ax.plot(grid_n, [a * n ** 0.4 for n in grid_n], "--", color=TGT, lw=1.5, label="slope 2/5 (owner's target; drawn through the rho line at 2^20, constant unknown)")
ax.set_xscale("log", base=2); ax.set_yscale("log", base=10)
ax.set_xlabel("group order n (log2 scale)", color=TEXT2); ax.set_ylabel("counted group additions to solve (log scale)", color=TEXT2)
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.grid(True, which="major", color=GRID, lw=0.6)
ax.legend(fontsize=7.4, frameon=False, loc="upper left")
ax.set_title("Prime-field IC today: measured slope 2/3 against rho's 1/2 and the 2/5 target (development checks, [pcc:unverified])", fontsize=9.2, color=TEXT, loc="left")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_distance.svg")); fig.savefig(os.path.join(HERE, "fig_distance.png"), dpi=72); plt.close(fig)
print("fig_distance: ladder points", {n: len(v) for n, v in pts.items()}, "rho median", med)

x2 = os.path.join(D, "x2_f4_degree", "cells.json")
if os.path.exists(x2):
    cells = json.load(open(x2))
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    for kind, col in (("kummer", IC), ("isogeny", TGT)):
        c = sorted([c for c in cells if c["kind"] == kind and c["m"] == 4 and c.get("D") is not None], key=lambda c: c["N"])
        ax.plot([c["N"] for c in c], [c["D"] for c in c], "o-", color=col, lw=1.8, label=f"{kind} tower, m = 4")
    ax.set_xlabel("N = m t (variables)", color=TEXT2); ax.set_ylabel("F4 solving degree D", color=TEXT2)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.grid(True, color=GRID, lw=0.6); ax.legend(fontsize=8, frameon=False)
    ax.set_title("X2: solving degree against N (one planted system per cell)", fontsize=9.2, color=TEXT, loc="left")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_x2_degree.svg")); fig.savefig(os.path.join(HERE, "fig_x2_degree.png"), dpi=72); plt.close(fig)
    print("fig_x2_degree written")
