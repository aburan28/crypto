#!/usr/bin/env python3
"""relcut (CROSSMUL) figures from the committed run files: ../analysis.json (all
estimates, schema relcut.analysis/v1, "pcc": "unverified") and ../results.tsv.gz
(per-target counted relations/front bitops, columns relations_A/relations_B,
front_A/front_B; gzipped, over the 64 KiB in-Git data limit). All numbers are
[pcc:unverified]. Arm A is the qsplit ten-flag baseline; arm B is CROSSMUL=1,
which removes one F_{p^2} inverse per base root in candidate peeling. There is
no arm C here (primary is R_relations, A vs B).
Usage: python3 make_figures.py   (run from relcut/runs/report)"""
import csv, gzip, io, json
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.hashsalt"] = "relcut-crossmul"
matplotlib.rcParams["font.size"] = 9
import matplotlib.pyplot as plt

with gzip.open("../results.tsv.gz", "rt") as fh:
    R = list(csv.DictReader(io.StringIO(fh.read()), delimiter="\t"))
an = json.load(open("../analysis.json"))
E = an["estimates"]

C_A, C_B, C_GRID = "#8a8f98", "#b3443b", "#d8dce0"


def yerr(e):
    return [[e["point"] - e["ci95"][0]], [e["ci95"][1] - e["point"]]]


# strata ordered by prime to read the per-prime trend; heldout-1009 shown apart
strata = [("ladder-383", "ladder", "383"), ("ladder-661", "ladder", "661"),
          ("ladder-1009", "ladder", "1009"), ("ladder-1511", "ladder", "1511"),
          ("heldout-1009", "heldout", "1009")]


def ratios(stratum, p):
    return [int(r["relations_B"]) / int(r["relations_A"]) for r in R
            if r["stratum"] == stratum and r["p"] == p]


# --- Figure 1: R_relations by stratum, per-target dots + CI, A = 1 baseline ---
fig, ax = plt.subplots(figsize=(6.6, 3.9))
for k, (sk, st, p) in enumerate(strata):
    rs = ratios(st, p)
    xj = [k + (j % 7 - 3) * 0.035 for j in range(len(rs))]
    col = C_B if st == "ladder" else "#7a8aa0"
    ax.scatter(xj, rs, s=10, color=col, alpha=0.45, zorder=2,
               label="per target" if k == 0 else None)
    e = E["R_relations@" + sk]
    ax.errorbar(k + 0.30, e["point"], yerr=yerr(e), fmt="D", color=C_B, ms=6,
                capsize=3, zorder=3, label="stratum point, 95% CI" if k == 0 else None)
    ax.text(k + 0.30, e["point"] - 0.0016, f"{e['point']:.4f}", ha="center",
            va="top", fontsize=7)
ax.axhline(1.0, color=C_A, lw=1.2, ls="--", label="arm A baseline = 1.000")
ax.set_xticks(range(len(strata)))
ax.set_xticklabels([f"{sk}\n(n={len(ratios(st, p))})" for sk, st, p in strata],
                   fontsize=7.8)
ax.set_ylabel("relations bitops, arm B / arm A")
ax.set_ylim(0.980, 1.003)
ax.set_title("relcut CROSSMUL: relations ratio by stratum (224 targets, paired)\n"
             "REDUCES in every stratum; reduction grows with the prime  [pcc:unverified]",
             fontsize=9)
ax.legend(fontsize=7, loc="lower left", framealpha=0.95)
ax.grid(axis="y", color=C_GRID, lw=0.6)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig("fig1_per_stratum.svg")
fig.savefig("fig1_per_stratum.png", dpi=110)
plt.close(fig)

# --- Figure 2: pooled phase ratios with CI, and the e2e composition A vs B ----
fig, (axl, axr) = plt.subplots(1, 2, figsize=(7.4, 3.8),
                               gridspec_kw={"width_ratios": [1.25, 1.0]})
# left: pooled B/A ratios with CI, plus e2e (no CI in analysis.json)
keys = [("R_relations", "relations\n(primary)"), ("R_front", "front"),
        ("R_total", "total")]
for i, (key, lab) in enumerate(keys):
    e = E[key]
    axl.bar(i, e["point"], 0.62, color=C_B, edgecolor="black", lw=0.6,
            yerr=yerr(e), capsize=4, ecolor="#333")
    axl.text(i, e["point"] - 0.0012, f"{e['point']:.4f}", ha="center", va="top",
             fontsize=7.3, color="white")
e2e = an["e2e_compose_outside_tables_abc"]["R_e2e_compose_heldout"]
axl.bar(3, e2e, 0.62, color="#7a8aa0", edgecolor="black", lw=0.6)
axl.text(3, e2e - 0.0012, f"{e2e:.4f}", ha="center", va="top", fontsize=7.3,
         color="white")
axl.axhline(1.0, color=C_A, lw=1.2, ls="--", label="arm A baseline = 1.000")
axl.set_xticks(range(4))
axl.set_xticklabels([k[1] for k in keys] + ["e2e compose\n(outside A-C)"],
                    fontsize=7.6)
axl.set_ylabel("counted bitops, arm B / arm A")
axl.set_ylim(0.980, 1.004)
axl.set_title("Pooled ratio dilutes relations -> total -> e2e\n[pcc:unverified]",
              fontsize=8.5)
axl.legend(fontsize=7, loc="lower left", framealpha=0.95)
axl.grid(axis="y", color=C_GRID, lw=0.6)
axl.set_axisbelow(True)
# right: e2e composition (front + descent) A vs B, normalized so A total = 1
ds = an["e2e_compose_outside_tables_abc"]["descent_share_compose_heldout_A"]
front_share = 1.0 - ds
rfront = E["R_front@heldout-1009"]["point"]
comp = {"A": (front_share, ds), "B": (front_share * rfront, ds)}
for i, arm in enumerate(["A", "B"]):
    fr, de = comp[arm]
    axr.bar(i, fr, 0.55, color=C_B if arm == "B" else C_A, edgecolor="black",
            lw=0.6, label="front" if i == 0 else None)
    axr.bar(i, de, 0.55, bottom=fr, color="#c9ccd1", edgecolor="black", lw=0.6,
            label="descent (not credited)" if i == 0 else None)
    axr.text(i, fr / 2, f"{fr:.4f}", ha="center", va="center", fontsize=7.2,
             color="white")
    axr.text(i, fr + de / 2, f"{de:.4f}", ha="center", va="center", fontsize=7.2)
    axr.text(i, fr + de + 0.004, f"total {fr + de:.4f}", ha="center", va="bottom",
             fontsize=7.3)
axr.set_xticks([0, 1])
axr.set_xticklabels(["arm A", "arm B"])
axr.set_ylabel("e2e counted bitops, normalized to arm A = 1")
axr.set_ylim(0.0, 1.08)
axr.set_title("e2e composition, heldout-1009 (n=128)\ndescent unchanged  "
              "[pcc:unverified]", fontsize=8.5)
axr.legend(fontsize=7, loc="lower center", framealpha=0.95)
axr.grid(axis="y", color=C_GRID, lw=0.6)
axr.set_axisbelow(True)
fig.tight_layout()
fig.savefig("fig2_pooled_e2e.svg")
fig.savefig("fig2_pooled_e2e.png", dpi=110)
plt.close(fig)

# --- Figure 3: per-prime reduction vs prime size (the F1 mechanism) -----------
# reduction = 1 - R_relations (fraction of relations bitops removed by the cut)
fig, ax = plt.subplots(figsize=(6.6, 3.9))
ladder = [("ladder-383", 383), ("ladder-661", 661), ("ladder-1009", 1009),
          ("ladder-1511", 1511)]
xs = [p for _, p in ladder]
red = [(1.0 - E["R_relations@" + sk]["point"]) * 100 for sk, _ in ladder]
lo = [(1.0 - E["R_relations@" + sk]["ci95"][1]) * 100 for sk, _ in ladder]
hi = [(1.0 - E["R_relations@" + sk]["ci95"][0]) * 100 for sk, _ in ladder]
yerr3 = [[r - l for r, l in zip(red, lo)], [h - r for h, r in zip(hi, red)]]
ax.errorbar(xs, red, yerr=yerr3, fmt="o-", color=C_B, ms=7, lw=1.6, capsize=4,
            label="ladder strata (fresh public, drand nonce)")
for x, r in zip(xs, red):
    ax.text(x, r + 0.035, f"{r:.3f}%", ha="center", va="bottom", fontsize=7.5)
# heldout-1009 (also p=1009) as a horizontal reference line for cross-check
he = (1.0 - E["R_relations@heldout-1009"]["point"]) * 100
ax.axhline(he, color="#7a8aa0", lw=1.3, ls=":", zorder=1,
           label=f"heldout-1009 reference (n=128): {he:.3f}%")
ax.set_xlabel("ladder prime p")
ax.set_ylabel("relations bitops removed by the cut, 1 - R  (%)")
ax.set_ylim(0.7, 1.75)
ax.set_title("The F_{p^2}-inverse cut removes more as the prime grows\n"
             "one f.inv dropped per base root; its bitop share rises with "
             "bits(p)  [pcc:unverified]", fontsize=9)
ax.legend(fontsize=7.5, loc="upper left", framealpha=0.95)
ax.grid(color=C_GRID, lw=0.6)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig("fig3_reduction_vs_p.svg")
fig.savefig("fig3_reduction_vs_p.png", dpi=110)
plt.close(fig)

print("ok")
