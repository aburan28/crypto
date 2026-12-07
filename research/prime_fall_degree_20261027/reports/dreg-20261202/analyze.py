"""Amendment 36: tabulate D_reg and the syzygy-based first fall degree against the recorded ffd and d_F.

Usage: python3 -I analyze.py RUNS_DIR OUT_DIR
Reads RUNS_DIR/*.jsonl (pkm_tower_pilot --engine dreg rows) and ../growth-law-20261115/data.json (recorded
medians), checks rank_koszul <= dim_syz on every syzygy row (Amendment 36 check), writes table.json and
fig_dreg.{svg,png}. Every number [pcc:unverified].
"""
import glob, json, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

runs, out = sys.argv[1], sys.argv[2]
here = os.path.dirname(os.path.abspath(__file__))
rec = json.load(open(os.path.join(here, "..", "growth-law-20261115", "data.json")))
rows = []
for f in sorted(glob.glob(os.path.join(runs, "*.jsonl"))):
    for line in open(f):
        r = json.loads(line)
        if "dreg_reached" not in r or "kind" not in r:
            continue
        rows.append(r)
# Check 2 (Amendment 36): below the least top degree the ideal is empty, so HF(d) is the square-free count
# n_tower choose d (free variables add sum_k C(n_tower,k) C(n_free+d-k-1, d-k)).
from math import comb
def mon_exact(nt, nf, d):
    if nf == 0:
        return comb(nt, d)
    return sum(comb(nt, k) * comb(nf + d - k - 1, d - k) for k in range(0, min(d, nt) + 1))
hf_check = [(r["kind"], r["m"], r["t"], r["target_index"], d) for r in rows
            for d in range(0, min(r["top_degrees"])) if d < len(r["hilbert_function"])
            and r["hilbert_function"][d] != mon_exact(r["n_tower"], r["n_free"], d)]
violations = [(r["kind"], r["m"], r["t"], r["target_index"], s["d"]) for r in rows for s in r["syzygies"]
              if s["rank_koszul"] > s["dim_syz"] or s["rank_koszul_plus"] > s["dim_syz"]]

def rec_dF(m, t):
    d = rec["kummer_dF"].get(str(m))
    if not d or t not in d["t"]:
        return None
    return d["dF"][d["t"].index(t)]

def rec_ffd(m, t):
    return 4 if t >= 2 else 3

def hf_tail_nondecreasing(hf):
    return len(hf) >= 3 and hf[-1] >= hf[-2] >= hf[-3] and hf[-1] > 0

cells = {}
for r in rows:
    key = (r["kind"], r["m"], r["t"])
    cells.setdefault(key, []).append(r)
table = []
for (kind, m, t), rs in sorted(cells.items()):
    rs.sort(key=lambda r: r["target_index"])
    def lower_median(vals):
        v = sorted(x for x in vals)
        return v[0] if len(v) == 2 else v[len(v) // 2]
    dregs = [r["dreg"] for r in rs]
    if all(d is not None for d in dregs):
        dreg = lower_median(dregs)
    else:
        no_reg = all(hf_tail_nondecreasing(r["hilbert_function"]) for r in rs if r["dreg"] is None)
        reached = min(r["dreg_reached"] for r in rs)
        dreg = (f"none (HF non-decreasing to {reached})" if (no_reg and rs[0]["n_free"] > 0)
                else f">{reached}")
    syz_k = [r["ffd_syz_koszul"] for r in rs]
    syz_kp = [r["ffd_syz_koszul_plus"] for r in rs]
    table.append({
        "kind": kind, "m": m, "t": t, "N": m * t, "n_tower": rs[0]["n_tower"], "n_free": rs[0]["n_free"],
        "draws": len(rs), "dreg_per_draw": dregs, "dreg": dreg,
        "hf_per_draw": [r["hilbert_function"] for r in rs],
        "ffd_syz_koszul_per_draw": syz_k, "ffd_syz_koszul_plus_per_draw": syz_kp,
        "ffd_operational_recorded": rec_ffd(m, t) if kind == "kummer" else None,
        "dF_recorded_median": rec_dF(m, t) if kind == "kummer" else None,
        "top_degrees": rs[0]["top_degrees"], "top_rules_a_nonzero": rs[0]["top_rules_a_nonzero"],
    })
json.dump({"schema": "pfd-dreg-a36/v1", "violations": violations, "hf_check_failures": hf_check, "rows": len(rows), "cells": table},
          open(os.path.join(out, "table.json"), "w"), indent=1)
print(f"rows {len(rows)}, cells {len(table)}, rank_koszul>dim_syz violations: {len(violations)}, HF-below-generators check failures: {len(hf_check)}")
for c in table:
    print(f"{c['kind']:8} m={c['m']} t={c['t']:2} N={c['N']:2} free={c['n_free']} D_reg={str(c['dreg']):28} "
          f"ffd_syz^K={c['ffd_syz_koszul_per_draw']} ^K+={c['ffd_syz_koszul_plus_per_draw']} "
          f"ffd_rec={c['ffd_operational_recorded']} dF_rec={c['dF_recorded_median']}")

# Figure: per m, D_reg (exact filled, bound open), syzygy ffd, recorded d_F, against t.
panels = [("kummer", m) for m in sorted({c["m"] for c in table if c["kind"] == "kummer"})] + [("isogeny", 2)]
fig, axes = plt.subplots(1, len(panels), figsize=(3.4 * len(panels), 3.6), squeeze=False)
for ax, (kind, m) in zip(axes[0], panels):
    cs = [c for c in table if c["kind"] == kind and c["m"] == m]
    ts = [c["t"] for c in cs]
    ex = [(c["t"], c["dreg"]) for c in cs if isinstance(c["dreg"], int)]
    bd = [(c["t"], int(c["dreg"][1:])) for c in cs if isinstance(c["dreg"], str) and c["dreg"].startswith(">")]
    if ex: ax.plot(*zip(*ex), "-o", color="#d1242f", label="D_reg (top-part HF)")
    if bd: ax.plot(*zip(*bd), "^", mfc="none", color="#d1242f", ms=8, label="D_reg > (bound)")
    nr = [c["t"] for c in cs if isinstance(c["dreg"], str) and c["dreg"].startswith("none")]
    if nr: ax.plot(nr, [14.6] * len(nr), "x", color="#d1242f", ms=8, label="no D_reg (HF stalls)")
    ax.plot(ts, [min(c["ffd_syz_koszul_per_draw"]) if None not in c["ffd_syz_koszul_per_draw"] else float("nan")
                 for c in cs], "-s", color="#1a7f37", label="ffd (syzygy, Koszul)")
    ffd_rec = [c["ffd_operational_recorded"] if kind == "kummer" else 5 for c in cs]
    ax.plot(ts, ffd_rec, ":", color="#1a7f37", lw=2, label="ffd (operational, recorded)")
    dfx = [(c["t"], c["dF_recorded_median"]) for c in cs if isinstance(c["dF_recorded_median"], int)]
    if dfx: ax.plot(*zip(*dfx), "-D", color="#1f6feb", label="d_F = D (recorded)")
    ax.set_title(f"{kind} m = {m}" + (" (p = 786433)" if kind == "isogeny" else ""), fontsize=9)
    ax.set_ylim(2, 15.5); ax.set_xlabel("tower height t"); ax.grid(alpha=0.3)
axes[0][0].set_ylabel("degree")
h, l = axes[0][1].get_legend_handles_labels(); h0, l0 = axes[0][0].get_legend_handles_labels()
seen = dict(zip(l0 + l, h0 + h)); fig.legend(seen.values(), seen.keys(), loc="upper center", ncol=6, fontsize=7, bbox_to_anchor=(0.5, 1.07))
fig.text(0.5, -0.03, "Kummer p = 2013265921, isogeny p = 786433 (Amendment 37); two draws per cell (lower median). Amendment 36. [pcc:unverified]", ha="center", fontsize=8)
fig.tight_layout()
for ext in ("svg", "png"):
    fig.savefig(os.path.join(out, f"fig_dreg.{ext}"), dpi=(72 if ext == "png" else 150), bbox_inches="tight")
