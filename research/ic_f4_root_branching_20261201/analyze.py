#!/usr/bin/env python3
"""Derive per-cell paired ratios from raw/*.jsonl -> results.json, figure.svg, sha256 list."""
import json, glob, math, random, hashlib, os, statistics as st
random.seed(7)
here = os.path.dirname(os.path.abspath(__file__))
ARMS = ["base2", "freq", "shrink", "root1", "root2"]

def gm(xs): return math.exp(sum(math.log(x) for x in xs) / len(xs))
def boot(ratios, B=2000):
    n = len(ratios); out = []
    for _ in range(B):
        out.append(gm([ratios[random.randrange(n)] for _ in range(n)]))
    out.sort(); return out[int(.025 * B)], out[int(.975 * B) - 1]

cells = {}; sha = {}; gate = {"attempts": 0}
for f in sorted(glob.glob(f"{here}/raw/*.jsonl")):
    sha[os.path.basename(f)] = hashlib.sha256(open(f, "rb").read()).hexdigest()
    rows = [json.loads(l) for l in open(f) if l.strip()]
    gate["attempts"] += len(rows)
    key = f"a{rows[0]['a']}_n{rows[0]['n']}"
    by = {}
    for r in rows:
        by.setdefault((r["target"], r["arm"]), []).append(r)
    targets = sorted({r["target"] for r in rows})
    def med(t, arm, k): return st.median(x[k] for x in by[(t, arm)])
    cell = {"n": rows[0]["n"], "a": rows[0]["a"], "dim": rows[0]["dim"], "targets": len(targets), "arms": {}}
    unsat = [t for t in targets if by[(t, "base")][0]["roots"] == 0]
    cell["unsat_targets"] = len(unsat)
    tot = sum(med(t, "base", "word_ops") for t in targets)
    cell["unsat_share_base_word_ops"] = sum(med(t, "base", "word_ops") for t in unsat) / tot
    cell["base_ms_median_per_target"] = st.median(med(t, "base", "ms") for t in targets)
    cell["base_word_ops_per_target_mean"] = tot / len(targets)
    for arm in ARMS:
        d = {}
        for metric in ("word_ops", "ms", "reductions", "splits"):
            rat = [max(med(t, arm, metric), 0.5) / max(med(t, "base", metric), 0.5) for t in targets]
            lo, hi = boot(rat)
            d[metric + "_gmean_ratio"] = gm(rat); d[metric + "_ci95"] = [lo, hi]
        tw = sum(med(t, arm, "word_ops") for t in targets)
        d["total_word_ops_ratio"] = tw / tot
        d["unsat_total_word_ops_ratio"] = (sum(med(t, arm, "word_ops") for t in unsat) /
                                           max(1, sum(med(t, "base", "word_ops") for t in unsat)))
        d["censored_attempts"] = sum(1 for t in targets for x in by[(t, arm)] if x["exhausted"])
        d["attempts"] = sum(len(by[(t, arm)]) for t in targets)
        cell["arms"][arm] = d
    # base repeatability of counted work across reps (native word ops deterministic?)
    cell["base_native_ops_repeatable"] = all(len({x["native_word_ops"] for x in by[(t, "base")]}) == 1 for t in targets)
    cells[key] = cell
res = {"status": "measured (single host, L0 development, [pcc:unverified])", "raw_sha256": sha, "attempts": gate["attempts"], "cells": cells}
json.dump(res, open(f"{here}/results.json", "w"), indent=1)

# parent-base byte check: same targets/reps -> base word_ops must equal the parent's raw rows
par = os.path.join(here, "..", "ic_f4_node_branching_20261201", "raw")
pm = {"checked": 0, "equal": 0, "missing_parent": 0}
for f in sorted(glob.glob(f"{here}/raw/*.jsonl")):
    pf = os.path.join(par, os.path.basename(f))
    if not os.path.exists(pf): pm["missing_parent"] += 1; continue
    pr = {(r["target"], r["rep"]): r["word_ops"] for r in map(json.loads, filter(str.strip, open(pf))) if r["arm"] == "base"}
    for r in map(json.loads, filter(str.strip, open(f))):
        if r["arm"] == "base" and (r["target"], r["rep"]) in pr:
            pm["checked"] += 1; pm["equal"] += pr[(r["target"], r["rep"])] == r["word_ops"]
res["parent_base_word_ops_check"] = pm
# predictions
def n_le1(arm): return sum(1 for c in cells.values() if c["arms"][arm]["word_ops_gmean_ratio"] <= 1.0)
def n_gt1(arm): return sum(1 for c in cells.values() if c["arms"][arm]["word_ops_gmean_ratio"] > 1.0)
res["predictions"] = {
  "P2_AA_max_dev": max(abs(c["arms"]["base2"]["word_ops_gmean_ratio"] - 1) for c in cells.values()),
  "P3_root1_cells_le_1": n_le1("root1"), "P3_root2_cells_le_1": n_le1("root2"),
  "P4_cells_upper_ci_lt_1": {a: [k for k, c in cells.items() if c["arms"][a]["word_ops_ci95"][1] < 1] for a in ("root1", "root2")},
  "P5_root1_max_ratio": max(c["arms"]["root1"]["word_ops_gmean_ratio"] for c in cells.values()),
  "P5_root2_ge_root1_cells": sum(1 for c in cells.values() if c["arms"]["root2"]["word_ops_gmean_ratio"] >= c["arms"]["root1"]["word_ops_gmean_ratio"]),
  "kill_cells_gt_1": {"root1": n_gt1("root1"), "root2": n_gt1("root2")},
}
json.dump(res, open(f"{here}/results.json", "w"), indent=1)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
keys = sorted(cells, key=lambda k: (cells[k]["n"], cells[k]["a"]))
colors = {"base2": "#888", "freq": "#c33", "shrink": "#36c", "root1": "#2a2", "root2": "#e90"}
fig, ax = plt.subplots(figsize=(10, 4.2))
bw = 0.16
for j, arm in enumerate(ARMS):
    xs = [i + (j - 2) * bw for i in range(len(keys))]
    ax.bar(xs, [cells[k]["arms"][arm]["word_ops_gmean_ratio"] for k in keys], bw, label=arm, color=colors[arm])
ax.axhline(1, color="k", lw=1); ax.set_yscale("log")
ax.set_xticks(range(len(keys))); ax.set_xticklabels([f"K({cells[k]['a']},{cells[k]['n']})" for k in keys])
ax.set_ylabel("word ops, arm / base (gmean)"); ax.set_title("Root-only vs per-node look-ahead branching [pcc:unverified]")
ax.legend(ncol=5, fontsize=8); fig.tight_layout(); fig.savefig(f"{here}/figure.svg")
print(json.dumps({k: {a: (round(v["word_ops_gmean_ratio"], 3), round(v["ms_gmean_ratio"], 3), v["censored_attempts"]) for a, v in c["arms"].items()} | {"unsat_share": round(c["unsat_share_base_word_ops"], 3)} for k, c in cells.items()}, indent=1))
