#!/usr/bin/env python3
"""Paired before/after timing and output identity for the f4_fp memory-traffic fixes.

Binaries: bin/base_* (built from the unmodified source at the base commit) and bin/cand_* (with the fixes).
Workload: FULL m = 3 systems (b = 13, 14, 15, instances 0-3) and m = 4 TREE and FULL (b = 12, 13,
instances 0-1) from ../split, same seeds.  Order per instance: base, cand, cand, base (ABBA), so each
arm gets two runs and drift cancels; the A/A control is base-vs-base on the two base runs.
Identity: both binaries must return the same solution set (solve) on every system."""
import json, os, subprocess, sys, tempfile, statistics as st
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "split"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "f4_vs_msolve"))
from split_ab import instance, full_poly, systems
from split_ab_f4 import terms
ENV = dict(os.environ, RAYON_NUM_THREADS="1")
HERE = os.path.dirname(os.path.abspath(__file__))

def run(binary, path):
    out = subprocess.run([binary, "solve", path], capture_output=True, text=True, env=ENV, timeout=900)
    return json.loads(out.stdout.strip().splitlines()[-1])

def sysfile(inst, arm):
    fullp, _ = full_poly(inst); v, ps = systems(inst, fullp)[arm]
    body = {"p": inst["p"], "n_vars": len(v), "polys": [terms(v, q, inst["p"]) for q in ps],
            "max_degree": 2 * inst["k"] + 16, "deadline_s": 900}
    f = tempfile.NamedTemporaryFile("w", suffix=".json", delete=False); json.dump(body, f); f.close(); return f.name

if __name__ == "__main__":
    base, cand = os.path.join(HERE, "bin/base_f4_profile_semaev"), os.path.join(HERE, "bin/cand_f4_profile_semaev")
    jobs = [(3, b, i, "full") for b in (13, 14, 15) for i in range(4)] + [(4, b, i, a) for b in (12, 13) for i in range(2) for a in ("tree", "full")]
    rows = []
    for m, b, i, arm in jobs:
        inst = instance(b, m, i); path = sysfile(inst, arm)
        r = [run(base, path), run(cand, path), run(cand, path), run(base, path)]
        os.unlink(path)
        # identity on the full solution set requires the solutions; f4_profile_semaev solve does not print them,
        # so identity is checked separately with split_semaev_f4 (see identity.py)
        tb, tc = [r[0]["wall_s"], r[3]["wall_s"]], [r[1]["wall_s"], r[2]["wall_s"]]
        same_shape = all(r[0][k] == x[k] for x in r for k in ("f4_runs", "solving_degree", "max_rows", "max_cols"))
        row = dict(m=m, b=b, i=i, arm=arm, base=tb, cand=tc, ratio=min(tc) / min(tb), aa=abs(tb[0] - tb[1]) / max(tb), same_shape=same_shape)
        rows.append(row); print(json.dumps(row), flush=True)
        json.dump(rows, open(os.path.join(HERE, "ab_out.json"), "w"), indent=0)
    for key in sorted({(r["m"], r["b"], r["arm"]) for r in rows}):
        rs = [r for r in rows if (r["m"], r["b"], r["arm"]) == key]
        print(key, "median cand/base", round(st.median(r["ratio"] for r in rs), 3), "max A/A", round(max(r["aa"] for r in rs), 3), "shape identical", all(r["same_shape"] for r in rs))
