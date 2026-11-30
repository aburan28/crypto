#!/usr/bin/env python3
"""Output identity, base vs candidate: (a) split_semaev_f4 solution sets and verdicts on every Semaev system
of ab.py plus the planted m = 4 instances; (b) f4_fp_bench basis fingerprints on its standard and large suites."""
import json, os, subprocess, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "split"))
from split_ab import instance, full_poly, systems
from split_ab_f4 import terms
from ab import sysfile, ENV, HERE
def solve(binary, path):
    out = subprocess.run([binary, path], capture_output=True, text=True, env=ENV, timeout=900)
    r = json.loads(out.stdout.strip().splitlines()[-1]); return r["verdict"], sorted(map(tuple, r["solutions"]))
jobs = [(3, b, i, "full") for b in (13, 14) for i in range(4)] + [(3, 13, i, "chain") for i in range(2)] + [(4, b, i, a) for b in (12, 13) for i in range(2) for a in ("tree", "full", "chain")]
ok = 0; res = []
for m, b, i, arm in jobs:
    inst = instance(b, m, i); path = sysfile(inst, arm)
    a = solve(os.path.join(HERE, "bin/base_split_semaev_f4"), path); c = solve(os.path.join(HERE, "bin/cand_split_semaev_f4"), path)
    os.unlink(path); same = a == c; ok += same
    res.append(dict(m=m, b=b, i=i, arm=arm, verdict=a[0], n_solutions=len(a[1]), identical=same)); print(res[-1], flush=True)
# planted (decompositions exist) via the tree_planted construction
from tree_planted import add
from split_ab import rng_for
from split_ab_f4 import sqrt_ts
import tempfile
for b, i in [(12, 0), (12, 1), (14, 0)]:
    inst = instance(b, 4, i); p, A, B = inst["p"], inst["A"], inst["B"]
    rat = [x for x in inst["mu"] if pow((x ** 3 + A * x + B) % p, (p - 1) // 2, p) == 1]
    r = rng_for("planted", b, i); xs = [r.choice(rat) for _ in range(4)]; S = None
    for x in xs: S = add(S, (x, sqrt_ts((x ** 3 + A * x + B) % p, p)), p, A)
    inst["xR"] = S[0]
    for arm in ("tree", "full"):
        path = sysfile(inst, arm)
        a = solve(os.path.join(HERE, "bin/base_split_semaev_f4"), path); c = solve(os.path.join(HERE, "bin/cand_split_semaev_f4"), path)
        os.unlink(path); same = a == c; ok += same
        res.append(dict(planted=True, b=b, i=i, arm=arm, verdict=a[0], n_solutions=len(a[1]), identical=same)); print(res[-1], flush=True)
bench = {}
for tag in ("base", "cand"):
    out = subprocess.run([os.path.join(HERE, f"bin/{tag}_f4_fp_bench"), "1", "large"], capture_output=True, text=True, env=ENV, timeout=3600).stdout
    bench[tag] = {}
    for line in out.splitlines():
        try: d = json.loads(line)
        except Exception: continue
        bench[tag][d["case"]] = [d.get("basis_fp"), d.get("solve_fp"), d.get("field_ops"), d.get("steps"), d.get("max_rows"), d.get("max_cols")]
same_bench = bench["base"] == bench["cand"] and len(bench["base"]) > 0
print("bench fingerprints identical:", same_bench, "cases:", len(bench["base"]))
json.dump(dict(systems=res, systems_identical=ok, systems_total=len(res), bench=bench, bench_identical=same_bench), open(os.path.join(HERE, "identity_out.json"), "w"), indent=1)
