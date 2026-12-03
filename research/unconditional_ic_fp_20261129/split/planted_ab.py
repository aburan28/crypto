#!/usr/bin/env python3
"""Paired arms on PLANTED m = 4 instances (x_R = x(P1+..+P4), rational P_i, x(P_i) in mu_k), b in {12, 14},
instances i = 0..3, arm order alternating, A/A repeat; gate = equal X-projections across arms and planted
tuple found. Seeds: sha256("split-ab/v1|planted|b|i")."""
import json
from split_ab import instance, full_poly, systems, rng_for
from split_ab_f4 import run_arm, sqrt_ts
from tree_planted import add

rows = []
for b in (12, 14):
    for i in range(4):
        inst = instance(b, 4, i); p, A, B = inst["p"], inst["A"], inst["B"]
        rat = [x for x in inst["mu"] if pow((x ** 3 + A * x + B) % p, (p - 1) // 2, p) == 1]
        r = rng_for("planted", b, i); xs = [r.choice(rat) for _ in range(4)]
        S = None
        for x in xs: S = add(S, (x, sqrt_ts((x ** 3 + A * x + B) % p, p)), p, A)
        inst["xR"] = S[0]
        fullp, _ = full_poly(inst); sysd = systems(inst, fullp)
        order = ["full", "chain", "tree"] if i % 2 == 0 else ["tree", "chain", "full"]
        order.append(order[0]); res, proj = [], {}
        for a in order:
            v, ps = sysd[a]; x = run_arm(v, ps, p, 2 * inst["k"] + 16, 180)
            if x["status"] == "ok": proj.setdefault(a, set()).update(tuple(s[:4]) for s in x["solutions"])
            x.pop("solutions", None); x["arm"] = a; res.append(x)
        sets = list(proj.values())
        gate = all(s == sets[0] for s in sets) and all(tuple(xs) in s for s in sets) if sets else None
        row = dict(b=b, i=i, k=inst["k"], p=p, planted=xs, n_proj=len(sets[0]) if sets else None, gate=gate, runs=res)
        rows.append(row)
        print(b, i, [(x["arm"], x["status"], round(x["wall_s"], 2)) for x in res], "proj", row["n_proj"], "gate", gate, flush=True)
json.dump(rows, open("planted_ab_out.json", "w"), indent=1)
