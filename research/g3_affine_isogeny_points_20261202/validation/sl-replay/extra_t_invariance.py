#!/usr/bin/env python3
"""Extra observation (not part of the requested comparison). The negative control NC-U evaluates the replay at
t' = t + 1 (mod p). Recompute the label at t' with c' = f(t') and compare with the recorded label at t.
Run with: python3 -I extra_t_invariance.py <census_main.jsonl> <census_aa.jsonl> <out/NC-U_CENSUS.jsonl>
Every key read is indexed with [] (a missing key raises)."""
import json
import sys

def chi(x, p):
    x %= p
    if x == 0:
        return 0
    return 1 if pow(x, (p - 1) // 2, p) == 1 else -1

panels = {"P_MAIN": [json.loads(l) for l in open(sys.argv[1])], "P_AA": [json.loads(l) for l in open(sys.argv[2])]}
tot = agree = deg = 0
byp = {}
for l in open(sys.argv[3]):
    o = json.loads(l)
    row = panels[o["panel"]][o["row"]]
    p = row["p"]
    assert o["p"] == p and o["t"] == row["t"] and o["c_rec"] == row["c"]
    f = row["f"]
    t2 = (o["t"] + 1) % p
    c2 = sum(cf * pow(t2, i, p) for i, cf in enumerate(f)) % p
    rec = [k for k in row["kernels"] if k["L"] == o["L"]][0]
    if o["val"] is None or rec["val"] == 0 or o["val"] == 0:
        deg += 1
        continue
    kappa = chi(-1, p)
    lab2 = "jac" if kappa * chi(c2, p) * chi(o["val"], p) == 1 else "twist"
    tot += 1
    a = lab2 == rec["label"]
    agree += a
    e = byp.setdefault(p, [0, 0])
    e[0] += 1
    e[1] += a
print("kernels compared (both values non-zero):", tot, "label at t+1 equals recorded label at t:", agree, "skipped (zero or not in F_p):", deg)
for p in sorted(byp):
    print(" p", p, byp[p][1], "/", byp[p][0])
