#!/usr/bin/env python3
"""Coefficient-box check of exact relations against the Lemma 3H cutoff.  [pcc:unverified]"""
import json, glob, math, sys, os
sys.path.insert(0, "/home/user/crypto/research/prime_field_ic_closure_20261112/finish/lifting/followup_20261118_lift_height/code")
from bounds_hermite import gamma
RHO0 = {7: 32.6, 8: 10.8, 9: 4.94}
def C(k, rho): return 1 if k == 0 else math.floor((gamma(k) * rho) ** (k / 2))
out = []
for f in sorted(glob.glob(sys.argv[1] + "/*.jsonl")):
    for l in open(f):
        d = json.loads(l)
        if d.get("verified") != "exact": continue
        n = d["rel"]; k = sum(1 for x in n if x) - 1; r = d["r"]
        rho0 = RHO0.get(r)
        row = dict(file=os.path.basename(f), bits=d["bits"], r=r, rel=n, k=k, maxn=max(map(abs, n)),
                   C=C(k, rho0) if rho0 else None)
        row["inside"] = None if rho0 is None else row["maxn"] <= row["C"]
        out.append(row)
json.dump(out, open(sys.argv[2], "w"), indent=1)
chk = [o for o in out if o["inside"] is not None]
print(len(out), "exact relations;", len(chk), "with r>=7;", "COEFF-INSIDE" if all(o["inside"] for o in chk) else "COEFF-OUTSIDE")
for o in chk: print(o["bits"], o["r"], o["k"], o["maxn"], o["C"], o["inside"])
