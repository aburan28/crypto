#!/usr/bin/env python3
"""Post-hoc check for NC_U_ANALYSIS.md section 5: the per-label degree of every term of the frozen formula.
Run: python3 -I formula_degrees.py <repo_root>   (reads research/g3_affine_twist_20261121/formulas/f_001000.json; keys indexed with [])"""
import hashlib
import json
import sys

path = sys.argv[1] + "/research/g3_affine_twist_20261121/formulas/f_001000.json"
raw = open(path, "rb").read()
print("sha256", hashlib.sha256(raw).hexdigest())
assert hashlib.sha256(raw).hexdigest() == "548ddebb57813fc4f5ce589e9581a3e4cb3df669b60941f57246c73e0c4e0f62"
fm = json.loads(raw)
pairs = fm["pairs"]
assert len(pairs) == 28
tot = [0] * 8
nterms = 0
for fi, fac in enumerate(fm["formula"]):
    vecs = set()
    for k, v in fac["terms"]:
        d = [0] * 8
        for (a, b), e in zip(pairs, v):
            d[a] += e
            d[b] += e
        vecs.add(tuple(d))
        nterms += 1
    assert len(vecs) == 1, "terms of factor %d have different per-label degrees" % fi
    d = next(iter(vecs))
    tot = [x + y for x, y in zip(tot, d)]
    print("factor", fi, "terms", len(fac["terms"]), "per-label degree", d)
print("factors", len(fm["formula"]), "terms", nterms)
print("sum over factors of per-label degree d_i:", tot, "; weight -D/4 =", [-x / 4 for x in tot])
