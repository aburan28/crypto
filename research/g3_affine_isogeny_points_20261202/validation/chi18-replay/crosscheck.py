#!/usr/bin/env python3
"""Post-hoc cross-check of values_main.jsonl (written by the Rust binary) against the
study's recorded data.  Independent of the Rust comparison code.  Run: python3 -I crosscheck.py
Every record key is indexed with [] (a missing key raises)."""
import json, sys
ROOT = "/home/user/crypto/research/g3_affine_twist_20261121"
V = "/home/user/crypto/research/g3_affine_isogeny_points_20261202/validation/chi18-replay/values_main.jsonl"
rows = [json.loads(l) for l in open(ROOT + "/data/main.jsonl")]
mine = [json.loads(l) for l in open(V)]
idx = {}
for m in mine:
    k = (m["row"], m["eval"])
    assert k not in idx, "duplicate"
    idx[k] = m
n = mism = 0
def leg(x, p):
    x %= p
    return 0 if x == 0 else (1 if pow(x, (p - 1) // 2, p) == 1 else -1)
def compare(flip=None):
    n = mism = 0
    for ri, r in enumerate(rows):
        for ei, e in enumerate(r["evals"]):
            m = idx[(ri, ei)]
            assert m["p"] == r["p"] and m["t"] == e["t"]
            v = m["val"]
            if flip == (ri, ei):
                v = (v + 1) % r["p"]
            n += 1
            mism += (v != e["val"])
    return n, mism
n, mism = compare()
assert n == len(mine) == 1680
print("compared", n, "mismatches", mism)
n2, mism2 = compare(flip=(1234, 0))
print("self-test: one value changed by +1 mod p ->", mism2, "mismatch (must be 1)")
cnt = {}
for ri, r in enumerate(rows):
    p = r["p"]; e = r["evals"][0]; v = idx[(ri, 0)]["val"]
    s = 0 if v == 0 else leg(p - 1, p) * leg(e["c"], p) * leg(v, p)
    c = cnt.setdefault(p, [0, 0, 0])
    c[0 if s == 1 else (1 if s == -1 else 2)] += 1
tot = [sum(c[i] for c in cnt.values()) for i in range(3)]
summ = json.load(open(ROOT + "/data/summary.json"))["main"]
ok = True
for p, c in sorted(cnt.items()):
    rec = summ["per_prime"][str(p)]
    good = (c[0], c[1], c[2]) == (rec["jac"], rec["twist"], rec["degenerate"])
    ok &= good
    print(p, "jac/twist/deg", c, "recorded", (rec["jac"], rec["twist"], rec["degenerate"]), "OK" if good else "DIFF")
a = summ["all"]
good = tuple(tot) == (a["jac"], a["twist"], a["degenerate"])
ok &= good
print("total", tot, "recorded", (a["jac"], a["twist"], a["degenerate"]), "OK" if good else "DIFF")
print("RESULT", "PASS" if (mism == 0 and mism2 == 1 and ok) else "FAIL")
