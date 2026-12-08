"""
Canary for the multivariate construction/reduction/recovery loop.

f = (x1*x2*x3)^4 - 1, root r = (1,1,1), t = 1, X = 1.
f(r) = 0 exactly, so a short vanishing polynomial is in the row span.
The pipeline must report a hit; otherwise the multivariate harness is broken
and its 0/6 rows at the benchmark are uninformative.
"""
import json
from sage.all import PolynomialRing, ZZ, matrix

P = 2**31 - 1
R3 = PolynomialRing(ZZ, names=("x1", "x2", "x3"))
x1, x2, x3 = R3.gens()
ALPHA = [(a, b, c) for a in range(4) for b in range(4) for c in range(4)]

f = (x1 * x2 * x3) ** 4 - 1
root = (1, 1, 1)
t, X = 1, 1

rows = []
for j in range(t + 1):
    for a in ALPHA:
        rows.append(x1**a[0] * x2**a[1] * x3**a[2] * (f ** j) * (P ** (t - j)))
cols = sorted({tuple(m) for r in rows for m in r.dict()})
idx = {m: i for i, m in enumerate(cols)}
M = []
for r in rows:
    v = [0] * len(cols)
    for m, c in r.dict().items():
        deg = tuple(m)
        v[idx[deg]] = int(c) * X ** sum(deg)
    M.append(v)
Lr = matrix(ZZ, M).LLL()

hits = []
for i in range(Lr.nrows()):
    v = Lr[i]
    h, ok = {}, True
    for j, c in enumerate(v):
        if c:
            m = cols[j]
            den = X ** sum(m)
            if int(c) % den:
                ok = False
                break
            h[m] = int(c) // den
    if not ok:
        continue
    hh = R3({m: ZZ(c) for m, c in h.items()})
    if hh != 0 and int(hh(*root)) == 0:
        hits.append(i)

print(json.dumps({"dim": Lr.nrows(), "cols": Lr.ncols(),
                  "hit_rows": hits, "recovered": bool(hits)}, default=int))
assert hits, "canary failed: the multivariate loop cannot report a known zero"
