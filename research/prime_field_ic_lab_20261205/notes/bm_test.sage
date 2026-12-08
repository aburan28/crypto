p = 1009
F = GF(p)
E = EllipticCurve(F, [0, 7])

def bm(s, p):
    C = [1]; B = [1]; L = 0; m = 1; b = 1
    for n in range(len(s)):
        d = s[n] % p
        for i in range(1, L+1):
            d = (d + C[i]*s[n-i]) % p
        if d == 0:
            m += 1
        else:
            T = C[:]
            coef = d * pow(b, p-2, p) % p
            need = len(B) + m
            if len(C) < need: C += [0]*(need-len(C))
            for j in range(len(B)):
                C[j+m] = (C[j+m] - coef*B[j]) % p
            if 2*L <= n:
                L = n + 1 - L; B = T; b = d; m = 1
            else:
                m += 1
    return L

B = 60
byx = {}
for P in E.points():
    if P.is_zero(): continue
    byx.setdefault(int(P[0]), P)
pts = [(int(byx[x][0]), int(byx[x][1])) for x in sorted(byx)[:B]]
print("points", len(pts))

coords = [
    [P[0] for P in pts],                 # x
    [2*P[1] % p for P in pts],           # 2y
    [(6*P[0]*P[0] + 0) % p for P in pts],# wp''
    [(24*P[0]*P[1]) % p for P in pts],   # wp'''
]
for i, s in enumerate(coords):
    print(f"jet {i}: BM linear complexity = {bm(s, p)} / {B}")

import random
random.seed("bm")
vals = []
for _ in range(10):
    s = [random.randrange(p) for _ in range(B)]
    vals.append(bm(s, p))
print("random BM mean", sum(vals)/len(vals), "values", vals)
