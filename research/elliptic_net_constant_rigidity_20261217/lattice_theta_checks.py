#!/usr/bin/env python3
"""Half-line-free theta expansions of the multiplication quotient H_b = Theta(Z^b,t)/Theta(Z,t).

Three exact checks (pure Python, deterministic), all to t-order K:

  L1  For b in {2,3,4,5}: phi(t)^2 * c_r(t) is theta-sparse, where
      H_b = sum_{r<N} c_r(t) vartheta_{N,r}(Z,t), N = b^2-1, phi = prod(1-t^a).
      For b in {6,7,8,9}: phi^3 * c_r has |coefficient of t^m| <= 2 d(m) (weight-1 growth),
      while phi^2 * c_r does not (explodes).  Densities and growth printed.
  L2  For b = 5, odd w: the Laurent coefficients of phi^2 H_5 are EXACTLY a rank-2 lattice
      theta:  [t^n Z^w] phi^2 H_5 = sum_{mu in Z : (3mu^2+3mu w+w^2-w)/12 = n} psi(mu mod 12, w mod 12),
      psi in {0,+-1}; verified as an exact linear system over all n <= K, odd |w| <= 3N.
  L3  c(n,w) of phi^3 H_b is a function of (2Nn - w^2 + (b-1)w, w mod N) and of nothing finer
      for b in {5,7,9} (the gluing modulus is N, as for a lattice theta of index N/2).

Usage: lattice_theta_checks.py [K]   (K=160 takes a few minutes)
"""
import sys
from collections import defaultdict
from fractions import Fraction
K = int(sys.argv[1]) if len(sys.argv) > 1 else 160
_src = open(__file__.replace("lattice_theta_checks.py", "theta_level_expansion.py")).read()
sys.argv = [sys.argv[0], str(K)]
exec(_src.replace('if __name__ == "__main__":', 'if False:'))

def dcount(n): return sum(1 for d in range(1, n + 1) if n % d == 0) if n > 0 else 1

print(f"== L1  (K={K})")
L1_ok = True
for b in (2, 3, 4, 5, 6, 7, 8, 9):
    N = b * b - 1; f = H_coeffs(b)
    rs = [r for r in range(N) if (r + 1) % (b + 1) != 0]
    van = all(not f.get(w) for w in range(-3 * N, 3 * N) if (w + 1) % (b + 1) == 0)
    d2 = [len(normalised(f.get(r, {}), -1)) / (K + 1) for r in rs]
    d3 = [len(f.get(r, {})) / (K + 1) for r in rs]
    g3 = max((abs(c) / dcount(m) for r in rs for m, c in f.get(r, {}).items()), default=0)
    g2 = max((abs(c) for r in rs for c in normalised(f.get(r, {}), -1).values()), default=0)
    sparse2 = max(d2) <= 3.0 * (K ** 0.5) / (K + 1)
    print(f"  b={b:d} N={N:3d}: c_w=0 for w=-1 mod(b+1): {van}; density phi^2 c_r {min(d2):.2f}-{max(d2):.2f} "
          f"(theta-sparse: {sparse2}); density phi^3 c_r {min(d3):.2f}-{max(d3):.2f}; "
          f"max|coeff|/d(m) of phi^3 c_r = {g3:.1f}; max|coeff| of phi^2 c_r = {g2:.0f}")
    L1_ok &= van and (sparse2 if b <= 5 else (g3 <= 2.0 and not sparse2))
print("L1 pattern (b<=5: phi^2 c_r theta-sparse; b>=6: phi^3 c_r weight-1 growth):", L1_ok)

print(f"== L2  (b=5, odd w, K={K})")
b = 5; N = 24; f = H_coeffs(b); W = 3 * N; rho = 12
c = {}
for w in range(-W, W + 1):
    if w % 2 == 0: continue
    for n, v in normalised(f.get(w, {}), -1).items(): c[(n, w)] = int(v)
pts = defaultdict(list)
for w in range(-W, W + 1):
    if w % 2 == 0: continue
    for mu in range(-3 * W, 3 * W + 1):
        num = 3 * mu * mu + 3 * mu * w + w * w - w
        if num % 12 == 0 and 0 <= num // 12 <= K: pts[(num // 12, w)].append(mu)
unk = {}
for k, mus in pts.items():
    for mu in mus: unk.setdefault((mu % rho, k[1] % rho), len(unk))
M = []
for k in set(c) | set(pts):
    r = [Fraction(0)] * len(unk)
    for mu in pts.get(k, []): r[unk[(mu % rho, k[1] % rho)]] += 1
    M.append(r + [Fraction(c.get(k, 0))])
n_unk = len(unk); rr = 0; piv = []
for col in range(n_unk):
    p = next((i for i in range(rr, len(M)) if M[i][col] != 0), None)
    if p is None: continue
    M[rr], M[p] = M[p], M[rr]; pv = M[rr][col]; M[rr] = [x / pv for x in M[rr]]
    for i in range(len(M)):
        if i != rr and M[i][col] != 0:
            fac = M[i][col]; M[i] = [x - fac * y for x, y in zip(M[i], M[rr])]
    piv.append(col); rr += 1
incons = sum(1 for row in M[rr:] if all(x == 0 for x in row[:-1]) and row[-1] != 0)
inv = {v: k for k, v in unk.items()}
sol = {inv[col]: M[i][-1] for i, col in enumerate(piv)}
nonzero_classes = sum(1 for k in set(c) if c[k])
print(f"  equations {len(M)} (nonzero coefficients {nonzero_classes}), unknowns {n_unk}, rank {rr}, inconsistent rows {incons}")
print("  psi(mu mod 12, w mod 12) pivots:", {k: str(v) for k, v in sorted(sol.items())})
L2_ok = incons == 0 and nonzero_classes > 300
print("L2 phi^2 H_5 (odd w) is a rank-2 lattice theta with character mod 12, no half-line:", L2_ok)

print(f"== L3  (K={K})")
L3_ok = True
for b in (5, 7, 9):
    N = b * b - 1; f = H_coeffs(b)
    allpts = {(n, w): 0 for w in range(-3 * N, 3 * N + 1) for n in range(K + 1)}
    for w in range(-3 * N, 3 * N + 1):
        for n, v in f.get(w, {}).items(): allpts[(n, w)] = v
    res = []
    for rho_ in (8, N // 2, N, 2 * N):
        table = {}; bad = 0
        for (n, w), v in allpts.items():
            key = (2 * N * n - w * w + (b - 1) * w, w % rho_)
            if key in table and table[key] != v: bad += 1
            table.setdefault(key, v)
        res.append((rho_, bad))
    ok = res[-1][1] == 0 and res[-2][1] == 0 and all(bad > 0 for _, bad in res[:-2])
    L3_ok &= ok
    print(f"  b={b}: inconsistencies of c(n,w) vs (D', w mod rho): {res}  -> gluing modulus exactly N: {ok}")
print("ALL OK" if (L1_ok and L2_ok and L3_ok) else "SOME CHECK FAILED", {"L1": L1_ok, "L2": L2_ok, "L3": L3_ok})
