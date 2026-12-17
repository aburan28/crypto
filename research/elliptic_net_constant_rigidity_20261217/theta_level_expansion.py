#!/usr/bin/env python3
"""Level-N theta expansion of the quotient H_b(Z,t) = Theta(Z^b,t)/Theta(Z,t).

Quasi-periodicity: Theta(tZ,t) = -Z^{-1} Theta(Z,t), so
    H_b(tZ,t) = (-1)^{b-1} t^{-T_b} Z^{-N} H_b(Z,t),   N = b^2 - 1.
Writing H_b = sum_w f_w(t) Z^w this forces  f_{w+N} = (-1)^{b-1} t^{w+T_b} f_w,
so H_b is determined by the N series c_r(t) = f_r(t), 0 <= r < N, and
    H_b = sum_{r<N} c_r(t) * vartheta_{N,r}(Z,t),
    vartheta_{N,r} = sum_m (-1)^{(b-1)m} t^{m r + N T_m + m T_b} Z^{r+Nm}.
Question (NOTE.md section 6.1): are the c_r(t) theta-sparse (O(sqrt K) nonzero
coefficients to order K, i.e. finite combinations of partial theta functions
carrying a 1-D half-line) or dense?  Everything is exact over Z, K = 80.
"""
import sys
from collections import defaultdict
K = int(sys.argv[1]) if len(sys.argv) > 1 else 80
def T(l): return l * (l - 1) // 2

def mul(A, B):
    C = defaultdict(lambda: defaultdict(int))
    for m1, A1 in A.items():
        for m2, B1 in B.items():
            if m1 + m2 > K: continue
            d = C[m1 + m2]
            for k1, c1 in A1.items():
                for k2, c2 in B1.items():
                    d[k1 + k2] += c1 * c2
    return {m: {k: c for k, c in d.items() if c} for m, d in C.items()}

theta = defaultdict(dict)
for l in range(-30, 31):
    if T(l) <= K: theta[T(l)][l] = (-1) ** l
Lam = {0: 1}
for a in range(1, K + 1):
    for _ in range(3):
        new = defaultdict(int)
        for m, c in Lam.items():
            new[m] += c
            if m + a <= K: new[m + a] -= c
        Lam = {m: c for m, c in new.items() if c}
# Lambda/Theta via the cone expansion (5.11), nu != 0 part + Theta/(1-Z) (formal in Z, finite per t-order)
recip = defaultdict(lambda: defaultdict(int))
for nu in range(-K - 1, K + 2):
    if nu == 0: continue
    for k in range(-K - 1, K + 2):
        chi = (1 if nu >= 0 else 0) - (1 if k < 0 else 0)
        if chi == 0: continue
        E = T(nu + 1) + nu * k
        if 0 <= E <= K: recip[E][k] += (-1 if nu % 2 else 1) * chi
recip = {m: {k: c for k, c in d.items() if c} for m, d in recip.items()}

def H_coeffs(b):
    """Laurent coefficients f_w(t) of Lambda(t)*H_b(Z,t) mod t^{K+1}: dict w -> dict m -> int."""
    thb = defaultdict(dict)
    for l in range(-30, 31):
        if T(l) <= K: thb[T(l)][b * l] = (-1) ** l
    # Lambda*H_b = Theta(Z^b) * (Lambda/Theta); the nu=0 piece is Theta(Z^b)*Theta(Z)/(1-Z) paired finitely:
    # Theta(Z^b)/(1-Z) = (1+Z+..+Z^{b-1}) * Theta(Z^b)/(1-Z^b) and Theta(w)/(1-w) = J(w) = 1 + t*(...) finite per order.
    # Build J(Z^b): J(w,t) = prod (1-t^a)(1-t^a w)(1-t^a/w).
    J = {0: {0: 1}}
    for a in range(1, K + 1):
        for fac in ({0: {0: 1}, a: {0: -1}}, {0: {0: 1}, a: {b: -1}}, {0: {0: 1}, a: {-b: -1}}):
            J = mul(J, fac)
    geom = {0: {i: 1 for i in range(b)}}
    nu0 = mul(geom, J)              # = Theta(Z^b)/(1-Z) * (1/ (1-t^a)^... ) -- careful: this is Theta(Z^b)/(1-Z^b)*(1+..+Z^{b-1})
    part = mul(thb, recip)          # nu != 0 part times Theta(Z^b)
    tot = defaultdict(lambda: defaultdict(int))
    for src in (nu0, part):
        for m, d in src.items():
            for k, c in d.items(): tot[m][k] += c
    f = defaultdict(dict)
    for m, d in tot.items():
        for w, c in d.items():
            if c: f[w][m] = c
    return f


phi = {0: 1}
for a in range(1, K + 1):
    new = defaultdict(int)
    for m, c in phi.items():
        new[m] += c
        if m + a <= K: new[m + a] -= c
    phi = {m: c for m, c in new.items() if c}
def smul(A, B):
    C = defaultdict(int)
    for m1, c1 in A.items():
        for m2, c2 in B.items():
            if m1 + m2 <= K: C[m1 + m2] += c1 * c2
    return {m: c for m, c in C.items() if c}
def sinv(A):  # inverse of a series with A[0] = 1
    R = {0: 1}
    for m in range(1, K + 1):
        R[m] = -sum(A.get(i, 0) * R[m - i] for i in range(1, m + 1))
    return {m: c for m, c in R.items() if c}
phi_inv = sinv(phi)
def normalised(c, j):  # c * phi^j, j may be negative; c is Lambda*c_r so j=-3 gives c_r itself
    out = dict(c)
    f = phi if j > 0 else phi_inv
    for _ in range(abs(j)): out = smul(out, f)
    return out

def check_and_report(b):
    N = b * b - 1
    eps = (-1) ** (b - 1)
    f = H_coeffs(b)
    ok = True
    for w in range(-3 * N, 3 * N):
        if w + T(b) < 0: continue
        lhs = {m: c for m, c in f.get(w + N, {}).items() if m <= K}
        rhs = {m + w + T(b): eps * c for m, c in f.get(w, {}).items() if m + w + T(b) <= K}
        if lhs != rhs: ok = False; break
    print(f"b={b} N={N} K={K}: quasi-periodicity f_(w+N) = eps t^(w+T_b) f_w: {ok}")
    allw = [w for w in f if f[w]]
    van = [w for w in range(-5 * N, 5 * N) if (w + 1) % (b + 1) == 0]
    van_ok = all(not f.get(w) for w in van)
    nonvan = [w for w in range(-5 * N, 5 * N) if (w + 1) % (b + 1) != 0 and not f.get(w)]
    print(f"  f_w == 0 for all w = -1 mod (b+1) in [-5N,5N): {van_ok}; other vanishing w in that window: {nonvan[:10]}")
    sqrtK = K ** 0.5
    print(f"  density of (Lambda*c_r)*phi^j, nonzero count / (K+1), min over r<N and max over r<N; theta-sparse would be ~{2*sqrtK/(K+1):.2f}")
    for j in (-3, -2, -1, 0, 1, 2, 3):
        dens = []
        for r in range(N):
            if (r + 1) % (b + 1) == 0: continue
            dens.append(len(normalised(f.get(r, {}), j)) / (K + 1))
        print(f"    j={j:+d}: min {min(dens):.2f} max {max(dens):.2f}")
    return f

if __name__ == "__main__":
    for b in (2, 3, 5):
        check_and_report(b)

def dump_sparse(b, j, rs=None):
    N = b * b - 1
    f = H_coeffs(b)
    for r in (rs if rs is not None else range(N)):
        if (r + 1) % (b + 1) == 0: continue
        s = normalised(f.get(r, {}), j)
        items = sorted(s.items())
        print(f"b={b} r={r:2d} phi^{3+j}*c_r: {[(m, c) for m, c in items]}")
