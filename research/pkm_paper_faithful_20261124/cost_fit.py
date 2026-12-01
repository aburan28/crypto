#!/usr/bin/env python3
"""Fit the F4 tower-engine cost per solve on the density-1 ridge points and
price the rho crossover under each fitted law.

Points are (m, t, V, D, seconds) from `pkm_tower_pilot --engine tower`, planted,
tower order. V = m*t + (m-2) tower variables plus chain unknowns; D is the
reported solving degree (`Dmax`). Times marked contended ran at nice 15 beside
two competitors; they are converted to solo-equivalent with the contention
factor measured on the (4,3) pair (26.96 s contended / 5.34 s solo).

Usage: `python3 cost_fit.py`            fit and print
       `python3 cost_fit.py --add m t V D seconds [--contended]`
                                          append a point (in memory only; edit
                                          POINTS below to persist it)
"""
import math, sys

LN2 = math.log(2)
def log2C(n, k): return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)) / LN2

# (m, t, V, D, seconds, contended)
POINTS = [
    (2, 5, 10, 4,    0.0344, False),
    (3, 4, 13, 6,    1.2464, False),
    (4, 3, 14, 7,    5.3384, False),
    (4, 3, 14, 7,   26.9577, True),   # matched contended control
    (4, 4, 18, 7, 2902.5848, True),
    (5, 3, 18, 8, 1453.2604, False),
]

def solve(A, b):
    """Least squares via normal equations with Gaussian elimination."""
    n = len(A[0]); M = [[sum(A[r][i] * A[r][j] for r in range(len(A))) for j in range(n)] +
                       [sum(A[r][i] * b[r] for r in range(len(A)))] for i in range(n)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(M[r][i])); M[i], M[p] = M[p], M[i]
        for r in range(n):
            if r != i and M[i][i] != 0:
                f = M[r][i] / M[i][i]
                M[r] = [x - f * y for x, y in zip(M[r], M[i])]
    return [M[i][n] / M[i][i] for i in range(n)]

def contention_factor(pts):
    solo = [p for p in pts if p[:2] == (4, 3) and not p[5]]
    cont = [p for p in pts if p[:2] == (4, 3) and p[5]]
    return (cont[0][4] / solo[0][4]) if solo and cont else 1.0

def main():
    pts = POINTS
    if "--add" in sys.argv:
        i = sys.argv.index("--add"); v = sys.argv[i + 1:i + 6]
        pts = pts + [(int(v[0]), int(v[1]), int(v[2]), int(v[3]), float(v[4]), "--contended" in sys.argv)]
    cf = contention_factor(pts)
    data = [(p[2], p[3], math.log2(p[4] / (cf if p[5] else 1.0))) for p in pts]
    print(f"points: {len(data)}  contention factor (4,3): {cf:.2f}x")
    print(f"{'m':>2} {'t':>2} {'V':>3} {'D':>2} {'log2 T_solo':>12} {'contended':>9}")
    for p in pts:
        print(f"{p[0]:>2} {p[1]:>2} {p[2]:>3} {p[3]:>2} {math.log2(p[4]/(cf if p[5] else 1)):>12.2f} {str(p[5]):>9}")

    # Model A: power law in the monomial count with a per-degree factor:
    #   log2 T = a + e*log2 C(V+D, D) + k*D
    A = [[1.0, log2C(V + D, D), D] for V, D, _ in data]; b = [y for _, _, y in data]
    aA, eA, kA = solve(A, b)
    resA = [y - (aA + eA * log2C(V + D, D) + kA * D) for (V, D, y) in data]
    # Model B: log-linear in V and D (pessimistic: exponential in the variable count)
    B = [[1.0, V, D] for V, D, _ in data]
    aB, bB, cB = solve(B, b)
    resB = [y - (aB + bB * V + cB * D) for (V, D, y) in data]
    print(f"\nModel A  log2 T = a + e*log2C(V+D,D) + k*D :  e = {eA:.2f}  k = {kA:+.2f}  rms resid = {math.sqrt(sum(r*r for r in resA)/len(resA)):.2f}")
    print(f"Model B  log2 T = a + b*V + c*D            :  b = {bB:.2f}  c = {cB:+.2f}  rms resid = {math.sqrt(sum(r*r for r in resB)/len(resB)):.2f}")

    def costA(V, D): return aA + eA * log2C(V + D, D) + kA * D
    def costB(V, D): return aB + bB * V + cB * D
    def best(L, cost):
        out = []
        for m in range(2, 13):
            n0 = (L + math.log2(math.factorial(m))) / m; V = m * n0 + (m - 2); D = m + 3
            g = (n0 - 1) + cost(V, D); la = 2.5 * n0
            out.append((max(g, la) + math.log2(1 + 2 ** -abs(g - la)), m))
        return min(out)
    for name, cost in (("A (power law)", costA), ("B (log-linear)", costB)):
        print(f"\n{name}: {'L':>4} {'m*':>3} {'log2 IC':>9} {'log2 rho':>9}")
        for L in (192, 256, 384, 512, 656, 1024):
            t, m = best(L, cost); print(f"        {L:>4} {m:>3} {t:>9.1f} {0.5*L:>9.1f}")
        lo, hi = 200.0, 4000.0; tie = None
        for _ in range(60):
            mid = (lo + hi) / 2
            if best(mid, cost)[0] > 0.5 * mid: lo = mid
            else: hi = mid
        tie = hi if hi < 3999 else None
        print(f"        crossover: " + (f"L = {tie:.0f}, m* = {best(tie, cost)[1]}" if tie else "none below L = 4000"))

if __name__ == "__main__":
    main()
