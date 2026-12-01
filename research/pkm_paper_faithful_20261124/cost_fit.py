#!/usr/bin/env python3
"""Fit the F4 tower-engine cost per solve on the density-1 ridge and price the
rho crossover.

Two unit systems, two lessons:

- WALL points (seconds) are contaminated: `nice 15` contention and a measured
  3.4-17 G-muladds/s throughput drift with matrix shape make wall ratios
  across differently-shaped runs unreliable. They are kept for the record.
- WORK points (muladds, summed over the tower cell's trace steps; ladder
  controls separated by matrix width) are the sound unit. Caveat: the F4's
  degrees interleave within a run, so only cell TOTALS are meaningful, not
  per-degree phases.

Models (both exactly determined by the three complete work points):
  A  log2 W = a + e*log2C(V+D, D) + k*D      (power law in the monomial count)
  B  log2 W = a + b*V + c*D                  (log-linear: exponential in V)
They agree near V ~ 18 by construction and diverge without bound at scale;
no reachable pilot cell discriminates them (V <= 23 is where they cross).

Crossover converts work to time with a throughput; the measured range is
2^30 (1 G/s, memory-bound, the m=6 run on 12.7 GB matrices) to 2^35
(32 G/s, cache-friendly small matrices).
"""
import math

LN2 = math.log(2)
def log2C(n, k): return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)) / LN2

WORK = [  # (m, t, V, D, muladds) — tower-cell totals, planted, tower order
    (4, 3, 14, 7,   90_983_561_499),
    (4, 4, 18, 7, 27_208_418_687_540),
    (5, 3, 18, 8, 47_656_342_652_818),
]

def fit_exact():
    (V1, D1, W1), (V2, D2, W2), (V3, D3, W3) = [(p[2], p[3], math.log2(p[4])) for p in WORK]
    # t-step: (V1,D1) -> (V2,D2) with D fixed; m-step: (V1,D1) -> (V3,D3)
    dC_t, dC_m = log2C(V2 + D2, D2) - log2C(V1 + D1, D1), log2C(V3 + D3, D3) - log2C(V1 + D1, D1)
    dW_t, dW_m = W2 - W1, W3 - W1
    e = dW_t / dC_t
    k = dW_m - e * dC_m          # per unit of D
    a = W1 - e * log2C(V1 + D1, D1) - k * D1
    b = dW_t / (V2 - V1)
    c = dW_m - b * (V3 - V1)
    aB = W1 - b * V1 - c * D1
    return (a, e, k), (aB, b, c)

def crossover(cost, thr):
    def best(L):
        out = []
        for m in range(2, 13):
            n0 = (L + math.log2(math.factorial(m))) / m
            V, D = m * n0 + (m - 2), m + 3
            g = (n0 - 1) + cost(V, D) - thr
            la = 2.5 * n0
            out.append((max(g, la) + math.log2(1 + 2 ** -abs(g - la)), m))
        return min(out)
    lo, hi = 200.0, 4000.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if best(mid)[0] > 0.5 * mid: lo = mid
        else: hi = mid
    return (hi if hi < 3999 else None), best(hi if hi < 3999 else 512)[1]

def main():
    (aA, eA, kA), (aB, bB, cB) = fit_exact()
    print("WORK points (tower cells, muladds):")
    for m, t, V, D, W in WORK:
        print(f"  ({m},{t})  V={V:>2} D={D}  {W:>16,}  = 2^{math.log2(W):.2f}")
    print(f"\nModel A: log2 W = {aA:.2f} + {eA:.2f}*log2C(V+D,D) + ({kA:+.2f})*D")
    print(f"Model B: log2 W = {aB:.2f} + {bB:.2f}*V + ({cB:+.2f})*D")
    for thr, name in [(30, "1 G/s (memory-bound, measured on the m=6 run)"),
                      (33, "8 G/s"),
                      (35, "32 G/s (cache-friendly)")]:
        def costA(V, D): return aA + eA * log2C(V + D, D) + kA * D
        x, mstar = crossover(costA, thr)
        print(f"Model A crossover at {name}: " + (f"L = {x:.0f}, m* = {mstar}" if x else "none below 4000"))
    def costB(V, D): return aB + bB * V + cB * D
    x, _ = crossover(costB, 35)
    print("Model B crossover at 32 G/s: " + (f"L = {x:.0f}" if x else "none below 4000"))
    # the m=6 projection in work units
    def wA(V, D): return 2 ** (aA + eA * log2C(V + D, D) + kA * D)
    w6 = wA(22, 9)
    print(f"\nm=6 (V=22, D=9) projected work: {w6/1e12:,.0f} T muladds "
          f"(= {w6/1e9/86400:,.0f} days at 1 G/s, {w6/1e9/86400/8:,.0f} at 8 G/s)")

if __name__ == "__main__":
    main()
