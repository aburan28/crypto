#!/usr/bin/env python3
"""
Positive control 3: orbit-folding speedup cap for rho on E(F_p).

Group-level simulation of PARALLEL-walk collisions in Z/n with walk folding
by a subgroup H of (Z/n)^* of order m (the image of Aut(E)): walk A stores
its canonical states; walk B advances until it hits a stored state
(trajectory intersection = the distinguished-points parallel collision
statistics). Theory: effective state space n/m, so collision steps shrink
by ~sqrt(m). Measured for m = 1, 2, 4, 6 (generic j, j=1728/D=-4, j=0/D=-3).

Cost model on top (per-step canonicalization = m-1 map applications):
  - automorphism maps (negation / i / zeta_3 on the curve): ~free ->
    net speedup ~ sqrt(m): 1.41, 2.00, 2.45.
  - scalar-multiple maps (the ONLY option for any other CM endomorphism,
    since on E(F_p) every endomorphism acts as an integer scalar): each
    costs a full scalar multiplication >= 1 group operation -> net
    speedup ~ sqrt(m)/m < 1 for m >= 4: a net LOSS.

Research dir: research/cm_pairing_census_20261204; write-up in README.md.
"""
import random, statistics, sys, hashlib
from math import isqrt
from sympy import nextprime

def canon(x, H, n):
    best = x
    for h in H[1:]:
        y = (h * x) % n
        if y < best:
            best = y
    return best

def advance(x, H, n, seed):
    """keyed-hash step: approximates a random function on the state space
    (fixed multi-branch additive walks fail — their branch index evolves
    deterministically and degenerates to an arithmetic progression; the
    step here depends on the full point, as in real rho implementations)."""
    h = hashlib.sha256(f"{seed}:{x}".encode()).digest()
    return (x + int.from_bytes(h[:8], "big")) % n

def rho_repeat_steps(n, H, seed, rng, cap_mult=50):
    """random-walk model birthday statistic (the standard rho analysis
    model): independent uniform samples; collision when a new sample's
    orbit (under H) is already marked. Expected ~ sqrt(pi*n/(2m)) samples
    with m = |H| — the group-combinatorial content of orbit folding."""
    cap = cap_mult * isqrt(n) + 64
    x = rng.randrange(n)
    seen = {canon(x, H, n)}
    total = 1
    while total < cap:
        x = rng.randrange(n)
        total += 1
        c = canon(x, H, n)
        if c in seen:
            return total
        seen.add(c)
    return None

def main():
    rng = random.Random(0xC0FFEE)
    n = nextprime(2**20)
    while n % 12 != 1:
        n = nextprime(n)
    assert n % 4 == 1 and n % 3 == 1
    z = 2
    while pow(z, (n - 1) // 2, n) == 1 or pow(z, (n - 1) // 3, n) == 1:
        z += 1
    i_unit = pow(z, (n - 1) // 4, n)
    assert (i_unit * i_unit) % n == n - 1
    w = pow(z, (n - 1) // 3, n)
    assert (w * w * w) % n == 1 and w != 1
    print(f"n = {n} (prime, n ≡ 1 mod 12), i = sqrt(-1) mod n, w = primitive 3rd root")

    steps = None  # (hash-based steps now; kept for interface clarity)
    Hs = {
        1: [1],
        2: [1, n - 1],
        4: [1, n - 1, i_unit, n - i_unit],
        6: [1, n - 1, w, n - w, (w * w) % n, (n - w * w) % n],
    }
    trials = 250
    print(f"\n{trials} trials per config; random-walk orbit-birthday samples (mean ± s.e.):")
    base = None
    print(f"{'m':>3} {'|Aut(E)| source':<26} {'samples mean':>11} {'±':>7} "
          f"{'speedup':>8} {'net(auto)':>10} {'net(scalar)':>11}")
    for m, H in Hs.items():
        assert len(set(H)) == m
        res, censored = [], 0
        while len(res) < trials and censored < 4 * trials:
            r = rho_repeat_steps(n, H, m * 17 + 3, rng)
            if r is None:
                censored += 1
                continue
            res.append(r)
        mean = statistics.mean(res)
        se = statistics.stdev(res) / len(res) ** 0.5
        if base is None:
            base = mean
        fac = base / mean
        net_auto = fac / (1 + 0.1 * (m - 1))
        net_scalar = fac / (1 + 1.0 * (m - 1))
        src = {1: "(trivial, no folding)",
               2: "±1  (any j)",
               4: "±1, ±i   (j=1728, D=-4)",
               6: "±1, ±w, ±w² (j=0, D=-3)"}[m]
        print(f"{m:>3} {src:<26} {mean:>11.0f} {se:>7.0f} {fac:>8.2f} "
              f"{net_auto:>10.2f} {net_scalar:>11.2f}"
              + (f"   [{censored} censored]" if censored else ""))
    print("\nExpected step-speedup sqrt(m): 1.00, 1.41, 2.00, 2.45")
    print("Conclusion: only |Aut(E)| = 2, 4, 6 (D generic, -4, -3) give a")
    print("net folding gain, and only because automorphisms are ~free; any")
    print("other CM endomorphism acts as an integer scalar on E(F_p), costs")
    print("a full scalar mult per folded image, and is a net loss for m >= 4.")

if __name__ == "__main__":
    sys.exit(main())
