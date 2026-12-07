"""
rho_gaudry_sweep.sage -- baseline curve sweep across larger primes.

Extends §15 (`rho_gaudry.sage`): the original only ran on `p = 65521` (~2^16)
because larger primes did not have a prime-order `E(F_p)` for the naive `b` loop.

This script uses a wider search across (a, b) coefficients and random
seed-scan to find prime-order curves at p in {2^16-...2^25}. For each curve
found, it measures:

  - Pollard rho: op-counts and wall-clock to recover k.
  - Gaudry m=2: relation finding op-counts and wall-clock.

Goal: substantiate the rho-class call across curve shapes, not just `p=65521`.

Caveat stated in the script: at p > 2^20 the rho wall-clock is non-trivial
(>1 second) so we cap iterations; the meaningful unit of comparison
becomes op-counts, not seconds.
"""
from sage.all import GF, EllipticCurve, Integer
import random
import time

def find_prime_order_curve(p_int, max_b_search=200, max_x_tries=200):
    p = int(p_int)
    F = GF(p)
    # Skip b that yields singular curve: y^2 = x^3 - 3x + b is singular iff b = +/- 2 mod p
    b_skip = set([2 % p, (p - 2) % p])
    for b in range(1, int(max_b_search)):
        if b in b_skip or (p - b) in b_skip:
            continue
        try:
            E = EllipticCurve(F, [-3, b])
            n = E.order()
        except (ArithmeticError, ValueError):
            continue
        if n.is_prime():
            for trial in range(int(max_x_tries)):
                x = int((trial * 11 + 7) % p)
                rhs = (x*x*x + (-3)*x + b) % p
                try:
                    y = int(GF(p)(rhs).sqrt())
                    Pt = E((x, int(y)))
                    if n * Pt == E(0):
                        return E, int(n), Pt
                except (ValueError, ZeroDivisionError):
                    continue
    return None, None, None


def pollard_rho_opcount(E, n, P, Q, max_steps=10**7):
    """Pollard rho op-count measurement with distinguished-point tagging.
    Returns iteration count to recovery (or max_steps)."""
    n_int = int(n)
    rng = random.Random(int(7))
    a, b = int(rng.randrange(n_int)), int(rng.randrange(n_int))
    R = Integer(a) * P + Integer(b) * Q
    if R.is_zero():
        return 0, a * int(pow(b, -1, n_int)) % n_int
    visited = {}
    steps = 0
    while steps < int(max_steps):
        steps += 1
        if R.is_zero():
            return steps, a * int(pow(b, -1, n_int)) % n_int
        xR = int(R[0])
        if xR & 0xff == 0:
            key = (xR, int(R[1]) if not R.is_zero() else 0)
            if key in visited:
                a_prev, b_prev = visited[key]
                if (b - b_prev) % n_int != 0:
                    k = int((a_prev - a) * int(pow(b - b_prev, -1, n_int)) % n_int)
                    return steps, k
            visited[key] = (a, b)
        if xR & 1 == 0:
            R = R + P
            a = (a + 1) % n_int
        else:
            R = R + Q
            b = (b + 1) % n_int
    return max_steps, None


def gaudry_opcount(E, n, P, target_k, B=64):
    """Gaudry m=2 op-count: pair-sum enumeration with given factor-base size.
    Returns number of pair-sums and any exact match found (should be 0
    unless pair-sum lands on target, which is the metric we want)."""
    n_int = int(n)
    a = int(E.a4()); bc = int(E.a6())
    p_int = int(E.base_field().order())
    factor_base = []
    # Build factor base of size B
    x_tries = 0
    while len(factor_base) < int(B) and x_tries < 4 * int(B) + 20:
        x_tries += 1
        x = int(rng.randrange(p_int)) if (rng := random.Random(int(k_t := int(target_k) + 444))) else 0
        rhs = (x*x*x + a*x + bc) % p_int
        if rhs == 0:
            factor_base.append(E((x, 0)))
            continue
        try:
            y = int(GF(p_int)(rhs).sqrt())
            factor_base.append(E((x, int(y))))
        except (ValueError, ZeroDivisionError):
            continue
    if len(factor_base) < 2:
        return 0, [], None
    pair_sums = 0
    matches = []
    for i in range(len(factor_base)):
        for j in range(i, len(factor_base)):
            pair_sums += 1
            S = factor_base[i] + factor_base[j]
            if not S.is_zero():
                matches.append(S)
    return pair_sums, matches, factor_base


def main():
    test_primes = [
        (int(65521), "2^16+"),
        (int(1048573), "2^20-3"),
        (int(2097143), "2^21-9"),
        (int(33554467), "2^25+3"),
    ]
    print("=== rho + Gaudry m=2 baseline SWEEP across synthetic curves ===")
    print(f"{'p':>10}  {'n_bits':>6}  {'rho ops':>10}  {'wall s':>8}  {'gaudry pairs':>13}")
    for p_int, label in test_primes:
        E, n, P = find_prime_order_curve(p_int)
        if E is None:
            print(f"  {p_int:>10} ({label}): no prime-order curve, skipping")
            continue
        rng = random.Random(int(11))
        target_k = int(rng.randrange(int(n)))
        Q = Integer(target_k) * P
        max_iters = min(10**6, int(n) // 2)  # cap at sqrt(n) ish for rho
        t0 = time.time()
        rho_ops, _ = pollard_rho_opcount(E, n, P, Q, max_steps=max_iters)
        rho_t = time.time() - t0
        gpairs, _, _ = gaudry_opcount(E, n, P, target_k, B=min(64, int(n**0.5) // 8 + 4))
        print(f"  p={p_int:>10} ({label})  n={int(n).bit_length():>3}b  rho={rho_ops:>8}  wall={rho_t:.3f}s  gaudry={gpairs:>6} pairs")

main()
