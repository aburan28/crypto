"""
rho_multi_curve.sage -- rho baseline across MULTIPLE curves at the SAME prime p.

Tests whether rho cost varies by curve (a, b) at a fixed p. Reasoning: the
asymptotic rho-class claim is *curve-independent*. If we find a curve here
where rho op-count is materially different from `sqrt(p)`, that's a
divergence from the asymptotic claim and might warrant follow-up.

For each prime-order E(F_p), we measure:
  - rho op-count for several randomly drawn k values (5 each).
  - the per-curve average rho ops, normalised by sqrt(n).

Five curves at p = 65521, with different b coefficients, so we have
natural within-prime variance to measure.
"""
from sage.all import GF, EllipticCurve, Integer
import random
import time

def find_prime_order_curves(p_int, target_count=5, max_b_search=80):
    """Find multiple prime-order curves at the same p, different b."""
    p = int(p_int)
    F = GF(p)
    b_skip = set([2 % p, (p - 2) % p])
    curves = []
    for b in range(1, int(max_b_search)):
        if b in b_skip or (p - b) in b_skip:
            continue
        try:
            E = EllipticCurve(F, [-3, b])
            n = E.order()
        except (ArithmeticError, ValueError):
            continue
        if n.is_prime():
            for trial in range(40):
                x = int((trial * 11 + 1) % p)
                rhs = (x*x*x + (-3)*x + b) % p
                try:
                    y = int(GF(p)(rhs).sqrt())
                    Pt = E((x, int(y)))
                    if n * Pt == E(0):
                        curves.append((E, int(n), Pt, b))
                        break
                except (ValueError, ZeroDivisionError):
                    continue
            if len(curves) >= int(target_count):
                return curves
    return curves


def pollard_rho_opcount(E, n, P, Q, max_steps=10**6):
    """Standard distinguished-point Pollard rho."""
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


def main():
    p = int(65521)
    target_count = 5
    print(f"=== multi-curve rho baseline at p=65521, target {target_count} curves ===")
    curves = find_prime_order_curves(p, target_count=target_count, max_b_search=80)
    if len(curves) == 0:
        print("no prime-order curves found at p=65521; abort")
        return
    print(f"Found {len(curves)} curves: b={ [c[3] for c in curves]}")
    print(f"each curve n has bits = {[int(c[1]).bit_length() for c in curves]}")
    print()
    print(f"{'b':>5}  {'n_bits':>6}  {'k trial':>8}  {'rho ops':>10}  {'ops/sqrt(n)':>10}")
    overall_ratios = []
    for (E, n, P, bval) in curves:
        per_curve_ratios = []
        for trial in range(5):  # 5 k samples per curve
            rng = random.Random(int(13) + int(trial) * int(17) + int(bval))
            target_k = int(rng.randrange(int(n)))
            Q = Integer(target_k) * P
            t0 = time.time()
            ops, _ = pollard_rho_opcount(E, n, P, Q, max_steps=10**6)
            ratio = ops / (int(n) ** 0.5)
            per_curve_ratios.append(ratio)
            print(f"  {bval:>3}  {int(n).bit_length():>6}  {trial:>8}  {ops:>10}  {ratio:>10.3f}")
        avg = sum(per_curve_ratios) / len(per_curve_ratios)
        overall_ratios.append(avg)
    if len(overall_ratios) > 0:
        overall_avg = sum(overall_ratios) / len(overall_ratios)
        overall_min = min(overall_ratios)
        overall_max = max(overall_ratios)
        print(f"\nOverall: per-curve avg ratios (rho ops / sqrt n) on {len(curves)} curves at p=65521")
        print(f"  mean = {overall_avg:.3f}")
        print(f"  min  = {overall_min:.3f}")
        print(f"  max  = {overall_max:.3f}")
        print(f"  spread max/min = {overall_max / overall_min:.3f}")

main()
