"""
rho_per_curve_n20.sage - Per-curve rho op-count averages across 20 trials.

§17 used 5 trials per curve and saw curve-to-curve variance factor ~4x
(b=3 avg 8.7x sqrt(n), b=14 avg 6.8x sqrt(n)).  But the trial-2
capped run on b=10 suggests that 5 trials may be too few to average
out the long tail.

This script measures the same thing with 20 trials per curve across
5 prime-order curves at p=65521.  Reports per-curve mean rho / sqrt(n)
and per-curve median rho / sqrt(n).
"""
from sage.all import GF, EllipticCurve, Integer
import random

def find_prime_order_curves(p_int, target_count=5, max_b_search=80):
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
                x = int((trial * 11 + 7) % p)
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


def pollard_rho_opcount(E, n_int, P, Q, seed, max_steps=10**6):
    n_int = int(n_int)
    rng = random.Random(int(seed))
    a, b = int(rng.randrange(n_int)), int(rng.randrange(n_int))
    R = Integer(a) * P + Integer(b) * Q
    if R.is_zero():
        return 0
    visited = {}
    steps = 0
    while steps < int(max_steps):
        steps += 1
        if R.is_zero():
            return steps
        xR = int(R[0])
        if xR & 0xff == 0:
            key = (xR, int(R[1]) if not R.is_zero() else 0)
            if key in visited:
                a_prev, b_prev = visited[key]
                if (b - b_prev) % n_int != 0:
                    return steps
            visited[key] = (a, b)
        if xR & 1 == 0:
            R = R + P
            a = (a + 1) % n_int
        else:
            R = R + Q
            b = (b + 1) % n_int
    return -1


def main():
    p = int(65521)
    n_trials = 20
    curves = find_prime_order_curves(p, target_count=5, max_b_search=80)
    if not curves:
        print("no curves"); return
    print(f"=== rho per-curve averages ({n_trials} trials each) at p={p} ===")
    print(f"{'b':>4}  {'n_bits':>6}  {'mean':>8}  {'median':>8}  {'min':>6}  {'max':>6}  {'caps':>5}  {'mean/sqrt(n)':>12}")
    for (E, n_int, P, bval) in curves:
        per_curve = []
        caps = 0
        for trial in range(int(n_trials)):
            rng = random.Random(int(13) + int(trial) * int(31) + int(bval))
            target_k = int(rng.randrange(int(n_int)))
            Q = Integer(target_k) * P
            ops = pollard_rho_opcount(E, n_int, P, Q, seed=10000 + trial * 13 + bval, max_steps=10**6)
            if ops < 0:
                caps += 1
            else:
                per_curve.append(ops)
        if not per_curve:
            print(f"  {bval:>3}  {int(n_int).bit_length():>6}         ALL CAPPED")
            continue
        per_curve_sorted = sorted(per_curve)
        median = per_curve_sorted[len(per_curve) // 2]
        mean = float(sum(per_curve)) / float(len(per_curve))
        sqrt_n = float(n_int) ** 0.5
        print(f"  {bval:>3}  {int(n_int).bit_length():>6}  {mean:>8.1f}  {median:>8}  {min(per_curve):>6}  {max(per_curve):>6}  {caps:>5}  {mean/sqrt_n:>12.3f}")
    print()
    print("Done. Observe per-curve mean/sqrt(n): if numerically stable across curves,")
    print("there's per-curve structure; if b-dependent, curve matters.")

main()
