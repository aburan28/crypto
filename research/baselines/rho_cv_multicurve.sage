"""
rho_cv_multicurve.sage - cross-curve CV measurement.

§25 found that on curve b=3 at p=65521, the rho convergence distribution
had CV=0.383 -- lower than the birthday-walk expected CV of ~0.523.

§26 tests whether this lower-than-birthday CV is **robust across curves**:
run 100 rho trials on each of 5 different curves (b=3, 4, 6, 10, 14) at
p=65521 with FIXED target Q = [k_target]*P.  Compute CV per curve.

If CV < birthday-CV (~0.523) on every curve, this is a robust
empirical observation about rho on small-prime curves.  If CV varies
wildly, the §25 finding was curve-specific.
"""
from sage.all import GF, EllipticCurve, Integer
import random
import math

def find_prime_order_curve(p_int, target_b=None, max_b_search=80):
    F = GF(int(p_int))
    b_skip = set([2 % int(p_int), (int(p_int) - 2) % int(p_int)])
    if target_b is not None:
        b_list = [int(target_b)]
    else:
        b_list = list(range(1, int(max_b_search)))
    for b in b_list:
        if b in b_skip or (int(p_int) - b) in b_skip:
            continue
        try:
            E = EllipticCurve(F, [-3, b])
            n = E.order()
        except (ArithmeticError, ValueError):
            continue
        if n.is_prime():
            for trial in range(40):
                x = int((trial * 11 + 5) % int(p_int))
                rhs = (x*x*x + (-3)*x + b) % int(p_int)
                try:
                    y = int(GF(int(p_int))(rhs).sqrt())
                    Pt = E((x, int(y)))
                    if n * Pt == E(0):
                        return E, int(n), Pt, b
                except (ValueError, ZeroDivisionError):
                    continue
    return None, None, None, None


def pollard_rho_opcount(E, n, P, Q, seed, max_steps=10**6):
    n_int = int(n)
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
    n_trials = int(100)
    bvals = [3, 4, 6, 10, 14]
    print(f"=== cross-curve CV measurement, N_trials={n_trials} per curve, p={p} ===", flush=True)
    print(f"expected birthday CV ~ {((4 - math.pi)/math.pi)**0.5:.4f}", flush=True)
    print(f"{'b':>3}  {'n_bits':>6}  {'mean':>8}  {'std':>8}  {'CV':>6}  {'cap':>4}", flush=True)
    for bv in bvals:
        E, n_int, P, _ = find_prime_order_curve(p, target_b=bv)
        if E is None:
            print(f"  {bv:>3}: no curve found, skipping")
            continue
        rng = random.Random(int(91) + int(bv))
        target_k = int(rng.randrange(int(n_int)))
        Q = Integer(target_k) * P
        ops_list = []
        caps = 0
        for trial in range(int(n_trials)):
            ops = pollard_rho_opcount(E, n_int, P, Q, seed=int(900000 + trial * int(13) + int(bv)), max_steps=10**6)
            if int(ops) < 0:
                caps += 1
            else:
                ops_list.append(int(ops))
        if not ops_list:
            print(f"  {bv:>3}  (all capped)")
            continue
        n_c = len(ops_list)
        ops_list.sort()
        sqrt_n = float(n_int) ** 0.5
        mean_v = sum(ops_list) / float(n_c)
        var_v = sum((op - mean_v) ** 2 for op in ops_list) / float(n_c)
        std_v = math.sqrt(var_v)
        cv_v = std_v / mean_v if mean_v > 0 else 0.0
        print(f"  {bv:>3}  {int(n_int).bit_length():>6}  {mean_v:>8.1f}  {std_v:>8.1f}  {cv_v:>6.3f}  {caps:>4}/{n_trials}", flush=True)
    print()
    print("Observation: if CV consistently < ~0.52 across all five curves,")
    print("§25's finding generalises (rho's distribution is narrower than")
    print("generic birthday on small-prime curves).  If CV varies wildly,")
    print("the §25 finding was curve-specific.")

main()
