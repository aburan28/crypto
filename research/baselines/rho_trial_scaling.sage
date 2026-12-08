"""
rho_trial_scaling.sage -- trial-count convergence of rho mean.

§19 used 20 trials per curve.  §21 used 40 trials per prime.
This §22 measurement asks: does the empirical mean / sqrt(n) converge
as we add trials, and at what trial-count does the running mean
stabilise?

Method: fix the same curve (b=3, p=65521, n ~ 65563) and a uniform
pseudo-random seed sequence.  For each N = 1, 2, 3, ..., 80:
  - take the first N trials' op-counts,
  - report mean, min, max, and (mean/sqrt(n)).

If the running mean stabilises rapidly (e.g., within N=20-30), §19's
20-trial average is asymptotically representative.  If it slowly
drifts with N, more trials are needed.
"""
from sage.all import GF, EllipticCurve, Integer
import random

def find_prime_order_curve(p_int):
    F = GF(int(p_int))
    for b in [3]:
        E = EllipticCurve(F, [-3, b])
        n = E.order()
        if n.is_prime():
            for trial in range(40):
                x = int((trial * 11 + 7) % int(p_int))
                rhs = (x*x*x + (-3)*x + b) % int(p_int)
                try:
                    y = int(GF(int(p_int))(rhs).sqrt())
                    Pt = E((x, int(y)))
                    if n * Pt == E(0):
                        return E, int(n), Pt
                except (ValueError, ZeroDivisionError):
                    continue
    return None, None, None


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
    E, n, P = find_prime_order_curve(p)
    if E is None:
        print("no curve"); return
    n_int = int(n)
    sqrt_n = float(n_int) ** 0.5

    # Generate all 80 trials up front, then compute running statistics.
    rng_k = random.Random(int(91))
    target_k = int(rng_k.randrange(n_int))
    Q = Integer(target_k) * P
    print(f"=== trial-count convergence of rho mean (b=3 curve, p={p}) ===")
    print(f"target_k bits = {int(target_k).bit_length()}; sqrt(n) ~ {sqrt_n:.2f}")
    print()
    print(f"{'N':>4}  {'mean ops':>10}  {'min':>6}  {'max':>6}  {'mean/sqrt(n)':>13}  {'caps':>5}")

    ops_list = []
    for trial in range(80):
        ops = pollard_rho_opcount(E, n, P, Q, seed=int(100000 + trial * int(7)), max_steps=10**6)
        ops_list.append(ops if ops >= 0 else None)
    cap_count = 0
    # Print at every N.
    for N in [1, 2, 3, 5, 10, 15, 20, 25, 30, 40, 50, 60, 80]:
        ops_valid = [op for op in ops_list[:N] if op is not None]
        cap_count = sum(1 for op in ops_list[:N] if op is None)
        if not ops_valid:
            print(f"  {N:>3}  (capped: {cap_count}/{N})")
            continue
        mean = float(sum(ops_valid)) / float(len(ops_valid))
        print(f"  {N:>3}  {mean:>10.1f}  {min(ops_valid):>6}  {max(ops_valid):>6}  {mean/sqrt_n:>13.3f}  {cap_count:>5}")
    print()
    print("Observation: if mean/sqrt(n) varies smoothly with N, the running")
    print("mean hasn't converged by N.  If it stabilises early, §19's 20-trial")
    print("mean is asymptotically representative.")

main()
