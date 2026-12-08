"""
rho_histogram.sage -- distribution histogram of rho recovery times.

The birthday bound says rho on E(F_p) takes expected-time ~ sqrt(n), but
the distribution is geometric with mean sqrt(n) and unbounded tail.  The
section 17 measurement showed one trial out of 25 hitting the 1M-step cap
on a 17-bit curve; that capped run is the tail.

This script measures the empirical histogram by running rho many times
with different seeds on the SAME curve.  We record:
  - op-count to recovery
  - whether the trial converged within the cap

Using a fixed curve (b=3 at p=65521) and 80 trials, we expect to see:
  - mode near sqrt(n) (256)
  - long-tail runs up to ~5-10x sqrt(n)
  - 0-3 capped runs near the tail
"""
from sage.all import GF, EllipticCurve, Integer
import random

def find_prime_order_curve(p_int):
    p = int(p_int)
    F = GF(p)
    for b in [3, 4, 6, 10]:
        try:
            E = EllipticCurve(F, [-3, b])
            n = E.order()
        except (ArithmeticError, ValueError):
            continue
        if n.is_prime():
            for trial in range(60):
                x = int((trial * 11 + 1) % p)
                rhs = (x*x*x + (-3)*x + b) % p
                try:
                    y = int(GF(p)(rhs).sqrt())
                    if n * E((x, int(y))) == E(0):
                        return E, int(n), E((x, int(y)))
                except (ValueError, ZeroDivisionError):
                    continue
    return None, None, None


def pollard_rho_opcount(E, n, P, Q, seed, max_steps=10**6):
    """Rho with a configurable RNG seed."""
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
    return -1  # capped


def main():
    p = int(65521)
    E, n, P = find_prime_order_curve(p)
    if E is None:
        print("no curve"); return
    n_int = int(n)
    print(f"=== rho op-count histogram at p={p}, n_bits={n_int.bit_length()} ===")
    target_k = random.Random(int(91)).randrange(n_int)
    Q = Integer(target_k) * P
    print(f"target_k_bits={int(target_k).bit_length()}")
    print()
    # Run rho with 80 different seeds, all targeting same Q.
    n_trials = 80
    ops_list = []
    caps = 0
    min_op = None
    max_op = None
    for trial in range(n_trials):
        ops = pollard_rho_opcount(E, n_int, P, Q, seed=1000 + trial, max_steps=10**6)
        if ops < 0:
            caps += 1
        else:
            ops_list.append(ops)
            if min_op is None or ops < min_op:
                min_op = ops
            if max_op is None or ops > max_op:
                max_op = ops
    if not ops_list:
        print("no trials converged")
        return
    ops_list.sort()
    n_converged = len(ops_list)
    print(f"Converged: {n_converged}/80  Capped: {caps}/80")
    print(f"min={min_op}  max(uncapped)={max_op}  median={ops_list[n_converged//2]}")
    print(f"mean of converged = {float(sum(ops_list))/float(n_converged):.1f}; sqrt(n) ~ {int(float(n_int)**0.5)}")
    # Histogram (8 bins, log-scale-ish)
    buckets = [0, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384, 65536]
    counts = [0] * (len(buckets))
    for op in ops_list:
        for i, ub in enumerate(buckets):
            if op <= ub:
                counts[i] += 1
                break
    print("\nHistogram (op-count bins, converged trials only):")
    print(f"{'op <=':>8}  {'count':>6}")
    cum = 0
    for i, ub in enumerate(buckets):
        cum += counts[i]
        print(f"  {ub:>6}    {counts[i]:>4}    cumulative={cum}/{n_converged}")

main()
