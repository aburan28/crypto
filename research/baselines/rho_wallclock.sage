"""
rho_wallclock.sage - rho wall-clock / op-count proportionality check.

The §15-§22 baseline measurements report OP-COUNTS (with timestamps logged
for wall-clock context). Are op-counts a reliable proxy for actual cost?
This script measures wall-clock / op-count ratio across primes.

Method: for each p in {65521, 1048573, 33554467}, run rho on a fixed
prime-order curve with 10 trials, recording BOTH op-counts and wall-clock.

If wall-clock / op-count is roughly constant across primes (e.g., ~1
microsecond per op), then op-counts ARE a reliable cost proxy.  If it
varies wildly (e.g., 5x at 2^25 vs 2^17), op-counts are unreliable and
need adjustment.
"""
from sage.all import GF, EllipticCurve, Integer
import random
import time

def find_prime_order_curve(p_int):
    F = GF(int(p_int))
    b_skip = set([2 % int(p_int), (int(p_int) - 2) % int(p_int)])
    for b in range(1, 80):
        if b in b_skip or (int(p_int) - b) in b_skip:
            continue
        try:
            E = EllipticCurve(F, [-3, b])
            n = E.order()
        except (ArithmeticError, ValueError):
            continue
        if n.is_prime():
            for trial in range(40):
                x = int((trial * 11 + 7) % int(p_int))
                rhs = (x*x*x + (-3)*x + b) % int(p_int)
                try:
                    y = int(GF(int(p_int))(rhs).sqrt())
                    Pt = E((x, int(y)))
                    if n * Pt == E(0):
                        return E, int(n), Pt, b
                except (ValueError, ZeroDivisionError):
                    continue
    return None, None, None, None


def pollard_rho_opcount(E, n, P, Q, seed, max_steps=8 * 10**6):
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
    primes = [int(65521), int(1048573), int(2097143), int(33554467)]
    n_trials = 10
    print(f"=== rho wall-clock proportionality ({n_trials} trials per prime) ===")
    print(f"{'p':>10}  {'n_bits':>6}  {'mean ops':>9}  {'wall s':>9}  {'us/op':>10}  {'ratio to 17b':>14}")
    base_us_op = None
    for p_int in primes:
        E, n, P, bval = find_prime_order_curve(p_int)
        if E is None:
            print(f"  {p_int:>10}: no curve")
            continue
        n_int = int(n)
        rng = random.Random(int(91))
        target_k = int(rng.randrange(n_int))
        Q = Integer(target_k) * P
        ops_list = []
        wall_list = []
        for trial in range(int(n_trials)):
            t0 = time.time()
            ops = pollard_rho_opcount(E, n, P, Q, seed=int(200000 + trial * int(13)), max_steps=8 * 10**6)
            t1 = time.time()
            if ops < 0:
                continue
            ops_list.append(ops)
            wall_list.append(t1 - t0)
        if not ops_list:
            continue
        mean_ops = float(sum(ops_list)) / float(len(ops_list))
        mean_wall = float(sum(wall_list)) / float(len(wall_list))
        us_per_op = (mean_wall / mean_ops) * 1e6
        if base_us_op is None:
            base_us_op = us_per_op
        ratio = (us_per_op / base_us_op) if base_us_op else 0
        print(f"  {p_int:>10}  {int(n).bit_length():>6}  {mean_ops:>9.0f}  {mean_wall:>9.4f}  {us_per_op:>10.2f}  {ratio:>14.3f}")
    print()
    print("Interpretation: if 'us/op' is stable across primes, then rho op-count")
    print("is a reliable proxy for cost, and §15-§22 calibration holds across")
    print("bit-widths.  If 'us/op' varies wildly, op-counts need adjustment.")

main()
