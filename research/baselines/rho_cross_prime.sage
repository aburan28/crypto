"""
rho_cross_prime.sage - Cross-prime mean/sqrt(n) stability check.

§19 showed that at p=65521, rho op-count per curve averages in
[7.8x, 10x] sqrt(n) with 20 trials per curve.  This script tests
whether this constant is stable across larger primes.

For primes in {65521, 1048573, 2097143, 33554467}:
  - Find a prime-order curve.
  - Run 20 trials of rho with distinct seeds.
  - Record mean / sqrt(n) and capped rate.

If the constant stays in [3x, 15x] across all primes (the expected
asymptotic region), it's a robust structural observation.  If it
diverges (e.g., grows like log p), that's a new finding.
"""
from sage.all import GF, EllipticCurve, Integer
import random

def find_prime_order_curve(p_int):
    F = GF(int(p_int))
    b_skip = set([2 % int(p_int), (int(p_int) - 2) % int(p_int)])
    for b in range(1, 60):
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


def pollard_rho_opcount(E, n, P, Q, seed, max_steps=4 * 10**6):
    """Cap at 4M for slightly larger primes; cap reduces only n=15+ bit."""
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
    primes = [
        (int(65521), "2^16"),
        (int(1048573), "2^20"),
        (int(2097143), "2^21"),
        (int(33554467), "2^25"),
    ]
    n_trials = 20
    print(f"=== cross-prime rho mean/sqrt(n) stability ({n_trials} trials each) ===")
    print(f"{'p':>10}  {'b':>3}  {'n_bits':>6}  {'mean':>7}  {'median':>7}  {'min':>5}  {'max':>6}  {'caps':>5}  {'mean/sqrt(n)':>12}")
    for p_int, label in primes:
        E, n, P, bval = find_prime_order_curve(p_int)
        if E is None:
            print(f"  {p_int:>10} ({label}): no prime-order curve")
            continue
        ops_list = []
        caps = 0
        for trial in range(n_trials):
            rng = random.Random(int(13) + int(trial) * int(7) + int(bval if bval else 0))
            target_k = int(rng.randrange(int(n)))
            Q = Integer(target_k) * P
            ops = pollard_rho_opcount(E, n, P, Q, seed=20000 + int(trial) * int(11) + int(bval if bval else 0), max_steps=4 * 10**6)
            if ops < 0:
                caps += 1
            else:
                ops_list.append(ops)
        if not ops_list:
            print(f"  {p_int:>10} ({label}): all {n_trials} trials capped")
            continue
        ops_list_sorted = sorted(ops_list)
        median = ops_list_sorted[len(ops_list) // 2]
        mean = float(sum(ops_list)) / float(len(ops_list))
        sqrt_n = float(n) ** 0.5
        print(f"  {p_int:>10} ({label})  {bval:>3}  {int(n).bit_length():>6}  {mean:>7.0f}  {median:>7}  {min(ops_list):>5}  {max(ops_list):>6}  {caps:>5}  {mean/sqrt_n:>12.3f}")
    print()
    print("Observation: if mean/sqrt(n) is stable across primes 16b-25b, the")
    print("standing-loop rho-class calibration is bit-width independent.")

main()
