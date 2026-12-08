"""
rho_histogram_cross.sage -- cross-prime histogram of rho op-counts.

§18 measured at p=65521 (n=65563, 17 bits): all 80 trials converged in
[2132, 3511], tight cluster around 9-10x sqrt(n).

§20 found that mean/sqrt(n) GROWS with n_bits (9x at 17b -> 20.6x at 25b).

§21 tests whether the *distribution* shape also changes: does the
histogram at p=2^25 spread wider and shift right, or stay tight?

Method: for each p in {65521, 1048573, 33554467}, find a prime-order
curve, fix one target k, run rho with 40 distinct RNG seeds, record
op-count distribution.
"""
from sage.all import GF, EllipticCurve, Integer
import random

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
    """Cap at 8M for 25-bit curves."""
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


def summarise(primes, n_trials):
    print(f"=== cross-prime histogram ({n_trials} trials per prime) ===")
    print(f"{'p':>10}  {'n_bits':>6}  {'min':>6}  {'median':>7}  {'mean':>8}  {'max':>6}  {'caps':>5}  {'mean/sqrt(n)':>12}")
    for p_int in primes:
        E, n, P, bval = find_prime_order_curve(p_int)
        if E is None:
            print(f"  {p_int:>10}: no prime-order curve")
            continue
        n_int = int(n)
        rng = random.Random(int(91))
        target_k = int(rng.randrange(n_int))
        Q = Integer(target_k) * P

        ops_list = []
        caps = 0
        for trial in range(n_trials):
            ops = pollard_rho_opcount(E, n, P, Q, seed=int(80000 + trial * int(13)) + int(bval if bval else 0), max_steps=8 * 10**6)
            if ops < 0:
                caps += 1
            else:
                ops_list.append(ops)
        if not ops_list:
            print(f"  {p_int:>10} ({int(n).bit_length()}b): all capped")
            continue
        ops_list_sorted = sorted(ops_list)
        median = ops_list_sorted[len(ops_list) // 2]
        mean = float(sum(ops_list)) / float(len(ops_list))
        sqrt_n = float(n_int) ** 0.5
        print(f"  {p_int:>10}  {int(n).bit_length():>6}  {min(ops_list):>6}  {median:>7}  {mean:>8.0f}  {max(ops_list):>6}  {caps:>5}  {mean/sqrt_n:>12.3f}")
        # small histogram (decade bins)
        buckets = [256, 1024, 4096, 16384, 65536, 262144, 1048576, 4194304, 8388608]
        counts = [0] * len(buckets)
        for op in ops_list:
            for i, ub in enumerate(buckets):
                if op <= ub:
                    counts[i] += 1
                    break
        line = "  histogram (op <= bin): "
        for i, ub in enumerate(buckets):
            line += f"{ub}:{counts[i]:>2}  "
        line += f"  capped:{caps}"
        print(line)


def main():
    primes = [int(65521), int(1048573), int(2097143), int(33554467)]
    summarise(primes, n_trials=40)

main()
