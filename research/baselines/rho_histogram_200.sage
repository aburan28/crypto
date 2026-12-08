"""
rho_histogram_200.sage - 200-trial rho convergence-time distribution.

§18 used 80 trials on a fixed curve and found a tight cluster in
[2132, 3511] ops.  §22 found the running mean stabilises by N=30.

§25 asks: at N=200 trials, what does the *distribution* shape look
like?  Is it a true geometric (birthday) distribution, or is there
hidden structure?

Method: pick curve (b=3 at p=65521, n ~ 65563); run 200 rho trials
with distinct seeds on the same target Q.  Record op-counts.  Output
detailed histogram with moments (mean, std, skew) for shape analysis.
"""
from sage.all import GF, EllipticCurve, Integer
import random
import math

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
    sqrt_n_val = float(n_int) ** 0.5
    rng_k = random.Random(int(91))
    target_k = rng_k.randrange(n_int)
    Q = Integer(target_k) * P

    n_trials = int(200)
    print(f"=== rho op-count distribution at p={p}, n_bits={n_int.bit_length()}, N_trials={n_trials} ===", flush=True)
    print(f"target_k bits = {int(target_k).bit_length()}", flush=True)
    ops_list = []
    caps = 0
    for trial in range(n_trials):
        ops = pollard_rho_opcount(E, n, P, Q, seed=int(700000 + trial * int(11)), max_steps=10**6)
        if int(ops) < 0:
            caps += 1
        else:
            ops_list.append(int(ops))
    if not ops_list:
        print(f"all {n_trials} trials capped")
        return

    n_c = len(ops_list)
    ops_list.sort()
    n_c_f = float(n_c)

    p_converged = n_c_f / float(n_trials) * 100.0
    print(f"Converged: {n_c}/{n_trials} ({p_converged:.1f}%); Capped: {caps}/{n_trials}", flush=True)
    print(f"Distribution stats over {n_c} converged trials:", flush=True)
    print(f"  min   = {min(ops_list)}", flush=True)
    p10 = ops_list[int(n_c * 0.10)]
    p25 = ops_list[int(n_c * 0.25)]
    p50 = ops_list[n_c // 2]
    p75 = ops_list[int(n_c * 0.75)]
    p90 = ops_list[int(n_c * 0.90)]
    op_max = max(ops_list)
    print(f"  P10   = {p10}", flush=True)
    print(f"  P25   = {p25}", flush=True)
    print(f"  P50 (median) = {p50}", flush=True)
    print(f"  P75   = {p75}", flush=True)
    print(f"  P90   = {p90}", flush=True)
    print(f"  max   = {op_max}", flush=True)
    mean_v = sum(ops_list) / n_c_f
    sumsq = sum((op - mean_v) ** 2 for op in ops_list)
    var_v = sumsq / n_c_f
    std_v = math.sqrt(var_v)
    cv_v = std_v / mean_v if mean_v > 0 else 0
    print(f"  mean  = {mean_v:.2f}  (= {mean_v/sqrt_n_val:.3f}x sqrt(n))", flush=True)
    print(f"  std   = {std_v:.2f}", flush=True)
    print(f"  CV (std/mean) = {cv_v:.4f}", flush=True)
    skew_num = sum((op - mean_v) ** 3 for op in ops_list) / n_c_f
    skewness = skew_num / (std_v ** 3) if std_v > 0 else 0
    print(f"  skewness = {skewness:.4f}", flush=True)
    print(f"  expected CV for birthdays ~ sqrt((4 - pi)/pi) ~ {((4 - math.pi)/math.pi)**0.5:.4f}", flush=True)

    print()
    print(f"Histogram (op-count bins, {n_c} converged trials):")
    buckets = [256, 512, 1024, 2048, 4096, 6144, 8192, 16384, 32768, 65536, 131072, 262144, 524288, 10**6]
    counts = [0] * len(buckets)
    for op in ops_list:
        for i, ub in enumerate(buckets):
            if op <= ub:
                counts[i] += 1
                break
    cum = 0
    for i, ub in enumerate(buckets):
        bar = "#" * counts[i]
        cum += counts[i]
        print(f"  op <= {ub:>7}  {counts[i]:>4}  cum {cum:>4}/{n_c}  {bar}", flush=True)

main()
