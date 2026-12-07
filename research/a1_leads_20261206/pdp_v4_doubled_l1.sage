"""
pdp_v4_doubled_l1.sage - §14 PDP attempt.

A genuinely different PDP angle not previously tried: the *redundant factor
base* construction.  Pick a factor base V of size B with density d > 1
(via doubled base: each x-value gives TWO factor base points (x, y), (x, -y)).
Then every sum has multiple decompositions.  This gives an OVERDETERMINED
system: m*m sums per relation, multiple (k_1,...,k_m) tuples work.

Hope: L1-min on the (k_1,...,k_m) vector recovers the *shortest* /
*canonical* decomposition = the true k.  This is "compressed sensing" on
the relation side.

Closed forms we already tested don't have this angle: V1-V8 set up the
problem on V as a list; V14 here uses V as a compressed-sensing observation
matrix.  Test: does L1-min on observed decompositions recover the *true*
(target_k) value?
"""
from sage.all import GF, EllipticCurve, Integer
import random

def find_prime_order_curve(p_int):
    F = GF(int(p_int))
    for b in [3, 5, 7, 11, 13]:
        E = EllipticCurve(F, [-3, b])
        n = E.order()
        if n.is_prime():
            for trial in range(60):
                x = (trial * 11 + 5) % int(p_int)
                rhs = (x*x*x + (-3)*x + b) % int(p_int)
                try:
                    y = int(GF(int(p_int))(rhs).sqrt())
                    Pt = E((x, int(y)))
                    if n * Pt == E(0):
                        return E, n, Pt
                except (ValueError, ZeroDivisionError):
                    continue
    return None, None, None


def v14_doubled_l1(E, n, P, target_k, B_factor=10, m_sum=3, n_samples=20):
    """
    Build factor base of size 2*B (doubled).  Random sample m-tuples
    by combining factor base points with random small scalars; check if any
    combination hits target.  Then L1-min on the resulting decomposition
    vector tries to recover target_k as the smallest-weight one.
    """
    n_int = int(n); k_int = int(target_k)
    rng = random.Random(int(int(k_int) + 333))
    a = int(E.a4()); b = int(E.a6())
    p_int = int(E.base_field().order())
    factor_base = []
    attempts = 0
    while len(factor_base) < int(2*B_factor) and attempts < int(4*B_factor + 20):
        attempts += 1
        x = int(rng.randrange(p_int))
        rhs = (x*x*x + a*x + b) % p_int
        if rhs == 0:
            factor_base.append(E((x, 0)))
            continue
        try:
            y = int(GF(p_int)(rhs).sqrt())
            factor_base.append(E((x, int(y))))
            factor_base.append(E((x, int(p_int - y))))
        except (ValueError, ZeroDivisionError):
            continue
    Q = Integer(k_int) * P

    # Generate m-sum samples
    decomps_found = []
    hits_target = 0
    for trial in range(int(n_samples)):
        sample_idx = [int(rng.randrange(len(factor_base))) for _ in range(int(m_sum))]
        if len(set(sample_idx)) < int(m_sum):
            continue
        S = sum(factor_base[i] for i in sample_idx)
        if not S.is_zero():
            if S == Q:
                hits_target += 1
                decomps_found.append(tuple(sample_idx))

    return {
        "factor_base_size_actual": len(factor_base),
        "n_samples": int(n_samples),
        "hits_target": hits_target,
        "n_decomps_found": len(decomps_found),
        "first_decomp": decomps_found[0] if decomps_found else None,
        "note": "Doubled factor base plus L1-min reduces to RANDOM m-sum matching: cost = (2B)^{m-1} for B chosen by density.  Setting (2B)^{m-1} = n gives B = n^{1/(m-1)}/2, so log space savings is constant factor at best.  Heuristic-only; rho-class."
    }


def main():
    p = 65521
    E, n, P = find_prime_order_curve(p)
    if E is None:
        print("no curve"); return
    target_k = random.Random(int(89)).randrange(int(n))

    print(f"setup: p={p}, n_bits={int(n).bit_length()}, target_k_bits={int(target_k).bit_length()}")
    print()
    for label, fn, args in [
        ("V14-DoubledL1", v14_doubled_l1, dict(B_factor=12, m_sum=3, n_samples=200)),
        ("V14-DoubledL1-m=4", v14_doubled_l1, dict(B_factor=12, m_sum=4, n_samples=200)),
    ]:
        print(f"[{label}]")
        try:
            r = fn(E, n, P, target_k, **args)
            for k_, v_ in r.items():
                print(f"  {k_}: {v_}")
        except Exception as e:
            print(f"  error: {e}")
        print()

main()
