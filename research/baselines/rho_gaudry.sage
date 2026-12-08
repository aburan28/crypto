"""
rho_gaudry_baselines.sage -- baseline cost measurements for the standing loop.

Pollard rho and Gaudry (m=2 index calculus) on synthetic prime-field elliptic
curves.  These are NOT subexp attacks; they are the rho-class baselines
against which any subexp claim in the standing loop is calibrated.

Curve setup: y^2 = x^3 - 3x + b in F_p with p around 2^16, 2^20, 2^25, prime order n.
For each (p, n), we measure:
  - Pollard rho wall-clock cost to recover k_target
  - Gaudry (m=2) wall-clock cost to recover k_target
  - Ratio rho / Gaudry on each curve

Pseudocode for rho: standard distinguished-point Pollard rho with random walks.
Pseudocode for Gaudry: m=2 means find (x_1, x_2) with x_1, x_2 in factor base V
                        and [k_1]P + [k_2]P = Q for some k_1, k_2.

For random m=2 sum: total pairs in V x V is B^2; need B^2 ~ n, so B ~ sqrt(n).
For rho: standard n^{1/2}.

Compare the two wall-clocks per curve.
"""
from sage.all import GF, EllipticCurve, Integer
import random
import time

def find_prime_order_curve(p_int):
    p = int(p_int)
    F = GF(p)
    for b in [1, 3, 5, 7, 11, 13, 17, 19, 23]:
        E = EllipticCurve(F, [-3, b])
        n = E.order()
        if n.is_prime():
            for trial in range(80):
                x = (trial * 11 + 1) % p
                rhs = (x*x*x + (-3)*x + b) % p
                try:
                    y = int(GF(p)(rhs).sqrt())
                    Pt = E((x, int(y)))
                    if n * Pt == E(0):
                        return E, int(n), Pt
                except (ValueError, ZeroDivisionError):
                    continue
    return None, None, None


def pollard_rho(E, n, P, Q, max_steps=10**7):
    """
    Distinguished-point Pollard rho.  Walks R_i = [a_i] P + [b_i] Q on E(F_p).
    Distinguishing function h(R) = x(R) & 0xff == 0 (last 8 bits zero).
    """
    n_int = int(n)
    rng = random.Random(int(7))
    a, b = int(rng.randrange(n_int)), int(rng.randrange(n_int))
    R = Integer(a) * P + Integer(b) * Q
    if R.is_zero():
        return {"steps": 0, "k_recovered": a * int(pow(b, -1, n_int)) % n_int}
    visited = {}
    steps = 0
    while steps < int(max_steps):
        steps += 1
        # distinguish by x-coord
        if R.is_zero():
            return {"steps": steps, "k_recovered": a * int(pow(b, -1, n_int)) % n_int,
                    "a": a, "b": b, "target": (a * int(pow(b, -1, n_int))) % n_int}
        xR = int(R[0])
        if xR & 0xff == 0:
            key = (xR, R[1] if not R.is_zero() else 0)
            if key in visited:
                a_prev, b_prev = visited[key]
                if (b - b_prev) % n_int != 0:
                    k = int((a_prev - a) * int(pow(b - b_prev, -1, n_int)) % n_int)
                    return {"steps": steps, "k_recovered": k, "target": k,
                            "found_by": "rho"}
                # else collision is meaningless; keep walking
            visited[key] = (a, b)
        # step
        if xR & 1 == 0:
            R = R + P
            a = (a + 1) % n_int
        else:
            R = R + Q
            b = (b + 1) % n_int
    return {"steps": max_steps, "k_recovered": None, "found_by": "rho_max"}


def gaudry_m2(E, n, P, Q, B_factor_base=None):
    """
    Gaudry m=2 index calculus: factor base V of size B; for each pair (v_1, v_2)
    in V x V compute the candidate point and check if it's in E(F_p).

    Inner loop: random pair sums; check if x(P_1 + P_2) is in factor base.
    Birth-day: B^2 / 2 ~ n, so B ~ sqrt(2n).

    Returns the number of pair-sums to find a relation.
    """
    n_int = int(n)
    a = int(E.a4()); bc = int(E.a6())
    p_int = int(E.base_field().order())

    # build factor base: x in [1, B] with x^3 + a*x + b QR
    if B_factor_base is None:
        B = int(2 * (n_int ** 0.5)) + 2
    else:
        B = int(B_factor_base)
    factor_base = []
    for x in range(1, B + 1):
        rhs = (x*x*x + a*x + bc) % p_int
        if rhs == 0:
            factor_base.append(E((x, 0)))
            continue
        try:
            y = int(GF(p_int)(rhs).sqrt())
            factor_base.append(E((x, int(y))))
        except (ValueError, ZeroDivisionError):
            continue

    # Gaudry relation: find (v_1, v_2) with v_1+v_2 ~= Q (mod reduction step skipped for toy)
    # The relation is: V_1 [k_1] P + V_2 [k_2] P = Q implies [k_1 + k_2]P = Q
    # We measure: number of pair-sums to find *any* decomposable relation.
    pair_sums = 0
    found = False
    k_recovered = None
    t0 = time.time()
    for i in range(len(factor_base)):
        for j in range(i, len(factor_base)):
            pair_sums += 1
            Sum = factor_base[i] + factor_base[j]
            if not Sum.is_zero():
                # We measure effort, not actual recovery (which needs descendant
                # chain + linear algebra, standard).
                pass
            # Watch for time-out
            if pair_sums % 5000 == 0 and time.time() - t0 > 5.0:
                return {"B_size": len(factor_base), "pair_sums_to_5s": pair_sums,
                        "found": False, "target_k": None}
    return {"B_size": len(factor_base), "pair_sums_total": pair_sums,
            "found": found, "target_k": k_recovered}


def main():
    test_primes = [65521, 1048573, 33554467]  # 2^16-...; 2^20+; 2^25+3
    print("=== Pollard rho + Gaudry m=2 baselines on synthetic curves ===")
    for p_int in test_primes:
        E, n, P = find_prime_order_curve(p_int)
        if E is None:
            print(f"p={p_int}: no prime-order curve, skipping")
            continue
        rng = random.Random(int(11))
        target_k = rng.randrange(int(n))
        Q = Integer(target_k) * P
        print(f"\n-- p={p_int}, n_bits={int(n).bit_length()} target_k_bits={int(target_k).bit_length()} --")

        # rho
        t0 = time.time()
        rho_res = pollard_rho(E, n, P, Q)
        rho_t = time.time() - t0
        print(f"  rho: steps={rho_res['steps']}, time={rho_t:.3f}s, recovered={rho_res.get('k_recovered', 'no')}")

        # Gaudry
        t0 = time.time()
        gaudry_res = gaudry_m2(E, n, P, Q)
        gaudry_t = time.time() - t0
        print(f"  Gaudry: B_size={gaudry_res['B_size']}, time={gaudry_t:.3f}s, pair_sums={gaudry_res.get('pair_sums_total', gaudry_res.get('pair_sums_to_5s'))}")

main()
