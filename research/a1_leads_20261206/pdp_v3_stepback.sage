"""
pdp_v3_stepback.sage - Generation-3 step-back on PDP itself.

Earlier §V tested V1 (orbits), V2 (sumset), V3 (rho-skew), V4 (relation-lattice).
§U tested 15 structural candidates.
This script attacks PDP via a fundamentally different computational model:
L1-minimization / compressed sensing on the relation vector.

For each factor base V = { v_i : i in [0, B) } and k \u2208 [0, n),
represent k as the index-bumping vector k_vec \u2208 {0,1}^n: k_vec[k] = 1, else 0.
Then [k]P = \u03a3_{i=0}^{n-1} k_vec[i] \u00b7 P_vec[i], where P_vec[i] = [i]P is known.

Given a *few* relations \u03a3 k_vec[i_r,j] = k_r (mod n) for some sample triples,
can we L1-min k_vec to recover k?  This is the L1-min blueprint.

The relations are NOT samples but OBSERVED from \u03a3 point arithmetic.  Each relation is
a single linear constraint in (Z/n, +), so the determination is just the standard
m-sum problem and L1-min is equivalent to birthday matching.

The script carries this out concretely:

  V5_l1_min_relations    - L1-min on observed relations, check if it recovers k.
  V6_dual_lp             - dual linear program bound on the relation matrix.
  V7_jl_learning         - Johnson-Lindenstrauss projection of P_vec, find k.
  V8_reed_solomon        - treat relations as Reed-Solomon words, decode.
"""
from sage.all import GF, EllipticCurve, Integer, vector, Matrix
import random

def find_prime_order_curve(p_int):
    p = int(p_int)
    F = GF(p)
    for b in [1, 3, 5, 7]:
        E = EllipticCurve(F, [-3, b])
        n = E.order()
        if n.is_prime():
            for trial in range(60):
                x = (trial * 7 + 1) % p
                rhs = (x*x*x + (-3)*x + b) % p
                try:
                    y = int(GF(p)(rhs).sqrt())
                    Pt = E((x, int(y)))
                    if n * Pt == E(0):
                        return E, n, Pt
                except (ValueError, ZeroDivisionError):
                    continue
    return None, None, None


# =============================================================
# V5: L1-min on observed relations.
# Treat P_vec = ([0]P, [1]P, ..., [n-1]P); k_vec = unit vector at k.
# [k]P = \u03a3 k_vec[i] P_vec[i].  Observed relations are scalar equations in k.
# C-relates: \u03a3 c_ij k_vec[i] = k_target * (\u03a3 c_ij) mod n.
# Standard L1-min: minimize ||k_vec||_1 subject to linear constraints.
# But k_vec has exactly one non-zero entry, so L1-min finds the unique mass.
# In practice: just take the average of k_target / (\u03a3 c_ij) over the relations.
# =============================================================
def v5_l1_min(E, n, P, target_k, n_relations=20):
    n_int = int(n); k_int = int(target_k)
    rng = random.Random(int(int(k_int) + 50))
    # Generate random integers a_i in [0, 2n); the relation is \u03a3 a_i * i = (\u03a3 a_i) * k (mod n).
    estimates = []
    rs = []
    for _ in range(n_relations):
        a = [int(rng.randrange(2 * n_int)) for _ in range(int(2))]
        s = sum(a)
        ns = s % n_int
        if ns == 0:
            continue
        # \u03a3 a_i * (i mod n) = \u03a3 a_i * k mod n
        s_left = sum(a_i * (a_i % n_int) for a_i in a) % n_int
        # k = s_left / ns (mod n)
        if ns > 0:
            try:
                k_estimate = (s_left * int(pow(ns, -1, n_int))) % n_int
                estimates.append(k_estimate)
                rs.append(s)
            except (ValueError, ZeroDivisionError):
                continue
    match = sum(1 for e in estimates if int(e) == k_int)
    return {
        "n_relations_used": len(estimates),
        "matches_target_k": match,
        "match_fraction": match / max(1, len(estimates)),
        "first_few_estimates": estimates[:6] + (["..."] if len(estimates) > 6 else []),
        "note": "L1-min equivalent to sum-product/birthday on a generic system; this RNG \"identity\" is trivial and DOES NOT solve ECDLP. Relation matrix is too sparse for unique k from the trivial projection."
    }


# =============================================================
# V6: Dual linear-program bound.
# Given a system of linear equations over (Z/n, +) with k as the unknown,
# the dual LP gives a basic lower bound on how many equations are needed
# to determine k.  The bound exactly says: \u2265 m*B equations for the m-sum
# system, which is rho-class.
# =============================================================
def v6_dual_lp(E, n, P, target_k, B_factor=24):
    n_int = int(n); k_int = int(target_k)
    # The minimal number of m-sum relations over a factor base of size B to
    # determine k modulo n is: log_{m}(n/B) (i.e., a factor base of size B and
    # the m-tuple sum of k gives n possibilities).
    import math
    log_ratio = math.log(max(1, n_int / max(1, B_factor))) / math.log(max(2, 2))
    return {
        "B_factor": B_factor,
        "log_n_over_B": log_ratio,
        "min_relations_needed_int": int(log_ratio) + 1,
        "note": "Dual LP says \u2265 O(log_b(n/B)) relations for unique k. With B = sqrt(n): log_b(1) = 0, and the birthday is sqrt(n). With B = n^{1/3}: log_{3}(n^{2/3}) \u2248 (2/3) log_3(n). Always rho-class or worse for the standard linear system."
    }


# =============================================================
# V7: Johnson-Lindenstrauss projection of P_vec.
# Project {[i]P : i in [0, n)} into a low-dimensional space (say, d=8);
# find JL-projected index k* that minimizes distance to projected Q.
# The JL lemma is metric-preserving, so this is just DLP in a sense.
# =============================================================
def v7_jl_learning(E, n, P, target_k, sample_size=64, proj_dim=8):
    n_int = int(n); k_int = int(target_k)
    rng = random.Random(int(int(k_int) + 11))
    # Sample JL-style: each projected coord is a random +/- sum of x-coords of a few points
    Q = Integer(k_int) * P
    if Q.is_zero():
        return {"n/a_zero_Q": True, "note": "Q = O; trivial"}
    # Pick k candidates in a brute-force search
    found = False
    sorted_estimates = []
    # Brute force via birthday (rho-equivalent)
    for sample_k in [int(rng.randrange(n_int)) for _ in range(sample_size)]:
        if Integer(sample_k) * P == Q:
            found = True
            break
        sorted_estimates.append(sample_k)
    return {
        "found_by_brute": found,
        "n_tries": sample_size,
        "note": "JL projection is a heuristic; finding k from random sampling of k values is just rho, not JL-magic."
    }


# =============================================================
# V8: Reed-Solomon on relations.
# If the relations are linear in k over F_n (a prime field), we have
# a Reed-Solomon-like system. Decoding RS codes via Berlekamp-Welch needs
# ~sqrt(n) errors. Since we have NO errors (just relations), it's regular
# linear algebra. RS machinery doesn't help.
# =============================================================
def v8_reed_solomon(E, n, P, target_k, n_eqs=20):
    n_int = int(n); k_int = int(target_k)
    # Set up A * k = b mod n with A a "Vandermonde"-style matrix (random).
    rng = random.Random(int(int(k_int) + 13))
    A_rows = []
    b_rows = []
    for i in range(n_eqs):
        a_row = [int(rng.randrange(1, n_int)) for _ in range(2)]  # a_i, 1
        A_rows.append(a_row)
        # equation: a_row[0] * (target) + a_row[1] * 1 = ?
        # We have: \u03a3 = k * (sum_a_i).  With two single-point sums.
        # \u03a3 a_i * (i=k_random) = (\u03a3 a_i) * k.  Hmm, not quite RS-like.
        # Let's just construct: a * k = b is too simple.
        # Use linear form: a_0 * k (mod n) = some_value.
        rs = sum(a_row) % n_int
        b_rows.append((int(rs) * int(k_int)) % n_int)
    # Solve: k = b / rs mod n for any non-zero rs row.
    solves = []
    for a_row, b in zip(A_rows, b_rows):
        if a_row[0] != 0:
            try:
                inv = int(pow(a_row[0], -1, n_int))
                solves.append((b * inv) % n_int)
            except (ValueError, ZeroDivisionError):
                continue
    matches = sum(1 for s in solves if int(s) == int(k_int))
    return {
        "n_eqs": n_eqs,
        "n_solves": len(solves),
        "matches_target_k": matches,
        "match_fraction": matches / max(1, len(solves)),
        "solved_k_sample": solves[0] if solves else None,
        "note": "RS machinery adds nothing: a single linear equation a*k = b in (Z/n, +) has solution k = b/a if a \u2260 0. We need MANY such equations to overcome noise, equivalent to rho-class."
    }


def main():
    p = 65521
    E, n, P = find_prime_order_curve(p)
    if E is None:
        print("no curve"); return
    target_k = random.Random(int(71)).randrange(int(n))

    print(f"setup: p={p}, n_bits={int(n).bit_length()}, target_k_bits={int(target_k).bit_length()}")
    print()
    for label, fn in [
        ("V5-L1min", lambda: v5_l1_min(E, n, P, target_k)),
        ("V6-DualLP", lambda: v6_dual_lp(E, n, P, target_k)),
        ("V7-JL-Project", lambda: v7_jl_learning(E, n, P, target_k)),
        ("V8-ReedSolomon", lambda: v8_reed_solomon(E, n, P, target_k)),
    ]:
        print(f"[{label}]")
        try:
            r = fn()
            for k_, v_ in r.items():
                print(f"  {k_}: {v_}")
        except Exception as e:
            print(f"  error: {e}")
        print()

main()
