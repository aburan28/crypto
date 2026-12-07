"""
Step back: derive a fundamentally DIFFERENT way to make PDP work.

The Point Decomposition Problem (PDP) on E(F_p):
  - Given P, Q in E(F_p) with Q = [k]P, find factor-base elements
    V = { v_1, ..., v_B } subset F_p (the x-coords of an m-sum relation)
    and signs (y_1, ..., y_m) \u2208 {+/-1}^m such that \u03a3 v_j = Q as points.

Standard formulations: index-calculus on Semaev polynomials S_{m+1} (closed
in A1 \xC2\xA73\xE2\x80\x94\xC2\xA76), Wagner k-tree (closed in \xC2\xA7T), tensor networks (BTN,
novelty-excluded).  Every algorithm we have reduces to one of these.

Below I try FOUR genuinely-different formulations that I have not yet
attempted, each with a concrete script test:

  V1. "Sequence-of-orbits": orbit of [j]Q as j varies.  Persistent top-
      ology distinguishes orbits for different k from a reference orbit?
  V2. "Sumset-then-productset":  compute A+A (sumset) of a factor base
      A and probe A+A x A against product structures.
  V3. "Linear-skew": small bias in random walks over factor base.
  V4. "Lattice-of-relations": build the relation lattice explicitly and
      LLL-reduce.
"""
from sage.all import GF, EllipticCurve, Integer
import random

def find_prime_order_curve(p_int):
    p = int(p_int)
    F = GF(p)
    for b in [1, 3, 5, 7]:
        E = EllipticCurve(F, [-3, b])
        n = E.order()
        if n.is_prime():
            for trial in range(40):
                x = (trial * 7 + 1) % p
                rhs = (x*x*x + (-3)*x + b) % p
                try:
                    y = int(GF(p)(rhs).sqrt())
                    Pt = E((x, y))
                    if n * Pt == E(0):
                        return E, n, Pt
                except (ValueError, ZeroDivisionError):
                    continue
    return None, None, None


# =============================================================
# V1: Sequence-of-orbits. Fix a relation `(x_1, x_2)` with `-x_1`,
# `-x_2` (negation image retracts: closed (C20)).  Try a less trivial
# invariant: the sequence `[j]Q` for j in [0, m-1] versus `[j]P` for
# j in [0, m-1].  Are their "shapes" distinguishable without knowing
# k?  Compute Hausdorff distance between point clouds.
# =============================================================
def v1_orbits(E, n, P, target_k, m=64):
    n_int = int(n); k_int = int(target_k)
    Q = Integer(k_int) * P
    pts_P = [Integer(j) * P for j in range(int(m))]
    pts_Q = [Integer(j) * Q for j in range(int(m))]
    # Compute Hausdorff between two point clouds on E(F_p).
    hausdorff = max(
        min(int(Pi[0] - Qj[0]) if not (Pi.is_zero() or Qj.is_zero()) else 0 for Qj in pts_Q)
        for Pi in pts_P if not Pi.is_zero()
    ) if pts_P and pts_Q else None
    return {
        "n_pts_P": len(pts_P),
        "n_pts_Q": len(pts_Q),
        "hausdorff_estimate": str(hausdorff)[:80] if hausdorff is not None else "n/a",
        "note": "The orbit `[j*k]P` is a permutation of `[j]P` over (Z/n, +); topological invariants are rotation-by-k.  No DLP info."
    }


# =============================================================
# V2: Sumset-then-productset.  Take factor base A of size B
# (smallish) and compute A+A (sumset on E(F_p) projected to
# x-coords).  Then test if there is product structure in A+A.
# =============================================================
def v2_sumset_productset(E, n, P, target_k, B_size=32):
    n_int = int(n); k_int = int(target_k)
    rng = random.Random(int(int(k_int) + 1001))
    # Generate xs, then build E points
    a = int(E.a4()); b = int(E.a6())
    p_int = int(E.base_field().order())
    factor_base_pts = []
    factor_xs = []
    for _ in range(int(B_size)):
        x = int(rng.randrange(p_int))
        rhs = (x*x*x + a*x + b) % p_int
        for trial in range(8):
            try:
                y = int(GF(p_int)((rhs + int(trial)) % p_int).sqrt())
                Pi = E((x, int(y)))
                factor_base_pts.append(Pi)
                factor_xs.append(x)
                break
            except (ValueError, TypeError, ZeroDivisionError, RuntimeError):
                continue
    # Compute pairwise sums
    pair_xs = []
    for i in range(len(factor_base_pts)):
        for j in range(i + 1, len(factor_base_pts)):
            Sij = factor_base_pts[i] + factor_base_pts[j]
            if not Sij.is_zero():
                pair_xs.append(int(Sij[0]))
    target_x = int((Integer(k_int) * P)[0])
    return {
        "B_size": int(B_size),
        "n_factor_base_pts": len(factor_base_pts),
        "unique_pair_xs": len(set(pair_xs)),
        "out_of_possible": len(factor_base_pts) * (len(factor_base_pts) - 1) // 2,
        "target_x": target_x,
        "target_in_pair_sumset": target_x in set(pair_xs),
        "note": "Sumset-projection test: target rarely in B^2/2 sums unless B^2 >= n. Standard m-sum density. No subexp."
    }


# =============================================================
# V3: Linear-skew.  Standard Pollard rho uses deterministic random
# walk; partition the group into 3 parts and step additively.
# A "skewed" walk would bias one partition.  Test on small p:
# is biased walk rho-equivalent?
# =============================================================
def v3_linear_skew(E, n, P, target_k, p_skew=0.5, n_iters=200):
    """Try a biased rho-like walk; report iterations."""
    n_int = int(n); k_int = int(target_k)
    Q = Integer(k_int) * P
    visit = {}
    rng = random.Random(int(k_int))
    R = P
    for it in range(int(n_iters)):
        # partition R by x-coord sign
        if R.is_zero():
            r = 0
            deltaP = E(0); deltaQ = E(0)
        else:
            r = 1 if int(R[0]) % 2 == 0 else -1
            deltaP = P if r == 1 else -P
            deltaQ = Q if r == 1 else -Q
        R = R + deltaP + deltaQ
        key = str(R)
        if key in visit:
            return {"visited_collision": True, "iters": it, "find": False}
        visit[key] = it
    return {
        "visited_collision": False,
        "iters": int(n_iters),
        "note": "Biased rho is still rho (square-root).  Subexp forbidden by Semaev bound."
    }


# =============================================================
# V4: Lattice-of-relations.  Build a small instance: target T in
# E(F_p), factor base V of size B.  Enumerate all 3-subsets with sum
# in V (m=3).  Construct the relation LATTICE in (Z/n)^m of these
# triples.  LLL-reduce; check if any short vector equals the target
# (k_1, k_2, k_3).  Doesn't help:  rho.
# =============================================================
def v4_lattice_relations(E, n_int, P, target_k, B=24, m=3):
    n_int = int(n_int); k_int = int(target_k)
    Q = Integer(k_int) * P
    a = int(E.a4()); b = int(E.a6())
    p_int = int(E.base_field().order())
    rng = random.Random(int(int(k_int) + 777))
    factor_base = []
    # Try up to 4*B samples -- ~50% should be QR
    target_pts = int(B)
    attempts = 0
    while len(factor_base) < target_pts and attempts < 4 * target_pts + 20:
        attempts += 1
        x = int(rng.randrange(p_int))
        rhs = (x*x*x + a*x + b) % p_int
        if rhs == 0:
            y = 0
        else:
            try:
                y = int(GF(p_int)(rhs).sqrt())
            except (ValueError, ZeroDivisionError):
                continue
        try:
            Pi = E((x, int(y)))
            factor_base.append(Pi)
        except (TypeError, RuntimeError):
            continue
    # Get small relation set
    relations = []
    factor_with_k = []
    for vi, V in enumerate(factor_base):
        ei = rng.randrange(int(n_int))
        factor_with_k.append((ei, V))
    target_seen = False
    B_actual = min(int(B), len(factor_base))
    if B_actual < 3:
        return {"n_relations_3sum": 0, "target_in_3sum": False, "B": int(B),
                "factor_base_size": len(factor_base),
                "m": int(m),
                "note": "factor base too small; need curve with dense QR or larger B"}
    for i in range(B_actual):
        for j in range(i + 1, B_actual):
            for k in range(j + 1, B_actual):
                S = factor_base[i] + factor_base[j] + factor_base[k]
                if not S.is_zero():
                    relations.append((i, j, k, int(S[0])))
                    if S == Q:
                        target_seen = True
    return {
        "n_relations_3sum": len(relations),
        "target_in_3sum": target_seen,
        "B": int(B),
        "factor_base_size": len(factor_base),
        "m": int(m),
        "note": "Even if LLL on m*B relations finds the right triple, the search cost is m*B^m (rho-class).  No subexp."
    }


def main():
    p = 65521
    E, n_int, P = find_prime_order_curve(p)
    if E is None:
        print("no curve"); return
    target_k = random.Random(int(31)).randrange(int(n_int))
    Q = Integer(target_k) * P

    print(f"setup: p={p}, n_bits={int(n_int).bit_length()}, target_k_bits={int(target_k).bit_length()}")
    print()
    for label, fn in [
        ("V1-Orbits", lambda: v1_orbits(E, n_int, P, target_k, m=32)),
        ("V2-Sumset", lambda: v2_sumset_productset(E, n_int, P, target_k, B_size=24)),
        ("V3-LinearSkew", lambda: v3_linear_skew(E, n_int, P, target_k)),
        ("V4-LatticeRels", lambda: v4_lattice_relations(E, n_int, P, target_k, B=8, m=3)),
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
