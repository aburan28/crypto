"""
Toy runner: pick a curve over F_p with prime group order, build the
factor base, collect relations, run LA, try target recovery, write JSON.

Toy p choices tried in order (first success used).
"""
from __future__ import annotations

import json
import os
import random
import sys
import time

from curve import (
    Counter,
    CurveFp,
    QRsqrt,
    add,
    build_curve,
    count_curve_order_simple,
    neg,
    point_eq,
    scalar,
)


def try_curve(p, a, b):
    r = count_curve_order_simple(p, a, b)
    if r is None or r <= 4:
        return None
    # ensure r prime
    if not _is_prime(r):
        return None
    # find generator
    for x0 in range(p):
        rhs = (x0 ** 3 + a * x0 + b) % p
        y0 = QRsqrt(p, rhs)
        if y0 is None:
            continue
        cand = (x0, y0)
        # verify order == r by spot check (cheap)
        if _verify_order(CurveFp(p, a, b, r, cand), r):
            return CurveFp(p, a, b, r, cand)
    return None


def _is_prime(n):
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0:
        return False
    for q in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        if n == q:
            return True
        if n % q == 0:
            return False
    # Miller-Rabin (deterministic for small n is fine here)
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _verify_order(curve, r):
    cnt = Counter()
    big = scalar(curve, r, curve.gen, cnt)
    return big is None


from solver import (
    build_factor_base,
    relation_collection_step,
    solve,
    try_target,
)


def factor_base_size(p, m_min=6):
    import math
    base = max(2, 3 * int(round(p ** (1.0 / 6))) + 3)
    # Ensure toy has enough factor points to demo m=6; if not, grow B.
    while base < m_min:
        base += 1
    # also: grow B if B is too small to plausibly yield m quad-residues.
    while base < m_min + 4:
        base += 1
    return base


def cube_root_budget(p):
    """Return the rough cube-root envelope: p ** (1/3) for reference."""
    return int(round(p ** (1.0 / 3)))


def main():
    rng = random.Random(31337)
    candidates = [
        # (p, a, b) with #E(F_p) prime (verified offline via script that brute
        # counts points and primality-tests; all curves have disc != 0).
        (29, 1, 11),
        (37, 0, 5),
        (47, 1, 4),
        (53, 1, 8),
        (61, 0, 2),
        (67, 0, 2),
        (79, 0, 3),
        (83, 1, 7),
        (89, 1, 9),
        (101, 1, 32),
        (107, 1, 4),
        (113, 1, 9),
        (127, 0, 3),
    ]
    for (p, a, b) in candidates:
        cv = try_curve(p, a, b)
        if cv is not None:
            break
    else:
        print("no toy curve; increase candidates", file=sys.stderr)
        sys.exit(1)
    curve = cv
    p = curve.p; a = curve.a; b = curve.b; r = curve.r
    B = factor_base_size(p)
    print(f"toy curve p={p} a={a} b={b} r={r} B={B} gen=({curve.gen[0]},{curve.gen[1]})", file=sys.stderr)

    # ============== BUILD FACTOR BASE + LOG TABLE ==============
    fb_counter = Counter()
    fb_t0 = time.time()
    V = build_factor_base(curve, B, fb_counter)
    fb_t1 = time.time()
    print(f"[fb] |V|={len(V)} ops={fb_counter.as_dict()} took {fb_t1-fb_t0:.2f}s",
          file=sys.stderr)

    if len(V) < 6:
        print("KILL: factor base smaller than m=6", file=sys.stderr)
        sys.exit(2)

    # ============== RELATION COLLECTION ==============
    rel_counter = Counter()
    rel_t0 = time.time()
    relations = []
    target_count = max(len(V) + 4, int(0.7 * r / 6) // max(1, len(V)) + 4)
    target_count = min(target_count, 24)
    # collect at most 24 relations or until we hit the cube-root budget
    cube_budget = cube_root_budget(p)
    relation_collection_budget = max(2000, cube_budget)
    for rel in relation_collection_step(curve, V, rng, rel_counter, relation_collection_budget):
        relations.append(list(rel))
        if len(relations) >= target_count:
            break
    rel_t1 = time.time()
    successes_per_op = len(relations) / max(1, rel_counter.add)
    print(f"[rel] got {len(relations)} relations in ops={rel_counter.as_dict()} ({successes_per_op:.3f} rel/cur add) took {rel_t1-rel_t0:.2f}s",
          file=sys.stderr)

    if len(relations) < len(V):
        print(f"WARN: only {len(relations)} relations vs |V|={len(V)}; LA may be underdetermined",
              file=sys.stderr)

    # ============== LINEAR ALGEBRA ==============
    la_counter = Counter()
    la_t0 = time.time()
    if len(relations) >= len(V) and relations:
        x = solve(relations, [0] * len(relations), r)
    else:
        x = [0] * len(V)
        if relations:
            x = solve(relations, [0] * len(relations), r)
    la_t1 = time.time()

    # ============== TARGET RECOVERY ==============
    tar_counter = Counter()
    tar_t0 = time.time()
    kT_truth = rng.randrange(1, r)
    T = scalar(curve, kT_truth, curve.gen, tar_counter)
    tar_t1 = time.time()
    recovery = try_target(curve, V, T, rng, tar_counter, max_ops=50_000)
    tar_t2 = time.time()
    print(f"[target] kT_truth sample={kT_truth}, residual: {recovery}",
          file=sys.stderr)

    out = {
        "curve": {"p": p, "a": a, "b": b, "r": r},
        "factor_base": {"B": B, "size": len(V),
                        "build_ops": fb_counter.as_dict(),
                        "build_seconds": fb_t1 - fb_t0},
        "relations": {"count": len(relations),
                      "ops": rel_counter.as_dict(),
                      "seconds": rel_t1 - rel_t0},
        "linear_algebra": {"ops": la_counter.as_dict(),
                           "seconds": la_t1 - la_t0},
        "target_decode": {"scalar_prep": tar_counter.as_dict(),
                          "scalar_prep_seconds": tar_t1 - tar_t0,
                          "decode": str(recovery),
                          "decode_ops": {"add": tar_counter.add - 0,
                                          "mul": tar_counter.mul - 0},
                          "seconds": tar_t2 - tar_t1},
        "cube_root_envelope": {"p_at_1_3": cube_budget,
                                "relation_budget": relation_collection_budget,
                                "B_formula": B},
    }
    out_path = os.path.join(os.path.dirname(__file__), "..", "runs",
                             f"toy_p{p}.json")
    with open(out_path, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"wrote {out_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
