"""
p3_spectral_relation.sage - P3 probe (ecdlp_subexp_ideas README §6), executed.

Question: does the relation matrix of a toy m=2 prime-field index-calculus run
carry spectral structure (circulant/Toeplitz-like) that a transform could
exploit, beyond a random sparse matrix of the same shape and density?

Method (self-contained, no external relation sets needed):
  1. prime-order curve E/F_p, n ~ 2^bits, generator G;
  2. factor base F = {(x,y) in E(F_p) : 1 <= x <= B}, B ~ sqrt(n) (m=2 density ~1);
  3. pair-sum lookup table of all P_i + P_j;
  4. random targets R decomposed via the lookup -> relations (i,j);
  5. relation incidence matrix M[k, i] = 1 iff P_i is a summand of relation k
     (row weight exactly 2 for m=2);
  6. singular-value profile of M vs a random row-weight-2 matrix of the same
     shape (the null).  Preregistered verdict: closes as cost-model if no
     statistic separates from the null; opens if a separation grows with N.

[pcc:unverified] - synthetic public parameters only.
"""
from sage.all import GF, EllipticCurve, Integer
import numpy as np
import random
import time
import math


def is_prime_int(x):
    return Integer(int(x)).is_prime()


def find_prime_order_curve(target_bits, seed=20261209):
    """Return (E, n, G, p, b) with n ~ 2^target_bits prime, or None."""
    rng = random.Random(int(seed))
    p_start = 1 << int(target_bits)
    for attempt in range(400):
        p = p_start + rng.randrange(0, 4000)
        if not is_prime_int(p):
            continue
        F = GF(int(p))
        # try a spread of b values
        for b in range(1, 60):
            if b == 0 or b == int(p) - 2:
                continue
            try:
                E = EllipticCurve(F, [-3, b])
                n = E.order()
            except (ArithmeticError, ValueError):
                continue
            if not n.is_prime():
                continue
            if abs(int(n).bit_length() - int(target_bits)) > 1:
                continue
            # find a generator
            for x_t in range(30):
                x = int(x_t) % int(p)
                rhs = (x * x * x - 3 * x + b) % int(p)
                try:
                    y = int(F(rhs).sqrt())
                except (ValueError, ZeroDivisionError):
                    continue
                try:
                    P = E((x, int(y)))
                except (TypeError, ArithmeticError):
                    continue
                if n * P == E(0):
                    return E, int(n), P, int(p), int(b)
    return None


def build_factor_base(E, p, b, B):
    """Points with 1 <= x <= B.  Returns list of points and (x,y)->idx map."""
    F = GF(int(p))
    pts = []
    idx = {}
    for x in range(1, int(B) + 1):
        rhs = (x * x * x - 3 * x + b) % int(p)
        try:
            y = int(F(rhs).sqrt())
        except (ValueError, ZeroDivisionError):
            continue
        for yy in (y, (-y) % int(p)):
            key = (x, yy)
            if key not in idx:
                idx[key] = len(pts)
                pts.append(E((x, yy)))
    return pts, idx


def build_pair_table(pts):
    """dict (x,y) -> (i,j) for P_i + P_j, i<=j."""
    table = {}
    m = len(pts)
    for i in range(m):
        Pi = pts[i]
        for j in range(i, m):
            try:
                S = Pi + pts[j]
            except (TypeError, ArithmeticError, ZeroDivisionError):
                continue
            if S.is_zero():
                continue
            key = (int(S[0]), int(S[1]))
            if key not in table:
                table[key] = (i, j)
    return table


def collect_relations(E, p, b, pts, table, n_want, seed):
    """Decompose random targets via the pair table; return list of (i,j)."""
    F = GF(int(p))
    rng = random.Random(int(seed))
    relations = []
    tried = 0
    while len(relations) < n_want and tried < 60 * n_want:
        tried += 1
        x = rng.randrange(1, int(p))
        rhs = (x * x * x - 3 * x + b) % int(p)
        try:
            y = int(F(rhs).sqrt())
        except (ValueError, ZeroDivisionError):
            continue
        key = (x, y)
        if key in table:
            relations.append(table[key])
    return relations, tried


def run_cell(target_bits, seed=20261209):
    t0 = time.time()
    found = find_prime_order_curve(target_bits, seed=seed)
    if found is None:
        return {"bits": target_bits, "status": "no curve"}
    E, n, G, p, b = found
    B = max(int(round(math.sqrt(n))), 8)
    pts, idx = build_factor_base(E, p, b, B)
    table = build_pair_table(pts)
    n_want = min(2 * len(pts), 600)
    relations, tried = collect_relations(E, p, b, pts, table, n_want, seed + 1)
    if not relations:
        return {"bits": target_bits, "status": "no relations"}
    rows = len(relations)
    cols = len(pts)
    M = np.zeros((rows, cols), dtype=np.float64)
    for k, (i, j) in enumerate(relations):
        M[k, i] = 1.0
        M[k, j] = 1.0
    sv = np.linalg.svd(M, compute_uv=False)
    # null: random row-weight-2 matrix, same shape
    rng = np.random.default_rng(int(int(seed) + 7))
    Mr = np.zeros((rows, cols), dtype=np.float64)
    for k in range(rows):
        i, j = rng.choice(cols, size=2, replace=False)
        Mr[k, i] = 1.0
        Mr[k, j] = 1.0
    svr = np.linalg.svd(Mr, compute_uv=False)
    # null ensemble (5 draws) for a band
    null_top = []
    for s in range(5):
        rng2 = np.random.default_rng(int(int(seed) + 100 + s))
        Ms = np.zeros((rows, cols), dtype=np.float64)
        for k in range(rows):
            i, j = rng2.choice(cols, size=2, replace=False)
            Ms[k, i] = 1.0
            Ms[k, j] = 1.0
        null_top.append(float(np.linalg.svd(Ms, compute_uv=False)[0]))
    density = float(M.sum()) / (rows * cols)
    return {
        "bits": int(target_bits), "p": int(p), "n": int(n),
        "n_bits": int(n).bit_length(), "b": int(b), "B": int(B),
        "factor_base": int(cols), "pair_table": int(len(table)),
        "relations": int(rows), "targets_tried": int(tried),
        "density": density,
        "top5_sv": [float(v) for v in sv[:5]],
        "top5_sv_random": [float(v) for v in svr[:5]],
        "top_sv_real": float(sv[0]),
        "top_sv_null_median": float(np.median(null_top)),
        "top_sv_null_min": float(min(null_top)),
        "top_sv_null_max": float(max(null_top)),
        "separation": float(sv[0]) / float(np.median(null_top)),
        "secs": round(time.time() - t0, 1),
    }


def main():
    import json, sys
    results = {"probe": "P3 (ecdlp_subexp_ideas §6)", "pcc": "unverified",
               "cells": []}
    for bits in [16, 18]:
        cell = run_cell(bits)
        results["cells"].append(cell)
        if cell.get("status"):
            print(f"bits={bits}: {cell['status']}", flush=True)
            continue
        print(f"bits={bits} p={cell['p']} n={cell['n']} B={cell['B']} "
              f"|F|={cell['factor_base']} rel={cell['relations']} "
              f"density={cell['density']:.4f}", flush=True)
        print(f"  top5 sv real = {[round(v,3) for v in cell['top5_sv']]}",
              flush=True)
        print(f"  top5 sv rand = {[round(v,3) for v in cell['top5_sv_random']]}",
              flush=True)
        print(f"  top sv real={cell['top_sv_real']:.3f} "
              f"null med={cell['top_sv_null_median']:.3f} "
              f"[{cell['top_sv_null_min']:.3f},{cell['top_sv_null_max']:.3f}] "
              f"separation={cell['separation']:.4f} ({cell['secs']}s)",
              flush=True)
    out = sys.argv[1] if len(sys.argv) > 1 else "p3_results.json"
    def _to_py(o):
        if isinstance(o, dict):
            return {str(k): _to_py(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [_to_py(v) for v in o]
        if isinstance(o, bool):
            return o
        if isinstance(o, str):
            return o
        # Sage Integer / numpy integer
        if hasattr(o, "__index__"):
            try:
                return int(o)
            except Exception:
                pass
        # any real (Sage RealDoubleElement, numpy float, python float)
        if hasattr(o, "__float__"):
            try:
                return float(o)
            except Exception:
                pass
        return str(o)
    with open(out, "w") as fh:
        json.dump(_to_py(results), fh, indent=2, sort_keys=True)
    print(f"\nwrote {out}", flush=True)


if __name__ == "__main__":
    main()
