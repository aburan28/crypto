#!/usr/bin/env python3
"""Positive and A/A controls for the delta-census estimator on a toy curve.

A synthetic prime-order curve over F_p, p = 131071 (public toy parameters).
For each arm (factor base = signed points over the k smallest on-curve
abscissae, m = 2) the exact constrained set C = F u {P+Q : P,Q in F} \\ {O}
is enumerated, so delta_exact = |C| / r is known. The census estimator
(sampled uniform targets, Wilson 95%) must

  (1) cover delta_exact at about the nominal rate (calibration),
  (2) flag exactly the arms with 1/delta_exact > sqrt(r) (positive control:
      sparse arms planted on both sides of the threshold),
  (3) agree between two independent seed streams (A/A).

Seeds: seeds.json (frozen before this script was first run).
"""
import hashlib
import json
import math
import os
import random
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
from delta_census import wilson  # noqa: E402

SEEDS = json.load(open(os.path.join(here, "seeds.json")))
STUDY, MASTER = SEEDS["study"], SEEDS["master_seed_hex"]
P = 131071  # 2^17 - 1, p = 3 mod 4
KS = [2, 4, 8, 13, 16, 32, 64]
REPS = 50
N = 20000


def stream(name, rep):
    h = hashlib.sha256(f"{STUDY}|{MASTER}|{name}|{rep}".encode()).digest()
    return random.Random(int.from_bytes(h[:8], "big"))


def legendre(a):
    a %= P
    return 0 if a == 0 else (1 if pow(a, (P - 1) // 2, P) == 1 else -1)


def order(a, b):
    return P + 1 + sum(legendre(x * x * x + a * x + b) for x in range(P))


def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


def add(p1, p2, a):
    if p1 is None:
        return p2
    if p2 is None:
        return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    if p1 == p2:
        lam = (3 * x1 * x1 + a) * pow(2 * y1, P - 2, P) % P
    else:
        lam = (y2 - y1) * pow(x2 - x1, P - 2, P) % P
    x3 = (lam * lam - x1 - x2) % P
    return (x3, (lam * (x1 - x3) - y1) % P)


def main():
    rng = stream("curve", 0)
    while True:
        a, b = rng.randrange(P), rng.randrange(P)
        if (4 * a ** 3 + 27 * b * b) % P == 0:
            continue
        n = order(a, b)
        if is_prime(n):
            break
    r = n
    pts, xs = [], []
    for x in range(P):
        rhs = (x * x * x + a * x + b) % P
        if rhs == 0:
            pts.append((x, 0)); xs.append(x)
        elif legendre(rhs) == 1:
            y = pow(rhs, (P + 1) // 4, P)
            pts += [(x, y), (x, P - y)]; xs.append(x)
    assert len(pts) == r - 1, (len(pts), r)
    sqrt_r = math.sqrt(r)
    arms, cover, total, flag_ok, aa_rows = [], 0, 0, 0, []
    for k in KS:
        F = [p for p in pts if p[0] in set(xs[:k])]
        C = set(F)
        for i in range(len(F)):
            for j in range(i, len(F)):
                s = add(F[i], F[j], a)
                if s is not None:
                    C.add(s)
        d_exact = len(C) / r
        truth_flag = (1 / d_exact) > sqrt_r
        hits_main, cov_main, flags = [], 0, {"point": 0, "robust": 0}
        for lab in ("targets", "aa"):
            for rep in range(REPS):
                g = stream(f"{lab}/k{k}", rep)
                hit = sum(1 for _ in range(N) if pts[g.randrange(r - 1)] in C)
                lo, hi = wilson(hit, N)
                if lo <= d_exact <= hi:
                    cover += 1
                    cov_main += 1
                total += 1
                hits_main.append((lab, rep, hit))
                fp = hit == 0 or (N / hit) > sqrt_r
                fr = (1 / hi) > sqrt_r
                flags["point"] += fp == truth_flag
                flags["robust"] += fr == truth_flag
        main = [h for l, _, h in hits_main if l == "targets"]
        aa = [h for l, _, h in hits_main if l == "aa"]
        mm, ma = sum(main) / (REPS * N), sum(aa) / (REPS * N)
        # A/A: pooled two-proportion z on the two streams
        pp = (mm + ma) / 2
        z = (mm - ma) / math.sqrt(max(pp * (1 - pp) * 2 / (REPS * N), 1e-300))
        aa_rows.append({"k": k, "stream_targets": mm, "stream_aa": ma, "z": z})
        flag_ok += flags["robust"]
        arms.append({"k": k, "signed_points": len(F), "constrained": len(C), "delta_exact": d_exact,
                     "inv_delta_exact": 1 / d_exact, "truth_flag_1_over_delta_gt_sqrt_r": truth_flag,
                     "coverage": cov_main / (2 * REPS), "pooled_delta_hat": (mm + ma) / 2,
                     "flag_agreement_point": flags["point"] / (2 * REPS),
                     "flag_agreement_robust": flags["robust"] / (2 * REPS)})
    res = {"curve": {"p": P, "a": a, "b": b, "r": r, "sqrt_r": sqrt_r},
           "design": {"N": N, "reps_per_stream": REPS, "streams": ["targets", "aa"], "m": 2, "ks": KS},
           "arms": arms, "aa": aa_rows,
           "overall_coverage": cover / total, "intervals": total}
    json.dump(res, open(os.path.join(here, "toy_control.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
