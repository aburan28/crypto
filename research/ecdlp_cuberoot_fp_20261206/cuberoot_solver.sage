# End-to-end cube-root-regime ECDLP solver for prime fields (m = 6, B = ceil(3 p^{1/6})).
#
# Continues research/ecdlp-ic-frontier-20261204/ (GOAL_LOWMEM_CUBEROOT.md,
# MITM_BENCH.md). The frontier measured 6-sum *decomposition finding* only
# (16-18 of 20 targets found, fitted exponent 0.487). This script closes the
# loop: it recovers the actual discrete log and verifies it, using the same
# curve family, factor-base construction and MITM 3+3 finder as mitm_bench.sage.
#
# Method (all arithmetic mod n, the prime group order):
#   1. Factor base FB = first B points with small x (C(B+5,6) ~ p coverage).
#   2. Anchor relations: for random r, decompose [r]G = P1+...+P6 with Pi in FB.
#      Since log([r]G) = r is known, each decomposition is one linear equation
#      sum_i x_{Pi} = r over the unknown FB logs x_P. With B unknowns, B+slack
#      independent equations determine every x_P by linear algebra over GF(n).
#   3. Target recovery: for random s, decompose Q + [s]G (log = k + s unknown
#      but the point is decomposable); then k = sum_i x_{Pi} - s.
#   4. Verification: exact point check kG == Q.
#
# Honest scope: this verifies the cube-root *parameter regime* end to end. The
# decomposition finder is the birthday-bounded MITM table, so the total cost is
# NOT p^{1/3}; the report states the measured gap. No solver-or-speedup claim.
#
# Usage:
#   sage cuberoot_solver.sage --bits 28 [--seed 20261206] [--slack 2] [--json-out results.json]

import argparse, json, time
from sage.all import *

def parse_args():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bits", type=int, default=28, choices=range(16, 33))
    ap.add_argument("--seed", type=int, default=20261206)
    ap.add_argument("--slack", type=int, default=2,
                    help="anchor equations beyond B (rank headroom)")
    ap.add_argument("--max-attempts-mult", type=int, default=8,
                    help="cap anchor attempts at mult * (B + slack)")
    ap.add_argument("--json-out", default=None)
    return ap.parse_args()

def prime_order_curve(bits):
    # Identical to mitm_bench.sage: smallest p >= 2^(bits-1) with #E(F_p) prime,
    # E : y^2 = x^3 - 3x + 1.
    p = next_prime(2**(bits-1))
    while True:
        E = EllipticCurve(GF(p), [-3, 1])
        n = E.order()
        if n.is_prime():
            return p, E, n
        p = next_prime(p)

def factor_base(E, p, B):
    # Identical to mitm_bench.sage: first B points with small x, x = 1, 2, ...
    fb, x = [], 1
    while len(fb) < B:
        pts = E.lift_x(GF(p)(x), all=True)
        if pts:
            fb.append(pts[0])
        x += 1
    return fb

def build_three_sum_table(fb):
    # Identical to mitm_bench.sage: all multisets {i,j,k}, i <= j <= k,
    # counting point additions. Returns (table, ops_build).
    sums, ops_build = {}, 0
    B = len(fb)
    for i in range(B):
        for j in range(i, B):
            pij = fb[i] + fb[j]; ops_build += 1
            for k in range(j, B):
                s = pij + fb[k]; ops_build += 1
                sums.setdefault(s, (i, j, k))
    return sums, ops_build

def decompose(R, sums):
    # Scan the table in insertion order; first hit wins (as in the bench).
    # Returns (ops_scanned, (i,j,k,i2,j2,k2)) or (ops_scanned, None) on a miss
    # (miss = full-table scan).
    ops = 0
    for s, t in sums.items():
        ops += 1
        if (R - s) in sums:
            t2 = sums[R - s]
            return ops, t + t2
    return ops, None

def emit(led, args):
    print(json.dumps(led, indent=2, default=int))
    if args.json_out:
        with open(args.json_out, "w") as f:
            json.dump(led, f, indent=2, default=int)

def main():
    args = parse_args()
    set_random_seed(args.seed)
    import random as _pyrandom
    _pyrandom.seed(int(args.seed))
    led = {"bits": args.bits, "seed": args.seed, "slack": args.slack}
    t0 = time.time()

    p, E, n = prime_order_curve(args.bits)
    Fq = GF(n)
    led["p"] = int(p); led["n"] = int(n)
    led["curve"] = "y^2 = x^3 - 3x + 1 over F_p, #E prime"
    led["t_curve_s"] = round(time.time() - t0, 3)

    B = int(math.ceil(3.0 * float(p)**(1.0/6.0)))
    led["B"] = B
    led["coverage_C_B5_6_over_n"] = float(binomial(B + 5, 6)) / float(n)

    fb = factor_base(E, p, B)
    t1 = time.time()
    sums, ops_build = build_three_sum_table(fb)
    led["t_table_s"] = round(time.time() - t1, 3)
    led["table_size"] = len(sums)
    led["ops_build"] = ops_build

    # Generators of the (prime-order) group.
    G = E.random_point()
    while G == E(0):
        G = E.random_point()
    led["t_table_done_s"] = round(time.time() - t0, 3)

    # ---- Phase 2: anchor relations + linear algebra over Fq(n) ----
    t2 = time.time()
    need = B + args.slack
    cap = args.max_attempts_mult * need
    rows, rhs = [], []
    attempts = misses = 0
    while len(rows) < need and attempts < cap:
        r = ZZ.random_element(1, n)
        R = Fq(r) * G
        attempts += 1
        ops, dec = decompose(R, sums)
        led.setdefault("anchor_ops_scanned", 0)
        led["anchor_ops_scanned"] += ops
        if dec is None:
            misses += 1
            continue
        i, j, k, i2, j2, k2 = dec
        row = vector(Fq, B)
        for idx in (i, j, k, i2, j2, k2):
            row[idx] += 1
        rows.append(row); rhs.append(Fq(r))
    t3 = time.time()
    led["anchor_attempts"] = attempts
    led["anchor_misses"] = misses
    led["anchor_relations"] = len(rows)
    led["t_anchors_s"] = round(time.time() - t2, 3)

    if len(rows) < B:
        led["status"] = "FAILED: too few anchor relations"
        print(json.dumps(led, indent=2, default=int)); return

    M = matrix(Fq, rows)
    b = vector(Fq, rhs)
    rk = M.rank()
    led["matrix_rank"] = rk
    led["matrix_rank_full"] = (rk == B)
    if rk < B:
        led["status"] = "FAILED: anchor system rank deficient"
        print(json.dumps(led, indent=2, default=int)); return
    # Particular solution (system has full column rank; unique).
    x = M.solve_right(b)
    led["t_la_s"] = round(time.time() - t3, 3)

    # ---- Phase 3: target recovery ----
    t5 = time.time()
    k = ZZ.random_element(1, n)
    Q = Fq(int(k)) * G
    target_attempts = target_misses = 0
    k_rec = None
    while k_rec is None and target_attempts < cap:
        s = ZZ.random_element(1, n)
        R = Q + Fq(int(s)) * G
        target_attempts += 1
        ops, dec = decompose(R, sums)
        led.setdefault("target_ops_scanned", 0)
        led["target_ops_scanned"] += ops
        if dec is None:
            target_misses += 1
            continue
        i, j, k2_, i2, j2, k3 = dec
        ssum = x[i] + x[j] + x[k2_] + x[i2] + x[j2] + x[k3]
        k_rec = ZZ(int(ssum)) - ZZ(int(s))
    led["target_attempts"] = target_attempts
    led["target_misses"] = target_misses
    led["t_target_s"] = round(time.time() - t5, 3)

    if k_rec is None:
        led["status"] = "FAILED: target never decomposed"
        print(json.dumps(led, indent=2, default=int)); return

    # ---- Phase 4: verification ----
    k_mod = ZZ(int(k_rec)) % n
    ok_point = (Fq(int(k_mod)) * G) == Q
    ok_scalar = (k_mod == ZZ(int(k)) % n)
    led["k_recovered"] = int(k_mod)
    led["k_secret"] = int(k)
    led["verify_point_kG_eq_Q"] = bool(ok_point)
    led["verify_scalar_equal"] = bool(ok_scalar)

    # ---- Cost ledger ----
    total_decomps = attempts + target_attempts
    total_ops = ops_build + led["anchor_ops_scanned"] + led["target_ops_scanned"]
    led["total_ec_adds"] = total_ops
    led["total_decompositions"] = total_decomps
    led["ops_per_decomposition"] = round(total_ops / total_decomps, 1)
    led["t_total_s"] = round(time.time() - t0, 3)
    led["status"] = "OK" if (ok_point and ok_scalar) else "FAILED"
    print(json.dumps(led, indent=2, default=int))
    if args.json_out:
        with open(args.json_out, "w") as f:
            json.dump(led, f, indent=2, default=int)

if __name__ == "__main__":
    main()
