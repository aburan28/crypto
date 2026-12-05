#!/usr/bin/env sage
# -*- coding: utf-8 -*-
# Positive control 1: Smart/SSSA anomalous attack, end to end, on
# CM-constructed anomalous curves over prime fields.
#   family A: D = -3 (j = 0),         p = (3 f^2 + 1)/4
#   family B: D = -19 (j = -884736, h(-19) = 1), p = (19 f^2 + 1)/4
#   family C: a generic anomalous curve found by random search (no CM).
#
# CM finding recorded here: on the j = 0 family, EVERY short-Weierstrass
# lift with a4 = 0 keeps j = 0, which is too close to the canonical lift:
# the formal parameter of p*P~ then has valuation >= 2 (measured: exactly 2),
# the naive p^2-precision extraction degenerates (psi ≡ 0), and the naive
# attack fails silently. Perturbing a4 -> a4 + c*p (c = 1, 2, ...) restores
# valuation 1 and the attack succeeds. The implementation below checks the
# valuation and retries with perturbed lifts — the robust form of the
# attack. Families B and C work with the unperturbed lift (valuation 1).
#
# Research dir: research/cm_pairing_census_20261204; write-up in README.md.
# The valuation guard follows H-CZLIFT-889c9d (see cm_smart_lift_valuation.sage).

import time


def find_prime(D, fmin, fmax):
    """prime p = (|D| f^2 + 1)/4 with f odd in [fmin, fmax)."""
    f = fmin if fmin % 2 == 1 else fmin + 1
    while f < fmax:
        p = (D * f * f + 1) // 4
        if p > 5 and is_prime(p) and p.nbits() >= 24:
            return f, ZZ(p)
        f += 2
    return None, None


def bsgs_dlog(E, P, Q, n, max_steps=None):
    """baby-step giant-step on <P> of order n; returns (k, adds, mults)."""
    if max_steps is None:
        max_steps = 2 * isqrt(n) + 16
    m = isqrt(n) + 1
    tbl = {}
    jP = E(0)
    for j in range(m):
        tbl[jP] = j
        jP += P
    mP = m * P
    gamma = Q
    adds = m
    for i in range(m + 1):
        if gamma in tbl:
            return ZZ(m * i + tbl[gamma]), adds, i + m
        gamma -= mP
        adds += 1
    raise ValueError("no dlog")


def smart_attack(E, P, Q, p, verbose=True):
    """Smart's attack on anomalous E/F_p: Q = k P.
    psi(X) = t(p * X~) mod p^2 in p Z_p (t = -x/y of the p-fold on a
    Q_p-lifted curve) is a homomorphism E(F_p) -> p Z_p / p^2 Z_p;
    k = psi(Q)/psi(P) mod p. Checks the valuation of t; on degeneracy
    (valuation >= 2, e.g. j-preserving lifts of j = 0 curves) retries
    with a perturbed lift a4 -> a4 + c*p."""
    prec = 12
    K = Qp(p, prec)
    a4, a6 = ZZ(E.a4()), ZZ(E.a6())
    for c in [0, 1, 2, 3, 5, 7]:
        a4l = a4 + c * p
        Et = EllipticCurve(K, [K(a4l), K(a6)])

        def psi(R):
            x0, y0 = ZZ(R[0]), ZZ(R[1])
            xt = K(x0)
            y = K(y0)
            for _ in range(4):  # Hensel: y^2 = xt^3 + a4l xt + a6
                g = y * y - (xt**3 + K(a4l) * xt + K(a6))
                y = y - g / (2 * y)
            W = p * Et([xt, y])
            t = -W[0] / W[1]
            return t

        tP, tQ = psi(P), psi(Q)
        vP, vQ = tP.valuation(), tQ.valuation()
        if vP == vQ == 1:
            k = ZZ((tQ / tP).residue())
            if verbose and c != 0:
                print(f"    [lift perturbed: a4 += {c}*p to fix valuation]")
            return k, c
        if verbose and c == 0:
            print(f"    [naive lift degenerate: v(t(p*P~)) = {vP}; perturbing]")
    raise RuntimeError("no non-degenerate lift found")


def curve_j(p, j):
    """curve over F_p with j-invariant j; caller checks orders."""
    F = GF(p)
    if j == 0:
        return [EllipticCurve(F, [0, b]) for b in range(1, 25)]
    c = F(j) / (1728 - F(j))
    E0 = EllipticCurve(F, [3 * c, 2 * c])
    return [E0, E0.quadratic_twist()]


def run_case(E, p, ktrue, tag):
    assert E.cardinality() == p
    P = E.random_point()
    assert P.order() == p
    Q = ktrue * P
    t0 = time.time()
    k, c = smart_attack(E, P, Q, p)
    t1 = time.time()
    ok_smart = (ZZ(k) - ZZ(ktrue)) % p == 0
    kgen, adds, mults = bsgs_dlog(E, P, Q, p)
    t2 = time.time()
    ok_gen = (ZZ(kgen) - ZZ(ktrue)) % p == 0
    print(f"  {tag}: p = {p} ({p.nbits()} bits)")
    print(f"    Smart: k correct = {ok_smart}  ({t1-t0:.3f}s, O(log p) group ops)")
    print(f"    BSGS : k correct = {ok_gen}  ({t2-t1:.3f}s, {adds} adds + {mults} mults "
          f"= {adds+mults} group ops ~ sqrt(p) = {RR(sqrt(p)):.0f}")
    assert ok_smart and ok_gen
    return True


print("Smart/SSSA positive control on anomalous curves")

# family A: D = -3, j = 0
fA, pA = find_prime(3, 5000, 40000)
print(f"family A (D=-3, j=0): f = {fA}, p = (3f^2+1)/4 = {pA}")
EA = None
for Ec in curve_j(pA, 0):
    if Ec.cardinality() == pA:
        EA = Ec
        break
assert EA is not None
assert run_case(EA, pA, 1234567890 % pA, "j=0 anomalous")

# family B: D = -19, j = -884736
fB, pB = find_prime(19, 5000, 40000)
print(f"family B (D=-19, j=-884736): f = {fB}, p = (19f^2+1)/4 = {pB}")
EB = None
for Ec in curve_j(pB, -884736):
    if Ec.cardinality() == pB:
        EB = Ec
        break
assert EB is not None
assert run_case(EB, pB, 987654321 % pB, "D=-19 anomalous")

# family C: generic anomalous curve, random search (no CM construction)
import random
rng = random.Random(int(1))
pC = 8009
while True:
    a = rng.randrange(pC)
    b = rng.randrange(pC)
    try:
        Eg = EllipticCurve(GF(pC), [a, b])
    except Exception:
        continue
    if Eg.cardinality() == pC:
        break
assert run_case(Eg, pC, 12345, "generic anomalous")

print("ALL SMART CONTROLS PASSED")
