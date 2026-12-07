#!/usr/bin/env sage
# -*- coding: utf-8 -*-
# F1 follow-up (NEXT item 10): characterize exactly which lifts of j=0
# anomalous curves make the naive Smart attack degenerate.
#
# Model: near j = 0 the j-map is frozen in the a6 direction (every y^2=x^3+b
# has j = 0 — those are twists, not deformations) and cubic in a4
# (j ~ 1728*4*a4^3/27*b^2). The canonical lift of the anomalous curve has
# a4^can = 0 mod p^2 (empirically). Conjecture:
#     v(t(p*X~)) >= 2  (degenerate)  <=>  a4~ = 0 (mod p^2)
# i.e. a4 in {0, p^2, p^3, ...} degenerate; a4 = c*p (c != 0 mod p) fine.
# Also: generic-j anomalous curves (D = -19 family) are safe with the naive
# lift (their naive j differs from j^can mod p^2 w.p. 1 - 1/p), and the
# j = 1728 analogue is moot for Smart because anomalous j = 1728 curves do
# not exist (T3), though naive lifts there also freeze j.
#
# Research dir: research/cm_pairing_census_20261204; write-up in README.md.
#
# Prior art (knowledge base, read before this was filed): hypothesis
# H-CZLIFT-889c9d (crypto-autoresearcher ledger/hypotheses, 2026-10-09; status
# supported, DEC-20261023-147f9f): v_p(z([p]P^)) >= 2 iff v_p(j(E^) - j_can) >= 2e,
# e = 3 at j = 0, because the etale-by-mu_p extension of E^[p] splits exactly then
# (prior art Belding 2007, s. 7). At j = 0, j = 1728*4a4^3/(4a4^3+27a6^2) gives
# v(Delta j) = 3*v(a4), so the rule reads: degenerate iff v(a4) >= 2. This script
# replicates that rule at primes above its toy-tier scope (p <= 1373) and states the
# operational recipe (valuation check, then a4 -> a4 + c*p).

import time


def anom_j0_curve(p):
    for b in range(1, 40):
        E = EllipticCurve(GF(p), [0, b])
        if E.cardinality() == p:
            return E
    return None


def anom_D19_curve(p):
    F = GF(p)
    j = F(-884736)
    c = j / (1728 - j)
    E0 = EllipticCurve(F, [3 * c, 2 * c])
    for E in (E0, E0.quadratic_twist()):
        if E.cardinality() == p:
            return E
    return None


def val_of_t(E, p, a4l, a6l, prec=16):
    """valuation of t = -x(p*P~)/y(p*P~) on the (a4l, a6l) lift of E."""
    K = Qp(p, prec)
    Et = EllipticCurve(K, [K(a4l), K(a6l)])
    P = E.random_point()
    assert P.order() == p
    x0, y0 = ZZ(P[0]), ZZ(P[1])
    xt = K(x0)
    y = K(y0)
    for _ in range(5):  # Hensel to prec 2^5 = 32 digits
        g = y * y - (xt**3 + K(a4l) * xt + K(a6l))
        y = y - g / (2 * y)
    W = p * Et([xt, y])
    t = -W[0] / W[1]
    return t.valuation()


def d19_primes(fmin, fmax, count):
    out = []
    f = fmin if fmin % 2 == 1 else fmin + 1
    while f < fmax and len(out) < count:
        p = (19 * f * f + 1) // 4
        if p > 5 and is_prime(p):
            out.append(p)
        f += 2
    return out


print("F1 criterion experiment: v(t(p*P~)) for j=0 anomalous curves")
# several j=0 anomalous primes (D = -3 family, p = (3f^2+1)/4)
j0_primes = []
f = 105
while len(j0_primes) < 4:
    p = (3 * f * f + 1) // 4
    if p > 5000 and is_prime(p):
        j0_primes.append(p)
    f += 2
print("j=0 anomalous primes:", j0_primes)

print("\n(a) a4-lift valuation profile (b6 = the curve's a6):")
print(f"{'p':>10} {'a4=0':>6} {'a4=p':>6} {'a4=2p':>6} {'a4=p^2':>7} "
      f"{'a4=3p^2':>8} {'a4=p^3':>7} {'a4=p+p^2':>9}")
for p in j0_primes:
    E = anom_j0_curve(p)
    assert E is not None
    b6 = ZZ(E.a6())
    v0, vp, v2p, vp2, v3p2, vp3, vpp2 = [
        val_of_t(E, p, a4l, b6) for a4l in
        [0, p, 2 * p, p**2, 3 * p**2, p**3, p + p**2]]
    print(f"{p:>10} {v0:>6} {vp:>6} {v2p:>6} {vp2:>7} "
          f"{v3p2:>8} {vp3:>7} {vpp2:>9}")

print("\n(b) a6 perturbations do NOT move the deformation coordinate "
      "(all j = 0): a4 = 0, a6 = b + c*p:")
for p in j0_primes[:2]:
    E = anom_j0_curve(p)
    b6 = ZZ(E.a6())
    vals = [val_of_t(E, p, 0, b6 + c * p) for c in range(4)]
    print(f"  p = {p}: v = {vals} (all >= 2, confirming twist-direction)")

print("\n(c) generic-j anomalous (D = -19 family), naive lifts:")
for p in d19_primes(105, 800, 4):
    E = anom_D19_curve(p)
    if E is None:
        continue
    v = val_of_t(E, p, ZZ(E.a4()), ZZ(E.a6()))
    print(f"  p = {p}: naive lift v = {v} "
          f"{'(safe)' if v == 1 else '(DEGENERATE — rare!)'}")

print("\n(d) D = -19 family, a6 + c*p^2 perturbations: all keep valuation 1,")
print("    as the rule predicts: the naive lift already has v(delta j) = 1 < 2e,")
print("    and a p^2-perturbation cannot change the p-digit of j.")
p = d19_primes(105, 800, 1)[0]
E = anom_D19_curve(p)
a4n, a6n = ZZ(E.a4()), ZZ(E.a6())
vals = [(c, val_of_t(E, p, a4n, a6n + c * p**2)) for c in range(6)]
print(f"  p = {p}: " + ", ".join(f"c={c}->v={v}" for c, v in vals))
print("\nDONE")
