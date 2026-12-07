#!/usr/bin/env sage
# F_21 P-192 adaptation: the descent-consistency obstruction, empirical.
#
# Lemma (this round): the (F_42, F_21) arithmetic form of the F_21-geometric
# septic cover requires mu_3 < F_p, i.e. 3 | p-1.  For p = 2 (mod 3), any
# sigma-semilinear descent sigma~ of the F_{p^2}-structure must invert mu_3
# (ord_3(p) = 2), which forces sigma~ tau sigma~^{-1} = tau^{-1} on the
# cubic generator; but sigma~(zeta) = zeta^p and the abelian (Z/7)^x force
# sigma~ tau sigma~^{-1} = tau.  tau has order 3, so tau != tau^{-1}: the
# two requirements are incompatible, and no F_p-form with arithmetic F_42
# exists.  P-192 has p = 2 (mod 3): the F_21 gate closes negatively.
#
# Empirical predictions verified here (all computations in F_{p^6}):
#  O1  p in {17, 47} (p = 2 mod 3, ord_7(p) = 6): the F_{p^2}-septic
#      F_P(W) = prod (W - w_k) has coefficients in F_{p^2} (tau-invariance,
#      c^{p^2} = c) but NOT in F_p (c^p != c for at least one coefficient);
#      sigma(F_P) != F_P; the sigma-image of a letter is not a letter.
#  O2  p = 61 (p = 1 mod 3, ord_7(p) = 6, positive control): the septic
#      coefficients ARE in F_p (c^p = c) -- the descent works.
#
# Deterministic; writes F21_DESCENT_OBSTRUCTION.json.

import json


def first_nonsquare(p):
    for a in range(2, p):
        if kronecker(a, p) == -1:
            return a
    raise RuntimeError


def probe(p, expect):
    Fp = GF(p)
    K = GF(p**6, name="c")
    omega = K.multiplicative_generator() ** ((p**6 - 1) // 3)
    assert omega**3 == 1 and omega != 1
    zeta = K.multiplicative_generator() ** ((p**6 - 1) // 7)
    zz = zeta
    o7 = 1
    while zz != 1:
        zz *= zeta
        o7 += 1
    assert o7 == 7

    a_ns = first_nonsquare(p)
    out = {"p": p, "expect": expect, "g": "x^2+%d" % a_ns,
           "ord7_p": Mod(p, 7).multiplicative_order(),
           "p_mod_3": p % 3, "points": 0, "skipped": 0,
           "coeffs_in_Fp2": 0, "coeffs_in_Fp": 0, "septic_sigma_fixed": 0,
           "sigma_letters_in_set": 0, "per_point": []}

    E = None
    for a in range(0, p):
        for b in range(1, p):
            if (4 * a**3 + 27 * b**2) % p == 0:
                continue
            C = EllipticCurve(GF(p), [a, b])
            if C.order() >= 12:
                E = C
                break
        if E is not None:
            break

    RK = PolynomialRing(K, "W")
    Wp = RK.gen()
    e7 = inverse_mod(7, p**2 - 1)
    cube_bijective = (gcd(3, p - 1) == 1)
    e3 = inverse_mod(3, p - 1) if cube_bijective else None

    for P in E.points():
        if P.is_zero():
            continue
        xP = Fp(P[0])
        gP = xP**2 + a_ns
        if gP == 0:
            out["skipped"] += 1
            continue
        if cube_bijective:
            s = Fp(gP) ** e3
            assert s**3 == gP
        else:
            # cube root in F_p only if gP is a cube; else skip (positive
            # control restricted to cube-valued fibers)
            if Mod(gP, p) ** ((p - 1) // gcd(3, p - 1)) != 1:
                out["skipped"] += 1
                continue
            Rx = PolynomialRing(Fp, "S")
            rts = (Rx.gen() ** 3 - gP).roots()
            if not rts:
                out["skipped"] += 1
                continue
            s = rts[0][0]
        out["points"] += 1
        sK = K(s)
        u0 = K(xP) - sK
        u1 = K(xP) - omega * sK
        u2 = K(xP) - omega**2 * sK
        if u0 == 0 or u1 == 0 or u2 == 0:
            out["skipped"] += 1
            continue
        h0 = 1 / (u2 * u1**2 * u0**4)
        assert h0 ** (p**2) == h0  # h0 in F_{p^2}
        z0 = h0**e7
        assert z0**7 == h0
        assert z0 ** (p**2) == z0  # z0 in F_{p^2}
        v0 = u1 * u0**2
        letters = [zeta**k * z0 + u0 * (zeta**k * z0) ** 2 + v0 * (zeta**k * z0) ** 4 for k in range(7)]
        if len(set(letters)) != 7:
            out["skipped"] += 1
            continue
        FP = prod(Wp - letters[k] for k in range(7))
        coeffs = FP.coefficients()
        inFp2 = all(c ** (p**2) == c for c in coeffs)
        nFp = sum(1 for c in coeffs if c**p == c)
        sig_fixed = RK([c**p for c in FP.coefficients(sparse=False)]) == FP if len(FP.coefficients(sparse=False)) == 8 else None
        # sigma-image of letter 0 in the letter set?
        sig0 = letters[0] ** p
        in_set = any(sig0 == L for L in letters)
        if inFp2:
            out["coeffs_in_Fp2"] += 1
        if nFp == len(coeffs):
            out["coeffs_in_Fp"] += 1
        if sig_fixed:
            out["septic_sigma_fixed"] += 1
        if in_set:
            out["sigma_letters_in_set"] += 1
        out["per_point"].append({"n_coeffs": len(coeffs), "n_in_Fp": nFp,
                                 "sigma_septic_fixed": bool(sig_fixed),
                                 "sigma_letter_in_set": bool(in_set)})
    return out


with open("F21_DESCENT_OBSTRUCTION.json", "w") as f:
    data = {"probes": [], "errors": []}
    for p, expect in ((17, "obstructed"), (47, "obstructed"), (61, "descent_works")):
        try:
            data["probes"].append(probe(p, expect))
        except Exception as exc:
            import traceback

            data["errors"].append("p=%d: %r\n%s" % (p, exc, traceback.format_exc()[-1200:]))
    json.dump(data, f, indent=1, default=str)

print(json.dumps(data, indent=1, default=str)[:3500])
