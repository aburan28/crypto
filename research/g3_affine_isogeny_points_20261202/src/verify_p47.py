#!/usr/bin/env python3
"""Independent re-verification of the lab's genus-3 affine-(2,2,2) example at p=47
(research/g3_affine_isogeny_20261123 RESULTS.md, kernel 0, label "Jacobian").

We recompute, from scratch in pure Python:
  * #C(F_{47^k}) for k=1,2,3 on the hyperelliptic curve C: y^2 = f(x);
  * the genus-3 Frobenius charpoly and #J(F_47); confirm it is the claimed
    prime 90523 and its L-key matches P_J;
  * #X(F_47^k) for the published plane quartic X, as far as is feasible in pure
    Python (k=1,2 by projective enumeration; k=3 by x-fibre root counting),
    and confirm P_X = P_J (so Jac(X) and J share order -> the transfer target
    is sound and prime-order).

Everything here is exact. Grounds prediction P1 of PROTOCOL.md. [pcc:unverified]
"""
from __future__ import annotations
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ff import GF, is_prime                       # noqa: E402
from charpoly import charpoly_from_counts         # noqa: E402

P = 47

# C: y^2 = f(x), f monic irreducible septic (odd model, one point at infinity).
F = [33, 20, 21, 5, 29, 38, 16, 1]  # constant .. x^7

# Published lab values (to be reproduced independently).
LAB = {
    "f": F,
    "J_order": 90523,
    "P_J": [103823, -15463, 2491, -375, 53, -7, 1],  # constant .. T^6 (their listing)
    "X_counts": {"N1": 41, "N2": 2267, "N3": 103469},
    "C_note": "f = x^7+16x^6+38x^5+29x^4+5x^3+21x^2+20x+33",
}

# X: homogeneous quartic in (x,y,z) over F_47, from RESULTS.md. Stored as a dict
# monomial (i,j,l) with i+j+l=4 -> coefficient (x^i y^j z^l).
X_TERMS = {
    (0, 0, 4): 1, (0, 1, 3): 32, (0, 2, 2): 21, (0, 3, 1): 10, (0, 4, 0): 8,
    (1, 0, 3): 42, (1, 1, 2): 24, (1, 2, 1): 22, (1, 3, 0): 25,
    (2, 0, 2): 6, (2, 1, 1): 14, (2, 2, 0): 5,
    (3, 0, 1): 31, (3, 1, 0): 41,
    (4, 0, 0): 42,
}


def count_C(p, k):
    """#C(F_{p^k}) for y^2=f(x), deg f = 7 (odd model): 1 + sum_x (#y)."""
    gf = GF(p, k)
    total = 1  # point at infinity (single, odd-degree model)
    one = gf.one()
    for x in gf.elements():
        fx = gf.poly_eval(F, x)
        if gf.is_zero(fx):
            total += 1
        elif gf.pow(fx, (gf.q - 1) // 2) == one:
            total += 2
        # else 0
    return total


# ---- polynomials over GF for the quartic x-fibre method ----
def poly_trim(gf, a):
    while len(a) > 1 and gf.is_zero(a[-1]):
        a.pop()
    return a


def poly_mul(gf, a, b):
    if (len(a) == 1 and gf.is_zero(a[0])) or (len(b) == 1 and gf.is_zero(b[0])):
        return [gf.zero()]
    res = [gf.zero()] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if gf.is_zero(ai):
            continue
        for j, bj in enumerate(b):
            if gf.is_zero(bj):
                continue
            res[i + j] = gf.add(res[i + j], gf.mul(ai, bj))
    return poly_trim(gf, res)


def poly_mod(gf, a, m):
    """a mod m, monic not required; m assumed with invertible leading coeff."""
    a = a[:]
    dm = len(m) - 1
    lead = m[-1]
    # inverse of lead
    inv = gf.pow(lead, gf.q - 2)
    while len(a) - 1 >= dm and not (len(a) == 1 and gf.is_zero(a[0])):
        da = len(a) - 1
        if gf.is_zero(a[-1]):
            a.pop()
            continue
        c = gf.mul(a[-1], inv)
        shift = da - dm
        for i in range(dm + 1):
            a[shift + i] = gf.sub(a[shift + i], gf.mul(c, m[i]))
        poly_trim(gf, a)
    return poly_trim(gf, a)


def poly_gcd(gf, a, b):
    a = poly_trim(gf, a[:])
    b = poly_trim(gf, b[:])
    while not (len(b) == 1 and gf.is_zero(b[0])):
        a, b = b, poly_mod(gf, a, b)
    # make monic
    inv = gf.pow(a[-1], gf.q - 2)
    return [gf.mul(c, inv) for c in a]


def poly_powmod_x(gf, e, m):
    """x^e mod m."""
    result = [gf.one()]
    base = poly_mod(gf, [gf.zero(), gf.one()], m)  # x mod m
    while e > 0:
        if e & 1:
            result = poly_mod(gf, poly_mul(gf, result, base), m)
        base = poly_mod(gf, poly_mul(gf, base, base), m)
        e >>= 1
    return result


def quartic_y_poly(gf, x):
    """G(x, y, 1) as a polynomial in y (coeff list, const..)."""
    coeffs = {}
    for (i, j, l), c in X_TERMS.items():
        # z = 1
        term = gf.mul(gf.from_int(c), gf.pow(x, i))
        coeffs[j] = gf.add(coeffs.get(j, gf.zero()), term)
    deg = max(coeffs) if coeffs else 0
    return poly_trim(gf, [coeffs.get(d, gf.zero()) for d in range(deg + 1)])


def count_X_affine_z1(gf):
    """count (x,y) in F_q^2 with G(x,y,1)=0 via x-fibre root counting."""
    total = 0
    xq = None
    for x in gf.elements():
        gpoly = quartic_y_poly(gf, x)
        if len(gpoly) == 1:
            # G(x,y,1) constant in y
            if gf.is_zero(gpoly[0]):
                total += gf.q  # every y works (shouldn't happen for smooth X)
            continue
        # number of distinct roots of gpoly in F_q = deg gcd(gpoly, y^q - y)
        yq = poly_powmod_x(gf, gf.q, gpoly)  # y^q mod gpoly
        # y^q - y
        ym = yq[:]
        if len(ym) < 2:
            ym = ym + [gf.zero()] * (2 - len(ym))
        ym[1] = gf.sub(ym[1], gf.one())
        ym = poly_trim(gf, ym)
        g = poly_gcd(gf, gpoly, ym)
        total += len(g) - 1  # number of distinct roots
    return total


def count_X_infinity(gf):
    """points on z=0 line: G(x,y,0)=0 projectively."""
    # binary quartic in (x,y). Count projective points [x:y:0].
    # chart y=1: roots x of G(x,1,0); plus point [1:0:0] if G(1,0,0)=0.
    cnt = 0
    # G(x,1,0)
    coeffs = {}
    for (i, j, l), c in X_TERMS.items():
        if l != 0:
            continue
        coeffs[i] = gf.add(coeffs.get(i, gf.zero()), gf.mul(gf.from_int(c), gf.one()))
    deg = max(coeffs) if coeffs else 0
    gpoly = poly_trim(gf, [coeffs.get(d, gf.zero()) for d in range(deg + 1)])
    if len(gpoly) == 1:
        if gf.is_zero(gpoly[0]):
            cnt += gf.q
    else:
        yq = poly_powmod_x(gf, gf.q, gpoly)
        ym = yq[:]
        if len(ym) < 2:
            ym = ym + [gf.zero()] * (2 - len(ym))
        ym[1] = gf.sub(ym[1], gf.one())
        ym = poly_trim(gf, ym)
        g = poly_gcd(gf, gpoly, ym)
        cnt += len(g) - 1
    # point [1:0:0]: coefficient of x^4 term
    if gf.is_zero(gf.from_int(X_TERMS.get((4, 0, 0), 0))):
        cnt += 1
    return cnt


def count_X(p, k):
    gf = GF(p, k)
    return count_X_affine_z1(gf) + count_X_infinity(gf)


def main():
    out = {"p": P, "lab": LAB, "computed": {}}
    t0 = time.time()

    # --- hyperelliptic C ---
    NC = {}
    for k in (1, 2, 3):
        NC[k] = count_C(P, k)
    out["computed"]["C_counts"] = NC
    cp = charpoly_from_counts(P, NC[1], NC[2], NC[3])
    out["computed"]["charpoly"] = cp
    out["computed"]["J_order"] = cp["order"]
    out["computed"]["J_order_prime"] = is_prime(cp["order"])
    out["checks"] = {}
    out["checks"]["J_order_matches_lab"] = (cp["order"] == LAB["J_order"])
    # Our Lpoly is L(T)=prod(1-a_i T) listed T^0..T^6; the lab lists the
    # characteristic poly prod(T-a_i) = reverse coefficient order. Same data.
    out["checks"]["Lpoly_matches_P_J"] = (
        cp["Lpoly"] == LAB["P_J"] or cp["Lpoly"] == LAB["P_J"][::-1]
    )

    print(f"[C] #C(F_47)   = {NC[1]}")
    print(f"[C] #C(F_47^2) = {NC[2]}")
    print(f"[C] #C(F_47^3) = {NC[3]}")
    print(f"[C] L-key (-e1,e2,-e3) = {(-cp['e'][0], cp['e'][1], -cp['e'][2])}")
    print(f"[C] #J(F_47) = {cp['order']}  prime={out['computed']['J_order_prime']}")
    print(f"[C] #J matches lab 90523: {out['checks']['J_order_matches_lab']}")
    print(f"[C] L-poly matches P_J:   {out['checks']['Lpoly_matches_P_J']}")

    # --- quartic X ---
    NX = {}
    for k in (1, 2):
        NX[k] = count_X(P, k)
        print(f"[X] #X(F_47^{k}) = {NX[k]}  (lab N{k}={LAB['X_counts'][f'N{k}']})  "
              f"t={time.time()-t0:.1f}s")
    # k=3 is the expensive one; attempt with a soft time budget.
    try:
        NX[3] = count_X(P, 3)
        print(f"[X] #X(F_47^3) = {NX[3]}  (lab N3={LAB['X_counts']['N3']})  "
              f"t={time.time()-t0:.1f}s")
    except KeyboardInterrupt:
        NX[3] = None
    out["computed"]["X_counts"] = NX

    if NX.get(3) is not None:
        cpx = charpoly_from_counts(P, NX[1], NX[2], NX[3])
        out["computed"]["X_charpoly"] = cpx
        out["checks"]["X_order_equals_J"] = (cpx["order"] == cp["order"])
        out["checks"]["P_X_equals_P_J"] = (cpx["Lpoly"] == cp["Lpoly"])
        print(f"[X] #Jac(X)(F_47) = {cpx['order']}")
        print(f"[X] P_X == P_J: {out['checks']['P_X_equals_P_J']}   "
              f"#Jac(X)==#J: {out['checks']['X_order_equals_J']}")
    else:
        # at least check N1,N2 reproduce a1,a2
        s1 = P + 1 - NX[1]
        s2 = P ** 2 + 1 - NX[2]
        a1 = s1
        a2 = (a1 * s1 - s2) // 2
        out["checks"]["X_a1_matches"] = (a1 == cp["e"][0])
        out["checks"]["X_a2_matches"] = (a2 == cp["e"][1])
        print(f"[X] a1,a2 from N1,N2: {a1},{a2}  match J: "
              f"{out['checks']['X_a1_matches']},{out['checks']['X_a2_matches']}")

    out["wall_seconds"] = round(time.time() - t0, 2)
    with open(os.path.join(HERE, "..", "data", "verify_p47.json"), "w") as fh:
        json.dump(out, fh, indent=2, default=str)
    print(f"\nwrote data/verify_p47.json  ({out['wall_seconds']}s)")
    allchecks = {k: v for k, v in out["checks"].items()}
    print("CHECKS:", json.dumps(allchecks))
    return all(bool(v) for v in allchecks.values())


if __name__ == "__main__":
    ok = main()
    sys.exit(0 if ok else 1)
