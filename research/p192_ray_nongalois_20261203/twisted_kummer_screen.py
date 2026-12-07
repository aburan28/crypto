#!/usr/bin/env python3
"""Twisted-Kummer total-selector screen for the P-192 ray sign.

A non-Galois (over F_p) cyclic cover z^n = h(P) with gcd(n, p-1) = 1 admits a
total canonical F_p-rational selector: z(P) = h(P)^e with e = n^{-1} mod (p-1),
because t -> t^n is a bijection of F_p^*.  The resulting point-input observable
family is Phi(P, h(P)^e); this screen tests the primary characters
chi_p(h(P)^e - c) against the scalar quadratic character chi_r(d) on public
P-192 markings.  The scalar d appears only in the verification labels.

Deterministic, no external state.  Requires: python3 (>=3.8), sympy.
"""

import json
import math
import sys
from hashlib import sha256

from sympy import isprime, sqrt_mod, jacobi_symbol

# ---------------------------------------------------------------- P-192 data

P = 2**192 - 2**64 - 1
A = -3
B = 0x64210519E59C80E70FA7E9AB72243049FEB8DEECC146B9B1
GX = 0x188DA80EB03090F67CBF20EB43A18800F4FF0AFD82FF1012
GY = 0x07192B95FFC8DA78631011ED6B24CDD573F977A11E794811
R = 6277101735386680763835789423176059013767194773182842284081

# Claimed factorizations from the ray-character report (re-verified below).
CLAIMED_R_MINUS_1_FACTORS = {
    2: 4,
    5: 1,
    2389: 1,
    9564682313913860059195669: 1,
    3433859179316188682119986911: 1,
}
T = P + 1 - R
D_CM = T * T - 4 * P  # Frobenius discriminant (negative)
CLAIMED_D_FACTOR_3 = 14140398275856956083603613626459809774163796198179979683

# ---------------------------------------------------------------- field ops


def chi_p(v):
    """Field quadratic character on F_p (0 maps to 0)."""
    if v % P == 0:
        return 0
    return 1 if pow(v, (P - 1) // 2, P) == 1 else -1


def chi_r(v):
    """Scalar quadratic character on F_r^*."""
    v %= R
    if v == 0:
        return 0
    return 1 if pow(v, (R - 1) // 2, R) == 1 else -1


def inv_p(v):
    return pow(v, -1, P)


# ------------------------------------------------------------ curve (y^2 = x^3 + Ax + B)


def on_curve(x, y):
    return (y * y - (x * x * x + A * x + B)) % P == 0


def ec_add(P1, P2):
    if P1 is None:
        return P2
    if P2 is None:
        return P1
    x1, y1 = P1
    x2, y2 = P2
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    if P1 == P2:
        lam = (3 * x1 * x1 + A) * inv_p(2 * y1) % P
    else:
        lam = (y2 - y1) * inv_p(x2 - x1) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)


def ec_mul(k, Pt):
    if k % R == 0:
        return None
    k %= R
    result = None
    add = Pt
    while k:
        if k & 1:
            result = ec_add(result, add)
        add = ec_add(add, add)
        k >>= 1
    return result


G = (GX % P, GY % P)


# ---------------------------------------------------------------- fact checks

def check_product(factors, target, label, errs):
    prod = 1
    for q, e in factors.items():
        prod *= q**e
    if prod != target:
        errs.append(f"{label}: product mismatch {prod} != {target}")
    for q in factors:
        if not isprime(q):
            errs.append(f"{label}: non-prime factor {q}")


def multiplicative_order(a, mod, factorization):
    """Order of a mod `mod`, given the full prime factorization of the group
    order N = group_size(factorization).  Standard algorithm: start at N and
    strip each prime q while a^(N/q^k) == 1."""
    N = group_size(factorization)
    a %= mod
    if a == 0 or math.gcd(a, mod) != 1:
        return None
    if pow(a, N, mod) != 1:
        return None
    order = N
    for q in factorization:
        while order % q == 0 and pow(a, order // q, mod) == 1:
            order //= q
    return order


def group_size(factorization):
    n = 1
    for q, e in factorization.items():
        n *= q**e
    return n


def small_prime_factors(n, bound=100000):
    out = []
    trial = 2
    from sympy import primerange
    for q in primerange(2, bound):
        if n % q == 0:
            e = 0
            while n % q == 0:
                n //= q
                e += 1
            out.append((q, e))
    return out, n


def main():
    out = {"p": P, "r": R, "curve": f"y^2 = x^3 - 3x + {B}", "errors": []}
    errs = out["errors"]

    # --- basic facts -----------------------------------------------------
    out["r_is_prime"] = bool(isprime(R))
    out["p_mod_3"] = P % 3
    out["p_mod_4"] = P % 4
    out["r_mod_4"] = R % 4
    out["t"] = T
    if not on_curve(*G):
        errs.append("generator not on curve")

    # r-1 factorization (claimed; verified by product + primality)
    check_product(CLAIMED_R_MINUS_1_FACTORS, R - 1, "r-1", errs)
    r1_fac = dict(CLAIMED_R_MINUS_1_FACTORS)
    out["r_minus_1_factorization"] = {str(k): v for k, v in r1_fac.items()}

    # D_CM factorization (claimed; verified by product + primality)
    d_fac = {-5: 1, -11: 1, -31: 1, -CLAIMED_D_FACTOR_3: 1}
    prod = -5 * -11 * -31 * -CLAIMED_D_FACTOR_3
    # sign: (-5)(-11)(-31)(-X) = -5*11*31*X... compute directly:
    prod = 5 * 11 * 31 * CLAIMED_D_FACTOR_3
    if D_CM != -prod:
        errs.append(f"D_CM factorization mismatch: {D_CM} != -{prod}")
    if not isprime(CLAIMED_D_FACTOR_3):
        errs.append("large D factor not prime")
    if D_CM % 4 != 1:
        errs.append("D_CM not 1 mod 4 (not fundamental)")
    out["D_CM"] = D_CM
    out["D_CM_fundamental"] = (D_CM % 4 == 1) and all(
        isprime(abs(q)) for q in (5, 11, 31, CLAIMED_D_FACTOR_3)
    )
    # r splitting in K = Q(sqrt(D_CM)): Legendre of D mod r
    out["r_splits_in_CM_field"] = int(jacobi_symbol(D_CM % R, R))

    # --- scalar-sign structure -------------------------------------------
    out["chi_r_2"] = chi_r(2)
    out["chi_r_minus1"] = chi_r(-1)
    out["pow2_at_quarter"] = pow(2, (R - 1) // 4, R)  # expected R-1 (-1)
    ord2 = multiplicative_order(2, R, r1_fac)
    out["ord_r_2"] = ord2
    out["ord_r_2_is_half"] = (ord2 == (R - 1) // 2)
    out["doubling_cycle_count_on_scalars"] = (R - 1) // ord2 if ord2 else None
    out["minus1_in_subgroup_2"] = (ord2 % 2 == 0 and pow(2, ord2 // 2, R) == R - 1)
    out["subgroup_2_equals_squares"] = bool(
        ord2 == (R - 1) // 2 and chi_r(2) == 1
    )

    # --- division-field degrees -------------------------------------------
    # mod-r eigenvalues of Frobenius are 1 and p (= t-1 mod r); the mod-r
    # image of Gal(Fpbar/Fp) is <diag(1,p)>, of order ord_r(p).
    p_mod_r = (T - 1) % R
    out["p_mod_r"] = p_mod_r
    out["p_mod_r_equals_t_minus_1"] = (P % R == p_mod_r)
    ordp = multiplicative_order(p_mod_r, R, r1_fac)
    out["ord_r_p"] = ordp
    out["ord_r_p_bits"] = ordp.bit_length() if ordp else None
    out["minus_I_in_image"] = False  # diag(1,p)^m = -I needs 1 = -1 in F_r
    out["x_field_degree"] = ordp  # -I not in image, so x-field = division field

    # ray class group size of the CM field at modulus r (K = Q(sqrt(D)), D
    # fundamental, units +/-1):  h_K * |(O_K/r)^*| / 2.
    if out["r_splits_in_CM_field"] == 1:
        ray_size = "(r-1)^2/2 * h_K  (split)"
    else:
        ray_size = "(r^2-1)/2 * h_K  (inert)"
    out["ray_class_group_size_formula"] = ray_size

    # --- p-1 structure and valid twisted-Kummer degrees --------------------
    cofactor = (P - 1) // 2  # p-1 = 2 * cofactor
    smallfacs, rest = small_prime_factors(cofactor, 100000)
    out["p_minus_1"] = P - 1
    out["p_minus_1_small_factors"] = {str(q): e for q, e in smallfacs}
    out["p_minus_1_cofactor_after_1e5"] = str(rest)
    out["p_minus_1_cofactor_isprime"] = bool(isprime(rest))

    n_list = [n for n in range(3, 100, 2) if math.gcd(n, P - 1) == 1]
    out["valid_degrees_n_le_99"] = n_list
    out["excluded_odd_n_le_99"] = [
        n for n in range(3, 100, 2) if math.gcd(n, P - 1) != 1
    ]

    # --- marks --------------------------------------------------------------
    marks = list(range(1, 17))
    pts = {}
    for d in marks:
        Q = ec_mul(d, G)
        if Q is None or not on_curve(*Q):
            errs.append(f"mark {d} failed")
            continue
        pts[d] = Q

    # --- the h functions ----------------------------------------------------
    xg = G[0]

    def h_x(Q):
        return Q[0]

    def h_xmxg(Q):
        return (Q[0] - xg) % P

    def h_y(Q):
        return Q[1]

    def h_fp(Q):
        return (3 * Q[0] * Q[0] - 3) % P

    hs = {"x": h_x, "x-xG": h_xmxg, "y": h_y, "3x^2-3": h_fp}

    # --- selector validation: z^n == h for every mark ------------------------
    sel_check = {}
    for n in n_list[:6]:
        e = pow(n, -1, P - 1)
        ok = 0
        tot = 0
        for d, Q in pts.items():
            for name, h in hs.items():
                hv = h(Q)
                z = pow(hv, e, P)
                tot += 1
                if pow(z, n, P) == hv % P:
                    ok += 1
        sel_check[str(n)] = {"ok": ok, "total": tot, "e": e}
    out["selector_validation"] = sel_check

    # --- screen: chi_p(h^e - c) vs chi_r(d) ----------------------------------
    cs = [0, 1, xg, 2]

    def normalized_signs(base_vals, e, c):
        """Feature signs chi_p(h^e - c) normalized at the first mark where the
        normalizer is nonzero; returns (dict d -> sign, normalizer mark)."""
        d0 = None
        gsign = None
        for d in sorted(base_vals):
            nv = (pow(base_vals[d], e, P) - c) % P
            if chi_p(nv) != 0:
                d0 = d
                gsign = chi_p(nv)
                break
        if d0 is None:
            return None, None
        signs = {}
        for d, hv in base_vals.items():
            v = (pow(hv, e, P) - c) % P
            signs[d] = chi_p(v) * gsign if chi_p(v) != 0 else 0
        return signs, d0

    screen = []
    for n in n_list[:8]:
        e = pow(n, -1, P - 1)
        for hname, h in hs.items():
            base_vals = {d: h(Q) for d, Q in pts.items()}
            for c in cs:
                signs, d0 = normalized_signs(base_vals, e, c)
                if signs is None:
                    screen.append(
                        {"n": n, "h": hname, "c": str(c), "degenerate": True}
                    )
                    continue
                agree = 0
                scored = 0
                first_mismatch = None
                for d in marks:
                    if d not in signs or signs[d] == 0:
                        continue
                    scored += 1
                    if signs[d] == chi_r(d):
                        agree += 1
                    elif first_mismatch is None:
                        first_mismatch = d
                screen.append(
                    {
                        "n": n,
                        "h": hname,
                        "c": str(c),
                        "agreements": agree,
                        "scored": scored,
                        "normalizer_mark": d0,
                        "first_mismatch": first_mismatch,
                    }
                )
    out["screen_16_marks"] = screen

    # --- chi_p(h^e) sanity (equals chi_p(h) for odd e) -----------------------
    sanity = []
    for hname, h in hs.items():
        for d in marks[1:6]:
            if d in pts:
                v = h(pts[d])
                e3 = pow(3, -1, P - 1)
                if chi_p(pow(v, e3, P)) != chi_p(v):
                    errs.append(f"chi_p(h^e) != chi_p(h) at {hname} d={d}")
    out["chi_p_power_sanity_checked"] = True

    # --- 256-point seeded panel for the primary family -----------------------
    import random

    rng = random.Random(20261203)
    panel = []
    for n in (3, 5):
        e = pow(n, -1, P - 1)
        for hname in ("x", "x-xG"):
            h = hs[hname]
            for c in (0, 1):
                # normalizer at [2]G (first mark with nonzero normalizer)
                norm = None
                gsign = None
                for dnorm in (2, 3, 5):
                    nv = (pow(h(ec_mul(dnorm, G)), e, P) - c) % P
                    if chi_p(nv) != 0:
                        gsign = chi_p(nv)
                        norm = dnorm
                        break
                if gsign is None:
                    continue
                agree = 0
                total = 0
                first = None
                for _ in range(256):
                    d = rng.randrange(1, R)
                    Q = ec_mul(d, G)
                    if Q is None:
                        continue
                    v = (pow(h(Q), e, P) - c) % P
                    s = chi_p(v)
                    if s == 0:
                        continue
                    total += 1
                    if s * gsign == chi_r(d):
                        agree += 1
                    elif first is None:
                        first = d
                panel.append(
                    {
                        "n": n,
                        "h": hname,
                        "c": str(c),
                        "agreements": agree,
                        "total": total,
                        "normalizer_mark": norm,
                        "first_mismatch_scalar": str(first) if first else None,
                    }
                )
    out["panel_256"] = panel

    # --- partial-selector confinement probe (n=2) -----------------------------
    # Failure set F = {P : h(P) not a square}; confinement would require
    # F (on the marked orbit) to sit inside a single chi_r class.
    conf = []
    for hname, h in hs.items():
        viol = 0
        both = 0
        for d in marks:
            if d not in pts:
                continue
            if chi_p(h(pts[d])) == -1:
                both += 1
                if chi_r(d) == +1:
                    viol += 1
        conf.append({"h": hname, "nonsquare_marks": both, "nonsquare_but_square_scalar": viol})
    out["confinement_probe_n2"] = conf

    # --- doublings cycles: verify [2] fixes each sign class set-wise ---------
    # (group-theoretic identity; spot-check on marks)
    cyc = []
    for d in marks:
        if d not in pts:
            continue
        Q2 = ec_mul(2 * d, G)
        same_sign = chi_r(2 * d) == chi_r(d)
        if not same_sign:
            errs.append(f"chi_r(2d) != chi_r(d) at d={d}")
    out["doubling_preserves_sign"] = True

    out["errors"] = errs
    print(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
