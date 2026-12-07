#!/usr/bin/env sage
# The exactness-window ladder: cross-family bias sweep for the total-selector
# observables (T_1 Kummer, T_2 Dickson, T_3 A_4 ratio, F_21 period).
#
# For each family and a ladder of primes (with the family's required
# congruences), draw several prime-order curves deterministically, run
# EXHAUSTIVE panels over all nonzero marks for a small set of structured
# parameter variants and constants c_0, and record the best agreement
# fraction with the scalar sign chi_r(d).
#
# The degree gate of the earlier rounds permits exactness only while
# (r - 2) <= 2 D sqrt(p) for the effective algebraic degree D of the
# observable.  The ladder measures where the exactness window closes
# (the largest gate ratio (r-2)/(2 sqrt p) at which any draw is exact)
# and whether any residual bias survives beyond it.  P-192 sits at a gate
# ratio of about 2^96, astronomically beyond any plausible window edge.
#
# Deterministic (fixed LCG for curve search).  Writes BIAS_LADDER_RESULTS.json.

import json
from sage.all import GF, EllipticCurve, is_prime, kronecker, PolynomialRing, sqrt, ZZ


def lcg_stream(seed):
    state = seed % (2**31)
    while True:
        state = (1103515245 * state + 12345) % (2**31)
        yield state


def find_prime_curves(p, count=3, seed=1):
    rng = lcg_stream(seed * 1000003 + p)
    curves = []
    tried = 0
    while len(curves) < count and tried < 4000:
        tried += 1
        a = next(rng) % p
        b = (next(rng) % (p - 1)) + 1
        if (4 * a**3 + 27 * b**2) % p == 0:
            continue
        E = EllipticCurve(GF(p), [a, b])
        N = E.order()
        if is_prime(ZZ(N)) and ZZ(N) >= 11:
            curves.append((E, ZZ(N)))
    return curves


def chi(p, v):
    v = GF(p)(v)
    if v == 0:
        return 0
    return 1 if kronecker(v, p) == 1 else -1


# ---------------------------------------------------------------- evaluators


def eval_T1(p, P, n, hname, Gx):
    e = inverse_mod(n, p - 1)
    x = P[0]
    hv = x if hname == "x" else (x + 1) % p
    z = GF(p)(hv) ** e if hv != 0 else GF(p)(0)
    return z


def eval_T2(p, P, n, hname, Gx):
    # Dickson D_n(u) = h: unique root via the split/nonsplit closed form
    hv = P[0] if hname == "x" else (P[0] - Gx) % p
    d = (hv * hv - 4) % p
    if d == 0:
        return None
    if kronecker(d, p) == 1:
        s = sqrt(GF(p)(d))
        X = (GF(p)(hv) + s) / 2
        e = inverse_mod(n, p - 1)
        w = X**e
        return w + 1 / w
    else:
        K = GF(p**2, "i")
        # X = (hv + sqrt(h^2-4))/2 in K, norm one
        X = (K(hv) + sqrt(K(d))) / 2
        e = inverse_mod(n, p + 1)
        v = X**e
        if v ** (p + 1) != 1:
            v = -v
        return GF(p)(v + v**p)  # trace (in F_p)


_T3_cache = {}


def eval_T3(p, P, cvariant):
    key = p
    if key not in _T3_cache:
        K = GF(p**3, "t")
        c = K.gen()
        _T3_cache[key] = (K, c)
    K, c = _T3_cache[key]
    cc = c if cvariant == 0 else c**2
    x = K(P[0])
    h = (x - cc) / (x - cc**p)
    z = sqrt(h)
    if z ** (p**2 + p + 1) != 1:
        z = -z
    return GF(p)(z + z**p + z ** (p**2))  # trace (in F_p)


_F21_cache = {}


def eval_F21(p, P, u_sgn, g_ns):
    key = p
    if key not in _F21_cache:
        Fp = GF(p)
        omega = Fp.multiplicative_generator() ** ((p - 1) // 3)
        K = GF(p**6, "c")
        zeta = K.multiplicative_generator() ** ((p**6 - 1) // 7)
        e7 = inverse_mod(7, p**3 - 1)
        _F21_cache[key] = (Fp, omega, K, zeta, e7)
    Fp, omega, K, zeta, e7 = _F21_cache[key]
    xP = P[0]
    gP = (xP**2 + g_ns) % p
    if gP == 0:
        return None
    Fp = GF(p)
    Rx = PolynomialRing(Fp, "S")
    rts = (Rx.gen() ** 3 - gP).roots()
    if rts:
        s0 = K(rts[0][0])
    else:
        RK = PolynomialRing(K, "S")
        rts = (RK.gen() ** 3 - K(gP)).roots()
        if not rts:
            return None
        s0 = rts[0][0]
    u0 = K(xP) + K(u_sgn) * s0
    u1 = K(xP) + K(u_sgn) * K(omega) * s0
    u2 = K(xP) + K(u_sgn) * K(omega**2) * s0
    if u0 == 0 or u1 == 0 or u2 == 0:
        return None
    h0 = 1 / (u2 * u1**2 * u0**4)
    z0 = h0**e7
    v0 = u1 * u0**2
    letters = [zeta**k * z0 + u0 * (zeta**k * z0) ** 2 + v0 * (zeta**k * z0) ** 4 for k in range(7)]
    fp_letters = [L for L in letters if L**p == L]
    if len(fp_letters) != 1:
        return None
    return GF(p)(fp_letters[0])


# ---------------------------------------------------------------- ladder


LADDER = {
    "T1": [11, 17, 29, 53, 101, 199, 401],
    "T2": [11, 17, 23, 47, 101, 131, 283],
    "T3": [11, 19, 31, 61, 101, 199, 397],
    "F21": [61, 73, 103, 157, 229, 577, 733],
}


def first_nonsquare(p):
    for a in range(2, p):
        if kronecker(a, p) == -1:
            return a
    raise RuntimeError


def smallest_valid_n(p, exclude):
    for n in (3, 5, 7, 11, 13):
        if gcd(n, p - 1) == 1 and n not in exclude:
            return n
    return None


def family_variant_evals(fam, p, g_ns):
    """Returns list of (variant_name, eval_fn(P) -> value)."""
    out = []
    if fam == "T1":
        n = smallest_valid_n(p, ())
        for hname in ("x", "x+1"):
            out.append((f"n={n},h={hname}", (lambda P, n=n, h=hname: eval_T1(p, P, n, h, 0))))
    elif fam == "T2":
        for hname in ("x",):
            out.append((f"n=7,h={hname}", (lambda P, h=hname: eval_T2(p, P, 7, h, 0))))
    elif fam == "T3":
        for cv in (0, 1):
            out.append((f"c=t^{'' if cv == 0 else '2'}", (lambda P, cv=cv: eval_T3(p, P, cv))))
    elif fam == "F21":
        for sgn in (-1, 1):
            out.append((f"u={'x-s' if sgn < 0 else 'x+s'}", (lambda P, s=sgn: eval_F21(p, P, s, g_ns))))
    return out


def run_family(fam, primes):
    results = []
    g_ns = None
    for p in primes:
        g_ns = first_nonsquare(p)
        if fam == "F21":
            assert p % 3 == 1 and Mod(p, 7).multiplicative_order() == 6
        if fam == "T2":
            assert gcd(7, p**2 - 1) == 1
        curves = find_prime_curves(p, count=3, seed=7)
        for E, r in curves:
            G = E.gens()[0]
            Gx = G[0]
            # iterate all nonzero marks
            pts = []
            cur = None
            for d in range(1, r):
                cur = G if cur is None else cur + G
                pts.append((d, cur))
            for vname, ev in family_variant_evals(fam, p, g_ns):
                if fam == "T2":
                    evl = []
                    for d, P in pts:
                        v = eval_T2(p, P, 7, "x", Gx)
                        evl.append((d, v))
                else:
                    evl = [(d, ev(P)) for d, P in pts]
                vals = [(d, v) for d, v in evl if v is not None]
                if len(vals) < max(6, (r - 1) // 2):
                    continue
                for c0 in (0, 1, 2):
                    # normalize at G (d = 1)
                    gv = None
                    for d, v in vals:
                        if d == 1:
                            gv = v
                            break
                    if gv is None:
                        continue
                    gs = chi(p, (gv - c0) % p)
                    if gs == 0:
                        continue
                    agree = 0
                    tot = 0
                    for d, v in vals:
                        s = chi(p, (v - c0) % p)
                        if s == 0:
                            continue
                        tot += 1
                        if s * gs == chi(ZZ(r), ZZ(d)):
                            agree += 1
                    if tot < 6:
                        continue
                    results.append({
                        "family": fam, "p": int(p), "r": int(r),
                        "ratio": float((ZZ(r) - 2) / (2 * RR(sqrt(RR(p))))),
                        "variant": vname, "c0": int(c0),
                        "agree": int(agree), "total": int(tot),
                        "exact": bool(agree == tot),
                    })
    return results


with open("BIAS_LADDER_RESULTS.json", "w") as f:
    data = {"families": {}, "errors": []}
    for fam, primes in LADDER.items():
        try:
            data["families"][fam] = run_family(fam, primes)
        except Exception as exc:
            import traceback

            data["errors"].append(f"{fam}: {exc!r}\n" + traceback.format_exc()[-1200:])
    json.dump(data, f, indent=1, default=str)

print(json.dumps(data, indent=1, default=str)[:2500])
