#!/usr/bin/env sage
# Toy controls for the twisted-Kummer / non-Galois selector note.
#
# C1  total selector: p = 53 (p = 2 mod 3), every F_p-point has exactly one
#     rational cube root of h = x(P); reproduced by z = h^(3^-1 mod p-1).
# C2  partial selector: p = 79 (p = 1 mod 3), fiber root count in {0,3},
#     density ~ 1/3; failure set meets both scalar-sign classes.
# C3  Frobenius-coset fixed-point statistics: for u in mu_3, the equation
#     u^(p-1) = zeta^i has 1 solution per i when gcd(3, p-1) = 1, and
#     3 solutions iff i = 0 when 3 | p-1.
# C4  isogeny bijection control: a Velu isogeny of a prime-order curve is a
#     bijection on rational points and transfers scalars verbatim.
# C5  derangement fractions of all transitive groups of degree 2..12.
# C6  doubling-cycle toy: order-7 group where ord(2) = (r-1)/2 and chi_r(2)=1;
#     the two doubling cycles are exactly the two scalar-sign classes.
# C7  class number of the P-192 CM field (bounded time).

import json

out = {"controls": {}}

def js(obj):
    """Make a Sage object JSON-safe."""
    from sage.all import Integer
    if isinstance(obj, bool):
        return obj
    if isinstance(obj, Integer):
        return int(obj)
    if isinstance(obj, (int, float, str)):
        return obj
    if isinstance(obj, (list, tuple)):
        return [js(x) for x in obj]
    if isinstance(obj, dict):
        return {str(k): js(v) for k, v in obj.items()}
    return str(obj)

# ---------------------------------------------------------------- C1
p = 53
F = GF(p)
cubes = {}
for t in F:
    cubes.setdefault(t**3, []).append(t)
assert all(len(v) == 1 for k, v in cubes.items() if k != 0), "cube map not injective on F_53"
# pick any curve over F_53
E = None
for a in range(0, p):
    for b in range(0, p):
        if (4 * a**3 + 27 * b**2) % p == 0:
            continue
        E = EllipticCurve(GF(p), [a, b])
        break
    if E is not None:
        break
e = inverse_mod(3, p - 1)
ok = 0
tot = 0
for Q in E.points():
    if Q.is_zero():
        continue
    h = Q[0]
    roots = cubes.get(h, [])
    tot += 1
    if len(roots) == 1 and roots[0] == h**e:
        ok += 1
out["controls"]["C1_total_selector_p53"] = {
    "curve": js(E.ainvs()),
    "points_checked": tot,
    "unique_rational_cube_root_matching_power": ok,
    "e": int(e),
}

# ---------------------------------------------------------------- C2
p = 79
E2 = None
for a in range(0, p):
    for b in range(0, p):
        if (4 * a**3 + 27 * b**2) % p == 0:
            continue
        C = EllipticCurve(GF(p), [a, b])
        if C.order() == 97:
            E2 = C
            break
    if E2 is not None:
        break
assert E2 is not None
F79 = GF(p)
cubelist = set(t**3 for t in F79 if t != 0)
G2 = E2.gens()[0]
assert G2.order() == 97
marks = [k * G2 for k in range(1, 97)]
rootcounts = {}
fail_signs = {"+1": 0, "-1": 0}
for k in range(1, 97):
    Q = k * G2
    h = Q[0]
    nroots = sum(1 for t in F79 if t**3 == h)
    rootcounts[nroots] = rootcounts.get(nroots, 0) + 1
    if h == 0 or h in cubelist:
        continue
    # failure set member; which scalar sign?
    s = 1 if kronecker(k, 97) == 1 else -1
    fail_signs["+1" if s == 1 else "-1"] += 1
out["controls"]["C2_partial_selector_p79"] = {
    "curve": js(E2.ainvs()),
    "order": int(E2.order()),
    "root_count_histogram": {str(k): v for k, v in rootcounts.items()},
    "failure_set_size": fail_signs["+1"] + fail_signs["-1"],
    "failure_set_scalar_signs": fail_signs,
}

# ---------------------------------------------------------------- C3
coset = {}
for p in (53, 79):
    K = GF(p**2)
    zeta = K(1)  # placeholder; find primitive 3rd root
    for z in K:
        if z != 1 and z**3 == 1:
            zeta = z
            break
    mu3 = [u for u in K if u**3 == 1]
    counts = []
    for i in range(3):
        c = sum(1 for u in mu3 if u ** (p - 1) == zeta**i)
        counts.append(c)
    coset[str(p)] = {
        "gcd_3_p_minus_1": gcd(3, p - 1),
        "solutions_of_u_pow_pm1_eq_zeta_i": counts,
    }
out["controls"]["C3_coset_fixed_points"] = coset

# ---------------------------------------------------------------- C4
# prime-order curve over a small field with a rational order-3 subgroup
found = None
for p in [79, 83, 89, 97, 101, 103, 107, 109]:
    for a in range(0, p):
        for b in range(0, p):
            if (4 * a**3 + 27 * b**2) % p == 0:
                continue
            C = EllipticCurve(GF(p), [a, b])
            N = C.order()
            if not is_prime(N) or N == 3:
                continue
            R = PolynomialRing(GF(p), "x")
            x = R.gen()
            div3 = 3 * x**4 + 6 * a * x**2 + 12 * b * x - a**2
            for f, m in div3.factor():
                if f.degree() == 1:
                    alpha = -f.constant_coefficient() / f.leading_coefficient()
                    if (alpha**3 + a * alpha + b) != 0:
                        found = (C, alpha, N, p)
                        break
            if found:
                break
        if found:
            break
    if found:
        break
assert found is not None, "no prime-order curve with rational cubic factor found"
C, alpha, N, pC = found
ker_poly = (PolynomialRing(GF(pC), "x").gen() - alpha)
phi = C.isogeny(ker_poly)
Cp = phi.codomain()
assert Cp.order() == N
Gc = C.gens()[0]
assert Gc.order() == N
img = set(phi(Q) for Q in C.points())
target = set(Cp.points())
bijection = img == target and len(img) == N
Gp = phi(Gc)
scalar_ok = 0
for k in range(1, N):
    if phi(k * Gc) == k * Gp:
        scalar_ok += 1
out["controls"]["C4_isogeny_bijection"] = {
    "p": int(pC),
    "curve": js(C.ainvs()),
    "order": int(N),
    "isogeny_degree": int(phi.degree()),
    "codomain": js(Cp.ainvs()),
    "bijection_on_rational_points": bool(bijection),
    "scalar_transfer_matches": scalar_ok,
    "scalar_transfer_total": int(N - 1),
}

# ---------------------------------------------------------------- C5
from sage.groups.perm_gps.permgroup_named import TransitiveGroup

der = {}
for d in range(2, 13):
    cnt = int(gap(f"NrTransitiveGroups({d})"))
    pairs = []
    for k in range(1, cnt + 1):
        G = TransitiveGroup(d, k)
        total = int(G.order())
        derang = 0
        for cl in G.conjugacy_classes():
            rep = cl.representative() if hasattr(cl, "representative") else cl[0]
            fixed = sum(1 for i in range(1, d + 1) if rep(i) == i)
            if fixed == 0:
                derang += int(cl.size() if hasattr(cl, "size") else len(cl))
        pairs.append((derang / total, total))
    der[str(d)] = {
        "groups": cnt,
        "min_derangement_fraction": min(f for f, _ in pairs),
        "max_derangement_fraction": max(f for f, _ in pairs),
        "all_geq_1_over_d": all(f >= 1 / d for f, _ in pairs),
        "burnside_bound_holds": all(
            f >= (d - 1) / total for f, total in pairs
        ),
    }
out["controls"]["C5_derangement_fractions"] = der

# ---------------------------------------------------------------- C6
toy = None
for pt in [7, 11, 13, 17, 19, 23]:
    for a in range(0, pt):
        for b in range(0, pt):
            if (4 * a**3 + 27 * b**2) % pt == 0:
                continue
            C = EllipticCurve(GF(pt), [a, b])
            if C.order() == 7:
                toy = (C, pt)
                break
        if toy:
            break
    if toy:
        break
assert toy is not None
C7, p7 = toy
G7 = C7.gens()[0]
assert G7.order() == 7
scalars = {}
for Q in C7.points():
    if Q.is_zero():
        continue
    for k in range(1, 7):
        if k * G7 == Q:
            scalars[Q] = k
# doubling cycles on the 6 nonzero scalars (as scalars mod 7)
seen = set()
cycles = []
for k0 in range(1, 7):
    if k0 in seen:
        continue
    cyc = []
    k = k0
    while k not in seen:
        seen.add(k)
        cyc.append(k)
        k = (2 * k) % 7
    cycles.append(cyc)
signs = {k: 1 if kronecker(k, 7) == 1 else -1 for k in range(1, 7)}
cycle_signs = [set(signs[k] for k in cyc) for cyc in cycles]
out["controls"]["C6_doubling_cycles"] = {
    "p": int(p7),
    "curve": js(C7.ainvs()),
    "group_order": 7,
    "ord_7_2": int(multiplicative_order(GF(7)(2))),
    "chi_7_2": int(kronecker(2, 7)),
    "cycles": cycles,
    "cycle_signs": [list(s) for s in cycle_signs],
    "cycles_are_sign_classes": all(len(s) == 1 for s in cycle_signs) and len(cycles) == 2,
}

# ---------------------------------------------------------------- C8
# Combinatorial total-coset enumeration: for every transitive group Gamma of
# degree d <= 7, every normal transitive subgroup gamma, and every coset of
# gamma in Gamma, record cosets in which EVERY element has exactly one fixed
# point (the total-selector condition of the coset-Burnside lemma), and
# cosets that are derangement-free (each element has >= 1 fixed point).
def fixed_points_count(perm, d):
    return sum(1 for i in range(1, d + 1) if perm(i) == i)

total_cosets = []
for d in range(2, 8):
    cnt = int(gap(f"NrTransitiveGroups({d})"))
    for k in range(1, cnt + 1):
        G = TransitiveGroup(d, k)
        order = G.order()
        for N in G.normal_subgroups():
            if N.order() == order or N.order() == 0:
                continue
            # transitivity of N on 1..d
            orb = N.orbit(1)
            if len(orb) != d:
                continue
            # cosets of N in G
            seen = set()
            for g in G.list() if order <= 5000 else []:
                if order > 5000:
                    break
                if g in seen:
                    continue
                coset = [g * n for n in N.list()]
                for c in coset:
                    seen.add(c)
                fps = [fixed_points_count(c, d) for c in coset]
                if all(f == 1 for f in fps):
                    total_cosets.append(
                        {
                            "d": int(d),
                            "group": f"T{d}k{k}",
                            "group_order": int(order),
                            "normal_subgroup_order": int(N.order()),
                            "coset_size": len(coset),
                            "all_exactly_one_fixed_point": True,
                        }
                    )
            if order > 5000:
                # sample cosets via representatives of G/N
                for g in G.coset_representatives(N) if hasattr(G, "coset_representatives") else []:
                    fps = [fixed_points_count(g * n, d) for n in N.list()]
                    if all(f == 1 for f in fps):
                        total_cosets.append(
                            {
                                "d": int(d),
                                "group": f"T{d}k{k}",
                                "group_order": int(order),
                                "normal_subgroup_order": int(N.order()),
                                "coset_size": len(fps),
                                "all_exactly_one_fixed_point": True,
                            }
                        )
out["controls"]["C8_total_cosets"] = total_cosets

# ---------------------------------------------------------------- C7
# Class number of the P-192 CM field: two PARI routes (quadclassunit,
# qfbclassno at 300-digit precision) each exceeded a 120 s budget on this
# 58-digit discriminant (host runs 2026-12-03); recorded as not computed.
# The ray class group size is dominated by (r-1)^2/2 regardless of h_K.
out["controls"]["C7_cm_class_number"] = {
    "D": str(-24109379060336110122544161233113975664949272517896865359515),
    "computed": False,
    "attempts": [
        "quadclassunit(D): > 120 s, killed",
        "qfbclassno(D) at realprecision 300: > 120 s, killed",
    ],
    "ray_class_group_size_dominant_term_log2": float(
        (RR(6277101735386680763835789423176059013767194773182842284081 - 1) ** 2 / 2).log(2)
    ),
}

with open("TOY_CONTROLS_RESULTS.json", "w") as f:
    json.dump(out, f, indent=1, default=js)
print(json.dumps(out, indent=1, default=js))
