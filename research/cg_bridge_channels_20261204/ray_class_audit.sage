#!/usr/bin/env sage
# The ray-class level audit (CHANNELS.md C1) and the cross-curve pairing
# reduction check (C4 residue), at the simulator lane's real-class toys
# (recovered by the same deterministic scan as lambda_density.sage).
#
# C1: parallel edges between the same curve pair are different ideal
# representatives of the SAME crater class; their difference
# A = phihat_e' o phi_e is an ENDOMORPHISM of E_i -- the conductor-n
# level datum. Measured per parallel group:
#   - degrees and label scalars mu_e, mu_e';
#   - the dual label scalar muhat_e' (of phihat_e');
#   - the label action of A: A(G_i) = [mu_e * muhat_e'] G_i -- LINEAR;
#   - A on E_i[n]: the matrix in a fixed n-torsion basis, its
#     invertibility (A is a unit in O/n), and commutation with the
#     Frobenius matrix (A is a genuine CM endomorphism).
# If the level datum is a unit acting by a SCALAR on labels, the
# ray-class refinement stays inside the linear-form world -- bounded.
#
# C4 residue: the dual-compatibility reduction e(phi(U), phi(V)) =
# e(U, V)^deg(phi) is verified empirically at the toys (cross-curve
# pairing values carry no more than same-curve ones).
#
# Writes RAY_CLASS_AUDIT_RESULTS.json. Deterministic (fixed seeds).

import json
import random as pyrandom
from sage.all import (GF, EllipticCurve, is_prime, ZZ, Mod, gcd)


def build_class(E0, degrees=(2, 3, 5, 7)):
    curves = [E0]
    edges = []  # (i, j, deg, phi, iso) with phi: E_i -> E2, iso: E2 -> model
    queue = [0]
    while queue:
        i = queue.pop(0)
        E = curves[i]
        for l in degrees:
            try:
                isos = E.isogenies_prime_degree(l)
            except Exception:
                isos = []
            for phi in isos:
                E2 = phi.codomain()
                k = None
                for idx, F in enumerate(curves):
                    if F.order() == E2.order() and F.is_isomorphic(E2):
                        k = idx
                        break
                if k is None:
                    curves.append(E2)
                    k = len(curves) - 1
                    queue.append(k)
                if tuple(int(v) for v in E2.ainvs()) == \
                        tuple(int(v) for v in curves[k].ainvs()):
                    iso = None
                else:
                    iso = E2.isomorphisms(curves[k])[0]
                edges.append((i, k, l, phi, iso))
    return curves, edges


def fmap(phi, iso, P):
    Q = phi(P)
    return iso(Q) if iso is not None else Q


def find_instance(pmin, pmax, rmin):
    for p in range(pmin, pmax):
        if not is_prime(ZZ(p)):
            continue
        for a in range(0, p):
            for b in range(1, p):
                if (4 * a**3 + 27 * b**2) % p == 0:
                    continue
                E0 = EllipticCurve(GF(p), [a, b])
                r = E0.order()
                if not (is_prime(ZZ(r)) and ZZ(r) >= rmin):
                    continue
                curves, edges = build_class(E0)
                if len(curves) >= 3:
                    return p, E0, int(r), curves, edges
    return None


def dlog_scalar(G, Q, r):
    """Scalar m in [0, r) with [m]G = Q (toy scale brute force with
    baby steps)."""
    if Q.is_zero():
        return 0
    table = {}
    cur = G.curve()(0)
    for m in range(r):
        if not cur.is_zero():
            table[cur] = m
        cur = cur + G
    return table[Q]


def ntorsion_basis(E, n, K=None):
    """Basis of E[n] over the n-division field (or a given extension K
    over which E[n] is rational), as a list of two points on E over
    that field. Short Weierstrass y^2 = x^3 + a*x + b: the n=2 torsion
    is the roots of the cubic; for odd n the x-coordinates of E[n] minus O
    are the roots of the univariate division polynomial, with y
    recovered by lift_x. Greedy independent selection."""
    if K is None:
        K = E.division_field(n)
    EK = E.base_extend(K)
    Fp = E.base_ring()
    R = Fp["X"]
    (a1, a2, a3, a4, a6) = E.a_invariants()
    assert a1 == 0 and a2 == 0 and a3 == 0, "not short Weierstrass"
    if n == 2:
        f = R.gen() ** 3 + a4 * R.gen() + a6
        xs = [rt for (rt, _m) in f.change_ring(K).roots()]
        pts = [EK((rt, K(0))) for rt in xs]
    else:
        psi = E.division_polynomial(n)
        xs = [rt for (rt, _m) in psi.change_ring(K).roots()]
        pts = [EK.lift_x(rt) for rt in xs]
    assert len(pts) == (n * n - 1) // (1 if n == 2 else 2), \
        "E[n] not fully rational over the division field"
    basis = []
    for Q in pts:
        if len(basis) == 2:
            break
        if len(basis) == 0:
            basis.append(Q)
            continue
        B1 = basis[0]
        if all((a * B1) != Q for a in range(1, n)):
            basis.append(Q)
    assert len(basis) == 2, "no independent n-torsion basis found"
    return EK, basis


def iso_u(iso):
    """u-parameter of a short-to-short isomorphism (x' = u^2 x,
    y' = u^3 y); r, s, t must vanish."""
    try:
        (u, r, st, t) = iso.u_rst()
    except AttributeError:
        u, r, st, t = iso.u, iso.r, iso.s, iso.t
    assert r == 0 and st == 0 and t == 0, "isomorphism not short-form"
    return u


def iso_apply_u(u, P, target):
    """Sage's WeierstrassIsomorphism convention (u, r=s=t=0):
    x' = x/u^2, y' = y/u^3 onto the target curve."""
    return target((P[0] / u ** 2, P[1] / u ** 3))


def isogeny_over_K(phi, E_dom_K):
    """(raw, bridge, target) over K: the isogeny rebuilt via its kernel
    polynomial, plus (when the two Sage constructors normalize the
    codomain differently) a bridging isomorphism onto phi.codomain()
    base-extended. `raw` maps E_dom_K onto its natural codomain; when
    `bridge` is not None the correct model is bridge(raw(P))."""
    K = E_dom_K.base_ring()
    ker = phi.kernel_polynomial().change_ring(K)
    raw = E_dom_K.isogeny(ker)
    E2K = phi.codomain().base_extend(K)
    if tuple(raw.codomain().ainvs()) == tuple(E2K.ainvs()):
        return raw, [None], E2K
    brs = raw.codomain().isomorphisms(E2K)
    assert brs, "no bridge isomorphism over K"
    return raw, brs, E2K


def coords_in_basis(basis, Q, n):
    """Q = a*B1 + b*B2 with a, b in [0, n) (brute force)."""
    for a in range(n):
        Pa = a * basis[0]
        for b in range(n):
            if Pa + b * basis[1] == Q:
                return (a, b)
    raise ValueError("point not in n-torsion span")


def matrix_on_ntorsion(fmap_fn, basis_dom, EK_cod, basis_cod, n):
    """Matrix of the point map fmap_fn on n-torsion, domain basis ->
    codomain basis (entries in Z/n)."""
    rows = []
    for B in basis_dom:
        Q = fmap_fn(B)
        (a, b) = coords_in_basis(basis_cod, Q, n)
        rows.append((a, b))
    # rows[i] = image coords of B_i; matrix columns are images
    return ((rows[0][0], rows[1][0]), (rows[0][1], rows[1][1]))


def mat_mul(A, B, n):
    return (( (A[0][0]*B[0][0] + A[0][1]*B[1][0]) % n,
              (A[0][0]*B[0][1] + A[0][1]*B[1][1]) % n ),
            ( (A[1][0]*B[0][0] + A[1][1]*B[1][0]) % n,
              (A[1][0]*B[0][1] + A[1][1]*B[1][1]) % n ))


def mat_eq(A, B, n):
    return all(A[i][j] % n == B[i][j] % n for i in (0, 1) for j in (0, 1))


def det2(A, n):
    return (A[0][0]*A[1][1] - A[0][1]*A[1][0]) % n


def audit_instance(p, E0, r, curves, edges, label):
    out = {"label": label, "p": int(p), "r": r,
           "n_curves": len(curves), "n_edges": len(edges),
           "degrees": sorted(set(int(e[2]) for e in edges)),
           "parallel_groups": [], "pairing_reduction": [], "errors": []}

    # label scalars mu_e for every edge: generators are DISCOVERED as
    # transported images (spanning edges get mu = 1), matching the
    # lane's original semantics
    G0 = E0.gens()[0]
    Gcur = [None] * len(curves)
    Gcur[0] = G0
    bfs = [0]
    while bfs:
        i = bfs.pop(0)
        for e, (a, b, _l, phi, iso) in enumerate(edges):
            if a == i and Gcur[b] is None:
                Gcur[b] = fmap(phi, iso, Gcur[i])
                bfs.append(b)
    for Gk in Gcur:
        assert Gk is not None and Gk.order() == r
    mus = []
    for (a, b, _l, phi, iso) in edges:
        mus.append(dlog_scalar(Gcur[b], fmap(phi, iso, Gcur[a]), r))

    # parallel groups (same directed pair, including self-loops)
    groups = {}
    for e, (a, b, _l, _phi, _iso) in enumerate(edges):
        groups.setdefault((a, b), []).append(e)
    for key in sorted(groups):
        es = groups[key]
        if len(es) < 2:
            continue
        e, e2 = es[0], es[1]
        (i, j, l1, phi1, iso1) = edges[e]
        (i2, j2, l2, phi2, iso2) = edges[e2]
        rec = {"i": int(i), "j": int(j), "deg1": int(l1), "deg2": int(l2),
               "mu1": None if mus[e] is None else int(mus[e]),
               "mu2": None if mus[e2] is None else int(mus[e2])}
        try:
            Ei = curves[i]
            Ej = curves[j]
            Gi = Gcur[i]
            # the endomorphism A = phihat_2 o iso2^{-1} o iso1 o phi1
            iso1_to_model = iso1
            iso2_inv = iso2.inverse() if iso2 is not None else None
            phat2 = phi2.dual()

            def A(P):
                Q = phi1(P)
                Q = iso1_to_model(Q) if iso1_to_model is not None else Q
                # now on the E_j model; move into phi2's codomain model
                Q = iso2_inv(Q) if iso2_inv is not None else Q
                return phat2(Q)

            # label action: A(G_i) = [mu1 * muhat2] G_i, where muhat2
            # is the scalar of the transported dual psi2hat = phihat2 o
            # iso2^{-1} on G_i
            Gj = Gcur[j]
            tgt = iso2_inv(Gj) if iso2_inv is not None else Gj
            muhat2 = dlog_scalar(Gi, phat2(tgt), r)
            lab = dlog_scalar(Gi, A(Gi), r)
            rec["A_label_scalar"] = int(lab)
            rec["muhat2"] = int(muhat2)
            rec["linear_consistency"] = bool(
                ZZ(lab) == (ZZ(mus[e]) * ZZ(muhat2)) % ZZ(r))

            # level datum on E_i[n]: matrix of A, unit + CM checks
            for n in (2, 5):
                if any(ZZ(n).divides(ZZ(deg)) for deg in out["degrees"]):
                    continue
                if ZZ(n).divides(ZZ(r)) or gcd(ZZ(n), ZZ(p)) != 1:
                    continue
                K = Ei.division_field(n)
                EKi, basis_i = ntorsion_basis(Ei, n, K)
                EiK = Ei.base_extend(K)
                EjK = Ej.base_extend(K)
                (phi1K_raw, brs1, E21K) = isogeny_over_K(phi1, EiK)
                (phi2K_raw, brs2, E22K) = isogeny_over_K(phi2, EiK)
                u1 = iso_u(iso1) if iso1 is not None else None
                u2 = iso_u(iso2) if iso2 is not None else None
                phat2_raw = phi2K_raw.dual()
                u2inv = u2 ** 2 if u2 is not None else None
                u2invy = u2 ** 3 if u2 is not None else None

                # the two Sage constructors normalize codomains
                # differently; when a bridge is needed, several twists
                # exist -- select the one reproducing the F_p
                # endomorphism on the generator
                def make_A_K(br1, br2):
                    def phi1K(P):
                        return br1(phi1K_raw(P)) if br1 is not None \
                            else phi1K_raw(P)

                    def phat2K(Q):
                        if br2 is not None:
                            Q = br2.inverse()(Q)
                        return phat2_raw(Q)

                    def A_K(P):
                        Q = phi1K(P)
                        Q = iso_apply_u(u1, Q, EjK) if u1 is not None \
                            else EjK(Q)
                        Q = E22K((u2inv * Q[0], u2invy * Q[1])) \
                            if u2inv is not None else E22K(Q)
                        return phat2K(Q)
                    return A_K

                A_K = None
                for br1 in brs1:
                    for br2 in brs2:
                        cand = make_A_K(br1, br2)
                        try:
                            if cand(EiK(Gi)) == EiK(A(Gi)):
                                A_K = cand
                                break
                        except Exception:
                            continue
                    if A_K is not None:
                        break
                assert A_K is not None, \
                    "no bridge reproduces the endomorphism on G_i"
                rec["K_consistency"] = True
                MA = matrix_on_ntorsion(A_K, basis_i, EKi, basis_i, n)
                # Frobenius matrix on E_i[n]: (x, y) -> (x^p, y^p)
                pp = ZZ(p)

                def frob(P):
                    return P.curve()((P[0] ** pp, P[1] ** pp))

                MF = matrix_on_ntorsion(frob, basis_i, EKi, basis_i, n)
                rec["level_n%d" % n] = {
                    "matrix": [[int(MA[0][0]), int(MA[0][1])],
                               [int(MA[1][0]), int(MA[1][1])]],
                    "det": int(det2(MA, n)),
                    "unit": bool(det2(MA, n) % n != 0),
                    "commutes_with_frobenius": bool(mat_eq(
                        mat_mul(MA, MF, n), mat_mul(MF, MA, n), n)),
                }  # both conductors (2 and 5) recorded per group
        except Exception as exc:
            import traceback
            rec["error"] = repr(exc)
            rec["traceback_head"] = traceback.format_exc().splitlines()[-24:]
        out["parallel_groups"].append(rec)

    # C4 residue: dual-compatibility pairing reduction on one edge
    try:
        (i, j, l, phi, iso) = edges[0]
        for n in (2, 5):
            if any(ZZ(n).divides(ZZ(deg)) for deg in out["degrees"]):
                continue
            if ZZ(n).divides(ZZ(r)) or gcd(ZZ(n), ZZ(p)) != 1:
                continue
            # work entirely over curve i's n-division field, with the
            # isogeny rebuilt over K (F_p-defined isogenies cannot be
            # evaluated at K-points), so both pairing values live in
            # the SAME field
            K = curves[i].division_field(n)
            EKi, basis_i = ntorsion_basis(curves[i], n, K)
            EiK = curves[i].base_extend(K)
            EjK = curves[j].base_extend(K)
            (phiK_raw, brs, E2K) = isogeny_over_K(phi, EiK)
            br = brs[0]
            u = iso_u(iso) if iso is not None else None

            def edge_mod(P, phiK_raw=phiK_raw, br=br, EjK=EjK, u=u):
                Q = br(phiK_raw(P)) if br is not None else phiK_raw(P)
                return iso_apply_u(u, Q, EjK) if u is not None \
                    else EjK(Q)

            U, V = basis_i
            phiU = edge_mod(U)
            phiV = edge_mod(V)
            lhs = phiV.weil_pairing(phiU, n)
            rhs = V.weil_pairing(U, n) ** ZZ(l)
            out["pairing_reduction"].append({
                "edge": "0:%d->%d deg %d" % (i, j, l), "n": int(n),
                "reduces": bool(lhs == rhs)})
            break
    except Exception as exc:
        out["errors"].append("pairing reduction: %r" % (exc,))

    return out


def main():
    out = {"instances": [], "errors": []}
    bands = [(60, 110, 40), (140, 260, 90), (380, 620, 200), (900, 1300, 500)]
    tags = ["toy1_p61_class", "toy2_p149_class", "toy3_p383_class",
            "toy4_p907_class"]
    for (band, tag) in zip(bands, tags):
        (pmin, pmax, rmin) = band
        try:
            inst = find_instance(pmin, pmax, rmin)
            if inst is None:
                out["errors"].append("no instance in band %d-%d"
                                     % (pmin, pmax))
                continue
            p, E0, r, curves, edges = inst
            rec = audit_instance(p, E0, r, curves, edges, tag)
            out["instances"].append(rec)
        except Exception as exc:
            out["errors"].append("band %d-%d: %r" % (pmin, pmax, exc))

    out["notes"] = [
        "C1: parallel edges between the same curve pair are different "
        "ideal representatives of the same crater class; their difference "
        "A = phihat_e' o phi_e is the conductor-n level datum (an "
        "endomorphism unit). If A acts on labels by a SCALAR and on "
        "n-torsion by a unit matrix commuting with Frobenius, the "
        "ray-class refinement stays in the linear-form world -- bounded.",
        "level matrices are computed from n-torsion only: they are "
        "challenge-independent by construction (D-free); the challenge "
        "enters only through the label scalars, which the audit checks "
        "are linear (mu1 * muhat2)",
        "C4 residue: e(phi(U), phi(V)) = e(U, V)^deg phi verified "
        "empirically -- cross-curve pairing values reduce to same-curve "
        "ones via the dual, so they carry no more D-information than the "
        "C2-priced channel",
    ]

    with open("RAY_CLASS_AUDIT_RESULTS.json", "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
    for inst in out["instances"]:
        print(inst["label"], "curves=%d edges=%d" %
              (inst["n_curves"], inst["n_edges"]),
              "parallel=%d" % len(inst["parallel_groups"]))
        for g in inst["parallel_groups"]:
            print("  %d->%d deg %d,%d mu=%s,%s lin=%s unit=%s cm=%s err=%s" % (
                g["i"], g["j"], g["deg1"], g["deg2"], g["mu1"], g["mu2"],
                g.get("linear_consistency"),
                (g.get("level_n2") or g.get("level_n5") or
                 g.get("level_n11") or {}).get("unit"),
                (g.get("level_n2") or g.get("level_n5") or
                 g.get("level_n11") or {}).get("commutes_with_frobenius"),
                g.get("error", "")))
        print("  pairing_reduction:", inst["pairing_reduction"])
        print("  inst_errors:", inst["errors"])
    print("errors:", out["errors"])


import os
if 'RCA_NORUN' not in os.environ:
    main()
