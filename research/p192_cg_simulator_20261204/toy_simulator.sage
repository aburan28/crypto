#!/usr/bin/env sage
# Toy curve-aware generic group on a real F_p-isogeny class.
#
# Formulation (no duals, no inverses): each class curve k carries the
# canonical generator G_k = Pi_k(G) via a BFS-tree path from curve 0.
# Every handle satisfies the invariant  true(h) = [a + b d] G_{curve(h)}:
#   - group op on curve k:  labels add: (a1+a2, b1+b2);
#   - class move via edge e: label scales by mu_e, where
#     phi_e(G_i) = [mu_e] G_j  (precomputed by discrete log on curve j).
# Closed walks at curve 0 act on labels by the loop scalar
# lambda = prod mu_e (mod r) -- computable with no point operations.
# Every encoding collision is a within-curve event and yields exactly one
# linear condition (a1-a2) + (b1-b2) d = 0.
#
# Experiments:
#   1. invariant on random mixed walks;
#   2. the loop-scalar scan (0 group ops; refutes the naive free-uncounted
#      lemma), for d in Lambda and for uniform d;
#   3. mixed-walk vs plain doubling-walk birthday with moves counted.
#
# Writes SIMULATOR_TOY_RESULTS.json.  Deterministic (fixed RNG seeds).
# All edge maps are normalized to the stored curve models (Sage compares
# curves up to isomorphism, so model equality is checked via a-invariants
# and codomains are composed with explicit isomorphisms).

import json
import random as pyrandom
from sage.all import GF, EllipticCurve, is_prime, ZZ


def build_class(E0):
    curves = [E0]
    edges = []  # (i, j, degree, fn) with fn: curves[i] -> curves[j] points
    queue = [0]
    while queue:
        i = queue.pop(0)
        E = curves[i]
        for l in (2, 3, 5, 7, 11):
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
                if tuple(int(v) for v in E2.ainvs()) == tuple(int(v) for v in curves[k].ainvs()):
                    fn = phi
                else:
                    iso = E2.isomorphisms(curves[k])[0]
                    fn = lambda P, phi=phi, iso=iso: iso(phi(P))
                edges.append((i, k, l, fn))
    return curves, edges


def find_instance(pmin=60, pmax=420):
    for p in range(pmin, pmax):
        if not is_prime(ZZ(p)):
            continue
        for a in range(0, p):
            for b in range(1, p):
                if (4 * a**3 + 27 * b**2) % p == 0:
                    continue
                E0 = EllipticCurve(GF(p), [a, b])
                r = E0.order()
                if not (is_prime(ZZ(r)) and ZZ(r) >= 40):
                    continue
                curves, edges = build_class(E0)
                if len(curves) >= 3 and len(edges) >= 4:
                    return p, E0, int(r), curves, edges
            if p > pmin + 40:
                break
    return None


def main():
    inst = find_instance()
    assert inst is not None, "no instance found"
    p, E0, r, curves, edges = inst
    G0 = E0.gens()[0]

    # canonical generators G_k via BFS tree
    Gcur = [None] * len(curves)
    Gcur[0] = G0
    bfs = [0]
    while bfs:
        i = bfs.pop(0)
        for (a, b, _l, fn) in edges:
            if a == i and Gcur[b] is None:
                Gcur[b] = fn(Gcur[i])
                bfs.append(b)
    for k, Gk in enumerate(Gcur):
        assert Gk is not None and Gk.order() == r, "class not connected"

    # per-curve discrete-log tables (multiples of G_k)
    dtab = []
    for k in range(len(curves)):
        tab = {}
        cur = None
        for m in range(1, r):
            cur = Gcur[k] if cur is None else cur + Gcur[k]
            tab[cur] = m
        dtab.append(tab)

    # per-edge scalar mu_e with fn(G_i) = [mu_e] G_j
    mus = []
    for (i, j, _l, fn) in edges:
        Q = fn(Gcur[i])
        assert not Q.is_zero() and Q in dtab[j], "edge map inconsistent"
        mus.append(dtab[j][Q] % r)

    def edge_consistency_check():
        bad = 0
        for e, (i, j, _l, fn) in enumerate(edges):
            Q = fn(Gcur[i])
            if Q.curve() != curves[j]:
                bad += 1
        return bad

    bad_edges = edge_consistency_check()

    class Model:
        def __init__(self, d, seed):
            self.d = int(d) % r
            self.rng = pyrandom.Random(int(seed))
            self.tokens = {}
            self.group_ops = 0
            self.moves = 0

        def token(self, ci, P):
            key = (ci, "O") if P.is_zero() else (ci, int(P[0]), int(P[1]))
            if key not in self.tokens:
                self.tokens[key] = self.rng.getrandbits(64)
            return self.tokens[key]

        def handle(self, ci, P, a, b):
            return {"ci": ci, "P": P, "a": a % r, "b": b % r,
                    "tok": self.token(ci, P)}

        def hG(self):
            return self.handle(0, G0, 1, 0)

        def hQ(self):
            return self.handle(0, self.d * G0, 0, 1)

        def add(self, h1, h2):
            assert h1["ci"] == h2["ci"]
            self.group_ops += 1
            return self.handle(h1["ci"], h1["P"] + h2["P"],
                               h1["a"] + h2["a"], h1["b"] + h2["b"])

        def move(self, h, eidx):
            i, j, _l, fn = edges[eidx]
            assert i == h["ci"]
            self.moves += 1
            mu = mus[eidx]
            return self.handle(j, fn(h["P"]), mu * h["a"], mu * h["b"])

        def verify(self, h):
            return ((h["a"] + h["b"] * self.d) % r) * Gcur[h["ci"]] == h["P"]

    out = {"p": int(p), "r": r, "n_curves": len(curves), "n_edges": len(edges),
           "edge_degrees": sorted(set(int(e[2]) for e in edges)),
           "bad_edges": bad_edges,
           "errors": [], "invariant": {}, "loop_scan": {}, "birthday": {}}

    # ---------------- 1. invariant on random mixed walks
    try:
        m = Model(int(17 % (r - 1)) + 1, 1)
        ok = 0
        tot = 0
        for _trial in range(50):
            h = m.hG()
            for _step in range(12):
                cand = [e for e, ed in enumerate(edges) if ed[0] == h["ci"]]
                if m.rng.random() < 0.5 and cand:
                    h = m.move(h, m.rng.choice(cand))
                else:
                    h = m.add(h, h)
                tot += 1
                if m.verify(h):
                    ok += 1
        out["invariant"] = {"ok": ok, "total": tot}
    except Exception as exc:
        out["errors"].append("invariant: " + repr(exc))

    # ---------------- 2. closed walks, loop scalars, the scan
    try:
        walks = []

        def dfs(ci, chain, depth, maxdepth):
            if len(walks) >= 1500:
                return
            if ci == 0 and chain:
                walks.append(list(chain))
            if depth >= maxdepth:
                return
            for e, ed in enumerate(edges):
                if ed[0] == ci:
                    dfs(ed[1], chain + [e], depth + 1, maxdepth)

        dfs(0, [], 0, 6)
        lam_of = []
        for w in walks:
            lam = 1
            for e in w:
                lam = lam * mus[e] % r
            lam_of.append(lam)
        Lam = sorted(set(l for l in lam_of if l not in (0, 1)))
        out["loop_scan"]["walks"] = len(walks)
        out["loop_scan"]["distinct_nontrivial_lambdas"] = len(Lam)
        out["loop_scan"]["lambda_sample"] = Lam[:20]

        d_in = Lam[0] if Lam else None
        if d_in is not None:
            m3 = Model(int(d_in), 3)
            hG = m3.hG()
            hQ = m3.hQ()
            found = None
            moves_used = 0
            for w, lam in zip(walks, lam_of):
                h = hG
                for e in w:
                    h = m3.move(h, e)
                moves_used += 1
                if h["tok"] == hQ["tok"]:
                    found = lam
                    break
            out["loop_scan"]["d_in_lambda"] = {
                "d": int(d_in), "found": found is not None,
                "found_lambda": int(found) if found is not None else None,
                "group_ops_used": m3.group_ops, "moves_used": moves_used,
            }
        hits = 0
        trials = 20
        for t in range(trials):
            d = pyrandom.Random(int(1000 + t)).randrange(1, r)
            m4 = Model(int(d), 4)
            hG = m4.hG()
            hQ = m4.hQ()
            hit = False
            for w in walks:
                h = hG
                for e in w:
                    h = m4.move(h, e)
                if h["tok"] == hQ["tok"]:
                    hit = True
                    break
            if hit:
                hits += 1
        out["loop_scan"]["random_d"] = {
            "trials": trials, "hits": hits,
            "lambda_fraction": len(Lam) / float(r - 1),
        }
    except Exception as exc:
        out["errors"].append("loop_scan: " + repr(exc))

    # ---------------- 3. mixed vs plain birthday (moves counted)
    try:
        def search(seed, allow_moves):
            m = Model(pyrandom.Random(int(seed)).randrange(1, r), int(seed))
            hG = m.hG()
            hQ = m.hQ()
            seen = {hG["tok"]: hG, hQ["tok"]: hQ}
            w1 = hG
            w2 = hQ
            for step in range(4 * r):
                for which in (0, 1):
                    h = w1 if which == 0 else w2
                    cand = [e for e, ed in enumerate(edges) if ed[0] == h["ci"]]
                    if allow_moves and m.rng.random() < 0.5 and cand:
                        h2 = m.move(h, m.rng.choice(cand))
                    else:
                        h2 = m.add(h, h)
                    if which == 0:
                        w1 = h2
                    else:
                        w2 = h2
                    if h2["tok"] in seen:
                        other = seen[h2["tok"]]
                        # within-curve collision: (a1-a2) + (b1-b2) d = 0
                        bcoef = (other["b"] - h2["b"]) % r
                        acoef = (other["a"] - h2["a"]) % r
                        if bcoef != 0:
                            # (a1-a2) + (b1-b2) d = 0  =>  d = -acoef/bcoef
                            d_guess = (-acoef) % r * inverse_mod(bcoef, r) % r
                            if d_guess * G0 == m.d * G0:
                                return m.group_ops, m.moves, step + 1
                    else:
                        seen[h2["tok"]] = h2
            return None, None, None

        for allow_moves, name in ((False, "plain"), (True, "mixed")):
            gops = []
            movs = []
            tots = []
            for t in range(30):
                g, mv, st = search(int(7000 + t), allow_moves)
                if g is None:
                    continue
                gops.append(g)
                movs.append(mv)
                tots.append(g + mv)
            if tots:
                tots.sort()
                out["birthday"][name] = {
                    "trials": len(tots), "median_total": tots[len(tots) // 2],
                    "median_group_ops": sorted(gops)[len(gops) // 2],
                    "median_moves": sorted(movs)[len(movs) // 2],
                    "max_total": max(tots),
                }
        out["birthday"]["sqrt_r"] = float(RR(sqrt(RR(r))))
    except Exception as exc:
        out["errors"].append("birthday: " + repr(exc))

    with open("SIMULATOR_TOY_RESULTS.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    print(json.dumps(out, indent=1, default=str)[:3000])


main()
