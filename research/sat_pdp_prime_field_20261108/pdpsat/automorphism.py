"""Idea: a factor base closed under a curve automorphism.

On y^2 = x^3 + b with p = 1 mod 3 (the shape of secp256k1) the map
psi(x, y) = (zeta x, y), zeta a primitive cube root of unity, is an
automorphism of order 3 acting on the prime-order group as multiplication by
lambda, a root of lambda^2 + lambda + 1 mod N. Together with negation this
gives orbits of 6 points sharing one unknown logarithm.

The orbit factor base is {psi^k(P) : x(P) < 2^ell}, r = 3 times the
interval set, with the interval points as the unknowns. A target that
decomposes gives a relation with coefficients +- lambda^k. Compared with an
interval factor base of the same number of points, the success probability
per target is the same but the number of unknowns, hence of relations
needed, is r times smaller; the known r-fold gain in relation collection and
r^2 in linear algebra. For a solver that enumerates the factor base this is
the only symmetry gain available: the search per call still grows with the
number of points, so canonicalising the orbit inside the formula does not
shrink the search.

Two encodings are implemented, and the difference between them is the result.

In-formula (`encode_orbit`): x_i = zeta^{k_i} u_i mod p with u_i < 2^ell and
k_i a variable, as a per-bit multiplexer over the candidates (each a constant
multiplication followed by a restoring reduction), then S_3 of the two
full-size x's. One call per target, but the solver has to see through the
multiplexer and two reductions, and it does not: it needs about 50 times
more conflicts than there are candidate pairs.

Canonicalised (`orbit_subinstances`, `decompose_orbit`): since psi is a group
automorphism, R = psi^{k1}(P_1) + psi^{k2}(P_2) is the same as
psi^{-k1}(R) = P_1 + psi^{k2-k1}(P_2). So the orbit problem splits, outside
the formula, into the unordered pairs {k1, k2}: for each, a plain interval
instance with the target's x multiplied by zeta^{-k1} and the constant
zeta^{k2-k1} folded into the coefficients of S_3. Every sub-instance is as
small as the interval encoding and the solver sees only small unknowns.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field

from .cnf import CNF, Bits
from .ecc import Curve, curve_order, is_prime, legendre, random_prime, sqrt_mod
from .encode import Encoding, Options, PolyBuilder
from .linalg import solve_mod_prime
from .rng import Rng
from .semaev import S3_SYMMETRIC
from .solve import solve


# ---------------------------------------------------------------------------
# Curves with an automorphism, and the eigenvalue of the automorphism


def random_prime_in_class(bits: int, modulus: int, residue: int, rng: Rng) -> int:
    while True:
        p = random_prime(bits, rng)
        if p % modulus == residue:
            return p


def cube_root_of_unity(p: int, rng: Rng) -> int:
    assert p % 3 == 1
    while True:
        z = pow(rng.between(2, p - 2), (p - 1) // 3, p)
        if z != 1:
            assert pow(z, 3, p) == 1
            return z


def random_j0_curve(bits: int, rng: Rng) -> tuple[Curve, int, tuple[int, int], int, int]:
    """(E: y^2 = x^3 + b, N prime, G, zeta, lambda) with psi(P) = lambda P for psi(x, y) = (zeta x, y).

    For a given p the curves y^2 = x^3 + b fall into six twists, hence six
    group orders; if none of them is prime the prime is redrawn.
    """
    while True:
        p = random_prime_in_class(bits, 3, 1, rng)
        zeta = cube_root_of_unity(p, rng)
        for _ in range(24):  # 24 draws miss one of six equally likely twists with probability 1%
            b = rng.between(1, p - 1)
            E = Curve(p, 0, b)
            N = curve_order(E, rng)
            if N == p or not is_prime(N):
                continue
            assert N % 3 == 1, "psi has an eigenvalue on a prime-order group"
            G = E.random_point(rng)
            root = sqrt_mod(N - 3, N)
            assert root is not None
            for lam in ((-1 + root) * pow(2, -1, N) % N, (-1 - root) * pow(2, -1, N) % N):
                if E.mul(lam, G) == (zeta * G[0] % p, G[1]):
                    return E, N, G, zeta, lam
            raise AssertionError("neither root is the eigenvalue")  # pragma: no cover


# Curves y^2 = x^3 + a x (j = 1728, automorphism (x, y) -> (-x, i y) of order 4) are not
# generated here: (0, 0) is always a point of order 2, so the group order is never
# prime, and the pipeline in this package works modulo a prime group order. The orbit
# encodings below take the multiplier and its order as parameters and would apply
# unchanged in the prime-order subgroup once cofactors are handled.


# ---------------------------------------------------------------------------
# The orbit factor base and its encoding


@dataclass
class OrbitEncoding(Encoding):
    us: list[Bits] = field(default_factory=list)
    ks: list[Bits] = field(default_factory=list)
    order: int = 3

    def decode_orbit(self, model: set[int]) -> tuple[tuple[int, int], ...]:
        from .cnf import value_of

        return tuple((value_of(u, model), value_of(k, model)) for u, k in zip(self.us, self.ks))

    def block_orbit(self, pairs) -> list[int]:
        lits = []
        for (u, k), ubits, kbits in zip(pairs, self.us, self.ks):
            for i, lit in enumerate(ubits):
                lits.append(-lit if u >> i & 1 else lit)
            for i, lit in enumerate(kbits):
                lits.append(-lit if k >> i & 1 else lit)
        return lits


def encode_orbit(E: Curve, R: tuple[int, int], ell: int, mult: int, order: int,
                 options: Options = Options()) -> OrbitEncoding:
    """m = 2 over the orbit factor base {x = mult^k u : u < 2^ell, 0 <= k < order}."""
    p, a, b = E.p, E.a, E.b
    L = p.bit_length()
    cnf = CNF()
    enc = OrbitEncoding(cnf, E, R, ell, 2, options, order=order)
    kbits = 1 if order == 2 else 2
    enc.us = [cnf.vars(ell), cnf.vars(ell)]
    enc.ks = [cnf.vars(kbits), cnf.vars(kbits)]
    for kb in enc.ks:
        for v in range(order, 1 << kbits):
            cnf.exclude(kb, v)
    if options.table:
        for u in range(1 << ell):
            if legendre(E.rhs(u), p) == -1:
                for ub in enc.us:
                    cnf.exclude(ub, u)
    if options.symmetry:
        # (k1, u1) <= (k2, u2): k1 <= k2, and k1 == k2 -> u1 <= u2
        k_lt = cnf.less_than(enc.ks[1], enc.ks[0])
        cnf.assert_true(-k_lt)
        k_eq = -cnf.OR(k_lt, cnf.less_than(enc.ks[0], enc.ks[1]))
        cnf.clause(-k_eq, -cnf.less_than(enc.us[1], enc.us[0]))
    # x_i = mult^k u_i, as a multiplexer over the candidates
    xs: list[Bits] = []
    for ub, kb in zip(enc.us, enc.ks):
        cands = [ub + [cnf.FALSE] * (L - ell)]
        for k in range(1, order):
            c = cnf.reduce(cnf.mul_const(ub, pow(mult, k, p)), p, "restoring")
            cands.append(c + [cnf.FALSE] * (L - len(c)))
        x: Bits = []
        for i in range(L):
            if order == 2:
                x.append(cnf.ITE(kb[0], cands[1][i], cands[0][i]))
            else:
                # k = 0, 1 or 2 on two bits (3 excluded): bit1 selects cands[2], else bit0 selects cands[1]
                x.append(cnf.ITE(kb[1], cands[2][i], cnf.ITE(kb[0], cands[1][i], cands[0][i])))
        xs.append(x)
    enc.xs = xs
    builder = PolyBuilder(cnf, p, L, "restoring")  # every wide product reduced, fully determined
    e1 = cnf.add(xs[0], xs[1])
    e2 = builder.maybe_reduce(cnf.mul(xs[0], xs[1]))
    builder.assert_zero(S3_SYMMETRIC, [e1, e2, R[0]], a, b)
    return enc


def orbit_subinstances(order: int) -> list[tuple[int, int]]:
    """The unordered pairs (k1, k2), k1 <= k2 < order."""
    return [(k1, k2) for k1 in range(order) for k2 in range(k1, order)]


def encode_orbit_canonical(E: Curve, R: tuple[int, int], ell: int, mult: int, k1: int, k2: int,
                           options: Options = Options()) -> Encoding:
    """The sub-instance psi^{-k1}(R) = P_1 + psi^{k2 - k1}(P_2) with x(P_i) = u_i < 2^ell.

    The unknowns are u_1, u_2 (in `xs`); the points of the decomposition of R
    have x-coordinates mult^{k1} u_1 and mult^{k2} u_2.
    """
    from .semaev import S3_PLAIN, coefficient_mod

    p, a, b = E.p, E.a, E.b
    L = p.bit_length()
    cnf = CNF()
    enc = Encoding(cnf, E, R, ell, 2, options)
    enc.xs = [cnf.vars(ell), cnf.vars(ell)]
    if options.table:
        for u in range(1 << ell):
            if legendre(E.rhs(u), p) == -1:
                for ub in enc.xs:
                    cnf.exclude(ub, u)
    target_x = pow(mult, -k1, p) * R[0] % p
    j = k2 - k1
    builder = PolyBuilder(cnf, p, options.width_limit(L), options.modular)
    if j == 0:
        if options.symmetry:
            cnf.assert_true(-cnf.less_than(enc.xs[1], enc.xs[0]))
        e1 = cnf.add(enc.xs[0], enc.xs[1])
        e2 = builder.maybe_reduce(cnf.mul(enc.xs[0], enc.xs[1]))
        builder.assert_zero(S3_SYMMETRIC, [e1, e2, target_x], a, b)
    else:
        # S_3(u_1, c u_2, x) with c = mult^j: c^e folds into the coefficient of u_2^e.
        c = pow(mult, j, p)
        folded = [({(0, 0): coefficient_mod(coeff, a, b, p) * pow(c, exps[1], p) % p}, exps)
                  for coeff, exps in S3_PLAIN]
        builder.assert_zero(folded, [enc.xs[0], enc.xs[1], target_x], a, b)
    return enc


def decompose_orbit(E: Curve, R: tuple[int, int], ell: int, mult: int, order: int,
                    solver: str = "cadical195", options: Options = Options(), all_solutions: bool = False) -> dict:
    """Decide R over the orbit factor base by solving the sub-instances in turn.

    Returns status, the (u, k) pairs and signs of the first decomposition found
    (or of all of them), and the conflicts and time summed over the calls made.
    """
    from .truth import signed_decomposition

    out = {"status": "unsat", "terms": None, "solutions": [], "conflicts": 0, "time": 0.0, "calls": 0}
    for k1, k2 in orbit_subinstances(order):
        enc = encode_orbit_canonical(E, R, ell, mult, k1, k2, options)
        t0 = time.perf_counter()
        s = None
        from .solve import make_solver

        s = make_solver(solver, enc.cnf.clauses, None)
        try:
            while s.solve():
                model = {lit for lit in s.get_model() if lit > 0}
                u1, u2 = enc.decode(model)
                xs = (pow(mult, k1, E.p) * u1 % E.p, pow(mult, k2, E.p) * u2 % E.p)
                signs = signed_decomposition(E, R, xs)
                assert signs is not None, "x-only soundness: every model is a decomposition"
                terms = ((signs[0], u1, k1), (signs[1], u2, k2))
                out["solutions"].append(terms)
                if out["terms"] is None:
                    out["terms"], out["status"] = terms, "sat"
                if not all_solutions:
                    break
                s.add_clause(enc.block((u1, u2)))
            out["conflicts"] += (s.accum_stats() or {}).get("conflicts", 0)
        finally:
            s.delete()
        out["time"] += time.perf_counter() - t0
        out["calls"] += 1
        if out["terms"] is not None and not all_solutions:
            break
    return out


def orbit_factor_base(E: Curve, ell: int, mult: int, order: int) -> dict[int, tuple[int, int]]:
    """x -> (u, k) for every point with x = mult^k u mod p, u < 2^ell on the curve."""
    out = {}
    for u in range(1 << ell):
        if E.lift_x(u) is None:
            continue
        for k in range(order):
            out[pow(mult, k, E.p) * u % E.p] = (u, k)
    return out


# ---------------------------------------------------------------------------
# Relation collection with either factor base, on the same curve


def collect(E: Curve, N: int, G, Q, ell: int, rng: Rng, *, orbit: tuple[int, int, int] | None,
            solver: str = "cadical195", extra: int = 8, log=None) -> dict:
    """Index calculus on E with the interval factor base (orbit=None) or the orbit factor
    base (orbit = (mult, order, lambda)). Returns statistics; asserts the recovered k."""
    from .ecc import factor_base
    from .encode import encode
    from .truth import signed_decomposition

    start = time.perf_counter()
    reps = [P[0] for P in factor_base(E, ell)]  # the unknowns: one per interval x
    column = {x: i for i, x in enumerate(reps)}
    ncols = len(reps) + 1
    points = len(reps) * (orbit[1] if orbit else 1)
    rows, rhs = [], []
    stats = {"attempts": 0, "sat": 0, "unsat": 0, "conflicts": 0, "decomp_time": 0.0}
    target = len(reps) + 1 + extra
    k = None
    while True:
        while len(rows) < target:
            a_, b_ = rng.between(1, N - 1), rng.between(1, N - 1)
            R = E.add(E.mul(a_, G), E.mul(b_, Q))
            if R is None or R[1] == 0:
                continue
            stats["attempts"] += 1
            t0 = time.perf_counter()
            if orbit is None:
                res = solve(encode(E, R, ell, 2, Options()), solver)
                stats["conflicts"] += res.conflicts
                stats["decomp_time"] += time.perf_counter() - t0
                if res.status != "sat":
                    stats["unsat"] += 1
                    continue
                stats["sat"] += 1
                terms = [(s, x, 1) for s, x in zip(res.signs, res.xs)]
            else:
                mult, order, lam = orbit
                res = decompose_orbit(E, R, ell, mult, order, solver)
                stats["conflicts"] += res["conflicts"]
                stats["calls"] = stats.get("calls", 0) + res["calls"]
                stats["decomp_time"] += time.perf_counter() - t0
                if res["status"] != "sat":
                    stats["unsat"] += 1
                    continue
                stats["sat"] += 1
                terms = [(sgn, u, pow(lam, kk, N)) for sgn, u, kk in res["terms"]]
                # check: sum s * lambda^k * P_u == R, i.e. the signed sum of psi^k(P_u)
                total = None
                for s, u, coeff in terms:
                    P = E.mul(coeff, E.lift_x(u))
                    total = E.add(total, P if s == 1 else E.neg(P))
                assert total == R, "orbit relation does not check"
            row = [0] * ncols
            for s, u, coeff in terms:
                row[column[u]] = (row[column[u]] + s * coeff) % N
            row[-1] = (-b_) % N
            if not any(row):
                continue
            rows.append(row)
            rhs.append(a_ % N)
            if log and len(rows) % 10 == 0:
                log(f"{len(rows)}/{target} relations after {stats['attempts']} attempts")
        values, rank = solve_mod_prime(rows, rhs, N)
        k = values[-1]
        if k is not None or len(rows) > target + 5 * extra:
            break
        target += extra
    verified = k is not None and E.mul(k, G) == Q
    assert verified, "k not recovered"
    stats.pop("table", None)
    return {"factor_base_points": points, "unknowns": len(reps), "relations": len(rows), **stats,
            "rate": stats["sat"] / stats["attempts"], "cost_per_relation": stats["decomp_time"] / len(rows),
            "k": k, "k_verified": verified, "total_time": time.perf_counter() - start, "rank": rank}
