"""Idea: a factor base closed under a curve automorphism.

On y^2 = x^3 + b with p = 1 mod 3 the map psi(x, y) = (zeta x, y), zeta a
primitive cube root of unity, is an automorphism of order 3 acting on the
prime-order group as multiplication by lambda, a root of lambda^2 + lambda + 1
mod N. On y^2 = x^3 + a x with p = 1 mod 4, psi(x, y) = (-x, i y) has order 4
and lambda^2 = -1. Together with negation these give orbits of 6 or 4 points
sharing one unknown logarithm.

The orbit factor base is {psi^k(P) : x(P) < 2^ell}, r = 3 (or 2) times the
interval set, with the interval points as the unknowns. A target that
decomposes gives a relation with coefficients +- lambda^k. Compared with an
interval factor base of the same number of points, the success probability
per target is the same but the number of unknowns, hence of relations
needed, is r times smaller; the known r-fold gain in relation collection and
r^2 in linear algebra. For a solver that enumerates the factor base this is
the only symmetry gain available: the search per call still grows with the
number of points, so canonicalising the orbit inside the formula does not
shrink the search.

Encoding: x_i = zeta^{k_i} u_i mod p with u_i < 2^ell and k_i in {0, 1, 2}, as
a per-bit multiplexer over the three candidates (each a constant
multiplication followed by a fully determined restoring reduction), then
S_3 in e_1, e_2 of the two full-size x's. Symmetry breaking: (k_1, u_1) <=
(k_2, u_2) lexicographically.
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
    """(E: y^2 = x^3 + b, N prime, G, zeta, lambda) with psi(P) = lambda P for psi(x, y) = (zeta x, y)."""
    p = random_prime_in_class(bits, 3, 1, rng)
    zeta = cube_root_of_unity(p, rng)
    while True:
        b = rng.between(1, p - 1)
        E = Curve(p, 0, b)
        N = curve_order(E, rng)
        if N == p or not is_prime(N) or N % 3 != 1:
            continue
        G = E.random_point(rng)
        root = sqrt_mod(N - 3, N)  # sqrt(-3) mod N exists since N = 1 mod 3
        assert root is not None
        for lam in ((-1 + root) * pow(2, -1, N) % N, (-1 - root) * pow(2, -1, N) % N):
            if E.mul(lam, G) == (zeta * G[0] % p, G[1]):
                return E, N, G, zeta, lam
        raise AssertionError("neither root is the eigenvalue")  # pragma: no cover


def random_j1728_curve(bits: int, rng: Rng) -> tuple[Curve, int, tuple[int, int], int, int]:
    """(E: y^2 = x^3 + a x, N prime, G, i, lambda) with psi(x, y) = (-x, i y) = lambda P."""
    p = random_prime_in_class(bits, 4, 1, rng)
    i = sqrt_mod(p - 1, p)
    assert i is not None
    while True:
        a = rng.between(1, p - 1)
        E = Curve(p, a, 0)
        N = curve_order(E, rng)
        if N == p or not is_prime(N) or N % 4 != 1:
            continue
        G = E.random_point(rng)
        root = sqrt_mod(N - 1, N)
        assert root is not None
        for lam in (root, N - root):
            if E.mul(lam, G) == ((-G[0]) % p, i * G[1] % p):
                return E, N, G, (p - 1) % p, lam  # the x-multiplier is -1
        raise AssertionError("neither root is the eigenvalue")  # pragma: no cover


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
                enc = encode_orbit(E, R, ell, mult, order)
                res = solve(enc, solver)
                stats["conflicts"] += res.conflicts
                stats["decomp_time"] += time.perf_counter() - t0
                if res.status != "sat":
                    stats["unsat"] += 1
                    continue
                stats["sat"] += 1
                # res.xs are the full x's; recover (u, k) for each
                table = orbit_factor_base(E, ell, mult, order) if "table" not in stats else stats["table"]
                stats["table"] = table
                terms = []
                for s, x in zip(res.signs, res.xs):
                    u, kk = table[x]
                    terms.append((s, u, pow(lam, kk, N)))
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
