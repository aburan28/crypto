"""The point decomposition problem as a CNF formula.

Instance: a curve E / F_p, a target R in E(F_p) of order > 2, a width `ell`
and a length `m`. Wanted: x-coordinates x_1, ..., x_m < 2^ell of points
P_i in E(F_p) with  +-P_1 +- ... +- P_m = R  for some choice of signs.

The encoding is x-only, through Semaev's S_3, and keeps the intermediate
sums as witnesses instead of eliminating them:

    S_3(x_1, x_2, t_1) = 0,  S_3(t_1, x_3, t_2) = 0,  ...,  S_3(t_{m-2}, x_m, x_R) = 0,

with each t_i a free element of F_p. Eliminating the t_i would give Semaev's
S_{m+1}, of degree 2^{m-1} in every variable; a SAT solver pays nothing for
an existential variable, so the degree stays at 2 per equation. Each
equation is a sum of monomials with constant coefficients mod p; it is
asserted to be divisible by p through a quotient witness.

Why x-only is sound here. S_3(x_1, x_2, x_3) = 0 says three points with
those x-coordinates sum to O over the algebraic closure; since x_i is in F_p,
each point lies in E(F_p) or on the quadratic twist, embedded in E(F_{p^2})
as the points negated by Frobenius. Twist points form a subgroup H, and a
rational point of order > 2 is not in H and is not the sum of two elements
of H. So with x_R rational of order > 2, every solution of the chain has all
its points rational, and is a genuine decomposition up to the signs, which
are recovered afterwards by trying them. (A 2-torsion intermediate t_i could
in principle admit a twist solution; a found model is verified by point
arithmetic regardless, and blocked if it does not check out.)

Options:
  symmetry   impose x_1 <= x_2 <= ... <= x_m, since a decomposition is a multiset
  table      forbid every x < 2^ell that is not the x-coordinate of a point of E(F_p)
             (2^ell / 2 clauses per variable; the factor base as an explicit table)
  symmetric  write each S_3 in e_1 = u + v, e_2 = u v of its two "input" slots
  reduce     "lazy": one reduction per equation; "eager": also reduce every
             intermediate product wider than p; or an integer bit width
  modular    how a reduction mod p is built: "witness" (free quotient),
             "restoring" (long division, fully determined) or "fold"
             (pseudo-Mersenne p = 2^L - c only; fully determined)
  direct     for m = 3: eliminate the witness and encode S_4 itself, written in
             the elementary symmetric functions of x_1, x_2, x_3 (35 monomials
             of degree up to 4 in each x_i; see elimination.py)
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .cnf import CNF, Bits, value_of
from .ecc import Curve, legendre
from .semaev import S3_PLAIN, S3_SYMMETRIC, coefficient_mod


@dataclass(frozen=True)
class Options:
    symmetry: bool = True
    table: bool = False
    symmetric: bool = True
    reduce: str | int = "lazy"
    modular: str = "witness"  # "witness", "restoring" or "fold" (see CNF.reduce)
    direct: bool = False  # m = 3 only: eliminate the witness and use S_4 in e1, e2, e3

    def width_limit(self, L: int) -> int | None:
        if self.reduce == "lazy":
            return None
        if self.reduce == "eager":
            return L
        return int(self.reduce)


@dataclass
class Encoding:
    cnf: CNF
    E: Curve
    R: tuple[int, int]
    ell: int
    m: int
    options: Options
    xs: list[Bits] = field(default_factory=list)
    witnesses: list[Bits] = field(default_factory=list)

    def decode(self, model: set[int]) -> tuple[int, ...]:
        return tuple(value_of(x, model) for x in self.xs)

    def decode_witnesses(self, model: set[int]) -> tuple[int, ...]:
        return tuple(value_of(t, model) for t in self.witnesses)

    def block(self, xs: tuple[int, ...]) -> list[int]:
        """The clause forbidding exactly this assignment of the x's."""
        lits = []
        for bits, value in zip(self.xs, xs):
            for i, lit in enumerate(bits):
                lits.append(-lit if value >> i & 1 else lit)
        return lits


class PolyBuilder:
    """Evaluate monomials in CNF, with a cache of powers and a reduction policy."""

    def __init__(self, cnf: CNF, p: int, width_limit: int | None, modular: str = "witness") -> None:
        self.cnf, self.p, self.limit, self.modular = cnf, p, width_limit, modular
        self.powers: dict[int, dict[int, Bits]] = {}

    def maybe_reduce(self, bits: Bits) -> Bits:
        if self.limit is not None and len(bits) > self.limit:
            return self.cnf.reduce(bits, self.p, self.modular)
        return bits

    def power(self, slot: int, base: Bits, e: int) -> Bits:
        cache = self.powers.setdefault(slot, {1: base})
        if e not in cache:
            if e % 2 == 0:
                half = self.power(slot, base, e // 2)
                cache[e] = self.maybe_reduce(self.cnf.square(half))
            else:
                cache[e] = self.maybe_reduce(self.cnf.mul(self.power(slot, base, e - 1), base))
        return cache[e]

    def assert_zero(self, monomials, args: list[int | Bits], a: int, b: int) -> Bits:
        """Assert sum(coeff * monomial) == 0 mod p. Constant arguments fold into the coefficients."""
        p = self.p
        collected: dict[tuple[int, ...], int] = {}
        var_slots = [i for i, arg in enumerate(args) if not isinstance(arg, int)]
        for coeff, exps in monomials:
            c = coefficient_mod(coeff, a, b, p)
            for i, arg in enumerate(args):
                if isinstance(arg, int):
                    c = c * pow(arg, exps[i], p) % p
            key = tuple(exps[i] for i in var_slots)
            collected[key] = (collected.get(key, 0) + c) % p
        rows: list[tuple[int, Bits]] = []
        for key, c in collected.items():
            if c == 0:
                continue
            mono: Bits | None = None
            for slot, e in zip(var_slots, key):
                if e == 0:
                    continue
                factor = self.power(slot, args[slot], e)
                mono = factor if mono is None else self.maybe_reduce(self.cnf.mul(mono, factor))
            if mono is None:
                rows.append((0, self.cnf.const(c)))
            else:
                rows.append((0, self.cnf.mul_const(mono, c)))
        self.cnf.assert_zero_mod(rows, p, self.modular)


def encode(E: Curve, R: tuple[int, int], ell: int, m: int, options: Options = Options()) -> Encoding:
    if m < 2:
        raise ValueError("m must be at least 2")
    if R is None or R[1] == 0:
        raise ValueError("the target must have order greater than 2")
    p, a, b = E.p, E.a, E.b
    L = p.bit_length()
    cnf = CNF()
    enc = Encoding(cnf, E, R, ell, m, options)
    enc.xs = [cnf.vars(ell) for _ in range(m)]
    enc.witnesses = [cnf.vars(L) for _ in range(m - 2)]
    for t in enc.witnesses:
        cnf.assert_less_than_const(t, p)

    if options.symmetry:
        for lo, hi in zip(enc.xs, enc.xs[1:]):
            cnf.assert_true(-cnf.less_than(hi, lo))  # lo <= hi

    if options.table:
        for x in range(1 << ell):
            if legendre(E.rhs(x), p) == -1:
                for bits in enc.xs:
                    cnf.exclude(bits, x)

    limit = options.width_limit(L)
    if options.direct:
        if m != 3:
            raise NotImplementedError("the direct encoding is implemented for m = 3 only")
        from .elimination import s4_symmetric

        x1, x2, x3 = enc.xs
        builder = PolyBuilder(cnf, p, limit, options.modular)
        e1 = cnf.sum_rows([(0, x1), (0, x2), (0, x3)])
        e2 = builder.maybe_reduce(cnf.sum_rows([(0, cnf.mul(x1, x2)), (0, cnf.mul(x1, x3)), (0, cnf.mul(x2, x3))]))
        e3 = builder.maybe_reduce(cnf.mul(builder.maybe_reduce(cnf.mul(x1, x2)), x3))
        builder.assert_zero(s4_symmetric(p, a, b, R[0]), [e1, e2, e3], a, b)
        return enc
    # The chain: inputs (u, v) and output w for each S_3. Slots are numbered so
    # that the power cache is shared when the same vector reappears.
    links: list[tuple[Bits, Bits, Bits | int]] = []
    if m == 2:
        links.append((enc.xs[0], enc.xs[1], R[0]))
    else:
        links.append((enc.xs[0], enc.xs[1], enc.witnesses[0]))
        for i in range(1, m - 2):
            links.append((enc.witnesses[i - 1], enc.xs[i + 1], enc.witnesses[i]))
        links.append((enc.witnesses[m - 3], enc.xs[m - 1], R[0]))

    for u, v, w in links:
        builder = PolyBuilder(cnf, p, limit, options.modular)
        if options.symmetric:
            e1 = cnf.add(u, v)
            e2 = builder.maybe_reduce(cnf.mul(u, v))
            builder.assert_zero(S3_SYMMETRIC, [e1, e2, w], a, b)
        else:
            builder.assert_zero(S3_PLAIN, [u, v, w], a, b)
    return enc
