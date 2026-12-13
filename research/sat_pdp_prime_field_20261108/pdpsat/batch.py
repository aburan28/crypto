"""Several targets in one formula (m = 2 only).

Relation collection draws many random targets R and asks the solver for a
decomposition R = +-P_1 +- P_2 of each; most targets have none, and every
such answer costs a fresh encoding and a fresh solver. Here k targets share
one formula instead. The unknowns are the two x-coordinates x1 <= x2 and a
one-hot selector s_1, ..., s_k, and the clause set says

    s_j  ->  S_3(x1, x2, x(R_j)) = 0   (mod p)        for every j,

so a model names a target j and a decomposition of R_j, and the formula is
unsatisfiable exactly when no target decomposes.

The expensive part, e1 = x1 + x2 and e2 = x1 x2 and their powers, is built
once and shared by all k polynomials; per target only the sum of monomials
with x(R_j) folded into the coefficients is new (exactly the folding encode()
does for m = 2), plus its quotient witness. The divisibility "total = q p" is
not asserted but made conditional on s_j: the bits of q p and of the total
must agree whenever s_j holds. Targets that are not selected leave their q
unconstrained, which is harmless: the solver is free to pick it.

Soundness is the same as for encode(): every target has order greater than 2,
so a solution of S_3 over F_p with rational x1, x2 is a genuine decomposition
up to signs, and callers check that by point arithmetic anyway.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .cnf import CNF, Bits, Lit, lit_true, value_of
from .ecc import Curve, legendre
from .encode import Options, PolyBuilder
from .semaev import S3_PLAIN, S3_SYMMETRIC, coefficient_mod


@dataclass
class BatchEncoding:
    cnf: CNF
    E: Curve
    Rs: list[tuple[int, int]]
    ell: int
    options: Options
    xs: list[Bits] = field(default_factory=list)  # [x1, x2], least significant bit first
    selectors: list[Lit] = field(default_factory=list)  # one-hot, one per target

    def decode(self, model: set[int]) -> tuple[int, tuple[int, ...]]:
        """(j, (x1, x2)): the chosen target and the x-coordinates found for it."""
        chosen = [j for j, s in enumerate(self.selectors) if lit_true(s, model)]
        if len(chosen) != 1:
            raise ValueError(f"model selects {len(chosen)} targets, expected exactly one")
        return chosen[0], tuple(value_of(x, model) for x in self.xs)

    def block(self, j: int, xs: tuple[int, ...]) -> list[int]:
        """The clause forbidding this pair (target j, x-coordinates xs) and nothing else."""
        lits = [-self.selectors[j]]
        for bits, value in zip(self.xs, xs):
            for i, lit in enumerate(bits):
                lits.append(-lit if value >> i & 1 else lit)
        return lits


def _add_clause(cnf: CNF, lits: list[Lit]) -> None:
    """A clause with the constants folded away: a TRUE literal satisfies it, FALSE ones drop out."""
    kept: list[Lit] = []
    for lit in lits:
        if lit == cnf.TRUE or -lit in kept:
            return
        if lit != cnf.FALSE and lit not in kept:
            kept.append(lit)
    cnf.clause(*kept)


def _imply_equal(cnf: CNF, s: Lit, x: Lit, y: Lit) -> None:
    """Clauses for  s -> (x <-> y)."""
    if x == y:
        return
    _add_clause(cnf, [-s, -x, y])
    _add_clause(cnf, [-s, x, -y])


class _RowBuilder(PolyBuilder):
    """PolyBuilder that hands back the rows of a polynomial instead of asserting them zero."""

    def rows(self, monomials, args: list[int | Bits], a: int, b: int) -> list[tuple[int, Bits]]:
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
        out: list[tuple[int, Bits]] = []
        for key, c in collected.items():
            if c == 0:
                continue
            mono: Bits | None = None
            for slot, e in zip(var_slots, key):
                if e == 0:
                    continue
                factor = self.power(slot, args[slot], e)
                mono = factor if mono is None else self.maybe_reduce(self.cnf.mul(mono, factor))
            out.append((0, self.cnf.const(c) if mono is None else self.cnf.mul_const(mono, c)))
        return out

    def assert_zero_if(self, s: Lit, rows: list[tuple[int, Bits]]) -> None:
        """Clauses for  s -> (sum of rows == 0 mod p)."""
        cnf, p = self.cnf, self.p
        total = cnf.sum_rows(rows)
        if self.modular == "witness":
            L = p.bit_length()
            q = cnf.vars(max(1, len(total) - L + 1))
            prod = cnf.mul_const(q, p)
            n = max(len(prod), len(total))
            prod = prod + [cnf.FALSE] * (n - len(prod))
            total = total + [cnf.FALSE] * (n - len(total))
            for x, y in zip(prod, total):
                _imply_equal(cnf, s, x, y)
        else:
            for bit in cnf.reduce(total, p, self.modular):
                _add_clause(cnf, [-s, -bit])


def encode_batch(E: Curve, Rs: list[tuple[int, int]], ell: int, options: Options = Options()) -> BatchEncoding:
    """One formula for k targets, m = 2. Options: symmetry, table, symmetric, reduce, modular."""
    if not Rs:
        raise ValueError("need at least one target")
    if any(R is None or R[1] == 0 for R in Rs):
        raise ValueError("every target must have order greater than 2")
    if options.direct:
        raise NotImplementedError("the direct encoding is for m = 3 only")
    p, a, b = E.p, E.a, E.b
    cnf = CNF()
    enc = BatchEncoding(cnf, E, list(Rs), ell, options)
    x1, x2 = cnf.vars(ell), cnf.vars(ell)
    enc.xs = [x1, x2]
    enc.selectors = cnf.vars(len(Rs))
    cnf.clause(*enc.selectors)  # at least one ...
    for i in range(len(Rs)):
        for j in range(i + 1, len(Rs)):
            cnf.clause(-enc.selectors[i], -enc.selectors[j])  # ... and at most one

    if options.symmetry:
        cnf.assert_true(-cnf.less_than(x2, x1))  # x1 <= x2
    if options.table:
        for x in range(1 << ell):
            if legendre(E.rhs(x), p) == -1:
                for bits in enc.xs:
                    cnf.exclude(bits, x)

    builder = _RowBuilder(cnf, p, options.width_limit(p.bit_length()), options.modular)
    if options.symmetric:
        monomials = S3_SYMMETRIC
        u = cnf.add(x1, x2)  # e1
        v = builder.maybe_reduce(cnf.mul(x1, x2))  # e2
    else:
        monomials, u, v = S3_PLAIN, x1, x2
    for s, R in zip(enc.selectors, Rs):
        builder.assert_zero_if(s, builder.rows(monomials, [u, v, R[0]], a, b))
    return enc
