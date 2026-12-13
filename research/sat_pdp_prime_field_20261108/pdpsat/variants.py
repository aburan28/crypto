"""Two variations on the m = 2 encoding of the point decomposition problem.

(e1, d) coordinates. Instead of the pair (x1, x2) with the swap symmetry
broken by a comparator, search over e1 = x1 + x2 and d = x2 - x1 >= 0. Every
unordered pair {x1, x2} is exactly one pair (e1, d), so there is no symmetry
left to break, and the leading term of S_3, (x1 - x2)^2 x_R^2, becomes
d^2 x_R^2. Since 4 e2 = e1^2 - d^2, the polynomial is multiplied by 16 to
clear denominators. With E = e1, D = d and R = x_R:

    16 S_3 = 16 R^2 D^2 - 8 R E^3 + 8 R E D^2 - 32 a R E - 64 b R
             + E^4 - 2 E^2 D^2 + D^4 - 8 a E^2 + 8 a D^2 + 16 a^2 - 64 b E.

Divisibility by p is unchanged because 16 is invertible mod p (p is odd).
The side conditions are: e1 and d have the same parity, d <= e1 (so that
x1 >= 0) and e1 + d < 2^(ell+1) (so that x2 < 2^ell). The x-coordinates are
also kept as determined bit-vectors (2 x1 + d = e1, 2 x2 = e1 + d), so the
generic table and trie helpers and the solver's decoding see the usual `xs`.

Prefix trie for the factor-base table. The flat table (Options(table=True))
forbids a complete value x that is not an x-coordinate of a point, which a
solver only notices once all ell bits are assigned. The trie version forbids
the shortest dead prefix of the high bits instead, so a doomed partial
assignment is cut as soon as its top bits are fixed.
"""

from __future__ import annotations

from dataclasses import dataclass

from .cnf import CNF, Bits, value_of
from .ecc import Curve, legendre
from .encode import Encoding, Options, PolyBuilder

# 16 S_3 in E = e1, D = d, R = x_R; exponents are (E, D, R), coefficients in a, b.
S3_ED = [
    ({(0, 0): 16}, (0, 2, 2)),
    ({(1, 0): 8}, (0, 2, 0)),
    ({(0, 0): -8}, (3, 0, 1)),
    ({(0, 0): 8}, (1, 2, 1)),
    ({(1, 0): -32}, (1, 0, 1)),
    ({(0, 1): -64}, (0, 0, 1)),
    ({(0, 0): 1}, (4, 0, 0)),
    ({(0, 0): -2}, (2, 2, 0)),
    ({(0, 0): 1}, (0, 4, 0)),
    ({(1, 0): -8}, (2, 0, 0)),
    ({(2, 0): 16}, (0, 0, 0)),
    ({(0, 1): -64}, (1, 0, 0)),
]


@dataclass
class EDEncoding(Encoding):
    """An encoding whose free variables are e1 and d; `xs` are derived from them."""

    e1: Bits = None  # type: ignore[assignment]
    d: Bits = None  # type: ignore[assignment]

    def decode_ed(self, model: set[int]) -> tuple[int, int]:
        return value_of(self.e1, model), value_of(self.d, model)

    def block(self, xs: tuple[int, ...]) -> list[int]:
        """The clause forbidding this (x1, x2), stated on the (e1, d) bits."""
        x1, x2 = sorted(xs)
        lits = []
        for bits, value in ((self.e1, x1 + x2), (self.d, x2 - x1)):
            for i, lit in enumerate(bits):
                lits.append(-lit if value >> i & 1 else lit)
        return lits


def encode_ed(E: Curve, R: tuple[int, int], ell: int, options: Options = Options()) -> EDEncoding:
    """The m = 2 instance over (e1, d). `options.symmetry` and `.symmetric` do not apply."""
    if R is None or R[1] == 0:
        raise ValueError("the target must have order greater than 2")
    p = E.p
    cnf = CNF()
    e1, d = cnf.vars(ell + 1), cnf.vars(ell)
    enc = EDEncoding(cnf, E, R, ell, 2, options, e1=e1, d=d)

    cnf.assert_equal([e1[0]], [d[0]])  # same parity
    cnf.assert_true(-cnf.less_than(e1, d))  # d <= e1, i.e. x1 >= 0
    total = cnf.add(e1, d)  # 2 x2
    if len(total) > ell + 1:
        cnf.assert_true(-total[ell + 1])  # e1 + d < 2^(ell+1), i.e. x2 < 2^ell
    x1, x2 = cnf.vars(ell), cnf.vars(ell)
    cnf.assert_equal(cnf.sum_rows([(1, x1), (0, d)]), e1)
    cnf.assert_equal([cnf.FALSE] + x2, total)
    enc.xs = [x1, x2]

    if options.table:
        for x in range(1 << ell):
            if legendre(E.rhs(x), p) == -1:
                for bits in enc.xs:
                    cnf.exclude(bits, x)

    builder = PolyBuilder(cnf, p, options.width_limit(p.bit_length()), options.modular)
    builder.assert_zero(S3_ED, [e1, d, R[0]], E.a, E.b)
    return enc


def add_trie_table(enc: Encoding, E: Curve) -> int:
    """Forbid every dead prefix of every unknown x; return the number of clauses added.

    A prefix is the top t bits of an ell-bit value. It is dead when no x < 2^ell
    with that prefix is the abscissa of a point of E(F_p); only maximal dead
    prefixes (parent alive) get a clause. At depth ell this is the flat table.
    """
    ell, p = enc.ell, E.p
    valid = [x for x in range(min(1 << ell, p)) if legendre(E.rhs(x), p) != -1]
    alive = [{x >> (ell - t) for x in valid} for t in range(ell + 1)]  # alive[t]: live t-bit prefixes
    dead = [(t, q) for t in range(1, ell + 1) for q in range(1 << t)
            if q not in alive[t] and (q >> 1) in alive[t - 1]]
    count = 0
    for bits in enc.xs:
        for t, q in dead:
            # the top t bits of the vector, most significant first, against q's bits
            enc.cnf.clause(*[-bits[ell - 1 - j] if q >> (t - 1 - j) & 1 else bits[ell - 1 - j]
                             for j in range(t)])
            count += 1
    return count
