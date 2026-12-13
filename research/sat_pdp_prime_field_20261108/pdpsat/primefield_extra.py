"""Square-root witness membership: the algebraic form of the factor-base table.

For every unknown x of an encoding, add a fresh L-bit y with
y^2 = x^3 + a x + b (mod p). A model then has every x the abscissa of a point
of E(F_p), which is what the flat table (Options(table=True)) lists
explicitly, but stated as an arithmetic constraint instead of 2^ell / 2 clauses.
"""

from __future__ import annotations

from .ecc import Curve
from .encode import Encoding


def add_square_witness(enc: Encoding, E: Curve, mode: str = "witness") -> int:
    """Constrain every x in enc.xs to be an abscissa of E(F_p); return the number of variables added."""
    cnf, p = enc.cnf, E.p
    L = p.bit_length()
    before = cnf.nvars
    for x in enc.xs:
        y = cnf.vars(L)
        cnf.assert_less_than_const(y, p)
        cube = cnf.mul(cnf.square(x), x)
        rows = [(0, cube), (0, cnf.mul_const(x, E.a)), (0, cnf.const(E.b))]
        rhs = cnf.reduce(cnf.sum_rows(rows), p, mode)
        lhs = cnf.reduce(cnf.square(y), p, mode)
        cnf.assert_equal(lhs, rhs)
    return cnf.nvars - before
