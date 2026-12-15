"""Witness-free decomposition for any m: table lookup plus complete projective addition.

The witness encodings (encode.py, multim.py) carry each intermediate sum as a
free element of F_p, and for m >= 4 the solver spends its effort searching
those L-bit witnesses rather than the ell-bit unknowns. This encoding has no
free full-width variable at all:

* each leaf chooses a signed factor-base point by index: j = 2 k + s selects the
  k-th factor-base point (x_k, y_k) and the sign s, read out of a constant
  table by a multiplexer, as projective (x_k : +-y_k : 1);
* the m leaves are summed in a balanced tree with the complete addition law of
  Renes, Costello and Batina (Algorithm 1, any a, valid for every pair of
  points on a curve of odd order, doubling and the identity included), every
  product and sum reduced mod p by fully determined circuits;
* the root (X : Y : Z) must satisfy X = x_R Z and Z != 0, i.e. equal +-R.

Every wire is then a function of the leaf indices, so the solver's search
space is exactly the leaf combinations: C(|F|, m) 2^(m-1) after strict ordering
of the indices and fixing the first sign (the global sign flip maps R to -R).
The question is the one the witness encodings could not ask cleanly at
large m: does conflict-driven search refute partial leaf assignments, or does
it visit the combinations one by one?

The arithmetic is written once against a small interface, so the same code
runs on Python integers (to check the formulas against the curve's own group
law) and on CNF bit-vectors (to build the formula).
"""

from __future__ import annotations

from .cnf import CNF, Bits
from .ecc import Curve, factor_base
from .encode import Encoding, Options


class IntArith:
    def __init__(self, p: int) -> None:
        self.p = p

    def add(self, u, v):
        return (u + v) % self.p

    def sub(self, u, v):
        return (u - v) % self.p

    def mul(self, u, v):
        return u * v % self.p

    def mulc(self, u, c: int):
        return u * c % self.p


class CnfArith:
    """Arithmetic mod p on L-bit vectors holding values in [0, p), every result
    reduced by a determined circuit (restoring reduction, conditional subtraction)."""

    def __init__(self, cnf: CNF, p: int) -> None:
        self.cnf, self.p, self.L = cnf, p, p.bit_length()

    def _fit(self, bits: Bits) -> Bits:
        return (bits + [self.cnf.FALSE] * self.L)[: self.L]

    def add(self, u, v):
        # u + v < 2p: one conditional subtraction
        return self._fit(self.cnf.conditional_subtract(self.cnf.add(u, v), self.p))

    def neg(self, v):
        # p - v for v in [0, p): 2^L + p - v has bit L set and p - v in its low bits; p itself maps to 0 below
        cnf, L = self.cnf, self.L
        s = cnf.sum_rows([(0, cnf.const(self.p, L)), (0, [-b for b in self._fit(v)]), (0, cnf.const(1))])
        return self._fit(cnf.conditional_subtract(self._fit(s), self.p))

    def sub(self, u, v):
        return self.add(u, self.neg(v))

    def mul(self, u, v):
        return self._fit(self.cnf.reduce(self.cnf.mul(u, v), self.p, "restoring"))

    def mulc(self, u, c: int):
        c %= self.p
        if c == 0:
            return self.cnf.const(0, self.L)
        if c == 1:
            return u
        return self._fit(self.cnf.reduce(self.cnf.mul_const(u, c), self.p, "restoring"))


def complete_add(A, P1, P2, a: int, b3: int):
    """Renes-Costello-Batina 2016, Algorithm 1: (X1:Y1:Z1) + (X2:Y2:Z2) on y^2 = x^3 + a x + b, b3 = 3b."""
    X1, Y1, Z1 = P1
    X2, Y2, Z2 = P2
    t0 = A.mul(X1, X2); t1 = A.mul(Y1, Y2); t2 = A.mul(Z1, Z2)
    t3 = A.add(X1, Y1); t4 = A.add(X2, Y2); t3 = A.mul(t3, t4)
    t4 = A.add(t0, t1); t3 = A.sub(t3, t4); t4 = A.add(X1, Z1)
    t5 = A.add(X2, Z2); t4 = A.mul(t4, t5); t5 = A.add(t0, t2)
    t4 = A.sub(t4, t5); t5 = A.add(Y1, Z1); X3 = A.add(Y2, Z2)
    t5 = A.mul(t5, X3); X3 = A.add(t1, t2); t5 = A.sub(t5, X3)
    Z3 = A.mulc(t4, a); X3 = A.mulc(t2, b3); Z3 = A.add(X3, Z3)
    X3 = A.sub(t1, Z3); Z3 = A.add(t1, Z3); Y3 = A.mul(X3, Z3)
    t1 = A.add(t0, t0); t1 = A.add(t1, t0); t2 = A.mulc(t2, a)
    t4 = A.mulc(t4, b3); t1 = A.add(t1, t2); t2 = A.sub(t0, t2)
    t2 = A.mulc(t2, a); t4 = A.add(t4, t2); t0 = A.mul(t1, t4)
    Y3 = A.add(Y3, t0); t0 = A.mul(t5, t4); X3 = A.mul(t3, X3)
    X3 = A.sub(X3, t0); t0 = A.mul(t3, t1); Z3 = A.mul(Z3, t5)
    Z3 = A.add(Z3, t0)
    return X3, Y3, Z3


def tree_sum(A, points: list, a: int, b3: int):
    if len(points) == 1:
        return points[0]
    mid = len(points) // 2
    return complete_add(A, tree_sum(A, points[:mid], a, b3), tree_sum(A, points[mid:], a, b3), a, b3)


def mux(cnf: CNF, sel: Bits, values: list[int], width: int) -> Bits:
    """The constant values[index] as a width-bit vector, index given by sel (LSB first)."""
    def rec(bit: int, vals: list[int]) -> Bits:
        if len(vals) == 1 or bit < 0:
            return cnf.const(vals[0], width)
        half = 1 << bit
        lo = rec(bit - 1, vals[:half])
        hi_vals = vals[half:] or vals[:1]
        hi = rec(bit - 1, hi_vals)
        return [cnf.ITE(sel[bit], h, l) for h, l in zip(hi, lo)]
    return rec(len(sel) - 1, values)


class LookupEncoding(Encoding):
    pass


def encode_lookup(E: Curve, R: tuple[int, int], ell: int, m: int, table_points=None) -> LookupEncoding:
    p, a, b = E.p, E.a, E.b
    L = p.bit_length()
    base = table_points if table_points is not None else factor_base(E, ell)
    if len(base) < m:
        raise ValueError("fewer factor-base points than m: no strictly ordered decomposition exists")
    cnf = CNF()
    enc = LookupEncoding(cnf, E, R, ell, m, Options())
    w = max(1, (len(base) - 1).bit_length())
    A = CnfArith(cnf, p)
    leaves = []
    ks = []
    for i in range(m):
        k = cnf.vars(w)
        for v in range(len(base), 1 << w):
            cnf.exclude(k, v)
        s = cnf.FALSE if i == 0 else cnf.var()  # global sign flip: fix the first leaf's sign
        x = mux(cnf, k, [P[0] for P in base], L)
        y_pos = mux(cnf, k, [P[1] for P in base], L)
        y_neg = mux(cnf, k, [(-P[1]) % p for P in base], L)
        y = [cnf.ITE(s, n, q) for n, q in zip(y_neg, y_pos)]
        leaves.append((x, y, cnf.const(1, L)))
        ks.append(k)
        enc.xs.append(x[:ell])
    for lo, hi in zip(ks, ks[1:]):
        cnf.assert_true(cnf.less_than(lo, hi))
    X, Y, Z = tree_sum(A, leaves, a % p, 3 * b % p)
    cnf.assert_equal(X, A.mulc(Z, R[0]))
    nonzero = cnf.FALSE
    for bit in Z:
        nonzero = cnf.OR(nonzero, bit)
    cnf.assert_true(nonzero)
    return enc
