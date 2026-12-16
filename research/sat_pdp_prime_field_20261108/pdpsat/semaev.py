"""Semaev's third summation polynomial, as data.

For E: y^2 = x^3 + a x + b over F_p,

    S_3(x1, x2, x3) = (x1 - x2)^2 x3^2 - 2((x1 + x2)(x1 x2 + a) + 2b) x3
                      + (x1 x2 - a)^2 - 4b (x1 + x2),

and S_3(x1, x2, x3) = 0 exactly when there are points P_i = (x_i, y_i), over
the algebraic closure, with P_1 + P_2 + P_3 = O. The encoder needs it as a
list of monomials with coefficients, in two shapes: plain, in x1, x2, x3, and
symmetric, in e1 = x1 + x2, e2 = x1 x2 and x3, which has fewer and lower
monomials and already identifies the two orderings of an unordered pair.

A coefficient is a polynomial in a and b with integer coefficients; it is
stored as a dict {(deg_a, deg_b): int} and evaluated mod p for a given curve.
"""

from __future__ import annotations

Coefficient = dict[tuple[int, int], int]
Monomials = list[tuple[Coefficient, tuple[int, ...]]]  # (coefficient, exponents of the slots)

# S_3 expanded in x1, x2, x3. Exponent tuples are (i, j, k) for x1^i x2^j x3^k.
S3_PLAIN: Monomials = [
    ({(0, 0): 1}, (2, 0, 2)),
    ({(0, 0): -2}, (1, 1, 2)),
    ({(0, 0): 1}, (0, 2, 2)),
    ({(0, 0): -2}, (2, 1, 1)),
    ({(0, 0): -2}, (1, 2, 1)),
    ({(1, 0): -2}, (1, 0, 1)),
    ({(1, 0): -2}, (0, 1, 1)),
    ({(0, 1): -4}, (0, 0, 1)),
    ({(0, 0): 1}, (2, 2, 0)),
    ({(1, 0): -2}, (1, 1, 0)),
    ({(2, 0): 1}, (0, 0, 0)),
    ({(0, 1): -4}, (1, 0, 0)),
    ({(0, 1): -4}, (0, 1, 0)),
]

# The same polynomial in e1 = x1 + x2, e2 = x1 x2, x3: exponents (i, j, k) for e1^i e2^j x3^k.
#   S_3 = e1^2 x3^2 - 4 e2 x3^2 - 2 e1 e2 x3 - 2a e1 x3 - 4b x3 + e2^2 - 2a e2 + a^2 - 4b e1
S3_SYMMETRIC: Monomials = [
    ({(0, 0): 1}, (2, 0, 2)),
    ({(0, 0): -4}, (0, 1, 2)),
    ({(0, 0): -2}, (1, 1, 1)),
    ({(1, 0): -2}, (1, 0, 1)),
    ({(0, 1): -4}, (0, 0, 1)),
    ({(0, 0): 1}, (0, 2, 0)),
    ({(1, 0): -2}, (0, 1, 0)),
    ({(2, 0): 1}, (0, 0, 0)),
    ({(0, 1): -4}, (1, 0, 0)),
]


def coefficient_mod(c: Coefficient, a: int, b: int, p: int) -> int:
    return sum(v * pow(a, i, p) * pow(b, j, p) for (i, j), v in c.items()) % p


def evaluate(monomials: Monomials, args: tuple[int, ...], a: int, b: int, p: int) -> int:
    """Evaluate a monomial list at integer arguments, mod p."""
    total = 0
    for coeff, exps in monomials:
        term = coefficient_mod(coeff, a, b, p)
        for x, e in zip(args, exps):
            term = term * pow(x, e, p) % p
        total = (total + term) % p
    return total


def s3(p: int, a: int, b: int, x1: int, x2: int, x3: int) -> int:
    """S_3 evaluated directly from the closed form, for cross-checking the tables."""
    d = (x1 - x2) % p
    s = (x1 + x2) % p
    pr = x1 * x2 % p
    t1 = d * d % p * (x3 * x3 % p) % p
    t2 = 2 * ((s * (pr + a) + 2 * b) % p) * x3 % p
    t3 = ((pr - a) * (pr - a) - 4 * b * s) % p
    return (t1 - t2 + t3) % p
