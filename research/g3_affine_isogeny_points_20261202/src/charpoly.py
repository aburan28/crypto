#!/usr/bin/env python3
"""Genus-3 Frobenius charpoly from point counts, and #J(F_p).

For a genus-3 curve with #C(F_{p^k}) = N_k, set power sums s_k = p^k + 1 - N_k
(= sum of the 6 Frobenius eigenvalues^k). Newton's identities give the
elementary symmetric functions e1,e2,e3 (the lab's (-e1, e2, -e3) L-key
convention). The functional equation fixes e4 = p*e2, e5 = p^2*e1, e6 = p^3,
and #J(F_p) = prod(1 - alpha_i) = 1 - e1 + e2 - e3 + e4 - e5 + e6.
"""
from __future__ import annotations
from fractions import Fraction


def charpoly_from_counts(p: int, N1: int, N2: int, N3: int):
    s1 = p + 1 - N1
    s2 = p ** 2 + 1 - N2
    s3 = p ** 3 + 1 - N3
    e1 = s1
    e2 = (Fraction(e1 * s1 - s2, 2))
    e3 = (Fraction(e2 * s1 - e1 * s2 + s3, 3))
    assert e2.denominator == 1 and e3.denominator == 1, (e2, e3)
    e2 = int(e2)
    e3 = int(e3)
    e4 = p * e2
    e5 = p ** 2 * e1
    e6 = p ** 3
    order = 1 - e1 + e2 - e3 + e4 - e5 + e6
    # L-poly coefficients L(T) = sum (-1)^i e_i T^i, listed constant..T^6
    Lpoly = [1, -e1, e2, -e3, e4, -e5, e6]
    return {"s": (s1, s2, s3), "e": (e1, e2, e3), "order": order, "Lpoly": Lpoly}
