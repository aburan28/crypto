"""Degree of regularity of semi-regular Boolean systems (with field equations).

For E equations of degrees d_1..d_E in N variables over F_2, with the field
equations x^2 = x, the semi-regular Hilbert series is

    HS(z) = (1 + z)^N / prod_i (1 + z^{d_i})

(Bardet, Faugere, Salvy). The degree of regularity is the index of the first
non-positive coefficient. This is the model CryptographicEstimators'
MQEstimator uses for q = 2, generalised here to mixed degrees so it applies to
the chained Weil-descended Semaev systems (n quadratic plus (m-2)n cubic
equations), the count LEAD-07 extends by hand.

The model is generic. This repository's F4 reads degree 4 on systems whose
semi-regular degree is 7-8 (LEAD-07 section 1), so callers can override it.
"""

from __future__ import annotations

from math import comb
from typing import Optional, Sequence


def semi_regular_dreg(n_vars: int, degrees: Sequence[int], max_degree: Optional[int] = None) -> Optional[int]:
    """First degree D with a non-positive coefficient of HS(z), or None if none <= max_degree."""
    if n_vars <= 0:
        return 0
    top = n_vars if max_degree is None else min(n_vars, max_degree)
    coeffs = [comb(n_vars, k) for k in range(top + 1)]
    for d in degrees:
        # multiply by 1/(1+z^d) = sum_j (-1)^j z^{jd}: c[i] -= c[i-d], ascending
        for i in range(d, top + 1):
            coeffs[i] -= coeffs[i - d]
    for k, c in enumerate(coeffs):
        if c <= 0:
            return k
    return None


def monomials_up_to(n_vars: int, degree: int) -> int:
    """Number of multilinear monomials of degree <= degree in n_vars Boolean variables."""
    return sum(comb(n_vars, k) for k in range(min(degree, n_vars) + 1))
