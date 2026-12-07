#!/usr/bin/env python3
"""Exact certificate: the small-root lattice ceiling for Semaev S_{m+1}.

Construction (fixed, stated in full so the bound is checkable):
  f in Z[x1..xn], degree d_i <= delta in each variable, leading monomial
  x1^delta...xn^delta with unit coefficient.
  Shifts, for j = 0..t and a in {0,...,delta-1}^n:
      g_{a,j} = x^a * f^j * p^(t-j).
  N = delta^n * (t+1) rows.  The leading monomial of g_{a,j} is
  a + j*(delta,...,delta), so the map (a,j) -> lead is injective and the
  projection of the row lattice onto those N coordinates is triangular with
  diagonal entries p^(t-j) (the leading coefficient of f is 1).
  Hence, with column scaling x_i -> X_i,

      det(L) >= p^(sum_j (t-j)*delta^n) * prod_{a,j} prod_i X_i^(a_i + j*delta)

  (covolume of a projection is at most the covolume of the lattice).

Howgrave-Graham: a reduced vector yields a polynomial that vanishes over Z
at the root only if

      2^((N-1)/4) * det(L)^(1/N) < p^t / sqrt(w),      w = #coefficient slots.

Substituting the lower bound and X_i = X gives the necessary condition

      X < p^beta(t),   beta(t) = t / (n*(delta-1) + n*delta*t),

so sup_t beta(t) = 1/(n*delta) (approached from below).

This script verifies every integer/ rational claim exactly and prints the
certificate for the benchmark (p = 2^31-1, B = 1536, n = 3, delta = 4).
"""
from fractions import Fraction
import math

P = 2**31 - 1
B = 1536


def beta(n, delta, t):
    return Fraction(t, n * (delta - 1 + delta * t))


def check_family(n, delta, tmax=200):
    rows = []
    for t in range(1, tmax + 1):
        rows.append((t, beta(n, delta, t)))
    lim = Fraction(1, n * delta)
    # beta(t) = t/(n*(delta-1)+n*delta*t) is increasing in t and < 1/(n*delta)
    for t, b in rows:
        assert b < lim, (t, b, lim)
        if t > 1:
            assert rows[t - 2][1] < b
    return lim, rows


def det_lower_bound(n, delta, t, X=1):
    """Return (log2 of det lower bound, N) for the family, X_i = X."""
    N = delta**n * (t + 1)
    # sum_j (t-j) * delta^n
    p_exp = delta**n * t * (t + 1) // 2
    # sum_{j,a} |a + j*delta|_1  (with X_i = X, |m|_1 multiplies log X)
    mean_abs_a = n * (delta - 1) / 2          # mean of |a|_1 over the box
    x_exp = delta**n * ((t + 1) * mean_abs_a + n * delta * t * (t + 1) / 2)
    return p_exp, Fraction(x_exp).limit_denominator(), N


def exact_benchmark():
    n, delta = 3, 4          # S_4 with x_R fixed: 3 unknowns, degree 4 each
    lim, rows = check_family(n, delta)
    out = {
        "p": P,
        "B": B,
        "n_unknowns": n,
        "degree": delta,
        "dimension_N(t)": "delta^n (t+1) = %d (t+1)" % delta**n,
        "beta(t)": "t / (%d + %d t)" % (n * (delta - 1), n * delta),
        "sup_beta": str(lim),
        "sup_beta_float": float(lim),
        "required_beta_volume": 3 * math.log(B, P),
        "gap_exponent": 3 * math.log(B, P) - float(lim),
    }
    return out, rows


def integer_certificate():
    """Exact integer comparisons that need no logs."""
    cert = {}
    # Required: B^3 <= p^(1/12)  <=>  B^36 <= p.  This is false.
    lhs = pow(B, 36)
    rhs = P
    cert["B^36 <= p"] = (lhs <= rhs)
    cert["B^36 bits"] = lhs.bit_length()
    cert["p bits"] = rhs.bit_length()
    cert["margin_bits"] = lhs.bit_length() - rhs.bit_length()
    # Univariate m=3 after fixing two coordinates: X < p^(1/4) <=> X^4 < p.
    cert["B^4 < p (univariate d=4)"] = (B**4 < P)
    cert["B^4"] = B**4
    # Univariate m=4 after fixing three coordinates: d=8, X < p^(1/8) <=> B^8 < p.
    cert["B^8 < p (univariate d=8)"] = (B**8 < P)
    cert["B^8"] = B**8
    return cert


def shortfall_bits(n, delta, t, X, p=P, w=None):
    """Bits by which the LLL guarantee misses p^t for construction C_t.

    log2(2^((N-1)/4) det^(1/N)) - log2(p^t / sqrt(w)), with
    det >= p^(p_exp) X^(x_exp).
    """
    N = delta**n * (t + 1)
    p_exp = delta**n * t * (t + 1) // 2
    mean_abs_a = n * (delta - 1) / 2
    x_exp = delta**n * ((t + 1) * mean_abs_a + n * delta * t * (t + 1) / 2)
    if w is None:
        w = N
    import math
    lhs = (N - 1) / 4 + (p_exp * math.log2(p) + x_exp * math.log2(X)) / N
    rhs = t * math.log2(p) - 0.5 * math.log2(w)
    return lhs - rhs


if __name__ == "__main__":
    import json
    out, rows = exact_benchmark()
    out["bit_shortfall_at_B"] = {
        str(t): round(shortfall_bits(3, 4, t, B), 1) for t in (1, 2, 3, 5, 10, 20)
    }
    out["volume_bound_n_beta"] = {
        str(t): float(3 * beta(3, 4, t)) for t in (1, 2, 3, 5, 10, 50, 200)
    }
    out["volume_limit"] = "1/delta = 1/4"
    print(json.dumps(out, indent=2))
    print("first rows:", [(t, str(b)) for t, b in rows[:6]])
    print("last rows:", [(t, str(b)) for t, b in rows[-3:]])
    print(json.dumps(integer_certificate(), indent=2, default=str))
    # Also the m=4 case: S_5, n=4 unknowns, degree delta=8.
    lim4, _ = check_family(4, 8)
    print("m=4 (S_5): sup beta =", lim4, float(lim4), "required =",
          round(4 * math.log(B, P), 6))
