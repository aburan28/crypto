"""Feature battery 3 for informative.py: non-algebraic conditions on the integer x(R').

THEORY.md §5 explains the flat spectra by equidistribution of *low-degree* coordinate
conditions. Multiplicative index calculus over F_p^* escapes that because its factor base
is defined by an integer, non-algebraic condition (smoothness of a lift). This battery
tests whether any integer-arithmetic condition on x(R') as an element of [0, p), or on
nearby integers, correlates with decomposability:

- smoothness (largest prime factor, B-smooth flags for B = 64, 256, 1024) of x, x + 1,
  p - x, and of y;
- number of prime factors with and without multiplicity;
- primality of x; smallest prime factor;
- representability by the quadratic forms a^2 + b^2 and a^2 + ab + b^2 (norms from
  Z[i] and Z[zeta_3], as integers, not modulo p);
- the 2-adic valuation of x + 1 and p - x (x's own was in battery 1).

All of these are cheap (a smallest-prime-factor sieve up to p, built once per curve).
Positive control: as in battery 1, one enumeration step.
"""

from __future__ import annotations

from .informative import ELLS, feature

_SPF: dict[int, list[int]] = {}


def spf_table(p: int) -> list[int]:
    """Smallest prime factor of every integer below p + 2."""
    if p not in _SPF:
        n = p + 2
        spf = list(range(n))
        for i in range(2, int(n ** 0.5) + 1):
            if spf[i] == i:
                for j in range(i * i, n, i):
                    if spf[j] == j:
                        spf[j] = i
        _SPF[p] = spf
    return _SPF[p]


def factor(n: int, spf: list[int]) -> dict[int, int]:
    out: dict[int, int] = {}
    while n > 1:
        q = spf[n]
        out[q] = out.get(q, 0) + 1
        n //= q
    return out


def _lpf(n, spf):
    return max(factor(n, spf)) if n > 1 else 1


def _integers(ds, P):
    x, y = P
    return {"x": x, "x+1": x + 1, "p-x": ds.E.p - x, "y": y}


# --- positive control
@feature("control: x(R - P0) in FB", "control")
def _c0(ds, P):
    Q = ds.E.add(P, ds.E.neg(ds.fb[ELLS[2]][0]))
    return int(Q is not None and Q[0] < (1 << ELLS[2]))


# --- smoothness
for name in ("x", "x+1", "p-x", "y"):
    def _lpf_feat(ds, P, name=name):
        n = _integers(ds, P)[name]
        return _lpf(n, spf_table(ds.E.p)).bit_length() if n > 1 else 0

    feature(f"bit length of largest prime factor of {name}", "integer")(_lpf_feat)
    for B in (64, 256, 1024):
        def _smooth(ds, P, name=name, B=B):
            n = _integers(ds, P)[name]
            return int(n > 1 and _lpf(n, spf_table(ds.E.p)) <= B) if n > 1 else 1

        feature(f"{name} is {B}-smooth", "integer")(_smooth)


@feature("Omega(x): prime factors with multiplicity", "integer")
def _Omega(ds, P):
    return sum(factor(P[0], spf_table(ds.E.p)).values()) if P[0] > 1 else 0


@feature("omega(x): distinct prime factors", "integer")
def _omega(ds, P):
    return len(factor(P[0], spf_table(ds.E.p))) if P[0] > 1 else 0


@feature("x is prime", "integer")
def _isprime(ds, P):
    x = P[0]
    return int(x > 1 and spf_table(ds.E.p)[x] == x)


@feature("smallest prime factor of x (capped at 32)", "integer")
def _spf(ds, P):
    x = P[0]
    return min(spf_table(ds.E.p)[x], 32) if x > 1 else 0


@feature("x = a^2 + b^2 over Z", "integer")
def _two_squares(ds, P):
    x = P[0]
    if x == 0:
        return 1
    return int(all(q % 4 != 3 or e % 2 == 0 for q, e in factor(x, spf_table(ds.E.p)).items()))


@feature("x = a^2 + ab + b^2 over Z", "integer")
def _eisenstein(ds, P):
    x = P[0]
    if x == 0:
        return 1
    return int(all(q % 3 != 2 or e % 2 == 0 for q, e in factor(x, spf_table(ds.E.p)).items()))


@feature("2-adic valuation of x + 1", "integer")
def _v2_x1(ds, P):
    n = P[0] + 1
    return (n & -n).bit_length() - 1


@feature("2-adic valuation of p - x", "integer")
def _v2_px(ds, P):
    n = ds.E.p - P[0]
    return (n & -n).bit_length() - 1
