"""Feature battery 1 for informative.py: arithmetic, characters, sizes, multiples,
rational approximation, summation-polynomial discriminants, and a positive control."""

from __future__ import annotations

from .ecc import legendre
from .informative import ELLS, feature


def _leg(a: int, p: int) -> int:
    return legendre(a % p, p)


# --- positive control: one step of enumeration (must be informative, excluded from findings)
@feature("control: x(R - P0) in FB", "control")
def _c0(ds, P):
    Q = ds.E.add(P, ds.E.neg(ds.fb[ELLS[2]][0]))
    return int(Q is not None and Q[0] < (1 << ELLS[2]))


@feature("control: x(R + P0) or x(R - P0) in FB", "control")
def _c1(ds, P):
    P0 = ds.fb[ELLS[2]][0]
    out = 0
    for Q in (ds.E.add(P, P0), ds.E.add(P, ds.E.neg(P0))):
        out |= int(Q is not None and Q[0] < (1 << ELLS[2]))
    return out


# --- residues and bits of the abscissa
for q in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 32):
    feature(f"x mod {q}", "residue")(lambda ds, P, q=q: P[0] % q)
feature("y mod 2", "residue")(lambda ds, P: P[1] % 2)
feature("y mod 3", "residue")(lambda ds, P: P[1] % 3)
feature("x size", "size")(lambda ds, P: P[0])
feature("y size", "size")(lambda ds, P: P[1])
feature("popcount x", "bits")(lambda ds, P: bin(P[0]).count("1"))
feature("trailing zeros x", "bits")(lambda ds, P: (P[0] & -P[0]).bit_length() if P[0] else 0)
feature("bit length x", "bits")(lambda ds, P: P[0].bit_length())
feature("top 4 bits x", "bits")(lambda ds, P: P[0] >> (ds.E.p.bit_length() - 4))

# --- quadratic and higher characters
for c in (0, 1, -1, 2, 3):
    feature(f"legendre(x {c:+d})", "character")(lambda ds, P, c=c: _leg(P[0] + c, ds.E.p))
feature("legendre(y)", "character")(lambda ds, P: _leg(P[1], ds.E.p))
feature("legendre(x^2 + a)", "character")(lambda ds, P: _leg(P[0] ** 2 + ds.E.a, ds.E.p))
feature("legendre(3x^2 + a)", "character")(lambda ds, P: _leg(3 * P[0] ** 2 + ds.E.a, ds.E.p))


@feature("quartic character of x", "character")
def _quartic(ds, P):
    p = ds.E.p
    if p % 4 != 1 or P[0] == 0:
        return -1
    return pow(P[0], (p - 1) // 4, p)


@feature("cubic character of x", "character")
def _cubic(ds, P):
    p = ds.E.p
    if p % 3 != 1 or P[0] == 0:
        return -1
    return pow(P[0], (p - 1) // 3, p)


# --- multiples of the point (O(1) group operations)
def _mul(ds, P, k):
    return ds.E.mul(k, P)


feature("x(2R) size", "multiple")(lambda ds, P: (_mul(ds, P, 2) or (0, 0))[0])
feature("x(2R) mod 8", "multiple")(lambda ds, P: (_mul(ds, P, 2) or (0, 0))[0] % 8)
feature("legendre x(2R)", "multiple")(lambda ds, P: _leg((_mul(ds, P, 2) or (0, 0))[0], ds.E.p))
feature("x(3R) size", "multiple")(lambda ds, P: (_mul(ds, P, 3) or (0, 0))[0])
feature("x(4R) size", "multiple")(lambda ds, P: (_mul(ds, P, 4) or (0, 0))[0])


# --- rational / real-embedding structure of x in [0, p)
@feature("min |b x mod p| for b <= 64", "rational")
def _ratapprox(ds, P):
    p, x = ds.E.p, P[0]
    best = p
    for b in range(1, 65):
        r = b * x % p
        best = min(best, r, p - r)
    return best


@feature("max partial quotient of x/p", "rational")
def _cf(ds, P):
    a, b, mx = P[0], ds.E.p, 0
    while a:
        q, r = divmod(b, a)
        mx = max(mx, q)
        b, a = a, r
    return mx


@feature("continued fraction length of x/p", "rational")
def _cflen(ds, P):
    a, b, n = P[0], ds.E.p, 0
    while a:
        b, a = a, b % a
        n += 1
    return n


# --- summation-polynomial structure: discriminant of S_3(u, v, x) in v, for small u
def _s3_coeffs_in_v(u, w, a, b):
    # S_3(u, v, w) = (u - v)^2 w^2 - 2((u + v)(u v + a) + 2b) w + (u v - a)^2 - 4b(u + v), collected in v
    A = w * w - 2 * u * w + u * u
    B = -2 * u * w * w - 2 * w * (u * u + a) - 2 * a * u - 4 * b
    C = u * u * w * w - 2 * w * (a * u + 2 * b) + a * a - 4 * b * u
    return A, B, C


@feature("squares among disc_v S3(u, ., x), first 8 FB u", "semaev")
def _semaev_disc(ds, P):
    p, a, b = ds.E.p, ds.E.a, ds.E.b
    cnt = 0
    for Q in ds.fb[ELLS[2]][:8]:
        A, B, C = _s3_coeffs_in_v(Q[0], P[0], a, b)
        cnt += _leg(B * B - 4 * A * C, p) == 1
    return cnt


@feature("legendre disc_v S3(0, ., x)", "semaev")
def _semaev_disc0(ds, P):
    A, B, C = _s3_coeffs_in_v(0, P[0], ds.E.a, ds.E.b)
    return _leg(B * B - 4 * A * C, ds.E.p)
