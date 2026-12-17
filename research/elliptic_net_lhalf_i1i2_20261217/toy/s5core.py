#!/usr/bin/env python3
"""Primitive arithmetic for the Section 5 toy (Zhang, L[1/2] ECDLP preprint).

Polynomials over F_p (dense coefficient lists) and bilinear multiplication
in the free basis of A = F_p[S][Y1,Y2]/(Y1^2+L1 Y1-N1, Y2^2+L2 Y2-N2).
Family-level logic lives in family.py.
"""

import numpy as np


# ------------------------------------------------------------- polys over F_p

def padd(a, b, p):
    n = max(len(a), len(b))
    ra = list(a) + [0] * (n - len(a))
    rb = list(b) + [0] * (n - len(b))
    return [(x + y) % p for x, y in zip(ra, rb)]


def psub(a, b, p):
    n = max(len(a), len(b))
    ra = list(a) + [0] * (n - len(a))
    rb = list(b) + [0] * (n - len(b))
    return [(x - y) % p for x, y in zip(ra, rb)]


def pmul(a, b, p):
    if not a or not b:
        return []
    return [int(x) for x in np.convolve(np.asarray(a, np.int64),
                                        np.asarray(b, np.int64)) % p]


def pscale(a, c, p):
    return [(int(x) * int(c)) % p for x in a]


def pdeg(a):
    """Degree of a coefficient list already reduced mod p."""
    for i in range(len(a) - 1, -1, -1):
        if a[i]:
            return i
    return -1


def pdiv_exact(a, b, p):
    """Exact division a/b of F_p-polynomials."""
    a = [x % p for x in a]
    b = [x % p for x in b]
    db = pdeg(b)
    assert db >= 0, "zero divisor"
    da = pdeg(a)
    if da < 0:
        return []
    if da < db:
        raise AssertionError("inexact polynomial division")
    q = [0] * (da - db + 1)
    r = list(a)
    linv = pow(b[db], p - 2, p)
    for d in range(da - db, -1, -1):
        coef = r[d + db] * linv % p
        q[d] = coef
        for k in range(db + 1):
            r[d + k] = (r[d + k] - coef * b[k]) % p
    if any(x % p for x in r):
        raise AssertionError("inexact polynomial division")
    return q


def binom(n, k, p):
    if k < 0 or k > n or n < 0:
        return 0
    from math import comb
    return comb(n, k) % p


# ------------------------------------------------------------- algebra A
# An element of A is a 4-tuple (c0,c1,c2,c3) of polynomials in S,
# coordinates on the free basis 1, Y1, Y2, Y1*Y2.  L = (L1,L2), N = (N1,N2)
# are polynomials in S; relations Yj^2 = Nj - Lj Yj.

def alg_mul(a, b, p, L, N):
    c = [[], [], [], []]
    for i in range(4):
        if not a[i]:
            continue
        for j in range(4):
            if not b[j]:
                continue
            t = pmul(a[i], b[j], p)
            if not t:
                continue
            i1, i2 = i & 1, i >> 1
            j1, j2 = j & 1, j >> 1
            e1, e2 = i1 + j1, i2 + j2
            # Expand t*Y_0^{e1}*Y_1^{e2} (e1, e2 <= 2) with
            #   Y_0^2 = N_0 - L_0 Y_0,   Y_1^2 = N_1 - L_1 Y_1.
            # Each reduction splits the term into two signed terms.
            stack = [(t, 1, e1, e2)]
            while stack:
                coef, sgn, x, y = stack.pop()
                if x == 2:
                    stack.append((pmul(coef, N[0], p), sgn, 0, y))
                    stack.append((pmul(coef, L[0], p), -sgn, 1, y))
                    continue
                if y == 2:
                    stack.append((pmul(coef, N[1], p), sgn, x, 0))
                    stack.append((pmul(coef, L[1], p), -sgn, x, 1))
                    continue
                idx = x + 2 * y
                if sgn > 0:
                    c[idx] = padd(c[idx], coef, p)
                else:
                    c[idx] = psub(c[idx], coef, p)
    return tuple(c)


def alg_add(a, b, p):
    return tuple(padd(a[i], b[i], p) for i in range(4))


def alg_sub(a, b, p):
    return tuple(psub(a[i], b[i], p) for i in range(4))


def alg_scale(a, c, p):
    return tuple(pscale(a[i], c, p) for i in range(4))


def alg_is_zero(a):
    return all(len(x) == 0 or all(v == 0 for v in x) for x in a)


def alg_zero():
    return ([], [], [], [])


def alg_unit(p, idx):
    e = [[], [], [], []]
    e[idx] = [1]
    return tuple(e)


def alg_project(a, p, y):
    """Linear projection Y_i -> y_i (input ordinates); polynomial in S."""
    return padd(padd(padd(a[0], pscale(a[1], y[0], p), p),
                     pscale(a[2], y[1], p), p),
                pscale(a[3], y[0] * y[1] % p, p), p)