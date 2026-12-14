"""Semaev's S_4 by elimination, for the comparison with the witness chain.

S_4(x1, x2, x3, x4) = Res_T(S_3(x1, x2, T), S_3(T, x3, x4)): both factors are
quadratic in T, so the resultant is the 4x4 Sylvester determinant

    Res(A T^2 + B T + C, a T^2 + b T + c) = (A c - C a)^2 - (A b - B a)(B c - C b).

With x4 = x_R fixed, S_4 is a polynomial in x1, x2, x3 of degree 4 in each,
symmetric under permutations, so it is a polynomial in the elementary
symmetric functions e1 = x1 + x2 + x3, e2 = x1 x2 + x1 x3 + x2 x3,
e3 = x1 x2 x3, found by the classical algorithm: subtract the leading term's
image, repeat. That form has 35 monomials rather than 125 and absorbs the
ordering symmetry of the unknowns. All arithmetic is over Z/pZ on dense
exponent dictionaries; the degrees are tiny.
"""

from __future__ import annotations

from .semaev import Monomials

Poly = dict[tuple[int, ...], int]  # exponent tuple -> coefficient mod p


def p_add(f: Poly, g: Poly, p: int) -> Poly:
    out = dict(f)
    for k, v in g.items():
        out[k] = (out.get(k, 0) + v) % p
    return {k: v for k, v in out.items() if v}


def p_sub(f: Poly, g: Poly, p: int) -> Poly:
    return p_add(f, {k: (-v) % p for k, v in g.items()}, p)


def p_mul(f: Poly, g: Poly, p: int) -> Poly:
    out: Poly = {}
    for k1, v1 in f.items():
        for k2, v2 in g.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            out[k] = (out.get(k, 0) + v1 * v2) % p
    return {k: v for k, v in out.items() if v}


def p_const(c: int, n: int, p: int) -> Poly:
    return {(0,) * n: c % p} if c % p else {}


def p_var(i: int, n: int) -> Poly:
    return {tuple(1 if j == i else 0 for j in range(n)): 1}


def p_eval(f: Poly, xs: tuple[int, ...], p: int) -> int:
    total = 0
    for k, v in f.items():
        term = v
        for x, e in zip(xs, k):
            term = term * pow(x, e, p) % p
        total = (total + term) % p
    return total


def s3_quadratic_in_last(p: int, a: int, b: int, u: Poly, v: Poly, n: int) -> tuple[Poly, Poly, Poly]:
    """S_3(u, v, T) = A T^2 + B T + C as polynomials in the ring of u and v.

    A = (u - v)^2,  B = -2((u + v)(u v + a) + 2b),  C = (u v - a)^2 - 4b(u + v).
    """
    two, four = p_const(2, n, p), p_const(4, n, p)
    d = p_sub(u, v, p)
    s = p_add(u, v, p)
    uv = p_mul(u, v, p)
    A = p_mul(d, d, p)
    B = p_mul(p_const(-2, n, p), p_add(p_mul(s, p_add(uv, p_const(a, n, p), p), p), p_const(2 * b, n, p), p), p)
    t = p_sub(uv, p_const(a, n, p), p)
    C = p_sub(p_mul(t, t, p), p_mul(p_const(4 * b, n, p), s, p), p)
    del two, four
    return A, B, C


def s4_plain(p: int, a: int, b: int, xR: int) -> Poly:
    """S_4(x1, x2, x3, xR) as a polynomial in x1, x2, x3 (n = 3 variables)."""
    n = 3
    x1, x2, x3 = (p_var(i, n) for i in range(n))
    A, B, C = s3_quadratic_in_last(p, a, b, x1, x2, n)
    # S_3(T, x3, xR) is S_3(x3, xR, T) by symmetry of S_3: quadratic in T with
    # coefficients in x3 (xR is a constant).
    al, be, ga = s3_quadratic_in_last(p, a, b, x3, p_const(xR, n, p), n)
    t1 = p_sub(p_mul(A, ga, p), p_mul(C, al, p), p)
    t2 = p_sub(p_mul(A, be, p), p_mul(B, al, p), p)
    t3 = p_sub(p_mul(B, ga, p), p_mul(C, be, p), p)
    return p_sub(p_mul(t1, t1, p), p_mul(t2, t3, p), p)


def elementary(n: int, k: int, p: int) -> Poly:
    """e_k in n variables."""
    from itertools import combinations

    out: Poly = {}
    for idx in combinations(range(n), k):
        out[tuple(1 if i in idx else 0 for i in range(n))] = 1
    return out


def symmetrize(f: Poly, n: int, p: int) -> Poly:
    """Rewrite a symmetric polynomial in e_1..e_n. Returns a polynomial whose
    exponent tuples are powers of (e_1, ..., e_n)."""
    es = [elementary(n, k, p) for k in range(1, n + 1)]
    cache: dict[tuple[int, ...], Poly] = {}

    def e_power(exps: tuple[int, ...]) -> Poly:
        if exps not in cache:
            out = p_const(1, n, p)
            for e, k in zip(es, exps):
                for _ in range(k):
                    out = p_mul(out, e, p)
            cache[exps] = out
        return cache[exps]

    result: Poly = {}
    f = dict(f)
    while f:
        lead = max(f)  # lexicographic leading monomial
        c = f[lead]
        if any(lead[i] < lead[i + 1] for i in range(n - 1)):
            raise ValueError("not a symmetric polynomial")
        exps = tuple(lead[i] - (lead[i + 1] if i + 1 < n else 0) for i in range(n))
        result[exps] = (result.get(exps, 0) + c) % p
        f = p_sub(f, {k: v * c % p for k, v in e_power(exps).items()}, p)
    return {k: v for k, v in result.items() if v}


def s4_symmetric(p: int, a: int, b: int, xR: int) -> Monomials:
    """S_4(x1, x2, x3, xR) in e1, e2, e3, as the encoder's monomial list."""
    sym = symmetrize(s4_plain(p, a, b, xR), 3, p)
    return [({(0, 0): c}, exps) for exps, c in sorted(sym.items())]


def elementary_values(xs: tuple[int, ...], p: int) -> tuple[int, ...]:
    from itertools import combinations

    n = len(xs)
    out = []
    for k in range(1, n + 1):
        total = 0
        for idx in combinations(range(n), k):
            term = 1
            for i in idx:
                term = term * xs[i] % p
            total = (total + term) % p
        out.append(total)
    return tuple(out)
