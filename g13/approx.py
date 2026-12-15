"""Exact integer checks for the conjunction approximant and hidden-bit model."""
from math import comb, isqrt
from itertools import product


def scaled(x, den, k):
    # den^k T_k(x/den) by recurrence
    u, v = 1, x
    for _ in range(k):
        u, v = v, 2*x*v - den*den*u
    return u


def closed(x, den, k):
    # independent binomial expansion of the real part formula
    return sum(comb(k, j) * x**(k-j) * (x*x-den*den)**(j//2)
               for j in range(0, k+1, 2))


def approx(n, t, x):
    if n <= 2*t:
        return int(x == 0), 1
    if 0 < x <= t:
        return 0, 1
    num, den = (1 if not x else (-1)**t * comb(x-1, t)), 1
    a = t
    while 2*a <= n:
        k = isqrt((9*t*t*n-1)//a)+1
        assert (k-1)**2*a < 9*t*t*n <= k*k*a
        num *= scaled(n+a-2*x, n-a, k)
        den *= scaled(n+a, n-a, k)
        a *= 2
    return num, den


def hidden():
    # Exact check for a function with no affine output combination.
    # All witness covers, including rows accepting both bits.
    from functools import lru_cache
    @lru_cache(None)
    def coeff(rows):
        return [sum((-1)**((a & x).bit_count()) for x in rows) for a in range(32)]
    cells = strict = 0
    for f in [lambda x: ((x >> 1) if x & 1 else 0), lambda x: (x*x >> 1) % 4,
              lambda x: x & 3]:
        graph = tuple(x+8*f(x) for x in range(8))
        delta8 = max(map(abs, coeff(graph)[1:]))
        for labels in product((1, 2, 3), repeat=8):
            norm32 = sizes = 0
            for bit in (1, 2):
                rows = tuple(x for x,h in zip(graph, labels) if h & bit)
                sizes += len(rows)
                norm32 += sum(map(abs, coeff(rows)))
            # 1 <= sum of section masses under product + delta*sum(norm).
            assert 256 <= 8*sizes + delta8*norm32
            assert sizes < 32
            strict += delta8 < 8
            cells += 1
    assert 0 < strict < cells
    print('three 3-to-2 bit graphs, exhaustive one-bit witness covers', cells,
          'discrepancy below one', strict)


if __name__ == '__main__':
    checks = 0
    for n in list(range(1, 65)) + [95, 127, 128, 129, 255, 256, 513]:
        for t in (1, 2, 3, 4, 5, 8, 13, 17, 32):
            for x in range(n+1):
                num, den = approx(n, t, x)
                assert den > 0
                assert num == den if x == 0 else abs(num)*(1 << t) <= den
                checks += 1
    for den, x, k in product(range(1, 6), range(-10, 11), range(37)):
        assert scaled(x, den, k) == closed(x, den, k)
    print('pointwise conjunction checks', checks, 'Chebyshev cross-checks', 5*21*37)
    hidden()
