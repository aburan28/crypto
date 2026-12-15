"""Integer-only parameter envelopes, including the first uncovered length."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, isqrt, perm
from six import partitions


@lru_cache(None)
def S(q, k, low):
    if k == 0:
        return int(q == 0)
    return sum(comb(q-1, i-1)*S(q-i, k-1, low) for i in range(low, q+1))


def exponent(m, q, l):
    return m*(q//2)-q-(m-2)*l-(m-1)*(l < q)


def check():
    for q in range(1, 9):
        ps = list(partitions(q))
        for low in (1, 2):
            for k in range(q+1):
                assert S(q, k, low) == sum(
                    len(set(x)) == k and all(x.count(j) >= low for j in set(x))
                    for x in ps)
    for m in range(2, 65):
        for q in range(2, 2*m+6):
            for l in range(1, q+1):
                a = exponent(m, q, l)
                assert a == (m-2)*(q//2-l)-(q % 2)-(m-1)*(l < q)
                if m >= 3 and (l >= q//2-1 or (q <= 2*m+3 and l >= m)):
                    assert a <= -1
                if m == 2 and l < q:
                    assert a <= -1
            if q == 6:
                beta = min(F(m, 2), F(m+2, 3))
                assert all(exponent(m, q, l)+(beta-1)*l <= 0 for l in range(3, 7))
        assert exponent(m, 2*m+4, m) == m-3
    print('partition identities q<=8 and power checks 2<=m<=64 passed')


def ceil_log2(z):
    assert z > 0
    k = z.numerator.bit_length()-z.denominator.bit_length()
    return k+int(z > F(2)**k)


def envelope(b, m, multiple):
    # Upper envelopes for unsigned slots and t <= multiple*m*R.
    lo, up = 2**(b-1), 2**((b+m-1)//m)
    n = ((m+1)*(up+1)+m-1)//m
    rho = F(up+1, lo)
    t = multiple*m*up
    tail = F(m**3, 2**((b-1)//m))
    assert 2**((b-1)//m) >= 10*m
    Q = 2*m+3
    C = isqrt(Q**2*m**(Q-1))
    few = F(sum(comb(t, j)*(2*C)**j for j in range(1, m)), lo)
    def many(q):
        if q < m:
            return F(0)
        K = sum(S(q, k, 2)*n**k for k in range(1, q//2+1))
        # All surviving patterns have nonnegative net exponent of n.
        return F(K**m, factorial(q))*sum(
            F(perm(t, l)*S(q, l, 1), lo**l*n**(q-l))*(rho if l < q else 1)
            for l in range(m, q+1))
    good = sum(many(q) for q in range(2, Q+1))
    print('b m multiple Q', b, m, multiple, Q,
          'ceil log2 cap/few/many/total/next_many',
          *map(ceil_log2, (tail, few, good, tail+few+good, many(Q+1))))


if __name__ == '__main__':
    check()
    for b, m in ((256, 3), (256, 4), (512, 4), (1024, 5), (4096, 8)):
        for multiple in (1, 256):
            envelope(b, m, multiple)
