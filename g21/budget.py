"""Check the upper envelopes and a separate-column slot comparison."""
from fractions import Fraction as Q
from itertools import product
from math import comb, prod


def constants():
    # Take D <= 10, e < 3. Raise each prefactor in (6),(8),(11)
    # to its fourth/eighth power where needed to stay in the integers.
    for m in range(64,1025):
        assert (9*m**2)**4 * 10 * 2**m <= 2**(8*m*4)
        assert (36*m**2)**8 * 10 * 2**m <= 2**(8*m*8)
        assert 2*m*12*m*m*2**(2*m+1)*10*12**(m//4+1) <= 2**(8*m)
    # Reduced exponents when 2^8 <= delta^(-1/256).
    assert 64*(Q(3,64)-Q(1,256)) >= 2
    assert 64*(Q(3,256)-Q(1,256)) >= Q(1,2)
    assert 64*(Q(1,16)-Q(1,256))-Q(1,4) >= Q(1,2)
    print('prefactors 64..1024 exponent tests passed')


def separate():
    # All unequal slot sizes at small arity, including empty slots.
    tests = 0
    for m in range(2,6):
        for data in product(((1,0),(2,0),(2,1),(2,2),(4,1),(4,3),(0,0)),repeat=m):
            n,w = map(sum,zip(*data))
            if not n:
                continue
            # Polynomial with coefficient k counting rows hitting W exactly k times.
            f = [1]
            for size,hits in data:
                out = [0]*(len(f)+1)
                for k,x in enumerate(f):
                    out[k] += x*(size-hits)
                    out[k+1] += x*hits
                f = out
            assert sum(f)==prod(i for i,_ in data)
            for a in range(1,m+1):
                bound = Q(n,m)**m*comb(m,a)*Q(w,n)**a*Q(m,a)**a
                if a<m:
                    bound *= Q(m,m-a)**(m-a)
                assert sum(f[a:]) <= bound
                tests += 1
    print('unequal slot checks',tests)


def cold():
    # Integer trial and output caps, no large-instance arithmetic or curve claims.
    from common import factor, threshold
    from math import ceil
    for m in (3,16,64,129):
        r = 1 << (80*m)
        H = 4*r
        for t in (m-1,2*m-2):
            F = factor(m,t)
            L = Q(r*threshold(r,r,m,H,F),H)
            n = ceil((1+Q(1,m))*L)
            x = L**m*F/r
            B = ceil(3200*(n+1)/x)
            M = ceil(160*B*x)
            assert L >= 64*m*m and 1<=x<=2 and F*n**m/r<10
            assert B*x/M <= Q(1,160)
            assert Q(1,40)-B*x/M >= Q(3,160)
            print('m t n_bits B_bits output_cap_bits',m,t,n.bit_length(),B.bit_length(),M.bit_length())


if __name__ == '__main__':
    constants()
    separate()
    cold()
