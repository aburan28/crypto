"""Exhaust all subspaces, compare column closure to the vanishing subcode."""
from itertools import combinations, product
from math import comb
from common import mask, rank


def bases(n,r):
    # Reduced row echelon bases, each subspace exactly once.
    for d in range(n+1):
        for pivots in combinations(range(n),d):
            free = [(i,j) for i,h in enumerate(pivots) for j in range(h+1,n) if j not in pivots]
            for values in product(range(r),repeat=len(free)):
                A = [[int(h==j) for j in range(n)] for h in pivots]
                for (i,j),x in zip(free,values):
                    A[i][j] = x
                yield tuple(map(tuple,A))


def check(n,r):
    spaces = samples = tested = 0
    for A in bases(n,r):
        d = len(A)
        assert rank(A,r)==d
        spaces += 1
        columns = [tuple(v[i] for v in A) for i in range(n)]
        supports = set()
        for c in product(range(r),repeat=d):
            v = tuple(sum(a*b for a,b in zip(c,col))%r for col in columns)
            supports.add(mask(v))
        sizes = []
        for R in range(1<<n):
            sampled = [x for i,x in enumerate(columns) if R >> i & 1]
            k = rank(sampled,r)
            outside = sum(1<<i for i,x in enumerate(columns) if rank(sampled+[x],r)>k)
            exact = 0
            for v in supports:
                if v & R == 0:
                    exact |= v
            assert outside == exact
            samples += 1
            sizes.append(outside.bit_count())
        for j in (1,2,4):
            den = (2*j)**n
            weights = [(2*j-1)**(n-R.bit_count()) for R in range(1<<n)]
            assert sum(weights)==den
            for a in range(1,n+1):
                tail = sum(p for p,v in zip(weights,sizes) if v>=a)
                rhs = sum(comb(a,z)*(2*j-1)**(a-z) for z in range(min(a,d)+1))
                assert tail*(2*j)**a <= rhs*den
                tested += 1
            for h in (1,2,3,6):
                moment = sum(p*v**h for p,v in zip(weights,sizes))
                assert moment <= den*(4*j*(d+h))**h
    print('n r subspaces sample_sets exact_tail_tests',n,r,spaces,samples,tested)
    return spaces


if __name__ == '__main__':
    assert check(5,2)==374
    assert check(4,3)==212
