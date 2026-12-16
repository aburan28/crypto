"""Exhaustive small decision trees and evaluation dimensions."""
from itertools import product
from functools import lru_cache
from math import comb,ceil,log2


def maximum(count,splits,depth):
    @lru_cache(None)
    def value(mask,left):
        if not mask or not left or mask.bit_count()==1:
            return int(bool(mask))
        return max([1]+[value(mask&a,left-c)+value(mask&~a,left-c)
                        for a,c in splits if c<=left and mask&a and mask&~a])
    return [value((1<<count)-1,d) for d in range(depth+1)]


def grids():
    for p in (2,3):
        grid=list(product(range(p),repeat=2))
        split={}
        for d in (1,2):
            for coef in product(range(p),repeat=(3 if d==1 else 6)):
                key=sum(1<<j for j,(x,y) in enumerate(grid)
                        if sum(a*b for a,b in zip(coef,(1,x,y,x*x,x*y,y*y)))%p==0)
                split.setdefault(key,d)
        bound=maximum(len(grid),list(split.items()),5)
        assert all(z<=comb(d+2,2) for d,z in enumerate(bound))
        print('grid p distinct_splits max_by_degree',p,len(split),bound)
    # Sphere of binary tests on one free value. Exact equality decisions attain
    # the one-variable dimension. A side bit doubles the reachable leaves.
    p=17
    tests=[(1<<j,1) for j in range(p)]
    eq=maximum(p,tests,4)
    assert eq==list(range(1,6))
    advice=sum(maximum(n,[(1<<j,1) for j in range(n)],4)[-1] for n in (8,9))
    assert advice==10
    # For each subset, product_{a in subset}(X-a) tests membership by zero.
    # This achieves a binary encoding at large degree.
    costs=[]
    for x in range(p):
        value=degree=0
        for j in range(ceil(log2(p))):
            z=1
            for a in range(p):
                if a>>j&1:
                    z=z*(x-a)%p
                    degree+=1
            value+=int(z==0)<<j
        assert value==x
        costs.append(degree)
    print('univariate p eq leaves advice_leaves bit_tests degree',p,eq,advice,ceil(log2(p)),max(costs))


def curve():
    p=7
    points=[(x,y,0) for x,y in product(range(p),repeat=2) if (y*y-x**3-2)%p==0]+[(0,0,1)]
    n=len(points)
    rules=set()
    for a,b,c,d in product(range(p),repeat=4):
        rules.add(sum(1<<j for j,(x,y,z) in enumerate(points) if (a*x+b*y+c*z+d)%p==0))
    best=maximum(n,[(M,1) for M in rules],6)
    assert all(z<=3*(1+2*d) for d,z in enumerate(best))
    print('curve p points linear splits max_by_depth',p,n,len(rules),best)
    # Explicit triangular evaluation test for all adaptive depth-two choices.
    count=0
    for a,b,c in product(sorted(rules),repeat=3):
        full=(1<<n)-1
        leaves=[(a&b,full),(a&~b,full&~b),(~a&c,full&~a),(full&~a&~c,full&~a&~c)]
        past=0
        for leaf,nonzero in leaves:
            assert leaf&nonzero==leaf and not past&nonzero
            past|=leaf
        assert past==full
        count+=1
    print('all triangular products',count)


def score():
    from fractions import Fraction as F
    from itertools import combinations
    # All nonempty left sets, repeated right values and a rational orthogonal basis.
    r=7
    B=[0,1,1,3,4,5,6,0]
    basis=[[1]*8,[1,-1]*4,[1,1,-1,-1]*2]
    assert all(sum(a*b for a,b in zip(x,y))==0 for x,y in combinations(basis,2))
    examined=0
    for mask in range(1,1<<r):
        A=[i for i in range(r) if mask>>i&1]
        for d in range(1,len(basis)+1):
            total=0
            for u in range(r):
                hit=[j for j,y in enumerate(B) if (u-y)%r in A]
                bound=F(len(hit)*d,8)
                total+=bound
                for c in product((-1,0,1),repeat=d):
                    if not any(c):
                        continue
                    v=[sum(x*y for x,y in zip(c,col)) for col in zip(*basis[:d])]
                    assert sum(v[i]**2 for i in hit)<=bound*sum(x*x for x in v)
                    examined+=1
                if hit:
                    winner=hit[0]
                    scores=[-(j-winner)**2 for j in range(len(B))]
                    assert scores.index(max(scores))==winner
            assert total==len(A)*d
    print('score inequalities and trace identities',examined,((1<<r)-1)*len(basis))


if __name__=='__main__':
    grids()
    curve()
    score()
