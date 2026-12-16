"""Symbolic propagation tests on all monomials, signed dyadic coordinates."""
from itertools import product
from math import comb
from random import Random
from lattice24 import rank,add


def check(h):
    r=1009
    # Test ray constraints independently as a finite-field matrix on all
    # h*h coefficients, including those of excessive total degree.
    terms=list(product(range(h),repeat=2))
    C=[(-1)**(h-j)*comb(h,j) for j in range(h+1)]
    A=[]
    for t in range(h):
        for x in range(h-1):
            A.append([sum(c*(x+j)**a*(t*(x+j))**b for j,c in enumerate(C))%r
                      for a,b in terms])
    d=rank(A,r)
    assert d==h*(h-1)//2
    assert not any(row[i] for row in A for i,(a,b) in enumerate(terms) if a+b<h)
    low=[(a,b) for a,b in terms if a+b<h]
    calls=0

    def mon(x):
        a,b=x
        return tuple(pow(a,i,r)*pow(b,j,r)%r for i,j in low)

    def verify(seq,back=False):
        # Infer the last element from the preceding h, without evaluating it.
        nonlocal calls
        if back:
            seq=seq[::-1]
        v=tuple(-sum(a*b for a,b in zip(C,col))%r for col in zip(*seq[:-1]))
        assert v==seq[-1]
        calls+=1

    def stage(w,e):
        # The values held in D are evaluation rows on all admissible
        # polynomial coefficients, so each check is simultaneous.
        D={(a,i,j):mon(add((i,j),w,a)) for a in range(h)
           for i,j in product(range(h),repeat=2)}
        big=range(-h,2*h+1)
        for axis in range(3):
            for u,v in product(big if axis==2 else range(h),range(h) if axis==0 else big):
                def key(x):
                    return ((u,x,v),(u,v,x),(x,u,v))[axis]
                for j in (list(range(-1,-h-1,-1))+list(range(h,2*h+1)) if axis<2
                          else range(h,2*h-1)):
                    seq=list(range(j,j+h+1)) if j<0 else list(range(j-h,j+1))
                    a,b,c=key(j)
                    assert key(j) not in D
                    D[key(j)]=mon(add((b,c),w,a))
                    verify([D[key(z)] for z in seq],j<0)
        new=add(e,w,2)
        for a,i,j in product(range(h),repeat=3):
            assert D[2*a,i+a*e[0],j+a*e[1]]==mon(add((i,j),new,a))
        return new

    for digit in product((-1,0,1),repeat=2):
        stage((17,-29),digit)
    rng=Random(240000+h)
    for b in (7,19,41):
        goal=tuple(rng.randrange(-(1<<b),1<<b) for _ in range(2))
        w=(0,0)
        for k in reversed(range(b+1)):
            e=tuple(((abs(v)>>k)&1)*(-1 if v<0 else 1) for v in goal)
            w=stage(w,e)
        assert w==goal
    print('difference_order ray_rank remaining_terms verified_recurrences',h,d,len(low),calls)


if __name__=='__main__':
    for h in (2,3,4,5):
        check(h)
