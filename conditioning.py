"""Exact synthetic trials and energy of public toy sets. No input keys."""
from collections import Counter
from itertools import combinations, product
from math import isqrt
from fractions import Fraction as F


def sum_counts(r,u):
    return Counter((a+b)%r for a in u for b in u)


def energy(r,u):
    return sum(x*x for x in sum_counts(r,u).values())


def masks(r,u,n=2):
    return Counter(frozenset((a+b)%r for a in A for b in B)
                   for A,B in product(product(u,repeat=n),repeat=2))


def exact(r,u):
    # One orientation A+B=C+D. Distribution includes repeated entries.
    m = masks(r,u)
    total=sum(m.values())**2
    h = F(sum(x*y for a,x in m.items() for b,y in m.items() if a&b),total)
    mu = F(16*energy(r,u),len(u)**4)
    assert mu/16 <= h <= min(1,mu)
    print('conditioned',r,u,'E',energy(r,u),'mean',mu,'point hit',h,'first usable',h*F(r-1,r))


def compiled(r):
    # Canonical +/- orbit plays the role of x. Choose the best d orbit
    # roots for the right set, before the independent left draw.
    m = masks(r,range(r))
    orbit = lambda t:min(t,(-t)%r)
    for d in (1,2):
        hits=0
        for right,w in m.items():
            cells = sorted(set(map(orbit,right)))
            def recall(roots):
                accepted={t for t in right if orbit(t) in roots}
                return sum(v for left,v in m.items() if accepted&left)
            hits+=w*max(recall(roots) for roots in combinations(cells,min(d,len(cells))))
        h=F(hits,sum(m.values())**2)
        assert h <= F(4,r)*(2*d+F(6,r))
        print('compiled',r,'d',d,'best point hit',h)


def prime(n):
    return n>1 and all(n%i for i in range(2,isqrt(n)+1))


# Source: ../prime-field-ic-resumption-20261213/track3.log
CURVES=[(1279,3,8,1291),(2017,3,2,2027),(3329,3,17,3407)]


def abscissas(p,a,b,r):
    assert prime(p) and prime(r) and (4*a**3+27*b*b)%p and a*b%p and r!=p
    roots={i*i%p:i for i in range(p)}
    pts=[(x,roots[v]) for x in range(p) if (v:=(x**3+a*x+b)%p) in roots]
    assert 1+sum(1 if y==0 else 2 for x,y in pts)==r
    x,y=pts[0]
    X,Y=x,y
    xs=[None]
    for j in range(1,r):
        xs.append(X)
        if X==x and (Y+y)%p==0:
            assert j==r-1
            break
        slope=((Y-y)*pow(X-x,-1,p) if X!=x else (3*x*x+a)*pow(2*y,-1,p))%p
        X=(slope*slope-X-x)%p
        Y=(slope*(x-X)-y)%p
    else:
        raise AssertionError('order mismatch')
    assert sorted(xs[1:])==sorted([v for v,y in pts]*2)
    return xs


def panels(curve):
    p,a,b,r=curve
    xs=abscissas(*curve)
    for width in (p//16,p//4):
        for name,test in [('interval',lambda x:x<width),('square',lambda x:x*x%p<width)]:
            U=[i for i,x in enumerate(xs) if x is not None and test(x)]
            u=len(U)
            assert 2*u<r
            control=range(u)
            assert energy(r,control)==(2*u**3+u)//3
            # Difference counts and energy identity, exclude shift 0 for the maximum.
            overlaps = Counter((i-j)%r for i in U for j in U)
            assert energy(r,U)==sum(x*x for x in overlaps.values())
            del overlaps[0]
            print('panel',p,name,width,'u',u,'max shift',max(overlaps.values()),
                  'E*r/u^4',round(energy(r,U)*r/u**4,5),
                  'planted',round(energy(r,control)*r/u**4,5))


if __name__=='__main__':
    for r in (5,7,11):
        compiled(r)
        for U in (tuple(range(r)),tuple(range((r+1)//2)),(0,1,3)):
            exact(r,U)
    for curve in CURVES[:2]:
        panels(curve)
