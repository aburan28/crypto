"""Price direct coordinate buckets via exact pair counts over the entire group."""
from collections import Counter
from fractions import Fraction as F
from math import isqrt
from itertools import product
from conditioning import CURVES, abscissas


def stats(tags):
    r=len(tags)
    hist=Counter(tags)
    beta=F(sum(x*x for x in hist.values()),r*r)
    matches=[0]*r
    groups={}
    for i,t in enumerate(tags):
        groups.setdefault(t,[]).append(i)
    for group in groups.values():
        for i,j in product(group,repeat=2):
            matches[(i-j)%r]+=1
    assert sum(matches)==beta*r*r and matches[0]==r
    return beta,matches


def exact(r,w,n=2):
    tags=[i//w for i in range(r)]
    beta,m=stats(tags)
    shifts={1,2}
    cost=hits=raw=0
    for x in product(range(r),repeat=2*n):
        accepted=[(a-b)%r for a in x[:n] for b in x[n:] if tags[a]==tags[b]]
        cost+=len(accepted)
        hits+=int(any(v in shifts for v in accepted))
        raw+=sum(v in shifts for v in accepted)
    assert cost==r**(2*n)*n*n*beta
    assert raw==r**(2*n-2)*n*n*sum(m[v] for v in shifts)
    assert hits<=raw
    print('exhaustive',r,'w',w,'comparisons',F(cost,r**(2*n)),'mean',F(raw,r**(2*n)),'hit',F(hits,r**(2*n)))


def panel(curve):
    p,_,_,r=curve
    xs=abscissas(*curve)
    n=round(r**(1/3))
    t=n//2
    for w in (n,isqrt(r),r//8):
        for name,vals in [('x',xs),('square',[None if x is None else x*x%p for x in xs]),
                          ('index oracle',list(range(r)))]:
            tags=[None if x is None else x//w for x in vals]
            beta,m=stats(tags)
            top=sum(sorted(m[1:],reverse=True)[:t])
            if name=='x':
                # Multiplication by any nonzero scalar reindexes both points and shifts.
                for a in (2,17,r//3):
                    changed=[tags[i*a%r] for i in range(r)]
                    b,ma=stats(changed)
                    assert b==beta and ma==[m[i*a%r] for i in range(r)]
            if name=='index oracle':
                assert min(m[1:t+1]) >= r//w*(w-t)
            W=2*n+t+n*n*beta
            h_upper=min(F(1),F(n*n*top,r*r))
            print('p',p,'width',w,name,'beta',round(float(beta),6),
                  'mean top',t,'shift recall',round(top/(t*r),6),
                  'work/h floor',round(float(W/h_upper),3))


if __name__=='__main__':
    for r,w in ((5,2),(7,3),(11,4)):
        exact(r,w)
    for curve in CURVES[:2]:
        panel(curve)
