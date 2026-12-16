"""Exact affine-seed population and deterministic exceptional tag checks."""
from collections import Counter
from itertools import combinations, product
from fractions import Fraction
from math import prod
from pathlib import Path
import sys
from support24 import rows
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g22'))
from incidence import rank


def evaluate(r,T,mask):
    codes=[i for i in range(r) if mask>>i&1]
    vals=[(i-(r-1)//2)%r for i in codes]
    M,H=rows(vals,[i%3 for i in codes],T,r)
    k=rank(M,r)
    g=rank([a+b for a,b in zip(M,H)],r)-k
    assert g<=1
    return g,len(M)-k-g


def exact():
    r,w=13,9
    dist=[]
    for i in range(3):
        dist.append(Counter(sum(1<<x for x in range(i,r,3) if (a*x+b)%r<w)
                           for a in range(1,r) for b in range(r)))
    for T in ((3,6),(r-3,3,6)):
        weights=Counter()
        for choices in product(*[tuple(h.items()) for h in dist]):
            mask=sum(x for x,n in choices)
            count=prod(n for x,n in choices)
            g,neutral=evaluate(r,T,mask)
            weights[g,bool(neutral)]+=count
        total=sum(weights.values())
        assert total==(r*(r-1))**3
        assert evaluate(r,T,(1<<r)-1)[0]==1
        print('order thirteen q masks seeds projection neutral counts probability',
              len(T),prod(map(len,dist)),total,sorted(weights.items()),
              Fraction(sum(n for (g,h),n in weights.items() if g),total))


def endpoints():
    r=101
    s=(r-3)//2
    low=[3*(i-s)%r for i in range(r//24+1)]
    high=[-x%r for x in low]
    for q in (2,3):
        Tset=list(combinations(low,2))
        if q==3:
            Tset=[z+(t,) for z,t in product(Tset,high)]
        results=[evaluate(r,T,(1<<r)-1) for T in Tset]
        assert all(g==0 for g,_ in results)
        print('order 101 full list excluded q tuples with_neutral',q,len(Tset),
              sum(k>0 for _,k in results))


if __name__=='__main__':
    exact()
    endpoints()
