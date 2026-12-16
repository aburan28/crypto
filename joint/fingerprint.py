"""Independent check of the collision calculation for the joint verifier."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'cycle2'))
from network import Curve
from verifier import Joint


def panel(E,sizes,K):
    tags=list(product(range(K),repeat=E.r))
    r=E.r
    N=prod(sizes)*2**(len(sizes)-1)
    hits=z=mu=sq=rows=seen_extra=0
    rate=F(0)
    for flat in product(range(r),repeat=2*len(sizes)):
        seeds=[(E.points[u],E.points[v]) for u,v in zip(flat[::2],flat[1::2])]
        net=Joint(E,seeds,sizes)
        pairs=Counter()
        lookup={P:j for j,P in enumerate(E.points)}
        for addr in range(1<<net.B):
            if net.valid(addr):
                i=lookup[net.L.point(net.L.pack(addr))]
                j=lookup[net.R.point(net.R.pack(addr))]
                pairs[min(i,j),max(i,j)]+=1
        a=sum(v for (i,j),v in pairs.items() if i==j)
        mult=sum(v*v for (i,j),v in pairs.items() if i!=j)
        z+=a
        hits+=bool(a)
        sq+=mult
        rows+=1
        hist=Counter(sum(v for (i,j),v in pairs.items()
                         if i!=j and tag[i]==tag[j]) for tag in tags)
        assert sum(x*f for x,f in hist.items())*K==(N-a)*len(tags)
        assert sum((K*x-(N-a))**2*f for x,f in hist.items())==(K-1)*len(tags)*mult
        mu+=sum(x*f for x,f in hist.items())
        seen_extra+=sum(f for x,f in hist.items() if x)
        rate+=sum(F(a*f,a+x) for x,f in hist.items() if a+x)
    assert r*z==N*rows
    assert sq*r<=rows*(N*r+2*N*(N-1))
    samples=rows*len(tags)
    assert F(mu,samples)==F(N*(r-1),r*K)
    print('sizes',sizes,'K',K,'samples',samples,'false mean',F(mu,samples),
          'nonzero false',F(seen_extra,samples),'success single',round(float(rate/samples),6),
          'exact hit',F(hits,rows))


if __name__=='__main__':
    E=Curve(7,1,1,5)
    for sizes in [(2,2),(3,2)]:
        for K in (1,2,4):
            panel(E,sizes,K)
