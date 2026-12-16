"""Held-out compressed curve words. No private labels or index recovery."""
from pathlib import Path
from collections import Counter,defaultdict
from itertools import product
from random import Random
from math import isqrt
import sys
from incidence25 import digits,words,stream,measure
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g22'))
from incidence import Curve,rank,key


def prime(n):
    return n>=2 and all(n%k for k in range(2,isqrt(n)+1))


def nextprime(n):
    while not prime(n):
        n+=1
    return n


def fixture(start):
    p=nextprime(start)
    roots=Counter(x*x%p for x in range(p))
    for c in range(1,p):
        if (4*9**3+27*c*c)%p:
            r=1+sum(roots[(x**3+9*x+c)%p] for x in range(p))
            if r not in (p,p+1) and prime(r):
                print('fixture p a c r seed',p,9,c,r,2500000+p)
                return Curve(p,9,c,r)
    raise AssertionError('missing fixture')


def run(E):
    r=E.r
    rng=Random(2500000+E.p)
    K,D,P=4,3,nextprime(2*E.p+1)
    w=(P+r-1)//r
    S=digits(3,D)
    linear=list(range(-(len(S)//2),len(S)//2+1))
    assert len(S)==len(linear)
    keys=[key(E,x) for x in E.points]
    assert max(keys)<P and len(set(keys))==r
    print('K D P w H',K,D,P,w,len(S))
    print('id q law anchors words unique rows anchor_controls points_controls rankA gA rankB gB rankW gW rankP gP')
    total=defaultdict(Counter)
    for build in range(12):
        seeds=[(rng.randrange(1,P),rng.randrange(P)) for i in range(K)]
        anchors=[(i,x) for i,(a,b) in enumerate(seeds) for x,k in enumerate(keys)
                 if (a*k+b)%P<w]
        tags=rng.sample(range(1,r),3)
        scales=rng.sample(range(1,r),K)
        for law,Tbl in (('common',[linear]*K),('radix',[S]*K),
                        ('oriented',[[j*a%r for j in linear] for a in scales])):
            W=words(anchors,Tbl,r)
            assert all(E.plus(E.points[x],E.points[s%r])==E.points[y] for i,p,x,s,y in W)
            size=len({z[-1] for z in W})
            for q in (2,3):
                T=tags[:q]
                R=list(stream(W,T,r))
                for (i,j,k),t,sign in R:
                    A,B,C=(E.points[W[h][-1]] for h in (i,j,k))
                    assert E.plus(E.plus(A,B),C)==E.points[sign*T[t]%r]
                def controls(fn):
                    return len({(tuple(sorted(fn(W[k]) for k in J)),t,sign) for J,t,sign in R})
                ac,pc=controls(lambda x:x[0]),controls(lambda x:x[-1])
                z=measure(W,R,q,r,rank if build==0 and len(R)<2000 else None)
                assert z[-1][1]<=1 and len(R)>=max(ac,pc)
                print(build,q,law,len(anchors),len(W),size,len(R),ac,pc,
                      *(a for pair in z for a in pair))
                total[q,law].update(n=1,words=len(W),unique=size,rows=len(R),ac=ac,pc=pc,
                                    A=z[0][1],B=z[1][1],W=z[2][1],P=z[3][1],
                                    blank=int(not R),inv=size-z[-1][0])
        E.plus.cache_clear()
    print('sum p q law builds words unique rows anchor_controls point_controls gA gB gW gP blanks invisible')
    for k,v in sorted(total.items()):
        print('sum',E.p,*k,*(v[f] for f in ('n','words','unique','rows','ac','pc',
                                             'A','B','W','P','blank','inv')))


if __name__=='__main__':
    run(fixture(631))
    run(fixture(857))
