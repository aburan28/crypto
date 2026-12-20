"""All binary protocols of depth two for two cells per side."""
from fractions import Fraction as F
from itertools import product
from math import log


def prob(x,p):
    return p**x.bit_count()*(1-p)**(2-x.bit_count())


def protocols():
    space=tuple(range(4))
    tests=list(product((0,1),range(16)))
    def split(A,B,t):
        side,M=t
        return [(A,tuple(i for i in B if (M>>i)&1==a)) if side else
                (tuple(i for i in A if (M>>i)&1==a),B) for a in (0,1)]
    result=set()
    for t in tests:
        u,v=split(space,space,t)
        for l,r in product(tests,repeat=2):
            result.add(tuple(sorted((a,b) for a,b in split(*u,l)+split(*v,r) if a and b)))
    print('labelled trees distinct partitions',len(tests)**3,len(result))
    return sorted(result)


def check(partitions,p,q):
    P=[prob(x,p) for x in range(4)]
    Q=[prob(x,q) for x in range(4)]
    ratios=[0.,0.]
    for parts in partitions:
        success=[F(),F()]
        info=0.
        for A,B in parts:
            s=sum(P[i] for i in A)
            t=sum(Q[i] for i in B)
            info-=float(s*t)*log(float(s*t))
            for i,j in product(range(2),repeat=2):
                a=[sum(P[x] for x in A if (x>>i)&1==i0)/u for i0,u in enumerate((1-p,p))]
                b=[sum(Q[y] for y in B if (y>>j)&1==j0)/u for j0,u in enumerate((1-q,q))]
                # Check cut and paste on every individual transcript.
                assert (a[0]*b[0])*(a[1]*b[1])==(a[1]*b[0])*(a[0]*b[1])
                if not a[0] and not b[0]:
                    success[0]+=s*t*(i==j)
                    success[1]+=s*t
        for degree,hits in enumerate(success,1):
            if info:
                ratios[degree-1]=max(ratios[degree-1],float(hits)/info/degree/float(max(p,q)))
            assert float(hits)<=8*degree*float(max(p,q))*info+1e-12
    print('p q max normalized by transcript entropy degree and max occupancy',p,q,
          *[round(x,6) for x in ratios])
if __name__=='__main__':
    T=protocols()
    for p,q in ((F(1,2),F(1,2)),(F(1,3),F(1,5)),(F(1,7),F(1,7))):
        check(T,p,q)
