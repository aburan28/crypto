"""Exact control, row and shift sumset counts. No independent-row model."""
from fractions import Fraction as Q
from itertools import product
from collections import Counter,defaultdict
from math import prod,comb
from incidence25 import digits


def affine():
    r,w,m=7,3,3
    shifts=(0,1)
    T=(1,2,3)
    f=Counter(sum(x)%r for x in product(shifts,repeat=m))
    pop=Counter(tuple(i for i in range(r) if (a*i+b)%r<w)
                for a in range(1,r) for b in range(r))
    triples=Counter(tuple((a*i+b)%r<w for i in (0,1,2))
                    for a in range(1,r) for b in range(r))
    triple=Q(triples[True,True,True],r*(r-1))
    assert triple<Q(w,r)**3
    b=17
    high=Q(sum(all((a*i+c)%b<w for i in (0,1,2))
               for a in range(1,b) for c in range(b)),b*(b-1))
    assert high>Q(w,b)**3
    print('arithmetic triple ratios at 7 and 17',triple/Q(w,r)**3,high/Q(w,b)**3)
    stats=Counter()
    for z in product(pop,repeat=m):
        n=prod(pop[x] for x in z)
        counts=Counter(sum(v)%r for v in product(*z))
        c=sum(val for u,val in counts.items() for t in T if (t-u)%r in f)
        k=sum(val*f[(t-u)%r] for u,val in counts.items() for t in T)
        stats[c,k]+=n
    total=sum(stats.values())
    assert total==(r*(r-1))**m
    print('three full-domain affine pools seeds masks',total,len(pop)**m)
    for j,weight in enumerate(({x:1 for x in f},f)):
        ex=Q(sum(pair[j]*a for pair,a in stats.items()),total)
        second=Q(sum(pair[j]**2*a for pair,a in stats.items()),total)
        assert ex==Q(len(T)*sum(weight.values())*w**m,r)
        # Recount using only paired raw tuples and the actual two-input law.
        bins=defaultdict(int)
        for x in product(range(r),repeat=m):
            v=sum(weight.get((t-sum(x))%r,0) for t in T)
            if v:
                bins[x]=v
        pairs=Counter()
        for x,s in bins.items():
            for y,t in bins.items():
                pairs[sum(i==k for i,k in zip(x,y))]+=s*t
        calc=sum(b*Q(w,r)**a*Q(w*(w-1),r*(r-1))**(m-a) for a,b in pairs.items())
        assert second==calc
        print(('controls','words')[j],ex,second)


def directions():
    r,H=31,2
    size=H**3
    hist=Counter()
    disjoint=0
    for a,b,c in product(range(1,r),repeat=3):
        n=len({(i*a+j*b+k*c)%r for i,j,k in product(range(H),repeat=3)})
        hist[n]+=1
        disjoint+=int(a not in (b,r-b))
    loss=Q(sum((size-k)*v for k,v in hist.items()),sum(hist.values()))
    assert loss<=Q(comb(size,2),r-1)
    print('orientations sumset histogram mean loss distinct_first_steps',sorted(hist.items()),loss,disjoint)


def sumsets():
    for m,D in ((3,3),(3,6),(3,14),(4,4),(5,3)):
        S=digits(m,D)
        A={0}
        for j in range(m):
            A={a+x for x in S for a in A}
        assert set(range(1-D**m,D**m))<=A
        print('m D H common radix required',m,D,len(S),m*(len(S)-1)+1,len(A),2*D**m-1)


if __name__=='__main__':
    affine()
    directions()
    sumsets()
