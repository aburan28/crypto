"""Two held-out public cyclic groups with matched tags and four layouts."""
from math import isqrt
from collections import Counter, defaultdict
from random import Random
from pathlib import Path
import sys
from support24 import rows,stats,lower
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g22'))
from incidence import Curve,key,rank


def prime(n):
    return n>1 and all(n%j for j in range(2,isqrt(n)+1))


def nextprime(n):
    while not prime(n):
        n+=1
    return n


def fixture(start):
    p=nextprime(start)
    squares=Counter(i*i%p for i in range(p))
    for c in range(1,p):
        if (4*7**3+27*c*c)%p==0:
            continue
        r=1+sum(squares[(x**3+7*x+c)%p] for x in range(p))
        if r not in (p,p+1) and prime(r):
            print('fixture p a c r seed',p,7,c,r,2400000+p)
            return Curve(p,7,c,r)
    raise AssertionError('fixture missing')


def one(E):
    r=E.r
    rng=Random(2400000+E.p)
    P=nextprime(2*E.p+1)
    centered=[(i-(r-1)//2)%r for i in range(r)]
    idx=sorted(range(r),key=lambda i:(i%3,i))
    inverse=[0]*r
    for k,u in zip(idx,[a for i in range(1,(r+1)//2) for a in (i,r-i)]+[0],strict=True):
        inverse[k]=u
    shuffled=list(range(r))
    rng.shuffle(shuffled)
    def words(image):
        assert sorted(image)==list(range(r))
        z=[0]*r
        for i,x in enumerate(image):
            z[x]=i
        return z
    models={'center':words(centered),'paired':words(inverse),'shuffle':words(shuffled),
            'compressed':[key(E,x) for x in E.points]}
    assert all(len(set(v))==r for v in models.values())
    print('model max_bucket_population',[(k,max(Counter(x%3 for x in v).values())) for k,v in models.items()])
    print('build targets q layout n k rank neutral projection lower_if_finite upper_or_zero')
    allstats=defaultdict(Counter)
    for build in range(12):
        seeds={h:[(rng.randrange(1,h),rng.randrange(h)) for _ in range(3)] for h in (r,P)}
        tags={'uniform':rng.sample(range(1,r),3),
              'near':[(3*j)%r for j in rng.sample([j for j in range(-(r//16),r//16+1) if j],3)]}
        for law,code in models.items():
            h=P if law=='compressed' else r
            coeff=seeds[h]
            w=isqrt(15*h*h//r)+1
            points=[]
            colors=[]
            for i,c in enumerate(code):
                a,b=coeff[c%3]
                if (a*c+b)%h<w:
                    points.append(i)
                    colors.append(c%3)
            n=len(points)
            for kind,targets in tags.items():
                for q in (2,3):
                    T=targets[:q]
                    assert len(set(T))==q and all(T)
                    M,H=rows(points,colors,T,r)
                    for row,tag in zip(M,H):
                        R=None
                        for i,d in enumerate(row):
                            if d:
                                R=E.plus(R,E.points[d*points[i]%r])
                        assert R==E.points[T[tag.index(1)]]
                    h0,g,up=stats(M,H,n,q,r)
                    if build==0 and kind=='near':
                        assert h0==rank(M,r)
                        assert h0+g==rank([a+b for a,b in zip(M,H)],r)
                    low=lower(T,r)
                    assert g<=1 and (not g or low<=up)
                    print(build,kind,q,law,n,len(M),h0,len(M)-h0-g,g,low,up)
                    s=allstats[kind,q,law]
                    s.update(builds=1,n=n,rows=len(M),hit=g,neutral=int(len(M)>h0+g),
                             low=low*g,up=up)
        E.plus.cache_clear()
    print('total p kind q layout builds n rows projections with_neutral low_sum upper_sum')
    for k,z in sorted(allstats.items()):
        print('sum',E.p,*k,*(z[j] for j in ('builds','n','rows','hit','neutral','low','up')))


if __name__=='__main__':
    one(fixture(1103))
    one(fixture(1453))
