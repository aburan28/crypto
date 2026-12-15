"""Matched public toy incidence with four fixed balanced code assignments."""
from collections import Counter,defaultdict
from math import isqrt
from pathlib import Path
from random import Random
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g22'))
from incidence import Curve, key, hashed, FIXED, CHAIN, toy_table, dimensions, rank
from panel22 import modular_rank


def encodings(E,K,rng):
    c=[key(E,x) for x in E.points]
    h=Counter(x%K for x in c)
    assert max(h.values())<=2*E.p//K+1
    order=sorted(range(E.r),key=lambda i:(c[i]%K,c[i]))
    perm=list(range(E.r))
    rng.shuffle(perm)
    # In the interval layout each bucket has a consecutive run of group
    # indices. The paired layout instead packs inverses together.
    interval,paired=[0]*E.r,[0]*E.r
    orbit=[u for i in range(1,(E.r+1)//2) for u in (i,E.r-i)]+[0]
    for i,x in enumerate(order):
        interval[x]=i
        paired[x]=orbit[i]
    for image in (interval,paired,perm):
        assert sorted(image)==list(range(E.r))
    print('bucket_count max_size paired_inverse_coincidences',len(h),max(h.values()),
          sum(c[order[i]]%K==c[order[i+1]]%K for i in range(0,E.r-1,2)))
    return {'code':list(range(E.r)),'interval':interval,'paired':paired,'shuffle':perm}


def panel(params,seed):
    E=Curve(*params)
    r,K,P=E.r,256,8209
    rng=Random(seed)
    layouts=encodings(E,K,rng)
    builds=12
    print('p r seed K P builds',E.p,r,seed,K,P,builds)
    print('id family rate layout n covered_anchor_sums rows rank ann evaldim g isolated invisible')
    totals=defaultdict(Counter)
    for j in range(builds):
        table=[(rng.randrange(1,P),rng.randrange(P)) for _ in range(K)]
        tags=[rng.randrange(1,r) for _ in range(3)]
        assert len(set(tags))==3
        for name,family,q in (('fixed',FIXED,3),('chain',CHAIN,2)):
            for rate in (1,4,9):
                w=isqrt((rate*P*P-1)//(4*len(family)*r))+1
                pts,colors=hashed(E,table,P,w)
                for law,image in layouts.items():
                    points=[image[i] for i in pts]
                    n=len(pts)
                    covered=len({(tags[0]-2*x-3*y)%r for i,x in enumerate(points)
                                for h,y in enumerate(points) if colors[i]!=colors[h]})
                    b=toy_table(points,colors,r,tags[:q],family,E)
                    z=dimensions(b,n,r,modular_rank)
                    if j==0 and rate==1:
                        assert z==dimensions(b,n,r,rank)
                    assert z['net']<=1
                    print(j,name,rate,law,n,covered,*(z[k] for k in
                          ('rows','rank','ann','evaldim','net','isolated','invisible')))
                    box=totals[name,rate,law]
                    box.update(n=n,covered=covered,rows=z['rows'],net=z['net'],
                               full=int(z['rank']==n),invisible=z['invisible'],
                               isolated=z['isolated'],fail=1-z['net'])
        E.plus.cache_clear()
    print('totals p family rate layout n anchor_fraction rows net full invisible isolated fail')
    for fields,b in sorted(totals.items()):
        print('sum',E.p,*fields,b['n'],f"{b['covered']/(builds*r):.5f}",
              *(b[k] for k in ('rows','net','full','invisible','isolated','fail')))


def prime(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))


def held_out(start):
    p=start
    while not prime(p):
        p+=1
    roots=Counter(y*y%p for y in range(p))
    for b in range(1,p):
        if (4*5**3+27*b*b)%p:
            r=1+sum(roots[(x**3+5*x+b)%p] for x in range(p))
            if r not in (p,p+1) and prime(r):
                print('fresh p a b r',p,5,b,r)
                panel((p,5,b,r),2300000+p)
                return
    raise AssertionError('no fixture')


if __name__=='__main__':
    assert prime(8209)
    panel((3329,3,17,3407),2303329)
    panel((2017,3,2,2027),2302017)
    held_out(2617)
    held_out(2833)
