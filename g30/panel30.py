"""Predeclared public curve comparisons. Explicit small sum tables as oracles."""
from collections import Counter,defaultdict
from itertools import product
from math import isqrt
from pathlib import Path
from random import Random
from linear30 import Stream
import sys

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'cycle2'))
from network import Curve


def prime(n):
    return n>1 and all(n%i for i in range(2,isqrt(n)+1))


def nextprime(n):
    while not prime(n):
        n+=1
    return n


def fixture(start):
    p=nextprime(start)
    roots=Counter(y*y%p for y in range(p))
    for c in range(1,p):
        if (4*23**3+27*c*c)%p:
            r=1+sum(roots[(x**3+23*x+c)%p] for x in range(p))
            if prime(r) and r not in (p,p+1):
                print('fixture p a c r seed',p,23,c,r,3000000+p,flush=True)
                return Curve(p,23,c,r)
    raise AssertionError


def key(E,x):
    return 2*E.p if x is None else 2*x[0]+x[1]%2


def draw(E,P,code,rng,width):
    a,b=rng.randrange(1,P),rng.randrange(P)
    inv=pow(a,-1,P)
    for j in range(width):
        x=(j-b)*inv%P
        if x in code:
            y=code[x]
            assert x==key(E,y) and (a*x+b)%P==j
            yield y,j,a,b


def panel(E,rng,k,mu2):
    r=E.r
    P=nextprime(2*E.p+1)
    code={key(E,x):x for x in E.points}
    assert len(code)==r
    width=1
    while 2*(r*width)**k<mu2*r*P**k:
        width+=1
    A=[]
    pools=[]
    for _ in range(k):
        start=len(A)
        A.extend(draw(E,P,code,rng,width))
        pools.append(range(start,len(A)))
    table=defaultdict(list)
    for I in product(*pools):
        y=None
        word=0
        for i in I:
            y=E.plus(y,A[i][0])
            word=(word<<(width-1).bit_length())+A[i][1]
        table[y].append((word,I))
    assert all(v==sorted(v) for v in table.values())
    T=rng.sample(E.points[1:],3)
    def fresh():
        return next(draw(E,P,code,rng,1),())
    for law in 'UW':
        l=2 if law=='U' else 1
        m=k+l
        common=A.copy()
        if l==2:
            refs=[fresh() for _ in range(r.bit_length())]
            C=next(x for x in refs if x)
            common.append(C)
        n=len(common)
        L=(4*n*P**l+r**l-1)//r**l
        raw_draws=[tuple(fresh() for _ in range(l)) for _ in range(L)]
        def target(i,s):
            return T[i] if s==1 else E.neg(T[i])
        def patterns(ends,q):
            tags=[(i,s) for i in range(q) for s in ((1,-1) if q==2 else (1,))]
            if l==2:
                params=[(1,(1,0),0,1,True),(1,(0,1),0,1,True)]
                params.extend((1,(1,1),i,s,False) for i,s in tags)
            else:
                params=[(m+1,(m+1,),i,s,False) for i,s in tags]
                params.append((m,(2*m,),0,1,False))
            for a,coeff,i,s,ref in params:
                v=target(i,s)
                for j,w in enumerate(coeff):
                    if w:
                        v=E.plus(v,E.neg(E.mult(ends[j][0],w)))
                if ref:
                    v=E.plus(v,E.neg(C[0]))
                residual=E.mult(v,pow(a,-1,r))
                yield residual,coeff,a,i,s,ref
        for q in (2,3):
            first=Stream(n,q,r,k,True)
            full=Stream(n,q,r,k,False)
            if l==2:
                first.limit-=1
                full.limit-=1
            picked={}
            c=Counter()
            for j,ends in enumerate(raw_draws):
                if not all(ends):
                    c['blank']+=1
                else:
                    one=[]
                    every=[]
                    for v,coeff,a,i,s,ref in patterns(ends,q):
                        cell=table.get(v,[])
                        c['queries']+=1
                        c['empty']+=not cell
                        c['multi']+=len(cell)>1
                        if cell:
                            # Emulate zero-first prefix decisions over the image bits.
                            lo=0
                            for bit in reversed(range(k*(width-1).bit_length())):
                                if not any(lo<=w<lo+(1<<bit) for w,_ in cell):
                                    lo+=1<<bit
                            assert lo==cell[0][0]
                        for pos,(_,I) in enumerate(cell):
                            ids=I+(len(A),) if ref else I
                            points=[common[h][0] for h in ids]
                            points.extend(x[0] for x,y in zip(ends,coeff) if y)
                            assert len(points)==m
                            if len(set(points))<m:
                                c['reject']+=1
                                c['first_reject']+=pos==0
                                continue
                            row=(ids,a,coeff,i,s)
                            every.append(row)
                            if not pos:
                                one.append(row)
                    c['selected']+=len(one)
                    c['available']+=len(every)
                    picked[j]=one
                    first.insert(one,j,l)
                    full.insert(every,j,l)
                if j==L//16-1:
                    early=first.flush()
                    early_all=full.flush()
            sampled=first.flush()
            population=full.flush()
            assert sampled[0]<=population[0] and early[1]<=sampled[1]<=population[1]
            assert early[0]<=early_all[0] and early[1]<=early_all[1]<=population[1]
            cert=first.certificate or {}
            assert bool(cert)==bool(sampled[1])
            occurrences=Counter()
            phys=Counter()
            tags=Counter()
            for (j,h),val in cert.items():
                ids,a,coeff,i,s=picked[j][h]
                assert i<q and s in ((1,-1) if q==2 else (1,))
                assert all(z in pool for z,pool in zip(ids[:k],pools,strict=True))
                ends=raw_draws[j]
                vs=[(u,common[u],a) for u in ids]
                vs.extend(((j,t),u,w) for t,(u,w) in enumerate(zip(ends,coeff)) if w)
                assert len(vs)==len({x[1][0] for x in vs})==m
                assert sum(w for _,_,w in vs)==(m if l==2 else m*(m+1))
                out=None
                for index,(point,image,aa,bb),w in vs:
                    assert (aa*key(E,point)+bb)%P==image
                    assert image<(width if type(index)==int and index<len(A) else 1)
                    out=E.plus(out,E.mult(point,w))
                    occurrences[index]+=val*w
                    phys[point]+=val*w
                assert out==target(i,s)
                tags[i]+=s*val
            assert not any(x%r for x in occurrences.values())
            assert not any(x%r for x in phys.values())
            assert any(x%r for x in tags.values())==bool(cert)
            assert len(cert)<=(l+1)*(n+1)
            print(law,m,q,mu2,width,n,len(table),L,*(c[i] for i in FIELDS),
                  *early,*early_all,*sampled,*population,len(cert),flush=True)
        E.plus.cache_clear()


FIELDS='blank queries empty multi reject first_reject selected available'.split()
if __name__=='__main__':
    print('law m q twice_mu w common coverage L',*FIELDS,
          'early_rank early_g early_full_rank early_full_g selected_rank selected_g full_rank full_g support')
    for start in (4001,6007):
        E=fixture(start)
        rng=Random(3000000+E.p)
        for k in (2,3):
            for mu2 in (1,10):
                panel(E,rng,k,mu2)
