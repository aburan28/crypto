"""Held-out small curves. Split queries compared with a complete oracle."""
from collections import Counter,defaultdict
from itertools import product
from random import Random
from pathlib import Path
import sys
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'g30'),str(root/'g32')]
from panel30 import Curve,key,draw,nextprime,prime
from linear30 import echelon
from sparse32 import randomized


def fixture(start):
    p=nextprime(start)
    roots=Counter(y*y%p for y in range(p))
    for c in range(1,p):
        if (4*37**3+27*c*c)%p:
            r=1+sum(roots[(x**3+37*x+c)%p] for x in range(p))
            if prime(r) and r not in (p,p+1):
                print('fixture p a c r seed',p,37,c,r,3300000+p,flush=True)
                return Curve(p,37,c,r)
    raise ValueError


def experiment(E,rng,m,h,twice):
    r=E.r
    P=nextprime(2*E.p+1)
    codes={key(E,x):x for x in E.points}
    l=h*(m-1)
    d=l-l//2
    w=1
    while 2*(r*w)**l<twice*r*P**l:
        w+=1

    def add(pts):
        v=None
        for x in pts:
            v=E.plus(v,x)
        return v

    def fresh():
        while True:
            item=next(draw(E,P,codes,rng,1),())
            if item:
                return item[0]

    pts=[]
    pools=[]
    for _ in range(l):
        first=len(pts)
        pts.extend(draw(E,P,codes,rng,w))
        pools.append(range(first,len(pts)))
    common={j:v[0] for j,v in enumerate(pts)}
    padding=[]
    while len(padding)<(h-1)*(m-3):
        z=fresh()
        if z not in [common[a] for a in padding]:
            padding.append(len(common))
            common[len(common)]=z
    n=len(common)
    C=add(common[j] for j in padding)
    T=rng.sample(E.points[1:],3)

    def total(I):
        return add(common[i] for i in I)

    def target(j,s):
        return T[j] if s==1 else E.neg(T[j])

    def bundle(b,j,x,I):
        e=(b,j)
        if h==1:
            return {},[[e,*I]]
        y,z=(e,I,0),(e,I,1)
        A,B=I[:m-1],I[m-1:]
        private={y:E.plus(T[0],E.neg(total(A))),z:E.plus(T[0],E.neg(total(B)))}
        return private,[[e,y,z,*padding],[y,*A],[z,*B]]

    table=defaultdict(list)
    for I in product(*pools):
        table[total(I)].append(I)
    outer=[(I,total(I)) for I in product(*pools[:-d])]
    inner=defaultdict(list)
    for I in product(*pools[-d:]):
        inner[total(I)].append(I)
    cut=(len(outer)+3)//4
    for q in (2,3):
        stats=Counter()
        tags=[(j,s) for j in range(q) for s in ((1,-1) if q==2 else (1,))]
        rows=[[],[],[]]
        records={}
        seen=set()
        cap=6*n
        for b in range(cap):
            a,s=rng.choice(tags)
            X=[fresh() for _ in range(m-1)]
            X.append(E.plus(target(a,s),E.neg(add(X))))
            assert add(X)==target(a,s)
            if len(set(X))!=m:
                stats['repeat']+=1
                continue
            records[b]=X,a,s
            options=[[],[],[]]
            for j,x in enumerate(X):
                u=E.plus(T[0],E.neg(x)) if h==1 else add((T[0],x,C))
                raw=table.get(u,[])
                seen.add(u)
                stats['tasks']+=1
                stats['hit']+=bool(raw)
                stats['multi']+=len(raw)>1
                stats['marked']+=any(len({I[v] for I in raw})<len(raw) for v in range(l))
                # Count occupied outer words through first raw match or exhaustion.
                split=[]
                cost=len(outer)
                for step,(I,v) in enumerate(outer,1):
                    cell=inner.get(E.plus(u,E.neg(v)),())
                    if cell and not split:
                        cost=step
                    split.extend(I+J for J in cell)
                assert split==raw
                stats['roots']+=cost
                stats['cheap_roots']+=min(cost,cut)
                stats['cheap_hit']+=bool(raw) and cost<=cut
                valid=[]
                for pos,I in enumerate(raw):
                    extra,support=bundle(b,j,x,I)
                    extra[b,j]=x
                    def val(v):
                        return common[v] if type(v)==int else extra[v]
                    assert all(len(ids)==m and add(map(val,ids))==T[0] for ids in support)
                    if all(len(set(map(val,ids)))==m for ids in support):
                        valid.append(I)
                    else:
                        stats['invalid']+=1
                        stats['badfirst']+=pos==0
                first=raw[:1] if raw and valid and raw[0]==valid[0] else []
                options[0].append(first if cost<=cut else [])
                options[1].append(first)
                options[2].append(valid)
            for mode,L in enumerate(options):
                if mode==2:
                    for j,A in enumerate(L):
                        for I in A[1:]:
                            diff=Counter(I)
                            diff.subtract(A[0])
                            rows[mode].append(({v:(3-2*h)*c%r for v,c in diff.items() if c},
                                               b,False,[(j,I,1),(j,A[0],-1)]))
                if all(L):
                    stats['complete'+str(mode)]+=1
                    v=Counter()
                    v[n+a]=s
                    for A in L:
                        for i in A[0]:
                            v[i]+=2*h-3
                        for i in padding:
                            v[i]-=1
                        v[n]+=2*h-3
                    rows[mode].append(({j:c%r for j,c in v.items() if c},
                                       b,True,[(j,A[0],-1) for j,A in enumerate(L)]))

        def verify(mode):
            R=rows[mode]
            A=np.zeros((len(R),n+q),dtype=np.int64)
            for out,(row,*_) in zip(A,R):
                for j,y in row.items():
                    out[j]=y
            (rank,g),chosen=echelon(A,r,n)
            if not g:
                return rank,g,0,0
            assert g==1
            basis=[R[i] for i in chosen]
            cols=[{a:y for a,y in col.items() if a<=n} for col,*_ in basis]
            sol,_=randomized(cols,[0]*n+[1],r,Random(33000000+r+q+n+mode),6)
            assert sol
            weights=Counter()
            for c,(_,b,main,terms) in zip(sol,basis,strict=True):
                if main:
                    weights[b,-1,()]+=c
                for j,I,sign in terms:
                    weights[b,j,I]+=sign*c
            literal=Counter()
            physical=Counter()
            tag=Counter()
            active=set()
            count=0

            def check(ids,coef,i,sign):
                nonlocal count
                count+=1
                assert len(ids)==len({points[v] for v in ids})==m
                assert add(points[v] for v in ids)==target(i,sign)
                for v in ids:
                    literal[v]+=coef
                    physical[points[v]]+=coef
                tag[i]+=coef*sign
            for (b,j,I),c in weights.items():
                if c%r==0:
                    continue
                X,i,sign=records[b]
                points=dict(common)
                points.update({(b,t):x for t,x in enumerate(X)})
                if j==-1:
                    check([(b,t) for t in range(m)],c,i,sign)
                else:
                    active.add((b,j))
                    for v,pool in zip(I,pools,strict=True):
                        assert v in pool
                        point,img,a,t=pts[v]
                        assert (a*key(E,point)+t)%P==img<w
                    joins,literal_rows=bundle(b,j,X[j],I)
                    points.update(joins)
                    for t,ids in enumerate(literal_rows):
                        check(ids,-c if t else c,0,1)
            assert not any(y%r for y in (*literal.values(),*physical.values()))
            assert tag[0]%r==1 and active
            return rank,g,len(active),count
        scores=[verify(i) for i in range(3)]
        assert scores[0][1]<=scores[1][1]<=scores[2][1]
        assert scores[0][0]<=scores[1][0]<=scores[2][0]
        print(m,h,q,twice,n,len(outer),sum(map(len,inner.values())),len(seen),cap,
              *(stats[k] for k in FIELDS),*(x for t in scores for x in t),flush=True)
        E.plus.cache_clear()


FIELDS='repeat tasks hit multi marked invalid badfirst roots cheap_roots cheap_hit complete0 complete1 complete2'.split()
if __name__=='__main__':
    print('m h q twice_mu n outer inner unique cap',*FIELDS,
          *(s+'_'+t for s in ('cheap','first','full') for t in ('rank','g','active','rows')))
    for start in (2309,2903):
        E=fixture(start)
        rng=Random(3300000+E.p)
        for m,h,twice in product((3,4),(1,2),(1,8)):
            experiment(E,rng,m,h,twice)
