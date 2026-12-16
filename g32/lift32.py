"""Compare literal F_r ranks and compressed formulas on all subfamilies."""
from itertools import product
from random import Random
from collections import Counter
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g30'))
from rank30 import rank
from linear30 import echelon
import numpy as np


def check(m,h,q):
    r=17
    T=[3,4,11]
    rng=Random(3200+m*100+h*10+q)
    pools=[]
    points={}
    for _ in range(h*(m-1)):
        w=6 if h==1 and m==3 else 4 if h==1 else 3 if m==3 else 2
        pool=[]
        for x in rng.sample(range(r),w):
            j=len(points)
            pool.append(j)
            points[j]=x
        pools.append(pool)
    pad=[]
    for x in range((m-3)*(h-1)):
        pad.append(len(points))
        points[pad[-1]]=x
    n=len(points)

    def val(I):
        return sum(points[i] for i in I)%r

    def choices(x):
        found=[]
        for I in product(*pools):
            if h==1:
                if (x+val(I))%r!=T[0]:
                    continue
                rows=[(x,)+tuple(points[i] for i in I)]
            else:
                a,b=I[:m-1],I[m-1:]
                y,z=(T[0]-val(a))%r,(T[0]-val(b))%r
                if (x+y+z+val(pad))%r!=T[0]:
                    continue
                rows=[(y,)+tuple(points[i] for i in a),(z,)+tuple(points[i] for i in b),
                      (x,y,z)+tuple(points[i] for i in pad)]
            if all(len(set(row))==m for row in rows):
                found.append(I)
            if len(found)==2:
                break
        return found
    lookup={x:choices(x) for x in range(r)}
    tags=[(i,s) for i in range(q) for s in ((1,-1) if q==2 else (1,))]
    groups=[]
    for j in range(7):
        i,s=tags[j%len(tags)]
        X=rng.sample(range(r),m-1)
        X.append((s*T[i]-sum(X))%r)
        while len(set(X))!=m or (j<4 and not all(lookup[x] for x in X)):
            X=rng.sample(range(r),m-1)
            X.append((s*T[i]-sum(X))%r)
        actual=[]
        reduced=[]
        ids=[(j,b) for b in range(m)]
        points.update(zip(ids,X))
        actual.append((ids,i,s))
        ids0=[]
        private=0
        for b,x in enumerate(X):
            L=lookup[x] if j!=5 or b else []
            if L:
                ids0.append(L[0])
                private+=1
            for z,I in enumerate(L):
                if h==1:
                    actual.append(([ids[b],*I],0,1))
                else:
                    center=[ids[b],*pad]
                    for side,chunk in enumerate((I[:m-1],I[m-1:])):
                        u=j,b,z,side
                        points[u]=(T[0]-val(chunk))%r
                        center.append(u)
                        actual.append(([u,*chunk],0,1))
                        private+=1
                    actual.append((center,0,1))
                if z:
                    d=Counter(I)
                    d.subtract(L[0])
                    reduced.append(d)
        if len(ids0)<m:
            private+=1
        else:
            v=Counter()
            v[n+i]=s
            for I in ids0:
                for a in I:
                    v[a]+=2*h-3
                for a in pad:
                    v[a]-=1
                v[n]+=2*h-3
            reduced.append(v)
        for I,i,s in actual:
            assert len(I)==len({points[u] for u in I})==m
            assert val(I)==s*T[i]%r
        groups.append((actual,reduced,private))
    wins=0
    for mask in range(1<<len(groups)):
        v=[g for j,g in enumerate(groups) if mask>>j&1]
        rows=[x for g in v for x in g[0]]
        cols={x:j for j,x in enumerate({u for I,_,_ in rows for u in I})}
        A=np.zeros((len(rows),len(cols)+q),dtype=np.int64)
        for z,(I,i,s) in zip(A,rows):
            z[[cols[u] for u in I]]=1
            z[len(cols)+i]=s%r
        (a,g),_=echelon(A,r,len(cols))
        reduced=[[x[i]%r for i in range(n+q)] for z in v for x in z[1]]
        private=sum(z[2] for z in v)
        assert a==private+rank([y[:n] for y in reduced],r)
        assert a+g==private+rank(reduced,r)
        assert g<=1
        wins+=g
    print('m h q masks projected',m,h,q,1<<len(groups),wins,flush=True)


if __name__=='__main__':
    for args in product((3,4),(1,2),(2,3)):
        check(*args)
