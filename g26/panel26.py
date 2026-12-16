"""Small public synthetic groups. All choices use points and visible words."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from random import Random
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g22'))
from incidence import Curve, key
from exchange26 import steps

D=2
K=6
S={a*D**j+e for a in range(-D,D+1) for j in range(3) for e in (-1,0,1)}
PISO=2147483647


def prime(n):
    return n>=2 and all(n%k for k in range(2,isqrt(n)+1))


def nextprime(n):
    while not prime(n):
        n+=1
    return n


def fixture(start):
    p=nextprime(start)
    roots=Counter(y*y%p for y in range(p))
    for c in range(1,p):
        if (4*11**3+27*c*c)%p:
            r=1+sum(roots[(x**3+11*x+c)%p] for x in range(p))
            if r not in (p,p+1) and prime(r):
                print('fixture p a c r seed',p,11,c,r,2600000+p)
                return Curve(p,11,c,r)
    raise AssertionError


def experiment(E,rng,build):
    r=E.r
    P=nextprime(2*E.p+1)
    w=(22*P+r-1)//r
    assert (K*w)**3*60<PISO
    G=E.points[1]
    offset={s:E.mult(G,s%r) for s in range(-20,21)}
    bad={offset[x-y] for x in S for y in S}
    decoded={key(E,x):x for x in E.points}
    seeds=[(rng.randrange(1,P),rng.randrange(P)) for i in range(K)]
    bucket=[{} for _ in range(K)]
    A=[]
    codes=[]
    for i,(a,b) in enumerate(seeds):
        for value in range(w):
            code=(value-b)*pow(a,-1,P)%P
            if code in decoded:
                x=decoded[code]
                bucket[i][x]=len(A)
                A.append((i,x))
                codes.append(i*w+value)
        assert set(bucket[i])=={x for x in E.points if (key(E,x)*a+b)%P<w}
    n=len(A)
    T=rng.sample(E.points[1:],3)
    def sub(x,y):
        return E.plus(x,E.neg(y))
    def sep(I):
        return all(sub(A[i][1],A[j][1]) not in bad for i,j in combinations(I,2))
    def pack(I):
        x=0
        for i in I:
            x=x*K*w+codes[i]
        return x
    refs=defaultdict(list)
    controls=[]
    # Enumerate a decision oracle for small fixtures. No log table for sums.
    residuals=[(i,sign,d,sub(t if sign>0 else E.neg(t),offset[d]))
               for i,t in enumerate(T) for sign in ([1,-1] if i<2 else [1])
               for d in range(-7,8)]
    for a,b,c in combinations(range(K),3):
        for x,y in product(bucket[a],bucket[b]):
            v=E.plus(x,y)
            for t,sign,d,goal in residuals:
                z=sub(goal,v)
                if z in bucket[c]:
                    I=(bucket[a][x],bucket[b][y],bucket[c][z])
                    controls.append((I,t,sign,d,sep(I)))
                    if (t,sign,d)==(0,1,0):
                        for i in I:
                            refs[i].append(I)
    def isolate(words,H):
        assert H>=len(words) and 8*H<PISO
        a,b=rng.randrange(PISO),rng.randrange(PISO)
        hit=np.flatnonzero((words*a+b)%PISO<PISO//(2*H))
        return int(hit[0]) if len(hit) else None

    def lift(expr,rows,exchange=False):
        out=Counter()
        def reference(i):
            if i in found:
                return found[i]
            opts=refs[i]
            # One merged reference population per anchor in these small panels.
            words=np.array([pack(I) for I in opts],dtype=np.int64)
            for _ in range(80):
                metrics['ref_tries']+=1
                k=isolate(words,max(1,len(opts)))
                if k is not None and sep(opts[k]):
                    I=opts[k]
                    found[i]=(i,)+tuple(j for j in I if j!=i)
                    return found[i]
            return None
        def add(I,x,y,v):
            for h,f in [((x,y,-x-y),1),((x+y,0,-x-y),-1),
                        ((0,y,-y),-1),((y,0,-y),1)]:
                out[I,h,0,1]+=v*f
        for coef,(I,s,t,sig) in zip(expr,rows,strict=True):
            v=int(coef)
            if not v:
                continue
            out[I,s,t,sig]+=v
            for i,d in zip(I,s,strict=True):
                if d in (0,1):
                    continue
                if exchange:
                    # Use the very same sampled incident anchors.
                    k=I.index(i)
                    for h,f in steps(sum(s),d).items():
                        u=h[-k:]+h[:-k] if k else h
                        out[I,u,t,sig]-=v*f
                    continue
                J=reference(i)
                if J is None:
                    return False
                assert abs(d)<=5
                # Subtract h(d)-d*h(1) using consecutive small shifts.
                for u in range(1,abs(d)):
                    add(J,u,1,v if d>0 else -v)
                if d<0:
                    add(J,-d,d,-v)
        point=Counter()
        unmerged=Counter()
        tag=Counter()
        for (I,s,t,sig),v in out.items():
            if v%r==0:
                continue
            assert len({A[i][0] for i in I})==3 and set(s)<=S
            physical=[E.plus(A[i][1],offset[d]) for i,d in zip(I,s,strict=True)]
            assert len(set(physical))==3
            assert E.plus(E.plus(*physical[:2]),physical[2])==(T[t] if sig==1 else E.neg(T[t]))
            for i,d,x in zip(I,s,physical,strict=True):
                pool,p=A[i]
                a,b=seeds[pool]
                assert (a*key(E,p)+b)%P<w
                unmerged[i,d]+=v
                point[x]+=v
            tag[t]+=sig*v
            metrics['exchange_rows' if exchange else 'lift_rows']+=1
        assert all(x%r==0 for x in [*point.values(),*unmerged.values()])
        assert [tag[j]%r for j in range(q)]==projection and any(projection)
        return True

    for q in (2,3):
        raw=[c for c in controls if c[1]<q and (q==2 or c[2]>0)]
        words=np.array([(pack(I)*4+(2*t+(sig<0) if q==2 else t))*15+d+7
                        for I,t,sig,d,_ in raw],dtype=np.int64)
        assert len(set(words))==len(raw)
        metrics=Counter(n=n,raw=len(raw),separated=sum(c[-1] for c in raw))
        found={}
        pivots={}
        basis=[]
        projection=None
        for _ in range(12*n):
            metrics['attempts']+=1
            k=isolate(words,max(1,len(raw)))
            if k is None:
                metrics['empty']+=1
                continue
            I,t,sig,d,ok=raw[k]
            if not ok:
                metrics['reject']+=1
                continue
            x,y,z=[(-1 if d<0 else 1)*(abs(d)&(1<<i)) for i in range(3)]
            for s in ((x,y,z),(x-1,y+1,z),(x-1,y,z+1)):
                metrics['submitted']+=1
                row=(I,s,t,sig)
                u=np.zeros(4*n+q+1,dtype=np.int64)
                for i,shift in zip(I,s,strict=True):
                    u[i]=1
                    u[n+i]=shift%r
                u[2*n+t]=sig%r
                u[2*n+q+len(basis)]=1
                for j,v in pivots.items():
                    if u[j]:
                        u=(u-u[j]*v)%r
                nz=np.flatnonzero(u[:2*n])
                if len(nz):
                    j=int(nz[0])
                    pivots[j]=u*pow(int(u[j]),-1,r)%r
                    basis.append(row)
                elif u[2*n:2*n+q].any():
                    projection=u[2*n:2*n+q].tolist()
                    metrics['projected']=1
                    expr=u[2*n+q:2*n+q+len(basis)+1]
                    metrics['support']=int(np.count_nonzero(expr))
                    metrics['lifted']=int(lift(expr,basis+[row]))
                    metrics['exchange']=int(lift(expr,basis+[row],True))
                    assert metrics['exchange']==1
                    break
            if projection is not None:
                break
        assert metrics['projected'] or metrics['attempts']==12*n
        print(build,q,*(metrics[f] for f in FIELDS))
        yield q,metrics


FIELDS='n raw separated attempts empty reject submitted projected support ref_tries lifted lift_rows exchange exchange_rows'.split()
if __name__=='__main__':
    assert prime(PISO)
    for start in (983,1571,2003):
        E=fixture(start)
        rng=Random(2600000+E.p)
        total=defaultdict(Counter)
        print('build q',*FIELDS)
        for b in range(12):
            for q,m in experiment(E,rng,b):
                total[q].update(m)
            E.plus.cache_clear()
        for q in total:
            print('sum',q,*(total[q][f] for f in FIELDS))
