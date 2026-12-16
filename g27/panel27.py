"""Held-out affine-plane incidence panels. Public points and formal ranks only."""
from collections import Counter,defaultdict
from itertools import product, combinations
from math import isqrt
from random import Random
from pathlib import Path
import sys
from plane27 import plane
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'g22'),str(root/'g26')]
from incidence import Curve,key
sys.path.insert(0,str(root/'g25'))
from incidence25 import rank_pair
import numpy as np
from exchange26 import shifts, fills, pair_lift

MOD=2**61-1
FIELDS='n empty_pools raw blank_types attempts empty reject repeats rows rank reduced lifted support actual'.split()


def prime(x):
    return x>=2 and all(x%d for d in range(2,isqrt(x)+1))


def nextprime(x):
    while not prime(x):
        x+=1
    return x


def fixture(start):
    p=nextprime(start)
    roots=Counter(y*y%p for y in range(p))
    for c in range(1,p):
        r=1+sum(roots[(x**3+13*x+c)%p] for x in range(p))
        if (4*13**3+27*c*c)%p and prime(r) and r not in (p,p+1):
            print('fixture p a c r seed',p,13,c,r,2700000+p)
            return Curve(p,13,c,r)
    raise ValueError


def addto(v,row,k,r):
    for j,x in row.items():
        y=(v.get(j,0)+k*x)%r
        if y:
            v[j]=y
        elif j in v:
            del v[j]


class Rank:
    """Record elimination factors and recover expansions only at first useful rank."""
    def __init__(self,n,r):
        self.n=n
        self.r=r
        self.basis={}

    def insert(self,entry):
        I,s,t,sign=entry
        n,r=self.n,self.r
        v={i:1 for i in I}
        v.update({n+i:d%r for i,d in zip(I,s,strict=True) if d})
        v[2*n+t]=sign%r
        used={}
        while v:
            j=min(v)
            if j>=2*n:
                # The combination has zero compressed columns. Earlier
                # pivots reference only smaller pivot numbers.
                out=Counter({entry:1})
                for k in sorted(self.basis,reverse=True):
                    if k in used:
                        _,e,mul,factors=self.basis[k]
                        a=used[k]*mul%r
                        out[e]+=a
                        addto(used,factors,a,r)
                return {e:a%r for e,a in out.items() if a%r},v
            if j not in self.basis:
                inv=pow(v[j],-1,r)
                self.basis[j]=({i:x*inv%r for i,x in v.items()},entry,inv,used)
                break
            used[j]=-v[j]%r
            addto(v,self.basis[j][0],used[j],r)
        return None


def run(E,t,rng):
    m=t+1
    points,lines,edges,ports=plane(t)
    r=E.r
    P=nextprime(2*E.p+1)
    w=((7 if t==3 else 5)*P+r-1)//r
    bits=(w-1).bit_length()
    G=E.points[1]
    S=shifts(m)
    R=2**m
    F=fills(m)
    assert 2**(bits*m+m+1)<MOD
    offsets={s:E.mult(G,s%r) for s in S|set(range(1-R,R))}
    bad={E.plus(offsets[x],E.neg(offsets[y])) for x,y in product(S,repeat=2)}
    decoded={key(E,x):x for x in E.points}
    assert len(decoded)==r
    seeds=[(rng.randrange(1,P),rng.randrange(P)) for _ in edges]
    A=[]
    pool=[[] for _ in edges]
    for j,(a,b) in enumerate(seeds):
        for val in range(w):
            code=(val-b)*pow(a,-1,P)%P
            if code in decoded:
                pool[j].append(len(A))
                A.append((j,decoded[code],val))
        assert {A[i][1] for i in pool[j]}=={x for x in E.points if (a*key(E,x)+b)%P<w}
    n=len(A)
    T=rng.sample(E.points[1:],3)

    def sub(x,y):
        return E.plus(x,E.neg(y))

    def total(I):
        x=None
        for j in I:
            x=E.plus(x,A[j][1])
        return x

    def evaluate(v,tag,sign):
        # Explicit finite oracle used to test the decision interface.
        goal=T[tag] if sign==1 else E.neg(T[tag])
        totals={sub(goal,offsets[d]):d for d in range(1-R,R)}
        assert len(totals)==2*R-1
        groups=[pool[j] for j in ports[v]]
        left=[(I,total(I)) for I in product(*groups[:m//2])]
        right=[(I,total(I)) for I in product(*groups[m//2:])]
        ans=[]
        for I,x in left:
            for J,y in right:
                d=totals.get(E.plus(x,y))
                if d is None:
                    continue
                word=0
                for i in I+J:
                    word=(word<<bits)+A[i][2]
                word=(word<<(m+1))+d+R-1
                ans.append((word,I+J,d,tag,sign))
        assert len(set(z[0] for z in ans))==len(ans)
        return ans

    def verify(expr,g,q):
        assert len(expr)<=2*n+1
        out=Counter()
        raw=Counter()
        for (I,s,k,sign),a in expr.items():
            out[I,s,k,sign]+=a
            for j,(i,x) in enumerate(zip(I,s,strict=True)):
                raw[i]+=a
                raw[i+n]+=x*a
                for h,f in pair_lift(m,sum(s),x,F).items():
                    u=h[-j:]+h[:-j] if j else h
                    out[I,u,k,sign]-=a*f
        assert all(x%r==0 for x in raw.values())
        labels=Counter()
        physical=Counter()
        net=Counter()
        count=0
        for (I,s,k,sign),a in out.items():
            if a%r==0:
                continue
            count+=1
            address=[A[i][0] for i in I]
            assert address in ports[:-1] and (address==ports[0] or (k,sign)==(0,1))
            assert k<q and sign in ((1,-1) if q==2 else (1,))
            assert set(s)<=S
            seen=set()
            Q=None
            for i,d in zip(I,s,strict=True):
                address,x,code=A[i]
                u,w0=seeds[address]
                assert (u*key(E,x)+w0)%P==code<w
                y=E.plus(x,offsets[d])
                Q=E.plus(Q,y)
                seen.add(y)
                labels[i,d]+=a
                physical[y]+=a
            assert len(seen)==m and Q==(T[k] if sign>0 else E.neg(T[k]))
            net[k]+=a*sign
        assert not any(x%r for x in labels.values()) and not any(x%r for x in physical.values())
        assert {i+2*n:x%r for i,x in net.items() if x%r}==g and g
        return count

    base=[evaluate(v,0,1) for v in range(1,len(ports)-1)]
    for q in (2,3):
        types=base+[evaluate(0,k,sign) for k in range(q)
                    for sign in ((1,-1) if q==2 else (1,))]
        H=max(1,max(map(len,types)))
        assert MOD>8*H
        c=Counter(n=n,empty_pools=pool.count([]),raw=sum(map(len,types)),
                  blank_types=types.count([]))
        rank=Rank(n,r)
        seen=set()
        for _ in range(32*n):
            c['attempts']+=1
            choices=rng.choice(types)
            a,b=rng.randrange(MOD),rng.randrange(MOD)
            picked=next((z for z in choices if (a*z[0]+b)%MOD<MOD//(2*H)),None)
            if picked is None:
                c['empty']+=1
                continue
            _,I,d,k,sign=picked
            if any(sub(A[i][1],A[j][1]) in bad for i,j in combinations(I,2)):
                c['reject']+=1
                continue
            if picked in seen:
                c['repeats']+=1
                continue
            seen.add(picked)
            for j in range(m):
                s=tuple((-1 if d<0 else 1)*(abs(d)&(1<<i))+(i==j)-(i==0)
                        for i in range(m))
                assert sum(s)==d and set(s)<=S
                c['rows']+=1
                result=rank.insert((I,s,k,sign))
                if result is not None:
                    expr,g=result
                    c['reduced']=1
                    c['support']=len(expr)
                    c['actual']=verify(expr,g,q)
                    c['lifted']=1
                    break
            if c['lifted']:
                break
        c['rank']=len(rank.basis)
        assert c['lifted'] or c['attempts']==32*n
        if not c['lifted']:
            # Distinguish sampling exhaustion from no useful rank in
            # this entire separated population. Never turn a miss into a hit.
            def analyze(control_list):
                mat=np.zeros((m*len(control_list),2*n+q),dtype=np.int64)
                for h,(_,I,d,k,sign) in enumerate(control_list):
                    for j in range(m):
                        v=mat[m*h+j]
                        v[list(I)]=1
                        v[n+np.array(I)]=[(-1 if d<0 else 1)*(abs(d)&(1<<i))
                                         for i in range(m)]
                        v[n+I[0]]-=1
                        v[n+I[j]]+=1
                        v[2*n+k]=sign
                return rank_pair(mat%r,2*n,r)
            all_sep=[z for group in types for z in group if
                     all(sub(A[i][1],A[j][1]) not in bad for i,j in combinations(z[1],2))]
            assert analyze(sorted(seen))==(c['rank'],0)
            h,g=analyze(all_sep)
            assert h>=c['rank'] and g<=1
            print('cap m q seen separated full_rank full_g',m,q,len(seen),len(all_sep),h,g)
        yield q,c


if __name__=='__main__':
    for start in (4099,8209):
        E=fixture(start)
        rng=Random(2700000+E.p)
        print('m build tags',*FIELDS)
        for t in (3,5):
            total=defaultdict(Counter)
            for j in range(4):
                for q,c in run(E,t,rng):
                    total[q].update(c)
                    print(t+1,j,q,*(c[f] for f in FIELDS))
                E.plus.cache_clear()
            for q in (2,3):
                print('sum',t+1,q,*(total[q][f] for f in FIELDS))
