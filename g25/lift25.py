"""Exact integer identities for local sums and finite digit predicates."""
from collections import Counter
from pathlib import Path
import sys
from incidence25 import digits,stream,words
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g22'))
from incidence import Curve


def test_lift(m,D):
    S=digits(m,D)
    legal=set(S)
    def addproof(x,y):
        assert {x,y,x+y,-y,-x-y}<=legal
        # Slot zero distinguished. The other two can be any different slots.
        a=Counter()
        for v,k in [((x,y,-x-y),1),((x+y,0,-x-y),-1),
                    ((0,y,-y),-1),((y,0,-y),1)]:
            a[v+(0,)*(m-3)]+=k
        return a

    def merge(a,b,scale=1):
        for k,v in b.items():
            a[k]+=scale*v

    def multiple(unit,k):
        # h(k*u)-k*h(u), k>=0
        v=0
        c=Counter()
        for d in bin(k)[2:]:
            merge(c,c)
            merge(c,addproof(v,v),-1)
            v*=2
            if d=='1':
                merge(c,addproof(v,unit),-1)
                v+=unit
        assert v==unit*k
        return c

    units=[Counter()]
    for i in range(m-1):
        c=multiple(D**i,D)
        merge(c,units[-1],D)
        units.append(c)
    def canonical(s):
        for k in range(m):
            for e in (-1,0,1):
                x=s-e
                if x%D**k==0 and abs(x//D**k)<=D:
                    return x//D**k,k,e
        raise ValueError
    assert sorted({a*D**k+e for a,k,e in map(canonical,S)})==S
    peak=0
    verified={}
    for s in S:
        a,k,e=canonical(s)
        c=multiple(D**k,abs(a))
        merge(c,units[k],abs(a))
        if a<0:
            c=Counter({u:-v for u,v in c.items()})
            merge(c,addproof(-a*D**k,a*D**k))
        if e==-1:
            merge(c,addproof(1,-1))
        merge(c,addproof(a*D**k,e),-1)
        image=Counter()
        assert sum(c.values())==0
        for row,v in c.items():
            assert sum(row)==0 and set(row)<=legal
            for j,x in enumerate(row):
                image[j,x]+=v
        want=Counter()
        for x,v in ((s,1),(0,s-1),(1,-s)):
            want[0,x]+=v
        assert {k:v for k,v in image.items() if v}=={k:v for k,v in want.items() if v}
        peak=max(peak,sum(v!=0 for v in c.values()))
        verified[s]={k:v for k,v in c.items() if v}
    for d in range(1-D**m,D**m):
        v=[(-1 if d<0 else 1)*((abs(d)//D**k)%D)*D**k for k in range(m)]
        assert sum(v)==d and all(x+e in legal for x in v for e in (-1,0,1))
    print('m radix shifts residuals maximum_lift_rows',m,D,len(S),2*D**m-1,peak)
    if (m,D)==(3,2):
        full_lift(verified,S)


def full_lift(verified,S):
    # A separated reference tuple. Keep physical word identities and
    # signs through a complete reduced-basis dependency and its lift.
    r=101
    W=words(list(enumerate((1,34,67))),[S]*3,r)
    for T in ((1,2),(1,2,3)):
        R=list(stream(W,T,r))
        entries=[(tuple(W[j][3] for j in J),t,sign) for J,t,sign in R]
        basis={}
        for key in entries:
            shifts,t,sign=key
            v=[1,1,1,*shifts]+[sign*int(i==t) for i in range(len(T))]
            v=[a%r for a in v]
            expr=Counter({key:1})
            for index in sorted(basis):
                row,c=basis[index]
                a=v[index]
                v=[(x-a*y)%r for x,y in zip(v,row)]
                for k,b in c.items():
                    expr[k]=(expr[k]-a*b)%r
            if any(v[:6]):
                i=next(i for i,x in enumerate(v[:6]) if x)
                inv=pow(v[i],-1,r)
                basis[i]=[x*inv%r for x in v],{k:b*inv%r for k,b in expr.items() if b}
            elif any(v[6:]):
                break
        else:
            raise AssertionError('no useful reduced dependency')
        out=expr.copy()
        for (shifts,t,sign),b in expr.items():
            for i,s in enumerate(shifts):
                for a,c in verified[s].items():
                    # Move distinguished slot zero to slot i.
                    h=a[-i:]+a[:-i] if i else a
                    out[h,0,1]-=b*c
        pool=set(entries)
        image=Counter()
        projected=[0]*len(T)
        for key,b in out.items():
            assert key in pool
            shifts,t,sign=key
            projected[t]=(projected[t]+sign*b)%r
            for i,s in enumerate(shifts):
                image[i,s]+=b
        assert not any(x%r for x in image.values()) and projected==v[6:] and any(projected)
        print('verified reduced and lifted row counts',len(T),
              sum(bool(x%r) for x in expr.values()),sum(bool(x%r) for x in out.values()))


def predicate():
    E=Curve(631,9,5,643)
    G=E.points[1]
    m,D=3,4
    slots={s:[] for s in digits(m,D)}
    for k in range(m):
        for a in range(-D,D+1):
            for e in (-1,0,1):
                s=a*D**k+e
                slots[s].append((k,e,a))
    checks=flips=0
    for s,choices in slots.items():
        k,e,a=min(choices)
        assert sum(c==min(choices) for c in choices)==1
        P=E.plus(E.mult(G,(a*D**k)%E.r),E.mult(G,e%E.r))
        code=E.code(P)
        assert P==E.points[s%E.r]
        H=E.H
        w=5
        def accepts(z):
            return all(((z^code)>>i)&((1<<w)-1)==0 for i in range(0,H,w))
        assert accepts(code)
        for i in range(H):
            assert not accepts(code^(1<<i))
            flips+=1
        for i in range(E.r):
            assert E.plus(E.points[i],P)==E.points[(i+s)%E.r]
            checks+=1
    print('public shifts additions rejected_flips',len(slots),checks,flips)


if __name__=='__main__':
    for m,D in ((3,2),(3,7),(3,32),(4,5),(5,4),(6,3)):
        test_lift(m,D)
    predicate()
