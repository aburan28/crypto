"""Exact same-tuple binary lifts, including the two small arities."""
from collections import Counter
from itertools import product


def shifts(m):
    return {a*2**k+e for a in range(-2,3) for k in range(m) for e in (-1,0,1)}


def steps(d,s):
    # h(s)-s*h(1) on slot zero, for a triple with sum d.
    S=shifts(3)
    c=Counter()
    for x in range(min(0,s),max(0,s)):
        if x==0:
            continue
        u=next(y for y in sorted(S) if y+1 in S and
               d-x-y-1 in S and d-y-1 in S)
        for j,f in [(x,1),(0,-1)]:
            z=d-j-u-1
            c[j+1,u,z]+=f*(1 if s>0 else -1)
            c[j,u+1,z]-=f*(1 if s>0 else -1)
    return c


def fills(m):
    S=sorted(shifts(m))
    out={0:()}
    for _ in range(m-2):
        out={x+y:v+(y,) for x,v in out.items() for y in S}
    return out


def pair_lift(m,d,s,fills):
    c=Counter()
    def add(x,y,a):
        # h(x)+h(y)-h(x+y) at the distinguished slot.
        for i,j,b in ((x,y,1),(x+y,0,-1),(y,0,1),(0,y,-1)):
            c[(i,j)+fills[d-i-j]]+=a*b
    if not s:
        return c
    t=abs(s)
    k=next(j for j in range(m) if abs(t-2**j)<=1)
    for j in range(k):
        add(2**j,2**j,-2**(k-1-j))
    e=t-2**k
    add(2**k,e,-1)
    if e==-1:
        add(1,-1,1)
    if s<0:
        c=Counter({v:-x for v,x in c.items()})
        add(t,-t,1)
    return c


def check():
    for m in range(3,8):
        S=shifts(m)
        R=2**m
        F=fills(m)
        cap=R+R//2 if m==4 else 2*R
        missing=sorted(set(range(cap+1))-set(F))
        if m>=4:
            assert not missing
        used={x for x in S if abs(x)<=R//2+1}
        peak=count=0
        for d,s in product(range(1-R,R),sorted(used)):
            c=steps(d,s) if m==3 else pair_lift(m,d,s,F)
            assert sum(c.values())==0
            got=Counter()
            for v,a in c.items():
                assert len(v)==m and sum(v)==d and set(v)<=S
                for j,t in enumerate(v):
                    got[j,t]+=a
            got[0,s]-=1
            got[0,0]-=s-1
            got[0,1]+=s
            assert not any(got.values())
            count+=1
            peak=max(peak,sum(bool(v) for v in c.values()))
        print('m tested_identities max_support nonnegative_filler_gaps',m,count,peak,missing)


if __name__=='__main__':
    check()
