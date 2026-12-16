"""Scalar Krylov projection for finite sparse consistency checks on toys.
Columns are sparse dictionaries. All polynomials use low powers first."""
from itertools import product
from random import Random
from collections import Counter


def clean(f):
    while f and f[-1]==0:
        f.pop()
    return f


def fraction(seq,p):
    n=len(seq)//2
    assert n and len(seq)==2*n
    f,g=[0]*(2*n)+[1],clean(list(seq))
    a,b=[],[1]
    while len(g)>n:
        inv=pow(g[-1],-1,p)
        while len(f)>=len(g):
            shift=len(f)-len(g)
            c=f[-1]*inv%p
            for j,x in enumerate(g):
                f[shift+j]=(f[shift+j]-c*x)%p
            clean(f)
            a.extend([0]*(len(b)+shift-len(a)))
            for j,x in enumerate(b):
                a[shift+j]=(a[shift+j]-c*x)%p
        f,g=g,f
        a,b=b,clean(a)
    if not g or not b or not b[0] or len(b)>n+1:
        return None
    inv=pow(b[0],-1,p)
    return [x*inv%p for x in b]


def apply(cols,v,n,p):
    out=[0]*n
    for col,c in zip(cols,v,strict=True):
        for i,x in col.items():
            out[i]=(out[i]+c*x)%p
    return out


def solve(cols,d,p,weights,left,project):
    n=len(d)
    assert len(left)==len(project)==n and len(weights)==len(cols)
    if not any(d):
        return [0]*len(cols),'zero'

    def back(v):
        y=[a*b%p for a,b in zip(v,left)]
        return [w*sum(y[i]*x for i,x in col.items())%p for col,w in zip(cols,weights)]

    def step(v):
        return apply(cols,back(v),n,p)

    seq=[]
    v=list(d)
    for _ in range(2*n):
        seq.append(sum(x*y for x,y in zip(v,project))%p)
        v=step(v)
    f=fraction(seq,p)
    if not f or len(f)==1:
        return None,'projection'
    v=list(d)
    for c in f[1:-1]:
        v=[(x+c*y)%p for x,y in zip(step(v),d)]
    coeff=-pow(f[-1],-1,p)
    out=back([x*coeff%p for x in v])
    if apply(cols,out,n,p)!=list(d):
        return None,'check'
    return out,'verified'


def randomized(cols,d,p,rng,tries):
    for t in range(1,tries+1):
        x,reason=solve(cols,d,p,[rng.randrange(1,p) for _ in cols],
                       [rng.randrange(1,p) for _ in d],[rng.randrange(p) for _ in d])
        if x is not None:
            return x,t
    return None,tries


def powers(M,d,p):
    return [sum(a*b for a,b in zip(row,d))%p for row in M]


def exhaustive():
    p=3
    vectors=list(product(range(p),repeat=2))
    stats=Counter()
    for entries in product(range(p),repeat=4):
        M=[entries[:2],entries[2:]]
        cols=[{i:v for i,v in enumerate(col) if v} for col in zip(*M)]
        possible={tuple(powers(M,x,p)) for x in vectors}
        for d in vectors:
            successes=0
            for a,b,c,e in product((1,2),repeat=4):
                for proj in vectors:
                    sol,status=solve(cols,d,p,[a,b],[c,e],proj)
                    stats[status]+=1
                    if sol is not None:
                        assert tuple(powers(M,sol,p))==d
                        successes+=1
            assert bool(successes)==(d in possible)
    print('order3_two_by_two trials outcomes',sum(stats.values()),sorted(stats.items()))
    rng=Random(3200100)
    trials=singular=nonzero=0
    for p in (11,101,1009):
        for n,m in ((1,5),(5,1),(4,6),(8,8),(12,10),(13,21)):
            for _ in range(30):
                M=[[rng.randrange(p) if rng.randrange(3)==0 else 0 for _ in range(m)] for _ in range(n)]
                if n>1:
                    M[-1]=M[0][:]
                    singular+=1
                cols=[{i:v for i,v in enumerate(col) if v} for col in zip(*M)]
                d=powers(M,[rng.randrange(p) for _ in range(m)],p)
                out,_=randomized(cols,d,p,rng,32)
                assert out is not None and powers(M,out,p)==d
                nonzero+=any(d)
                trials+=1
    print('rectangular trials forced_duplicate_row nonzero_rhs',trials,singular,nonzero)


if __name__=='__main__':
    exhaustive()
