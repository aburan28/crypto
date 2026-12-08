"""Rank per relation/trial: shared interval vs disjoint per-slot intervals."""
import json, random, sys
from sage.all import EllipticCurve, GF, ZZ, matrix

p = 65537

def pick_curve(p, a=-3):
    for b in range(1, 500):
        if (4*a**3 + 27*b**2) % p == 0: continue
        E = EllipticCurve(GF(p), [a, b])
        if E.order().is_prime(): return E

def base(E, p, lo, B):
    out=[]
    a,b=int(E.a4()),int(E.a6())
    for x in range(lo, lo+B):
        rhs=(x*x*x+a*x+b)%p
        if rhs==0: out.append(E((x,0))); continue
        F=GF(p)(rhs)
        if not F.is_square(): continue
        y=int(F.sqrt())
        out.append(E((x,y))); out.append(E((x,p-y)))
    return out

def collect(E, n, bases, K, rng, merge):
    pairs={}
    for A in bases[0]:
        for C in bases[1]:
            pairs[A+C]=(A,C)
    rows=[]; trials=0; hit_targets=0
    P=E.random_point()
    while len(rows)<K and trials<4000:
        trials+=1
        R = rng.randrange(1,n)*P
        found=False
        for A3 in bases[2]:
            v=pairs.get(R-A3)
            if v is not None:
                A1,A2=v; found=True
                rows.append((A1,A2,A3))
        hit_targets += found
    # columns
    if merge:
        cols={}
        for A,B,C in rows:
            for Q in (A,B,C): cols.setdefault(Q,len(cols))
        M=matrix(GF(2),len(rows),len(cols))
        for i,(A,B,C) in enumerate(rows):
            for Q in (A,B,C): M[i,cols[Q]]=1
    else:
        cols={}
        for i,(A,B,C) in enumerate(rows):
            for slot,Q in enumerate((A,B,C)):
                cols.setdefault((slot,Q),len(cols))
        M=matrix(GF(2),len(rows),len(cols))
        for i,(A,B,C) in enumerate(rows):
            for slot,Q in enumerate((A,B,C)): M[i,cols[(slot,Q)]]=1
    r=M.rank()
    return {"merge":merge,"relations":len(rows),"cols":M.ncols(),"rank":int(r),
            "rank_per_rel":round(r/len(rows),3),"trials":trials,
            "hit_targets":hit_targets,"rank_per_trial":round(r/trials,4)}

if __name__=="__main__":
    rng=random.Random(int('11'))
    E=pick_curve(p); n=int(E.order())
    K=400
    shared=collect(E,n,[base(E,p,1,40)]*3,K,rng,True)
    disj=collect(E,n,[base(E,p,1,40),base(E,p,20000,40),base(E,p,40000,40)],K,rng,False)
    print(json.dumps(shared,default=float)); print(json.dumps(disj,default=float))
