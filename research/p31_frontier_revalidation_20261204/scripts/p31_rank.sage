"""p31 rank per trial: shared vs disjoint slots, GF(2) bitset elimination."""
import json, random, time
from operator import xor
from sage.all import EllipticCurve, GF, ZZ

p = int(2**31 - 1)
E = EllipticCurve(GF(p), [-3, 21])
n = int(E.order())

def base(lo, B):
    lo, B = int(lo), int(B)
    out=[]
    for x in range(lo, min(lo+B,p)):
        rhs=(x*x*x-3*x+21)%p
        if rhs==0: out.append(E((x,0))); continue
        if pow(rhs,(p-1)//2,p)!=1: continue
        y=pow(rhs,(p+1)//4,p)
        out.append(E((x,y))); out.append(E((x,p-y)))
    return out

def pack(A):
    return -1 if A.is_zero() else (int(A[0])<<1)|(int(A[1])&1)

def rank_rows(rows, ncols):
    piv={}   # leading bit -> mask
    r=0
    for m in rows:
        x=m
        while x:
            b=x.bit_length()-1
            q=piv.get(b)
            if q is None:
                piv[b]=x; r+=1; break
            x = xor(x, q)
    return r

def run(offsets, B, K, trials_cap, seed, merge):
    rng=random.Random(int(seed))
    bases=[base(o,B) for o in offsets]
    t0=time.time()
    pairs={}
    for A in bases[0]:
        pa=pack(A)
        for C in bases[1]:
            pairs[pack(A+C)]=(pa,pack(C))
    t1=time.time()
    P=None
    for x in range(1,2000):
        rhs=(x*x*x-3*x+21)%p
        if pow(rhs,(p-1)//2,p)==1:
            P=E((x,pow(rhs,(p+1)//4,p))); break
    col={}; rows=[]; trials=0; hits=0
    while len(rows)<K and trials<trials_cap:
        trials+=1
        R=rng.randrange(1,n)*P
        got=False
        for A3 in bases[2]:
            v=pairs.get(pack(R-A3))
            if v is None: continue
            got=True
            keys = v[0],v[1],pack(A3)
            idx=[]
            if merge:
                for q in keys:
                    idx.append(col.setdefault(q,len(col)))
                idx=sorted(set(idx))
            else:
                for slot,q in enumerate(keys):
                    idx.append(col.setdefault((slot,q),len(col)))
            mask=0
            for i in idx: mask |= (1<<i)
            rows.append(mask)
        hits+=got
    t2=time.time()
    r=rank_rows(rows, len(col))
    return {"merge":merge,"B":B,"cols":len(col),"relations":len(rows),"rank":r,
            "rank_per_rel":round(r/len(rows),3),"trials":trials,"hit_targets":hits,
            "rank_per_trial":round(r/trials,4),
            "trials_per_unknown":round(trials/len(col),2),
            "pair_build_s":round(t1-t0,1),"total_s":round(t2-t0,1)}

print(json.dumps(run([1,1,1],1290,2500,20000,int('1'),True), default=float), flush=True)
print(json.dumps(run([1,p//3,2*p//3],1290,2500,20000,int('1'),False), default=float), flush=True)
