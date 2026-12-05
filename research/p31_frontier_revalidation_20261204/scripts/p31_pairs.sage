"""p31: ordered tuples vs distinct multisets per target, shared vs disjoint slots."""
import json, random, time
from sage.all import EllipticCurve, GF, ZZ

p = 2**31 - 1
E = EllipticCurve(GF(p), [-3, 21])
n = int(E.order())

def base(lo, B):
    out = []
    for x in range(lo, min(lo + B, p)):
        rhs = (x*x*x - 3*x + 21) % p
        if rhs == 0: out.append(E((x,0))); continue
        if pow(rhs,(p-1)//2,p) != 1: continue
        y = pow(rhs,(p+1)//4,p)
        out.append(E((x,y))); out.append(E((x,p-y)))
    return out

def pack(A):
    return -1 if A.is_zero() else (int(A[0])<<1)|(int(A[1])&1)

def unpk(k):
    return None if k < 0 else E(((k>>1), k&1 and 1 or 0)) if False else None

def run(offsets, B, samples, seed):
    rng = random.Random(int(seed))
    bases = [base(o,B) for o in offsets]
    t0=time.time()
    pairs = {}
    for A in bases[0]:
        pa = pack(A)
        for C in bases[1]:
            pairs[pack(A+C)] = (pa<<32) | (pack(C) & 0xffffffff)
    t1=time.time()
    # base point
    P=None
    for x in range(1,2000):
        rhs=(x*x*x-3*x+21)%p
        if pow(rhs,(p-1)//2,p)==1:
            P=E((x,pow(rhs,(p+1)//4,p))); break
    tuples=0; multis=set(); targets_hit=0; per=[]
    for _ in range(samples):
        R = rng.randrange(1,n)*P
        hits=[]
        for A3 in bases[2]:
            k = pack(R - A3)
            if k in pairs:
                v = pairs[k]
                hits.append((v>>32, v & 0xffffffff, pack(A3)))
        if hits:
            targets_hit += 1
            tuples += len(hits)
            for h in hits:
                multis.add(tuple(sorted(h)))
            per.append(len(hits))
    return {"offsets":[int(o) for o in offsets],"B":B,"sizes":[len(F) for F in bases],
            "samples":samples,"targets_hit":targets_hit,"tuples":tuples,
            "distinct_multisets":len(multis),
            "tuples_per_hit_target": round(tuples/targets_hit,2) if targets_hit else 0,
            "multisets_per_hit_target": round(len(multis)/targets_hit,2) if targets_hit else 0,
            "max_hits_one_target": max(per) if per else 0,
            "build_s": round(t1-t0,1)}

B=1290
print(json.dumps(run([1,p//3,2*p//3],B,150,1), default=int), flush=True)
print(json.dumps(run([1,1,1],B,150,1), default=int), flush=True)
