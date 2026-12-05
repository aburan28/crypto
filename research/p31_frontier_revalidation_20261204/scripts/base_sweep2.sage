"""Fast one-pass factor-base sweep (avoids list(E))."""
import json, random, sys
from sage.all import EllipticCurve, GF, ZZ

def pick_curve(p, a=-3):
    for b in range(1, 500):
        if (4*a**3 + 27*b**2) % p == 0: continue
        E = EllipticCurve(GF(p), [a, b])
        if E.order().is_prime(): return E

def main(p, m, samples, seed, target):
    rng = random.Random(int(seed))
    E = pick_curve(p); a, b = int(E.a4()), int(E.a6())
    lo = [(i*977) % (p//2) for i in range(m)]
    alpha = [rng.randrange(1,p) for _ in range(m)]
    beta = [rng.randrange(0,p) for _ in range(m)]
    T = max(1, int(round(target*p/p)))
    # subgroup of order 2^k for coset slot
    g = GF(p).multiplicative_generator()
    k = max(1, int(target).bit_length()-1)
    H = set(int(g**(i*((p-1)//(1<<k)))) for i in range(1<<k))
    c = [int(GF(p)(rng.randrange(2,p))**7) for _ in range(m)]
    bases = {kind: [[] for _ in range(m)] for kind in ("interval","hash","coset")}
    for x in range(p):
        rhs = (x*x*x + a*x + b) % p
        if rhs == 0:
            ys = [0]
        elif pow(rhs, (p-1)//2, p) == 1:
            ys = [pow(rhs,(p+1)//4,p), p-pow(rhs,(p+1)//4,p)]
        else:
            continue
        for y in ys:
            A = E((x,y))
            for i in range(m):
                if lo[i] <= x < lo[i]+target:
                    bases["interval"][i].append(A)
                if (alpha[i]*x + beta[i]) % p < T:
                    bases["hash"][i].append(A)
                if x in H:
                    bases["coset"][i].append(A)
    out=[]
    for kind in ("interval","hash","coset"):
        B=bases[kind]
        if min(len(F) for F in B) < 2:
            out.append({"kind":kind,"error":"empty","sizes":[len(F) for F in B]}); continue
        table=set()
        for A in B[0]:
            for C in B[1]: table.add(A+C)
        hits=sum(1 for _ in range(samples) if any((E.random_point()-A) in table for A in B[2]))
        s=[len(F) for F in B]; d=s[0]*s[1]*s[2]/p
        out.append({"kind":kind,"sizes":s,"samples":samples,"hits":hits,
                    "rate":float(hits)/samples,"density":d,"poisson":1-2.718281828459045**(-d)})
    for r in out: print(json.dumps(r, default=int))

if __name__=="__main__":
    main(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]))
