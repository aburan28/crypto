"""C15b: negation-image rows at p31 with m=3 (density one, the frontier's structure)."""
from sage.all import EllipticCurve, GF, ZZ, set_random_seed
import time
from operator import xor

p = 2**31 - 1
E = EllipticCurve(GF(p), [-3, 21])
n = int(E.order()); B = 1290
def pack(R): return -1 if R.is_zero() else (int(R[0]) << 1) | (int(R[1]) & 1)
def base(B):
    pts = []
    for x in range(1, B+1):
        r = (x*x*x - 3*x + 21) % p
        if r == 0: pts.append(E((x,0))); continue
        if pow(r, (p-1)//2, p) != 1: continue
        y = pow(r, (p+1)//4, p)
        pts.append(E((x,y))); pts.append(E((x, p-y)))
    return pts
t0=time.time(); Fb = base(B); print("base", len(Fb), "s", round(time.time()-t0,1), flush=True)
cols = {pack(P): i for i, P in enumerate(Fb)}
t0=time.time()
table = {}
for A in Fb:
    for C in Fb:
        table.setdefault(pack(A+C), (A, C))
print("table", len(table), "s", round(time.time()-t0,1), flush=True)
set_random_seed(5)
P = E.random_point()
while P.order() != n: P = E.random_point()
decs=[]; tries=0
while len(decs) < 200 and tries < 4000:
    tries += 1
    u = int(ZZ.random_element(n)); v = int(ZZ.random_element(n))
    R = u*P + v*P
    for A3 in Fb:
        pr = table.get(pack(R - A3))
        if pr is not None:
            decs.append((pr[0], pr[1], A3)); break
print("decompositions", len(decs), "tries", tries, flush=True)
def rank_bits(rows):
    piv={}; r=0
    for m in rows:
        x=m
        while x:
            b=x.bit_length()-1; q=piv.get(b)
            if q is None: piv[b]=x; r+=1; break
            x=xor(x,q)
    return r
rows1=[]; rows2=[]
for (A1,A2,A3) in decs:
    m = (1<<cols[pack(A1)]) | (1<<cols[pack(A2)]) | (1<<cols[pack(A3)])
    rows1.append(m)
    m2 = (1<<cols[pack(-A1)]) | (1<<cols[pack(-A2)]) | (1<<cols[pack(-A3)])
    rows2.append(m2)
r1=rank_bits(rows1); r2=rank_bits(rows1+rows2)
print("rank1", r1, "rank/dec", round(r1/len(decs),3), flush=True)
print("rank2", r2, "rank/dec", round(r2/len(decs),3), flush=True)
