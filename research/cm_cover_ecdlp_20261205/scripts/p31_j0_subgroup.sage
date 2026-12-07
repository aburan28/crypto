"""C16: the order-6 CM orbit on a j=0 curve at p=2^31-1, in a large prime-order subgroup."""
from sage.all import GF, ZZ, EllipticCurve, factor, set_random_seed
import time
from operator import xor

p = 2**31 - 1
F = GF(p)
best = None
for b in range(1, 60):
    E = EllipticCurve(F, [0, b]); n = ZZ(E.order())
    fac = factor(n)
    r = max(q for q, e in fac)
    if best is None or r > best[0]:
        best = (r, b, n, fac)
r, b, n, fac = best
print("curve b", b, "n", n, "factor", fac, "largest prime r", r, "cofactor", n//r, flush=True)

E = EllipticCurve(F, [0, b])
cof = n // r
P = E.random_point() * cof
while P.is_zero() or P.order() != r:
    P = E.random_point() * cof
print("P order", P.order(), flush=True)

zeta = F.multiplicative_generator() ** ((p - 1) // 3)
def phi(R): return E((zeta*R[0], R[1])) if not R.is_zero() else R
Aut = []
for i in range(3):
    for s in (1, -1):
        Aut.append(lambda R, i=i, s=s: E(((zeta**i)*R[0], s*R[1])) if not R.is_zero() else R)

B = 1290
reps = B // 6
Fb = []
for x in range(1, reps+1):
    rr = (x*x*x + b) % p
    if rr == 0: pts = [E((x,0))]
    elif pow(rr, (p-1)//2, p) == 1:
        y = pow(rr, (p+1)//4, p); pts = [E((x,y)), E((x, p-y))]
    else: continue
    for Q in pts:
        # project to the r-subgroup, then take the full orbit (orbit-stable base)
        Qr = Q * (n // r)
        if Qr.is_zero(): continue
        for g in Aut:
            Fb.append(g(Qr))
# dedupe
seen=set(); Fb=[Q for Q in Fb if not (int(Q[0]),int(Q[1])) in seen and not seen.add((int(Q[0]),int(Q[1])))]
print("base in subgroup", len(Fb), flush=True)

def pack(R): return (int(R[0]), int(R[1]))
cols = {pack(Q): i for i, Q in enumerate(Fb)}
t0=time.time(); table={}
for A in Fb:
    for C in Fb: table.setdefault(pack(A+C), (A, C))
print("table", len(table), "s", round(time.time()-t0,1), flush=True)

set_random_seed(7)
decs=[]; tries=0
while len(decs) < 60 and tries < 5000:
    tries += 1
    u = int(ZZ.random_element(r)); v = int(ZZ.random_element(r))
    R = u*P + v*P
    for A3 in Fb:
        pr = table.get(pack(R - A3))
        if pr is not None: decs.append((pr[0], pr[1], A3)); break
print("dec", len(decs), "tries", tries, flush=True)

def rank_bits(rows):
    piv={}; rk=0
    for m in rows:
        x=m
        while x:
            bb=x.bit_length()-1; q=piv.get(bb)
            if q is None: piv[bb]=x; rk+=1; break
            x=xor(x,q)
    return rk

rows=[]
for (A1,A2,A3) in decs:
    for g in Aut:
        m = (1<<cols[pack(g(A1))]) | (1<<cols[pack(g(A2))]) | (1<<cols[pack(g(A3))])
        rows.append(m)
rk=rank_bits(rows)
print("rows", len(rows), "rank", rk, "rank/dec", round(rk/len(decs),3), flush=True)
