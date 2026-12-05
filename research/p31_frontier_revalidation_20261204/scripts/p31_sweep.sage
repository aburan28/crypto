"""p = 2^31-1 benchmark: coverage of independent shifted intervals vs shared."""
import json, random, sys, time
from sage.all import EllipticCurve, GF, ZZ

p = 2**31 - 1
E = EllipticCurve(GF(p), [-3, 21])
n = int(E.order())
print("n prime:", ZZ(n).is_prime(), "n =", n, flush=True)

def base(lo, B):
    out = []
    for x in range(lo, min(lo + B, p)):
        rhs = (x*x*x - 3*x + 21) % p
        if rhs == 0:
            out.append(E((x, 0))); continue
        if pow(rhs, (p-1)//2, p) != 1:
            continue
        y = pow(rhs, (p+1)//4, p)
        out.append(E((x, y))); out.append(E((x, p - y)))
    return out

def pack(A):
    if A.is_zero(): return -1
    return (int(A[0]) << 1) | (int(A[1]) & 1)

def run(offsets, B, samples, seed):
    rng = random.Random(int(seed))
    bases = [base(o, B) for o in offsets]
    t0 = time.time()
    table = set()
    for A in bases[0]:
        pa = pack(A)
        for C in bases[1]:
            table.add(pack(A + C))
    t1 = time.time()
    P = None
    for x in range(1, 1000):
        rhs = (x*x*x - 3*x + 21) % p
        if pow(rhs, (p-1)//2, p) == 1:
            P = E((x, pow(rhs, (p+1)//4, p))); break
    hits = 0
    for _ in range(samples):
        R = rng.randrange(1, n) * P
        if any(pack(R - A) in table for A in bases[2]):
            hits += 1
    sizes = [len(F) for F in bases]
    dens = sizes[0]*sizes[1]*sizes[2] / p
    return {"offsets": [int(o) for o in offsets], "B": B, "sizes": sizes,
            "samples": samples, "hits": hits, "rate": float(hits)/samples,
            "density": dens, "poisson": 1 - 2.718281828459045**(-dens),
            "build_s": round(t1-t0, 1)}

B = 1290
print(json.dumps(run([1, p//3, 2*p//3], B, 200, 1), default=int), flush=True)
print(json.dumps(run([1, 1, 1], B, 200, 1), default=int), flush=True)
