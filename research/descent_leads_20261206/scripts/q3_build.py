"""Q3 build-cost ratio with a SHARED denominator (one inversion per pair)."""
import time, random

p = 2**31 - 1
a4 = -3

def lift(x):
    rr = (x*x*x + a4*x + 21) % p
    if rr == 0: return (x, 0)
    if pow(rr, (p-1)//2, p) != 1: return None
    return (x, pow(rr, (p+1)//4, p))

def add(P, Q):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = (3*x1*x1 + a4) * pow(2*y1, p-2, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, p-2, p) % p
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1 - x3) - y1) % p)

def mul(k, P):
    R = None
    while k:
        if k & 1: R = add(R, P)
        P = add(P, P); k >>= 1
    return R

rng = random.Random(20261123)
A = []
while len(A) < 64:
    Q = lift(rng.randrange(2, p))
    if Q is not None: A.append(Q)
fb = []
for Q in A:
    for t in range(1, 25):
        fb.append(mul(t, Q))
B = len(fb)
print("fb", B, flush=True)

# sums only: one inversion + 3 mults + 1 insert per pair
t0 = time.time()
sums = set()
for i in range(B):
    x1, y1 = fb[i]
    for j in range(i, B):
        x2, y2 = fb[j]
        if i == j:
            num = 3*x1*x1 + a4
            den = 2*y1
        else:
            num = y2 - y1
            den = x2 - x1
        lam = num * pow(den % p, p-2, p) % p
        x3 = (lam*lam - x1 - x2) % p
        sums.add(x3)
t_sum = time.time() - t0
print("sums", len(sums), round(t_sum, 2), "s", round(1e6*t_sum/(B*(B+1)//2), 0), "us/pair", flush=True)

# both: shared inversion, two lambdas, two inserts
t0 = time.time()
both = set()
for i in range(B):
    x1, y1 = fb[i]
    for j in range(i, B):
        x2, y2 = fb[j]
        inv = pow((x2 - x1) % p, p-2, p)
        if i == j:
            lp = (3*x1*x1 + a4) * pow(2*y1, p-2, p) % p
            xp = (lp*lp - 2*x1) % p
            both.add(xp)
            continue
        lp = (y2 - y1) * inv % p
        lm = (y2 + y1) * inv % p
        xp = (lp*lp - x1 - x2) % p
        xm = (lm*lm - x1 - x2) % p
        both.add(xp); both.add(xm)
t_both = time.time() - t0
print("both", len(both), round(t_both, 2), "s", round(1e6*t_both/(B*(B+1)//2), 0), "us/pair", flush=True)
print("ratio both/sums", round(t_both/t_sum, 3), flush=True)
print("keys per pair: sums", round(len(sums)/(B*(B+1)//2), 3), "both", round(len(both)/(B*(B+1)//2), 3), flush=True)

# cost model with the measured Rust constants
cb = 25.0e-9          # s per pair, sums-only (29.5 ms / 1.18M)
cp = 17.6e-9          # s per probe (Q1: 16.8 ms / (1024*930))
T = 1024
n = 2147487637
r = t_both / t_sum
def total(B, cbp, probes_factor):
    build = cbp * (B*(B+1)//2)
    probes = T * n / (probes_factor * B*B / 2)
    return build, cp*probes
for lbl, fac, cbp in (("sums", 2, cb), ("both", 4, cb*r)):
    best = None
    for Bv in range(700, 2200, 20):
        b, d = total(Bv, cbp, fac)
        if best is None or b + d < best[0]: best = (b+d, Bv, b, d)
    print(f"{lbl}: ratio r={round(r,2) if lbl=='both' else 1} best B={best[1]} "
          f"build={round(1000*best[2],1)} ms descent={round(1000*best[3],1)} ms "
          f"total={round(1000*best[0],1)} ms", flush=True)
