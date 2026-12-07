"""Q3 measurement: difference (Kummer) keys - build cost and hit rate at p31.

Factor base and pair graph as in anchor64: 1536 points P_{a,t} = t*A_a
(64 anchors x 24 strides).  Compares the sum-only key set {x(P_i+P_j): i<=j}
with the union plus {x(P_i-P_j): i<j}, timed in the same process.
"""
import time, random

p = 2**31 - 1
a4, a6 = -3, 21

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

def lift(x):
    rr = (x*x*x + a4*x + a6) % p
    if rr == 0: return (x, 0)
    if pow(rr, (p-1)//2, p) != 1: return None
    return (x, pow(rr, (p+1)//4, p))

rng = random.Random(20261123)
A = []
while len(A) < 64:
    Q = lift(rng.randrange(2, p))
    if Q is not None: A.append(Q)

fb = []
for Q in A:
    for t in range(1, 25):
        fb.append(mul(t, Q))
print("fb", len(fb), flush=True)

# ---- sum-only table (i <= j), one inversion per pair ----
t0 = time.time()
sums = set()
for i in range(len(fb)):
    x1, y1 = fb[i]
    for j in range(i, len(fb)):
        x2, y2 = fb[j]
        if i == j:
            lam = (3*x1*x1 + a4) * pow(2*y1, p-2, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, p-2, p) % p
        x3 = (lam*lam - x1 - x2) % p
        sums.add(x3)
t_sums = time.time() - t0
print("sums", len(sums), "build", round(t_sums, 2), "s", round(1e9*t_sums/ (len(fb)*(len(fb)+1)//2), 0), "ns/pair", flush=True)

# ---- add the difference keys with the shared denominator ----
t0 = time.time()
diffs = set()
for i in range(len(fb)):
    x1, y1 = fb[i]
    for j in range(i+1, len(fb)):
        x2, y2 = fb[j]
        lam = (y2 + y1) * pow(x2 - x1, p-2, p) % p
        x3 = (lam*lam - x1 - x2) % p
        diffs.add(x3)
t_diffs = time.time() - t0
both = sums | diffs
print("diffs", len(diffs), "build", round(t_diffs, 2), "s",
      round(1e9*t_diffs/ (len(fb)*(len(fb)-1)//2), 0), "ns/pair", flush=True)
print("union", len(both), "overlap", len(sums) + len(diffs) - len(both), flush=True)

# ---- hit rate on random points ----
N = 200000
hits_s = hits_b = valid = 0
t0 = time.time()
for _ in range(N):
    Q = lift(rng.randrange(2, p))
    if Q is None: continue
    valid += 1
    if Q[0] in sums: hits_s += 1
    if Q[0] in both: hits_b += 1
t_probe = time.time() - t0
print(f"valid draws {valid}", flush=True)
print(f"hit rate sums {hits_s/valid:.6f} (2K/n {2*len(sums)/p:.6f})", flush=True)
print(f"hit rate both {hits_b/valid:.6f} (2K/n {2*len(both)/p:.6f})", flush=True)
print(f"probe loop {round(t_probe,2)} s for {N} points", flush=True)

# cost model at T = 1024 targets
T = 1024
for label, K, build_s in (("sums", len(sums), t_sums), ("both", len(both), t_sums + t_diffs)):
    c_b = 1e9 * build_s / (len(fb)*(len(fb)+1)//2)     # ns per pair (not per key)
    c_p = 22.0                                          # measured ns per probe (Q1)
    probes = T * p / (2*K)
    print(f"{label}: K={K} build={round(1000*build_s,1)} ms probes/target={round(p/(2*K),1)} "
          f"descent={round(c_p*probes/1e6,1)} ms total={round(1000*build_s + c_p*probes/1e6,1)} ms", flush=True)
