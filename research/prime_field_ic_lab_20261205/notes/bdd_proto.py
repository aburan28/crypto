#!/usr/bin/env python3
"""ROBDD prototype for the low-weight S_3 relation.

Builds the exact truth table of
    (x1,x2) -> [x1,x2 < p] & [wt(x1),wt(x2) <= w] & [both on curve] & [S_3=0]
and reduces it to a ROBDD bottom-up. Prints the node count per level, so the
growth rate can be compared with rho's 2^(b/2).
"""
import sys, time

def ec_rhs(x, p, bcoef): return (x*x*x + bcoef) % p

def is_square(v, p):
    if v == 0: return True
    return pow(v, (p-1)//2, p) == 1

def s3_zero(x1, x2, xr, p, bcoef):
    # (x1-x2)^2 xr^2 term and the rest; all mod p.
    d = (x1 - x2) % p
    t1 = (d*d % p) * xr % p * xr % p
    t2 = (2 * (((x1+x2) % p) * x1 % p * x2 % p + 2*bcoef) % p) * xr % p
    t3 = (x1*x2 % p) ** 2 % p
    t4 = (4*bcoef % p) * ((x1+x2) % p) % p
    return (t1 - t2 + t3 - t4) % p == 0

def build(p, bits, bcoef, w, xr):
    N = 1 << bits
    # level 2b leaves: truth values, indexed by (x1<<b)|x2
    cur = bytearray(N*N)
    t0 = time.time()
    xs = [x for x in range(N)
          if x < p and x.bit_count() <= w and is_square(ec_rhs(x, p, bcoef), p)]
    print(f"valid x: {len(xs)} of {N}")
    for x1 in xs:
        base = x1 << bits
        for x2 in xs:
            if s3_zero(x1, x2, xr, p, bcoef):
                cur[base | x2] = 1
    tp = time.time() - t0
    print(f"truth table {N*N} entries in {tp:.2f}s, ones={sum(cur)}")

    # Reduce bottom-up. level l has 2^l nodes; node ids are unique-table ids.
    unique = {}
    zero, one = 0, 1
    counts = [N*N]
    t0 = time.time()
    for l in range(2*bits - 1, -1, -1):
        nxt = []
        for prefix in range(1 << l):
            lo = cur[2*prefix]; hi = cur[2*prefix+1]
            if lo == hi:
                nxt.append(lo)
            else:
                key = (l, lo, hi)
                nid = unique.get(key)
                if nid is None:
                    nid = len(unique) + 2
                    unique[key] = nid
                nxt.append(nid)
        cur = nxt
        counts.append(len(cur))
        if l % 2 == 0 or l == 2*bits-1:
            print(f"level {l:2d}: nodes={len(cur)} unique={len(unique)}")
    print(f"root={cur[0]} unique_nodes={len(unique)} build={time.time()-t0:.2f}s")

if __name__ == '__main__':
    p = int(sys.argv[1], 16); bits = int(sys.argv[2])
    bcoef = int(sys.argv[3], 16); w = int(sys.argv[4]); xr = int(sys.argv[5], 16)
    build(p, bits, bcoef, w, xr)
