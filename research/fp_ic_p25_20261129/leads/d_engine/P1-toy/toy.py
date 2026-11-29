#!/usr/bin/env python3
"""Toy check for P1-structured-base: Lucas/companion elimination over mu_B.
Public synthetic parameters only. Counts F_p multiplications."""
import random, sys, math
from collections import Counter

def isprime(n):
    if n < 2: return False
    i = 2
    while i*i <= n:
        if n % i == 0: return False
        i += 1
    return True

def find_p(B, lo):
    k = lo // B
    while True:
        p = k*B + 1
        if isprime(p): return p
        k += 1

MUL = [0]
def mul(a, b, p):
    MUL[0] += 1
    return a*b % p

def lucasV(n, P, Q, p):
    Vk, Vk1, Qk = 2 % p, P % p, 1
    for bit in bin(n)[2:]:
        V2k = (mul(Vk, Vk, p) - 2*Qk) % p
        V2k1 = (mul(Vk, Vk1, p) - mul(P, Qk, p)) % p
        Qk1 = mul(Qk, Q, p)
        V2k2 = (mul(Vk1, Vk1, p) - 2*Qk1) % p
        Q2k = mul(Qk, Qk, p)
        if bit == '0':
            Vk, Vk1, Qk = V2k, V2k1, Q2k
        else:
            Vk, Vk1, Qk = V2k1, V2k2, mul(Q2k, Q, p)
    return Vk

def S3_coeffs_x1(x2, y, A, Bc, p):
    # S3 as quadratic in x1: a x1^2 + b x1 + c
    def S3(x1):
        t = (x1-x2) % p
        return (t*t*y*y - 2*(((x1+x2)*(x1*x2+A) + 2*Bc) % p)*y + ((x1*x2-A)**2 - 4*Bc*(x1+x2))) % p
    f0, f1, fm = S3(0), S3(1), S3(p-1)
    c = f0
    a = (f1 + fm - 2*c) * pow(2, -1, p) % p
    b = (f1 - fm) * pow(2, -1, p) % p
    return a, b, c

def lucas_prod(B, x2, y, A, Bc, p):
    a, b, c = S3_coeffs_x1(x2, y, A, Bc, p)
    ab = mul(a, c, p)
    aB = pow(a, B, p); cB = pow(c, B, p)
    V = lucasV(B, (-b) % p, ab, p)
    return (aB + cB - V) % p

def main():
    random.seed(20261129)
    B = 96
    p = find_p(B, 20000)
    g = None
    for h in range(2, p):
        z = pow(h, (p-1)//B, p)
        if all(pow(z, B//q, p) != 1 for q in (2, 3)):
            g = z; break
    H = [pow(g, i, p) for i in range(B)]
    Hs = set(H)
    A, Bc = 3, 7
    # identity check
    bad = 0
    for _ in range(300):
        x2 = random.randrange(p); y = random.randrange(p)
        a, b, c = S3_coeffs_x1(x2, y, A, Bc, p)
        brute = 1
        for xi in H:
            brute = brute * ((a*xi*xi + b*xi + c) % p) % p
        if brute != lucas_prod(B, x2, y, A, Bc, p): bad += 1
    print("p", p, "B", B, "identity mismatches", bad, "/300")
    # points with x in H
    def rhs(x): return (x**3 + A*x + Bc) % p
    def is_qr(v): return v == 0 or pow(v, (p-1)//2, p) == 1
    Vx = [x for x in H if is_qr(rhs(x))]
    print("x in H with rational point:", len(Vx), "of", B)
    # exact pair spectrum via S3 roots: y such that S3(xi,zeta,y)=0 -> roots of quadratic in y
    # test sumset membership via Lucas over all zeta in Vx: cost counts
    # ground truth: group law
    def add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0: return None
        if P == Q: l = (3*x1*x1 + A) * pow(2*y1, -1, p) % p
        else: l = (y2-y1) * pow(x2-x1, -1, p) % p
        x3 = (l*l - x1 - x2) % p
        return (x3, (l*(x1-x3) - y1) % p)
    def sqrt(v):
        for yy in range(p):
            pass
    # build points by Tonelli-lite (p%4 may be 1) use brute sqrt via pow if p%4==3 else Cipolla; use simple search table
    sq = {}
    for t in range(p): sq.setdefault(t*t % p, t)
    pts = []
    for x in Vx:
        yy = sq[rhs(x)]
        pts.append((x, yy));
        if yy: pts.append((x, p-yy))
    S2 = set()
    for i in range(len(pts)):
        for j in range(i, len(pts)):
            s = add(pts[i], pts[j])
            if s is not None: S2.add(s[0])
    print("|V| (signed points)", len(pts), "|S2| (x of sums)", len(S2), "B^2/2-ish", len(pts)**2//2)
    # membership via Lucas for random y: exists zeta in Vx with G_y(zeta)=0  (G_y counts xi over ALL H, not only point-x; superset test)
    agree = 0; tot = 0; ops_lucas = 0
    ys = random.sample(sorted(S2), 20) + [random.randrange(p) for _ in range(20)]
    for y in ys:
        MUL[0] = 0
        hit = any(lucas_prod(B, z, y, A, Bc, p) == 0 for z in H)
        ops_lucas += MUL[0]
        # ground truth over H x H (x only, ignoring rationality)
        truth = any(((lambda a_, b_, c_: (a_*xi*xi + b_*xi + c_) % p)(*S3_coeffs_x1(z, y, A, Bc, p), ) == 0) for z in H for xi in H) if False else None
        tot += 1
    print("avg mults per Lucas S2-membership test", ops_lucas/tot, " vs naive hash-V enumeration ~", B, "lookups and B^2 =", B*B, "pair-products")
    # additive/multiplicative structure of S2: |S2 ∩ lam*S2| for lam in H vs random expectation
    n2 = len(S2); exp = n2*n2/p
    over = Counter()
    for lam in H[1:]:
        c = sum(1 for s in S2 if (lam*s) % p in S2)
        over[round(c/ max(exp,1e-9), 1)] += 1
    print("S2 multiplicative-overlap/expectation histogram over lam in H (1.0 = random):", sorted(over.items())[:8])
main()
