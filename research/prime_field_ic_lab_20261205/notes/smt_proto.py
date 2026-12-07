#!/usr/bin/env python3.15
"""Prototype: low-Hamming-weight factor base + SMT decomposition of S_3.

Novel candidate: factor base = points whose x-coordinate has Hamming weight <= w.
Relation P1 + P2 = R is the summation-polynomial equation S_3(x1,x2,xR)=0 over F_p.
We solve it with z3 bit-vectors, not with a pair table, Groebner basis or BTN.
"""
import sys, time
from z3 import (BitVec, BitVecVal, URem, ULT, Extract, PbLe, Solver, sat, Or)

def ec_add(P, Q, p, a):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = ((3*x1*x1 + a) * pow(2*y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam*lam - x1 - x2) % p
    y3 = (lam*(x1 - x3) - y1) % p
    return (x3, y3)

def ec_mul(k, P, p, a):
    R = None
    while k:
        if k & 1: R = ec_add(R, P, p, a)
        P = ec_add(P, P, p, a); k >>= 1
    return R

def main():
    p = int(sys.argv[1], 16); bcoef = int(sys.argv[2], 16)
    n = int(sys.argv[3], 16); gx = int(sys.argv[4], 16); gy = int(sys.argv[5], 16)
    w = int(sys.argv[6]); d = int(sys.argv[7], 16) % n
    bits = p.bit_length()
    G = (gx, gy); R = ec_mul(d, G, p, 0)
    xr = R[0]
    print(f"p={p} bits={bits} n={n} w={w} target_x={xr}")

    W = 96
    P = BitVecVal(p, W)
    B = BitVecVal(bcoef, W)
    XR = BitVecVal(xr, W)
    def modp(e): return URem(e, P)
    def lowweight(x, name):
        bs = [Extract(i, i, x) == BitVecVal(1, 1) for i in range(bits)]
        return PbLe([(bit, 1) for bit in bs], w)

    x1, x2 = BitVec('x1', W), BitVec('x2', W)
    y1, y2 = BitVec('y1', W), BitVec('y2', W)
    s = Solver()
    s.set(timeout=60000)
    for x in (x1, x2):
        s.add(ULT(x, P)); s.add(lowweight(x, 'x'))
    for y in (y1, y2):
        s.add(ULT(y, P))
    s.add(modp(y1*y1) == modp(x1*x1*x1 + B))
    s.add(modp(y2*y2) == modp(x2*x2*x2 + B))
    # S_3(x1,x2,xR) = 0, all terms reduced mod p to avoid signed overflow.
    x1px2 = modp(x1 + x2)
    x1mx2 = modp(x1 + P - x2)
    t1 = modp(x1mx2*x1mx2*XR)
    t2 = modp(BitVecVal(2, W) * modp(modp(x1px2*x1*x2) + BitVecVal(2*bcoef, W)) * XR)
    t3 = modp(x1*x2*x1*x2)
    t4 = modp(BitVecVal(4*bcoef, W) * x1px2)
    s.add(modp(t1 + P - t2 + t3 + P - t4) == BitVecVal(0, W))

    t0 = time.time()
    res = s.check()
    dt = time.time() - t0
    print(f"z3={res} time={dt:.3f}s")
    if res != sat: return
    m = s.model()
    X1 = m.eval(x1).as_long(); X2 = m.eval(x2).as_long()
    Y1 = m.eval(y1).as_long(); Y2 = m.eval(y2).as_long()
    print(f"x1={X1} (wt {bin(X1).count('1')}) x2={X2} (wt {bin(X2).count('1')})")
    print("on curve:", (Y1*Y1 - X1**3 - bcoef) % p == 0, (Y2*Y2 - X2**3 - bcoef) % p == 0)
    S = ec_add((X1, Y1), (X2, Y2), p, 0)
    print("sum:", S, "target:", R, "match:", S is not None and S[0] == R[0])
    if S is not None and S[0] == R[0] and S[1] != R[1]:
        print("sign is negative: R = -(P1+P2)")

if __name__ == '__main__':
    main()
