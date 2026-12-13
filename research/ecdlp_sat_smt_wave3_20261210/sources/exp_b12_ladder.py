#!/usr/bin/env python3
"""B12 — x-only Kummer-ladder encoding without Montgomery form (B2 revival).

Wave-3 lead B12 (leads/LEADS_BATCH3.md). The B2 blocker ("no Montgomery form
over F_p for P-256") is lifted by ladders that work on arbitrary short
Weierstrass curves. This experiment uses **LadderPrime** (Hisil–Pala, IJISS
15(1), March 2026): exception-free 2-coordinate Kummer-line dbladd, no
cofactor masking, handles the neutral point natively — no Hamburg-style
zero-avoidance machinery needed.

Formulas (short Weierstrass y^2 = x^3 + a x + b; a0=1,a1=a3=a2=0,a4=a,a6=b):
  dbl  (Thm 1, eq 5):  X4 = (X^2 - a Z^2)^2 - 8 b X Z^3
                       Z4 = 4 (X^3 Z + a X Z^3 + b Z^4)
  add  (Thm 3, eq 6):  D  = X2 Z3 - Z2 X3
                       X5 = 4 b Z1 Z2^2 Z3^2 - X1 D^2
                            + 2 Z1 (X2 X3 + a Z2 Z3)(X2 Z3 + Z2 X3)
                       Z5 = Z1 D^2
  (Thm 4, eq 7 multiplicative variant also transcribed; it FAILS for base
   points with x=0 — Thm 4 excludes (X1:Z1)=(0:1), e.g. p=101's P=(0,13).
   Additive (6) is the safe default and is what the encodings use.)

Census (reference Python): x([k]P) for ALL k in [0, r] on p=97 (even order 48)
and p=101 (prime order 31), including neutral-point cases (k=0, k=r) —
0 mismatches for the additive form on both.

Encodings (single-scalar [k]P = Q, Z3 QF_BV, same Tier-1/Tier-2 discipline as
exp_b11_rcb.py):
  A  guarded affine double-and-add (the toy's build_nested structure);
  B  RCB complete strongly-unified single chain (B11's build_b_single);
  L  x-only LadderPrime ladder (Algorithm 1: cswap + dbladd per bit, no
     conditional-add mux, no inf flag, no inversions).
Target (L): cross-multiplied X2 == Qx*Z2, Z2 != 0, plus an on-curve predicate
at the final x (existential y: y^2 Z^3 = X^3 + a X Z^2 + b Z^3) to exclude
twist solutions (the Kummer line doesn't distinguish E from its twist).
Sign ambiguity (B2's note): x-only gives {d, r-d}; exact k needs one y-bit or
a second solve. Gate: x([k]P) == Qx AND on-curve (i.e. [k]P = ±Q).

Usage:  ../.venv/bin/python exp_b12_ladder.py [--timeout SEC]
"""
import argparse, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bcommon import *
from z3 import *
from exp_b11_rcb import Ctx, machinery, build_b_single

# ---------------- reference LadderPrime formulas (mod p) ----------------
def lp_dbl(X, Z, a, b, p):
    X4 = ((X * X - a * Z * Z) ** 2 - 8 * b * X * Z ** 3) % p
    Z4 = 4 * (X ** 3 * Z + a * X * Z ** 3 + b * Z ** 4) % p
    return X4, Z4

def lp_add(X3, Z3, X2, Z2, X1, Z1, a, b, p):
    D = (X2 * Z3 - Z2 * X3) % p
    X5 = (4 * b * Z1 * Z2 * Z2 * Z3 * Z3
          - X1 * D * D
          + 2 * Z1 * (X2 * X3 + a * Z2 * Z3) * (X2 * Z3 + Z2 * X3)) % p
    Z5 = Z1 * D * D % p
    return X5, Z5

def lp_add_mult(X3, Z3, X2, Z2, X1, Z1, a, b, p):
    D = (X2 * Z3 - Z2 * X3) % p
    X5 = (-4 * b * Z1 * Z2 * Z3 * (X2 * Z3 + Z2 * X3)
          + Z1 * (X2 * X3 - a * Z2 * Z3) ** 2) % p
    Z5 = X1 * D * D % p
    return X5, Z5

def ladderprime(k, xP, a, b, p, wk, add=lp_add):
    X1, Z1 = xP % p, 1
    X3, Z3 = X1, Z1
    X2, Z2 = 1, 0
    prevbit = 0
    for i in range(wk - 1, -1, -1):
        bit = (k >> i) & 1
        swap = bit ^ prevbit
        prevbit = bit
        if swap:
            X3, Z3, X2, Z2 = X2, Z2, X3, Z3
        nX3, nZ3 = add(X3, Z3, X2, Z2, X1, Z1, a, b, p)
        nX2, nZ2 = lp_dbl(X2, Z2, a, b, p)
        X3, Z3, X2, Z2 = nX3, nZ3, nX2, nZ2
    if k & 1:
        X3, Z3, X2, Z2 = X2, Z2, X3, Z3
    return X2, Z2

def census(a, b, Pt, r, p):
    wk = max(4, r.bit_length())
    out = {}
    for name, add in (("additive(6)", lp_add), ("multiplicative(7)", lp_add_mult)):
        bad = 0
        neutral = {}
        for k in range(0, r + 1):
            X2, Z2 = ladderprime(k, Pt[0], a, b, p, wk, add)
            ref = pmul(k, Pt, a, p)
            if ref is None:
                neutral[k] = (X2, Z2)
                continue
            if Z2 == 0:
                bad += 1
                continue
            x = X2 * pow(Z2, p - 2, p) % p
            if x != ref[0]:
                bad += 1
        out[name] = (bad, neutral)
        print(f"  p={p} {name}: mismatches={bad}/{r+1}  neutral(k=0,r): {neutral}")
    return out

# ---------------- Z3 builders (additive dbladd) ----------------
def lp_dbl_z(ctx, X, Z, a, b):
    X2 = ctx.fmul(X, X)
    Z2 = ctx.fmul(Z, Z)
    t = ctx.fsub(X2, ctx.fmul(a, Z2))
    t2 = ctx.fmul(t, t)
    XZ3 = ctx.fmul(X, ctx.fmul(Z2, Z))
    X4 = ctx.fsub(t2, ctx.fmul(ctx.bv(8), ctx.fmul(b, XZ3)))
    X3Z = ctx.fmul(ctx.fmul(X2, X), Z)
    Z4v = ctx.fmul(Z2, Z2)
    Z4 = ctx.fmul(ctx.bv(4), ctx.fadd(ctx.fadd(X3Z, ctx.fmul(a, XZ3)),
                                       ctx.fmul(b, Z4v)))
    return X4, Z4

def lp_add_z(ctx, X3, Z3, X2, Z2, X1, Z1, a, b):
    D = ctx.fsub(ctx.fmul(X2, Z3), ctx.fmul(Z2, X3))
    t1 = ctx.fmul(ctx.fmul(ctx.bv(4), b),
                  ctx.fmul(Z1, ctx.fmul(ctx.fmul(Z2, Z2), ctx.fmul(Z3, Z3))))
    t2 = ctx.fmul(X1, ctx.fmul(D, D))
    u = ctx.fadd(ctx.fmul(X2, X3), ctx.fmul(a, ctx.fmul(Z2, Z3)))
    v = ctx.fadd(ctx.fmul(X2, Z3), ctx.fmul(Z2, X3))
    t3 = ctx.fmul(ctx.fmul(ctx.bv(2), Z1), ctx.fmul(u, v))
    X5 = ctx.fadd(ctx.fsub(t1, t2), t3)
    Z5 = ctx.fmul(Z1, ctx.fmul(D, D))
    return X5, Z5

# Z3-builder parity check (pure-python emulation of the field ops)
def parity_check(a, b, Pt, r, p):
    class PyCtx:
        def __init__(self, p): self.p = p; self.w = 1
        def bv(self, x): return x % self.p
        def fadd(self, x, y): return (x + y) % self.p
        def fsub(self, x, y): return (x - y) % self.p
        def fmul(self, x, y): return (x * y) % self.p
    py = PyCtx(p)
    rng = __import__('random').Random(999)
    mism = 0
    for _ in range(200):
        X2 = rng.randrange(p); Z2 = rng.randrange(p)
        X3 = rng.randrange(p); Z3 = rng.randrange(p)
        z = lp_add_z(py, X3, Z3, X2, Z2, Pt[0], 1, a, b)
        r_ = lp_add(X3, Z3, X2, Z2, Pt[0], 1, a, b, p)
        if z != r_: mism += 1
        z = lp_dbl_z(py, X2, Z2, a, b)
        r_ = lp_dbl(X2, Z2, a, b, p)
        if z != r_: mism += 1
    print(f"  Z3-builder parity (200 random inputs x2): mismatches={mism}")
    return mism

# ---------------- encodings ----------------
def build_a_single(ctx, a, P, Q, nbits):
    """Guarded affine single chain (the toy's build_nested structure)."""
    bv = ctx.bv
    s = Solver()
    k = BitVec('k', nbits)
    x, y, inf = bv(0), bv(0), True
    for i in range(nbits - 1, -1, -1):
        num = ctx.fadd(ctx.fmul(ctx.fmul(bv(3), x), x), bv(a))
        den = ctx.fmul(bv(2), y)
        sl = ctx.fmul(num, ctx.finv(den))
        dx = ctx.fsub(ctx.fmul(sl, sl), ctx.fmul(bv(2), x))
        dy = ctx.fsub(ctx.fmul(sl, ctx.fsub(x, dx)), y)
        dinf = Or(inf, y == bv(0))
        cx, cy = bv(P[0]), bv(P[1])
        den = ctx.fsub(cx, dx); num = ctx.fsub(cy, dy)
        sl2 = ctx.fmul(num, ctx.finv(den))
        ax = ctx.fsub(ctx.fsub(ctx.fmul(sl2, sl2), dx), cx)
        ay = ctx.fsub(ctx.fmul(sl2, ctx.fsub(dx, ax)), dy)
        is_neg = And(dx == cx, dy == ctx.fsub(bv(0), cy))
        is_eq = And(dx == cx, dy == cy)
        num2 = ctx.fadd(ctx.fmul(ctx.fmul(bv(3), dx), dx), bv(a))
        den2 = ctx.fmul(bv(2), dy)
        sl3 = ctx.fmul(num2, ctx.finv(den2))
        bx = ctx.fsub(ctx.fsub(ctx.fmul(sl3, sl3), dx), cx)
        by = ctx.fsub(ctx.fmul(sl3, ctx.fsub(dx, bx)), dy)
        binf = Or(inf, dy == bv(0))
        cond = Extract(i, i, k) == 1
        x = If(cond, If(inf, cx, If(is_neg, bv(0), If(is_eq, bx, ax))), dx)
        y = If(cond, If(inf, cy, If(is_neg, bv(0), If(is_eq, by, ay))), dy)
        inf = If(cond, If(inf, False, If(is_neg, True, If(is_eq, binf, False))), dinf)
    s.add(Not(inf)); s.add(x == bv(Q[0])); s.add(y == bv(Q[1]))
    s.add(UGE(k, BitVecVal(1, nbits)))
    return s, (k,)

def build_ladder(ctx, a, b, P, Q, nbits):
    """x-only LadderPrime (additive dbladd) single-scalar encoding."""
    bv = ctx.bv
    a_z = bv(a); b_z = bv(b % ctx.p)
    s = Solver()
    k = BitVec('k', nbits)
    X1, Z1 = bv(P[0]), bv(1)
    X3, Z3 = X1, Z1
    X2, Z2 = bv(1), bv(0)
    prevbit = False
    for i in range(nbits - 1, -1, -1):
        bit = Extract(i, i, k) == 1
        swap = Xor(bit, prevbit)
        prevbit = bit
        nX3 = If(swap, X2, X3); nX2 = If(swap, X3, X2)
        nZ3 = If(swap, Z2, Z3); nZ2 = If(swap, Z3, Z2)
        X3, Z3, X2, Z2 = nX3, nZ3, nX2, nZ2
        sX3, sZ3 = lp_add_z(ctx, X3, Z3, X2, Z2, X1, Z1, a_z, b_z)
        dX2, dZ2 = lp_dbl_z(ctx, X2, Z2, a_z, b_z)
        X3, Z3, X2, Z2 = sX3, sZ3, dX2, dZ2
    last = Extract(0, 0, k) == 1
    X3, Z3, X2, Z2 = If(last, X2, X3), If(last, Z2, Z3), If(last, X3, X2), If(last, Z3, Z2)
    # target: x = X2/Z2 == Qx, Z2 != 0, on-curve predicate (excludes twist)
    s.add(X2 == ctx.fmul(bv(Q[0]), Z2))
    s.add(Z2 != bv(0))
    yv = BitVec('y_final', ctx.w)
    Z3v = ctx.fmul(Z2, ctx.fmul(Z2, Z2))
    lhs = ctx.fmul(ctx.fmul(yv, yv), Z3v)
    X3v = ctx.fmul(X2, ctx.fmul(X2, X2))
    rhs = ctx.fadd(ctx.fadd(X3v, ctx.fmul(ctx.fmul(a_z, X2), ctx.fmul(Z2, Z2))),
                   ctx.fmul(b_z, Z3v))
    s.add(lhs == rhs)
    s.add(UGE(k, BitVecVal(1, nbits)))
    return s, (k,)

# ---------------- harness ----------------
def run_one(name, build, ctx, a, b, P, Q, r, p, gate_kind, timeout_ms=180000):
    res = build(ctx)
    s, ks = res[0], res[1]
    def rb(model):
        kv = model.eval(ks[0], model_completion=True).as_long()
        if gate_kind == "full":
            return verify(kv, P, Q, a, p)
        # x-only gate: x([k]P) == Qx AND on-curve (i.e. [k]P = ±Q)
        R = pmul(kv, P, a, p)
        if R is None:
            return False
        return R[0] == Q[0]
    st, dt, aggs, ok = bench(name, lambda: (s, rb), timeout_ms)
    it, bo = machinery(s)
    print(f"  [{name}] ite={it} bool={bo} ops={ctx.total()} {ctx.ops}")
    return st, dt, aggs, ok, it, bo

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--timeout", type=int, default=180)
    args = ap.parse_args()
    for p in (97, 101):
        I = inst(p)
        a, b, Pt, r, d = I['a'], I['b'], (I['Px'], I['Py']), I['r'], I['d']
        Q = pmul(d, Pt, a, p)
        nbits = max(4, r.bit_length())
        print(f"\n=== instance p={p}: a={a} b={b} P={Pt} true_order={r} d={d} Q={Q} nbits={nbits} ===")
        print("census:")
        census(a, b, Pt, r, p)
        parity_check(a, b, Pt, r, p)
        print("encodings:")
        ctxA = Ctx(p)
        run_one("A  guarded affine", lambda ctx: build_a_single(ctx, a, Pt, Q, nbits),
                ctxA, a, b, Pt, Q, r, p, "full", args.timeout * 1000)
        ctxB = Ctx(p)
        run_one("B  RCB complete single chain",
                lambda ctx: build_b_single(ctx, a, (3 * b) % p, Pt, Q, nbits),
                ctxB, a, b, Pt, Q, r, p, "full", args.timeout * 1000)
        ctxL = Ctx(p)
        run_one("L  x-only LadderPrime ladder",
                lambda ctx: build_ladder(ctx, a, b, Pt, Q, nbits),
                ctxL, a, b, Pt, Q, r, p, "xonly", args.timeout * 1000)

if __name__ == "__main__":
    main()
