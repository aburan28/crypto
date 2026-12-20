#!/usr/bin/env python3
"""B13 — Montgomery/Edwards over F_{p^3} for P-256-style curves (speculative).

Wave-3 lead B13 (leads/LEADS_BATCH3.md). P-256's 2-torsion splits over F_{p^3}
(verified: disc 27(4-b^2) is a QR mod p), so a Montgomery model exists there
with E(F_p) embedded. This experiment constructs the Montgomery model for the
toy curve p=101 (a=94, b=68, order 93 — odd, so no rational 2-torsion, exactly
P-256's situation) over F_{p^3} = F_101[x]/(x^3+x+1), then measures the cost of
encoding a Montgomery-ladder step over F_{p^3} vs the F_p encodings (B11's RCB
single chain and B12's x-only LadderPrime ladder).

Reference construction (SafeCurves ladder page):
  find r with r^3 + a r + b = 0 over F_{p^3} (the 2-torsion root);
  find s with s^2 = 3 r^2 + a;
  then B*y^2 = u^3 + A u^2 + u with B = 1/s^3, A = 3r/s, u = (x-r)/s, y unchanged.
The model is verified by mapping the base point P=(0,13) to Montgomery
coordinates and checking B*y^2 == u^3 + A u^2 + u in F_{p^3}.

Census: LadderPrime's Algorithm 1 with Montgomery parameters
(a0=B, a1=0, a3=0, a2=A, a4=1, a6=0) over F_{p^3} for all k in [0, r],
verifying x([k]P) against the mapped Weierstrass reference.

Encoding: the same Algorithm 1 over F_{p^3} in Z3 QF_BV, with F_{p^3} elements
as triples of w-bit BVs and schoolbook multiplication (9 F_p mulmods) +
reduction mod x^3+x+1. Target: cross-multiplied X2 == Qu*Z2, Z2 != 0, and the
on-curve predicate at the final x with an existential base-field y:
B y^2 Z^3 = X^3 + A X^2 Z + X Z^2. A base-field y suffices because the
ladder starts in E(F_p), and it also excludes the F_p quadratic twist.
Sign ambiguity per B2 ({d, r-d}).

Usage:  ../.venv/bin/python exp_b13_fp3.py [--timeout SEC]
"""
import argparse, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bcommon import *
from z3 import *
from exp_b11_rcb import Ctx, machinery, build_b_single
from exp_b12_ladder import build_ladder

P = 101

# ---------------- F_{p^3} arithmetic over F_101[x]/(x^3+x+1) ----------------
def fadd(a, b): return tuple((a[i] + b[i]) % P for i in range(3))
def fsub(a, b): return tuple((a[i] - b[i]) % P for i in range(3))
def fmul(a, b):
    a0,a1,a2 = a; b0,b1,b2 = b
    c0 = a0*b0 % P
    c1 = (a0*b1 + a1*b0) % P
    c2 = (a0*b2 + a1*b1 + a2*b0) % P
    c3 = (a1*b2 + a2*b1) % P
    c4 = (a2*b2) % P
    # x^3 = -x-1, x^4 = -x^2-x
    return ((c0 - c3) % P, (c1 - c3 - c4) % P, (c2 - c4) % P)
def fsqr(a): return fmul(a, a)
def finv(a):
    q = P**3 - 2
    r = (1,0,0)
    base = a
    while q:
        if q & 1: r = fmul(r, base)
        base = fmul(base, base)
        q >>= 1
    return r
def fscale(a, c): return tuple((a[i] * c) % P for i in range(3))
ZERO = (0,0,0)
def is_zero(a): return a == ZERO

# ---------------- Montgomery model construction ----------------
def build_montgomery(a, b, Pt):
    """Find r (2-torsion root) and s (s^2 = 3r^2+a) over F_{p^3}; return
    (A, B, r, s) for B*y^2 = u^3 + A u^2 + u with u = (x-r)/s."""
    # discriminant QR check (splits over F_{p^3} iff QR)
    disc = (-4 * pow(a,3,P) - 27 * b * b) % P
    is_qr = pow(disc, (P-1)//2, P) == 1
    print(f"2-torsion disc QR mod {P}: {is_qr} (True => splits over F_p^3)")
    assert is_qr, "2-torsion does not split over F_p^3 — need F_p^6"
    root = None
    for a2 in range(P):
        for a1 in range(P):
            for a0 in range(P):
                r = (a0,a1,a2)
                val = fadd(fadd(fmul(fmul(r,r),r), fscale(r, a)), (b,0,0))
                if is_zero(val):
                    root = r
                    break
            if root: break
        if root: break
    print(f"root r = {root}")
    assert root is not None, "no 2-torsion root in F_p^3"
    target = fadd(fscale(fmul(root,root), 3), (a,0,0))
    s = None
    for a2 in range(P):
        for a1 in range(P):
            for a0 in range(P):
                cand = (a0,a1,a2)
                if fmul(cand,cand) == target:
                    s = cand
                    break
            if s: break
        if s: break
    print(f"s = {s}")
    assert s is not None, "no s with s^2 = 3r^2+a in F_p^3"
    s3 = fmul(fmul(s,s),s)
    B = finv(s3)
    A = fmul(fscale(root,3), finv(s))
    print(f"Montgomery model: B*y^2 = u^3 + A u^2 + u with A={A}, B={B}")
    # verify by mapping the base point
    u = fmul(fsub((Pt[0],0,0), root), finv(s))
    y = (Pt[1],0,0)
    lhs = fmul(B, fmul(y,y))
    rhs = fadd(fadd(fmul(fmul(u,u),u), fmul(A, fmul(u,u))), u)
    print(f"model check B*y^2 == u^3+A*u^2+u: {lhs == rhs}")
    assert lhs == rhs, "Montgomery model verification failed"
    return A, B, root, s

# ---------------- LadderPrime Algorithm 1 with Montgomery parameters ----------------
def lp_dbl_mont(X, Z, A, B):
    # Thm 1, eq 5 with Montgomery params (a0=B,a1=0,a3=0,a2=A,a4=1,a6=0):
    # X4 = (X^2 - Z^2)^2 ; Z4 = 4(X^3 Z + A X^2 Z^2 + X Z^3)
    X2 = fmul(X, X)
    Z2 = fmul(Z, Z)
    t = fsub(X2, Z2)
    X4 = fmul(t, t)
    X3Z = fmul(X2, fmul(X, Z))
    AX2Z2 = fmul(A, fmul(X2, Z2))
    XZ3 = fmul(X, fmul(Z2, Z))
    Z4 = fscale(fadd(fadd(X3Z, AX2Z2), XZ3), 4)
    return X4, Z4

def lp_add_mont(X3, Z3, X2, Z2, X1, Z1, A, B):
    # Thm 3, eq 6 with Montgomery params: e0=4A, e1=0, e2=0
    # X5 = 4A Z1 Z2 Z3 X2 X3 - X1 D^2 + 2 Z1 (X2 X3 + Z2 Z3)(X2 Z3 + Z2 X3)
    D = fsub(fmul(X2, Z3), fmul(Z2, X3))
    u = fadd(fmul(X2, X3), fmul(Z2, Z3))
    v = fadd(fmul(X2, Z3), fmul(Z2, X3))
    t1 = fmul(fscale(A, 4), fmul(Z1, fmul(fmul(Z2, Z3), fmul(X2, X3))))
    t2 = fmul(X1, fmul(D, D))
    t3 = fscale(fmul(Z1, fmul(u, v)), 2)
    X5 = fadd(fsub(t1, t2), t3)
    Z5 = fmul(Z1, fmul(D, D))
    return X5, Z5

def ladderprime_mont(k, xP, A, B, r, s, wk):
    # start from the MONTGOMERY representation of the base point: u = (xP-r)/s
    X1, Z1 = fmul(fsub((xP, 0, 0), r), finv(s)), (1, 0, 0)
    X3, Z3 = X1, Z1
    X2, Z2 = (1, 0, 0), ZERO
    prevbit = 0
    for i in range(wk - 1, -1, -1):
        bit = (k >> i) & 1
        swap = bit ^ prevbit
        prevbit = bit
        if swap:
            X3, Z3, X2, Z2 = X2, Z2, X3, Z3
        nX3, nZ3 = lp_add_mont(X3, Z3, X2, Z2, X1, Z1, A, B)
        nX2, nZ2 = lp_dbl_mont(X2, Z2, A, B)
        X3, Z3, X2, Z2 = nX3, nZ3, nX2, nZ2
    if k & 1:
        X3, Z3, X2, Z2 = X2, Z2, X3, Z3
    return X2, Z2

def census_mont(a, b, Pt, r, A, B, root, s):
    wk = max(4, r.bit_length())
    bad = 0
    neutral = {}
    for k in range(0, r + 1):
        X2, Z2 = ladderprime_mont(k, Pt[0], A, B, root, s, wk)
        ref = pmul(k, Pt, a, P)
        if ref is None:
            neutral[k] = (X2, Z2)
            continue
        if is_zero(Z2):
            bad += 1
            continue
        x = fmul(X2, finv(Z2))
        # map Weierstrass [k]P to Montgomery: u = (x_k - r)/s
        u_ref = fmul(fsub((ref[0],0,0), root), finv(s))
        if x != u_ref:
            bad += 1
            if bad <= 3: print(f"  k={k}: ladder x={x} vs mapped ref {u_ref}")
    print(f"census (Montgomery over F_p^3): mismatches={bad}/{r+1}  neutral(k=0,r): {neutral}")
    return bad

# ---------------- Z3 F_{p^3} arithmetic and ladder encoding ----------------
class Fp3Ctx:
    """Triples of base-field BVs; every fmul is exactly nine F_p mulmods."""
    def __init__(self, p):
        self.base = Ctx(p)
        self.p, self.w = p, self.base.w
        self.ops = self.base.ops
    def bv(self, x): return tuple(self.base.bv(v) for v in x)
    def fadd(self, a, b):
        return tuple(self.base.fadd(a[i], b[i]) for i in range(3))
    def fsub(self, a, b):
        return tuple(self.base.fsub(a[i], b[i]) for i in range(3))
    def fscale(self, a, c):
        return tuple(self.base.fmul(a[i], self.base.bv(c)) for i in range(3))
    def fmul(self, a, b):
        a0, a1, a2 = a; b0, b1, b2 = b
        m00 = self.base.fmul(a0, b0)
        m01 = self.base.fmul(a0, b1)
        m02 = self.base.fmul(a0, b2)
        m10 = self.base.fmul(a1, b0)
        m11 = self.base.fmul(a1, b1)
        m12 = self.base.fmul(a1, b2)
        m20 = self.base.fmul(a2, b0)
        m21 = self.base.fmul(a2, b1)
        m22 = self.base.fmul(a2, b2)
        c0 = m00
        c1 = self.base.fadd(m01, m10)
        c2 = self.base.fadd(self.base.fadd(m02, m11), m20)
        c3 = self.base.fadd(m12, m21)
        c4 = m22
        # x^3 = -x-1, x^4 = -x^2-x
        return (self.base.fsub(c0, c3),
                self.base.fsub(self.base.fsub(c1, c3), c4),
                self.base.fsub(c2, c4))
    def total(self): return self.base.total()

def eq3(a, b): return And(*[a[i] == b[i] for i in range(3)])
def ne3(a, b): return Or(*[a[i] != b[i] for i in range(3)])
def mux3(cond, a, b): return tuple(If(cond, a[i], b[i]) for i in range(3))

def lp_dbl_fp3_z(ctx, X, Z, A):
    X2 = ctx.fmul(X, X)
    Z2 = ctx.fmul(Z, Z)
    t = ctx.fsub(X2, Z2)
    X4 = ctx.fmul(t, t)
    X3Z = ctx.fmul(X2, ctx.fmul(X, Z))
    AX2Z2 = ctx.fmul(A, ctx.fmul(X2, Z2))
    XZ3 = ctx.fmul(X, ctx.fmul(Z2, Z))
    Z4 = ctx.fscale(ctx.fadd(ctx.fadd(X3Z, AX2Z2), XZ3), 4)
    return X4, Z4

def lp_add_fp3_z(ctx, X3, Z3, X2, Z2, X1, Z1, A):
    D = ctx.fsub(ctx.fmul(X2, Z3), ctx.fmul(Z2, X3))
    u = ctx.fadd(ctx.fmul(X2, X3), ctx.fmul(Z2, Z3))
    v = ctx.fadd(ctx.fmul(X2, Z3), ctx.fmul(Z2, X3))
    t1 = ctx.fmul(ctx.fscale(A, 4),
                  ctx.fmul(Z1, ctx.fmul(ctx.fmul(Z2, Z3), ctx.fmul(X2, X3))))
    t2 = ctx.fmul(X1, ctx.fmul(D, D))
    t3 = ctx.fscale(ctx.fmul(Z1, ctx.fmul(u, v)), 2)
    X5 = ctx.fadd(ctx.fsub(t1, t2), t3)
    Z5 = ctx.fmul(Z1, ctx.fmul(D, D))
    return X5, Z5

def parity_check_fp3(Pt, A, B, root, s):
    """Execute the Z3 builders with Python field ops and compare to the census formulas."""
    class PyCtx:
        def bv(self, x): return x
        def fadd(self, x, y): return fadd(x, y)
        def fsub(self, x, y): return fsub(x, y)
        def fmul(self, x, y): return fmul(x, y)
        def fscale(self, x, c): return fscale(x, c)
    py = PyCtx()
    rng = __import__('random').Random(1313)
    X1 = fmul(fsub((Pt[0], 0, 0), root), finv(s)); Z1 = (1, 0, 0)
    mism = 0
    for _ in range(100):
        X2 = tuple(rng.randrange(P) for _ in range(3))
        Z2 = tuple(rng.randrange(P) for _ in range(3))
        X3 = tuple(rng.randrange(P) for _ in range(3))
        Z3 = tuple(rng.randrange(P) for _ in range(3))
        if lp_add_fp3_z(py, X3, Z3, X2, Z2, X1, Z1, A) != \
           lp_add_mont(X3, Z3, X2, Z2, X1, Z1, A, B): mism += 1
        if lp_dbl_fp3_z(py, X2, Z2, A) != lp_dbl_mont(X2, Z2, A, B): mism += 1
    print(f"Z3-builder parity (100 random inputs x2): mismatches={mism}")
    return mism

def build_ladder_fp3(ctx, A, B, root, s, Pt, Q, nbits):
    """x-only Montgomery LadderPrime over F_{p^3}; scalar is the only secret input."""
    base_u = fmul(fsub((Pt[0], 0, 0), root), finv(s))
    target_u = fmul(fsub((Q[0], 0, 0), root), finv(s))
    A_z, B_z = ctx.bv(A), ctx.bv(B)
    X1, Z1 = ctx.bv(base_u), ctx.bv((1, 0, 0))
    X3, Z3 = X1, Z1
    X2, Z2 = ctx.bv((1, 0, 0)), ctx.bv(ZERO)
    solver = Solver()
    k = BitVec('k_fp3', nbits)
    prevbit = False
    for i in range(nbits - 1, -1, -1):
        bit = Extract(i, i, k) == 1
        swap = Xor(bit, prevbit)
        prevbit = bit
        X3, X2 = mux3(swap, X2, X3), mux3(swap, X3, X2)
        Z3, Z2 = mux3(swap, Z2, Z3), mux3(swap, Z3, Z2)
        X3, Z3 = lp_add_fp3_z(ctx, X3, Z3, X2, Z2, X1, Z1, A_z)
        X2, Z2 = lp_dbl_fp3_z(ctx, X2, Z2, A_z)
    last = Extract(0, 0, k) == 1
    oldX3, oldZ3, oldX2, oldZ2 = X3, Z3, X2, Z2
    X3, Z3 = mux3(last, oldX2, oldX3), mux3(last, oldZ2, oldZ3)
    X2, Z2 = mux3(last, oldX3, oldX2), mux3(last, oldZ3, oldZ2)
    solver.add(eq3(X2, ctx.fmul(ctx.bv(target_u), Z2)))
    solver.add(ne3(Z2, ctx.bv(ZERO)))
    # The subgroup is in E(F_p), so an existential base-field y is sufficient.
    y = BitVec('y_final_fp3', ctx.w)
    y3 = (y, ctx.base.bv(0), ctx.base.bv(0))
    Z2v = ctx.fmul(Z2, Z2)
    Z3v = ctx.fmul(Z2v, Z2)
    lhs = ctx.fmul(B_z, ctx.fmul(ctx.fmul(y3, y3), Z3v))
    X2v = ctx.fmul(X2, X2)
    X3v = ctx.fmul(X2v, X2)
    AX2Z = ctx.fmul(A_z, ctx.fmul(X2v, Z2))
    XZ2 = ctx.fmul(X2, Z2v)
    rhs = ctx.fadd(ctx.fadd(X3v, AX2Z), XZ2)
    solver.add(eq3(lhs, rhs))
    solver.add(UGE(k, BitVecVal(1, nbits)))
    return solver, (k,)

# ---------------- comparison harness ----------------
def run_encoding(name, solver, ks, ctx, Pt, Q, a, p, gate_kind, timeout_ms):
    def readback(model):
        kv = model.eval(ks[0], model_completion=True).as_long()
        R = pmul(kv, Pt, a, p)
        if gate_kind == "full":
            return R == Q
        return R is not None and R[0] == Q[0]
    st, dt, aggs, ok = bench(name, lambda: (solver, readback), timeout_ms)
    ite, boolean = machinery(solver)
    recovered = None
    if st == sat:
        recovered = solver.model().eval(ks[0], model_completion=True).as_long()
    print(f"  [{name}] recovered_k={recovered} gate={gate_kind} ok={ok} "
          f"ite={ite} bool={boolean} base_ops={ctx.total()} {ctx.ops}")
    return dict(name=name, status=str(st), seconds=dt, recovered_k=recovered,
                gate=gate_kind, verified=ok, tier1=aggs, ite=ite,
                bool=boolean, base_ops=ctx.total(), ops=dict(ctx.ops))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--timeout", type=int, default=180)
    args = ap.parse_args()
    a, b = 94, 68
    I = inst(101)
    Pt = (I['Px'], I['Py'])
    r = I['r']
    A, B, root, s = build_montgomery(a, b, Pt)
    bad = census_mont(a, b, Pt, r, A, B, root, s)
    assert bad == 0, "Montgomery reference census failed"
    assert parity_check_fp3(Pt, A, B, root, s) == 0, "Z3 builder parity failed"

    d = I['d']
    Q = pmul(d, Pt, a, P)
    nbits = max(4, r.bit_length())
    print(f"instance: p={P} a={a} b={b} P={Pt} order={r} Q={Q} nbits={nbits}")
    results = []
    ctxB = Ctx(P)
    solver, ks, _ = build_b_single(ctxB, a, (3 * b) % P, Pt, Q, nbits)
    results.append(run_encoding("B  RCB over F_p", solver, ks, ctxB, Pt, Q, a, P,
                                "full", args.timeout * 1000))
    ctxL = Ctx(P)
    solver, ks = build_ladder(ctxL, a, b, Pt, Q, nbits)
    results.append(run_encoding("L  LadderPrime over F_p", solver, ks, ctxL, Pt, Q, a, P,
                                "xonly", args.timeout * 1000))
    ctxM = Fp3Ctx(P)
    solver, ks = build_ladder_fp3(ctxM, A, B, root, s, Pt, Q, nbits)
    results.append(run_encoding("M  Montgomery ladder over F_p^3", solver, ks, ctxM,
                                Pt, Q, a, P, "xonly", args.timeout * 1000))
    print("summary:")
    for row in results:
        t = row['tier1']
        print(f"  {row['name']}: {row['status']} time={row['seconds']:.2f}s "
              f"nodes={t['dag_nodes']} depth={t['depth']} ops={row['base_ops']} "
              f"k={row['recovered_k']} verified={row['verified']}")

if __name__ == "__main__":
    main()
