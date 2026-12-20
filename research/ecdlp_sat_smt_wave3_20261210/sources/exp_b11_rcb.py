#!/usr/bin/env python3
"""B11 — Complete strongly-unified (RCB) relation encoding vs guarded Weierstrass.

Wave-3 lead B11 (leads/LEADS_BATCH3.md). Ground instance: the B10 p=97
multi-scalar relation ([k1]P1 + [k2]P2 == Q, P2=[7]P1, k1=13, k2=29, Q=(44,0));
plus the p=101 prime-order single-chain instance (order 31) as RCB's clean
guaranteed domain.

Variants (same instance, same Tier-1/Tier-2 metrics as exp_b569_10.py):
  A  guarded affine double-and-add x2 + guarded unknown+unknown addition
     (the B10 baseline, verbatim structure).
  C  guarded projective control: Bernstein-Lange 2007 dbl/add formulas
     (inversion-free), same guard/flag structure as A, equality tests
     cross-multiplied (state==base:  X == cx*Z and Y == cy*Z).  A->C isolates
     the coordinate/inversion axis.
  B  Renes-Costello-Batina complete strongly-unified formulas, projective,
     guard-free (EUROCRYPT 2016, ePrint 2015/1060; EFD entries add-2015-rcb
     12M+2*b3+3a, madd-2015-rcb 11M+2*b3+3a, dbl-2015-rcb 8M+3S+2*b3+3a;
     b3=3b precomputed).  C->B isolates the completeness/guard-removal axis.

Formula census (reference Python, mod p), before any encoding:
  - exhaustive verification of rcb_dbl/madd/add and bl_dbl/add against the
    affine reference (pdbl/padd) over all point pairs of each instance;
    classification: correct | exceptional ((0:0:0) output) | wrong | bad
    (invalid projective output).
  - projective-rep invariance: random non-canonical representatives (x:y:z)
    must give the same affine result.
  - B10 true-path aliveness: the k1=13 / k2=29 RCB chain states must never hit
    an exceptional pair, and the chain must land on Q.
  - p=101 (odd order 31): zero exceptional pairs expected (RCB completeness).

Encoding notes:
  - RCB chains: state (X:Y:Z) starting at O=(0:1:0); per bit: dbl-2015-rcb,
    then madd-2015-rcb of the result with the affine base point; the scalar-
    dependent outer mux stays (it encodes the addition chain itself). Removed
    vs baseline: the inf flag, is_neg/is_eq guards, nested Ifs, the redundant
    third (is_eq-branch) point formula, and every inversion.
  - final unknown+unknown addition (B): add-2015-rcb + cross-multiplied target
    constraint  FX == Qx*FZ, FY == Qy*FZ, FZ != 0  — inversion-free. Soundness:
    exceptional pairs output exactly (0:0:0) (census-verified) and dead states
    are absorbing ((0:0:0) in -> (0:0:0) out, census-verified), so FZ != 0
    keeps the encoding exact even on the even-order p=97 instance.
  - verification gate: coordinate-only — [k1]P1+[k2]P2 recomputed from model
    values in the affine reference and compared to Q. No secret-scalar access
    inside any solver.
"""
import sys, random, time
sys.path.insert(0, '.')
from bcommon import *
from z3 import *

# ---------------- instances ----------------
I97 = inst(97)    # a=73 b=68 P=(4,6) true order 48 d=21  (EVEN order)
I101 = inst(101)  # a=94 b=68 P=(0,13) true order 31 d=11 (PRIME order)

def all_points(a, b, p):
    pts = set()
    for xx in range(p):
        rhs = (pow(xx, 3, p) + a * xx + b) % p
        for yy in range(p):
            if yy * yy % p == rhs:
                pts.add((xx, yy))
    return pts

# ---------------- reference implementations (EFD-verbatim, mod p) ----------------
# RCB 2015 (b3 = 3b). Transcriptions of EFD entries add-2015-rcb,
# madd-2015-rcb (Z2=1), dbl-2015-rcb. Squarings written as x*x.

def rcb_dbl(X1, Y1, Z1, a, b3, p):
    t0 = X1 * X1 % p
    t1 = Y1 * Y1 % p
    t2 = Z1 * Z1 % p
    t3 = X1 * Y1 % p
    t3 = (t3 + t3) % p
    Z3 = X1 * Z1 % p
    Z3 = (Z3 + Z3) % p
    X3 = a * Z3 % p
    Y3 = b3 * t2 % p
    Y3 = (X3 + Y3) % p
    X3 = (t1 - Y3) % p
    Y3 = (t1 + Y3) % p
    Y3 = X3 * Y3 % p
    X3 = t3 * X3 % p
    Z3 = b3 * Z3 % p
    t2 = a * t2 % p
    t3 = (t0 - t2) % p
    t3 = a * t3 % p
    t3 = (t3 + Z3) % p
    Z3 = (t0 + t0) % p
    t0 = (Z3 + t0) % p
    t0 = (t0 + t2) % p
    t0 = t0 * t3 % p
    Y3 = (Y3 + t0) % p
    t2 = Y1 * Z1 % p
    t2 = (t2 + t2) % p
    t0 = t2 * t3 % p
    X3 = (X3 - t0) % p
    Z3 = t2 * t1 % p
    Z3 = (Z3 + Z3) % p
    Z3 = (Z3 + Z3) % p
    return X3, Y3, Z3

def rcb_add(X1, Y1, Z1, X2, Y2, Z2, a, b3, p):
    t0 = X1 * X2 % p
    t1 = Y1 * Y2 % p
    t2 = Z1 * Z2 % p
    t3 = (X1 + Y1) * (X2 + Y2) % p
    t4 = (t0 + t1) % p
    t3 = (t3 - t4) % p                      # t3 = X1Y2 + X2Y1
    t4 = (X1 + Z1) * (X2 + Z2) % p
    t5 = (t0 + t2) % p
    t4 = (t4 - t5) % p                      # t4 = X1Z2 + X2Z1
    t5 = (Y1 + Z1) * (Y2 + Z2) % p
    X3 = (Y2 + Z2) % p
    t5 = (t5 - (t1 + t2) % p) % p           # t5 = Y1Z2 + Y2Z1
    Z3 = a * t4 % p
    X3 = b3 * t2 % p
    Z3 = (X3 + Z3) % p
    X3 = (t1 - Z3) % p
    Z3 = (t1 + Z3) % p
    Y3 = X3 * Z3 % p
    t1 = (t0 + t0) % p
    t1 = (t1 + t0) % p                      # t1 = 3*X1X2
    t2 = a * t2 % p
    t4 = b3 * t4 % p
    t1 = (t1 + t2) % p                      # t1 = 3X1X2 + aZ1Z2
    t2 = (t0 - t2) % p
    t2 = a * t2 % p                         # t2 = aX1X2 - a^2 Z1Z2
    t4 = (t4 + t2) % p                      # t4 = aX1X2 + 3b(X1Z2+X2Z1) - a^2 Z1Z2
    t0 = t1 * t4 % p
    Y3 = (Y3 + t0) % p
    t0 = t5 * t4 % p
    X3 = t3 * X3 % p
    X3 = (X3 - t0) % p
    t0 = t3 * t1 % p
    Z3 = t5 * Z3 % p
    Z3 = (Z3 + t0) % p
    return X3, Y3, Z3

def rcb_madd(X1, Y1, Z1, x2, y2, a, b3, p):
    """madd-2015-rcb: Z2=1 specialization."""
    t0 = X1 * x2 % p
    t1 = Y1 * y2 % p
    t3 = (x2 + y2) * (X1 + Y1) % p
    t4 = (t0 + t1) % p
    t3 = (t3 - t4) % p                      # t3 = X1Y2 + X2Y1
    t4 = (x2 * Z1 + X1) % p                 # t4 = X1Z2 + X2Z1
    t5 = (y2 * Z1 + Y1) % p                 # t5 = Y1Z2 + Y2Z1
    Z3 = a * t4 % p
    X3 = b3 * Z1 % p
    Z3 = (X3 + Z3) % p
    X3 = (t1 - Z3) % p
    Z3 = (t1 + Z3) % p
    Y3 = X3 * Z3 % p
    t1 = (t0 + t0) % p
    t1 = (t1 + t0) % p                      # t1 = 3X1X2
    t2 = a * Z1 % p
    t4 = b3 * t4 % p
    t1 = (t1 + t2) % p
    t2 = (t0 - t2) % p
    t2 = a * t2 % p
    t4 = (t4 + t2) % p
    t0 = t1 * t4 % p
    Y3 = (Y3 + t0) % p
    t0 = t5 * t4 % p
    X3 = t3 * X3 % p
    X3 = (X3 - t0) % p
    t0 = t3 * t1 % p
    Z3 = t5 * Z3 % p
    Z3 = (Z3 + t0) % p
    return X3, Y3, Z3

# BL 2007 (incomplete, strongly unified; the guarded-projective control C).
def bl_dbl(X1, Y1, Z1, a, p):
    XX = X1 * X1 % p
    ZZ = Z1 * Z1 % p
    w = (a * ZZ + 3 * XX) % p
    s = 2 * Y1 * Z1 % p
    ss = s * s % p
    sss = s * ss % p
    R = Y1 * s % p
    RR = R * R % p
    B = ((X1 + R) * (X1 + R) - XX - RR) % p
    h = (w * w - 2 * B) % p
    X3 = h * s % p
    Y3 = (w * (B - h) - 2 * RR) % p
    Z3 = sss
    return X3, Y3, Z3

def bl_add(X1, Y1, Z1, X2, Y2, Z2, a, p):
    U1 = X1 * Z2 % p
    U2 = X2 * Z1 % p
    S1 = Y1 * Z2 % p
    S2 = Y2 * Z1 % p
    ZZ = Z1 * Z2 % p
    T = (U1 + U2) % p
    TT = T * T % p
    M = (S1 + S2) % p
    R = (TT - U1 * U2 + a * ZZ * ZZ) % p
    F = ZZ * M % p
    L = M * F % p
    LL = L * L % p
    G = ((T + L) * (T + L) - TT - LL) % p
    W = (2 * R * R - G) % p
    X3 = 2 * F * W % p
    Y3 = (R * (G - 2 * W) - 2 * LL) % p
    Z3 = 4 * F * F * F % p
    return X3, Y3, Z3

# ---------------- projective -> affine classification ----------------
EXC = 'EXC'   # (0:0:0) exceptional output
BAD = 'BAD'   # invalid projective output (Z3==0, X3!=0)
def dehomog(X3, Y3, Z3, p):
    """(0,0,0) -> EXC ; Z3==0 (with X3==0) -> None (O) ; else affine point."""
    if X3 == 0 and Y3 == 0 and Z3 == 0:
        return EXC
    if Z3 == 0:
        return BAD if X3 != 0 else None
    iz = pow(Z3, p - 2, p)
    return (X3 * iz % p, Y3 * iz % p)

def matches(got, ref, p):
    if got in (EXC, BAD):
        return False
    if ref is None:          # expected O
        return got is None
    return got == ref

# ---------------- formula census ----------------
def census(a, b, p, label, include_bl=True):
    b3 = (3 * b) % p
    pts = sorted(all_points(a, b, p))
    print(f"\n=== census {label}: p={p} a={a} b={b}  #E(F_p)={len(pts)+1} (affine {len(pts)} + O) ===")
    rng = random.Random(12345)
    # doubling
    fns = [('rcb_dbl', lambda X, Y, Z: rcb_dbl(X, Y, Z, a, b3, p)),
           ('rcb_madd', None),   # madd is an addition; checked below
           ]
    if include_bl:
        fns.append(('bl_dbl', lambda X, Y, Z: bl_dbl(X, Y, Z, a, p)))
    for name, fn in fns:
        if fn is None: continue
        exc = wrong = bad = 0
        for (x, y) in pts:
            ref = pdbl((x, y), a, p)
            got = dehomog(*fn(x, y, 1), p)
            if got is EXC: exc += 1
            elif got is BAD: bad += 1
            elif not matches(got, ref, p): wrong += 1
        print(f"  {name}: dbl  exceptional={exc}/{len(pts)}  wrong={wrong}  bad={bad}")
    # addition (all ordered pairs, canonical reps)
    add_fns = [('rcb_add', lambda P1, P2: rcb_add(P1[0], P1[1], 1, P2[0], P2[1], 1, a, b3, p)),
               ('rcb_madd', lambda P1, P2: rcb_madd(P1[0], P1[1], 1, P2[0], P2[1], a, b3, p))]
    if include_bl:
        add_fns.append(('bl_add', lambda P1, P2: bl_add(P1[0], P1[1], 1, P2[0], P2[1], 1, a, p)))
    for name, fn in add_fns:
        exc = wrong = bad = 0
        for P1 in pts:
            for P2 in pts:
                ref = padd(P1, P2, a, p)
                got = dehomog(*fn(P1, P2), p)
                if got is EXC: exc += 1
                elif got is BAD: bad += 1
                elif not matches(got, ref, p): wrong += 1
        n = len(pts) ** 2
        print(f"  {name}: add  exceptional={exc}/{n}  wrong={wrong}  bad={bad}")
    # projective-rep invariance (random non-canonical representatives).
    # Compare scaled output against the CANONICAL output (both EXC, or same
    # affine point) — EXC is legitimate on exceptional pairs, not a failure.
    inv_fail = 0
    for _ in range(300):
        P1 = rng.choice(pts); P2 = rng.choice(pts)
        l1 = rng.randrange(1, p); l2 = rng.randrange(1, p)
        for fn_can, fn_sc in (
            (lambda: rcb_add(P1[0], P1[1], 1, P2[0], P2[1], 1, a, b3, p),
             lambda: rcb_add(P1[0]*l1 % p, P1[1]*l1 % p, l1,
                             P2[0]*l2 % p, P2[1]*l2 % p, l2, a, b3, p)),
            (lambda: rcb_dbl(P1[0], P1[1], 1, a, b3, p),
             lambda: rcb_dbl(P1[0]*l1 % p, P1[1]*l1 % p, l1, a, b3, p)),
            (lambda: rcb_madd(P1[0], P1[1], 1, P2[0], P2[1], a, b3, p),
             lambda: rcb_madd(P1[0]*l1 % p, P1[1]*l1 % p, l1, P2[0], P2[1], a, b3, p)),
        ):
            can = dehomog(*fn_can(), p)
            sc = dehomog(*fn_sc(), p)
            ok = (can is EXC and sc is EXC) or (can == sc) or \
                 (can is None and sc is None) or (can not in (EXC, BAD, None) and can == sc)
            if not ok:
                inv_fail += 1
                print(f"    INV FAIL: canonical={can} scaled={sc}")
    print(f"  projective-rep invariance (300 random reps x 3 formulas): failures={inv_fail}")
    # Z3-builder parity: the Z3 transcriptions (rcb_dbl_z/rcb_madd_z/rcb_add_z)
    # must agree with the reference builders on every pair, under canonical and
    # scaled representatives. Pure-python emulation of the field ops.
    class PyCtx:
        def __init__(self, p): self.p = p; self.w = 1
        def bv(self, x): return x % self.p
        def fadd(self, x, y): return (x + y) % self.p
        def fsub(self, x, y): return (x - y) % self.p
        def fmul(self, x, y): return (x * y) % self.p
    py = PyCtx(p)
    mism = 0
    for P1 in pts:
        for P2 in pts:
            l1 = 1 + (P1[0] + P2[1]) % (p - 1)
            l2 = 1 + (P1[1] + P2[0]) % (p - 1)
            z = rcb_add_z(py, P1[0]*l1 % p, P1[1]*l1 % p, l1,
                          P2[0]*l2 % p, P2[1]*l2 % p, l2, a, b3)
            r = rcb_add(P1[0], P1[1], 1, P2[0], P2[1], 1, a, b3, p)
            if dehomog(*z, p) != dehomog(*r, p): mism += 1
            z = rcb_dbl_z(py, P1[0]*l1 % p, P1[1]*l1 % p, l1, a, b3)
            r = rcb_dbl(P1[0], P1[1], 1, a, b3, p)
            if dehomog(*z, p) != dehomog(*r, p): mism += 1
            z = rcb_madd_z(py, P1[0]*l1 % p, P1[1]*l1 % p, l1, P2[0], P2[1], a, b3)
            r = rcb_madd(P1[0], P1[1], 1, P2[0], P2[1], a, b3, p)
            if dehomog(*z, p) != dehomog(*r, p): mism += 1
    print(f"  Z3-builder parity (all pairs, scaled reps): mismatches={mism}")
    return pts

def chain_rcb_ref(k, base, a, b, p):
    """Reference simulation of the RCB chain (double-and-add, MSB-first).
    Returns (final_projective, n_exceptional_hits)."""
    b3 = (3 * b) % p
    nbits = max(4, (k).bit_length())
    X, Y, Z = 0, 1, 0          # O = (0:1:0)
    exc = 0
    for i in range(nbits - 1, -1, -1):
        dX, dY, dZ = rcb_dbl(X, Y, Z, a, b3, p)
        if (dX, dY, dZ) == (0, 0, 0): exc += 1
        if (k >> i) & 1:
            aX, aY, aZ = rcb_madd(dX, dY, dZ, base[0], base[1], a, b3, p)
            if (aX, aY, aZ) == (0, 0, 0): exc += 1
            X, Y, Z = aX, aY, aZ
        else:
            X, Y, Z = dX, dY, dZ
    return (X, Y, Z), exc

# ---------------- Z3 encoding helpers ----------------
class Ctx:
    def __init__(self, p):
        self.w, self._bv, self._fadd, self._fsub, self._fmul, self._finv = field_ops(p)
        self.p = p
        self.ops = dict(fadd=0, fsub=0, fmul=0, finv=0)
    def _c(self, k): self.ops[k] += 1
    def bv(self, x): return self._bv(x)
    def fadd(self, x, y): self._c('fadd'); return self._fadd(x, y)
    def fsub(self, x, y): self._c('fsub'); return self._fsub(x, y)
    def fmul(self, x, y): self._c('fmul'); return self._fmul(x, y)
    def finv(self, x):
        self._c('finv'); return self._finv(x)
    def total(self): return sum(self.ops.values())

def machinery(solver):
    """ITE/Bool node census over assertions (as exp_b569_10.py)."""
    it = [0]; bo = [0]; seen = set()
    ITE = getattr(__import__('z3'), 'Z3_OP_ITE', -12345)
    def walk(e):
        i = e.get_id()
        if i in seen: return
        seen.add(i)
        try:
            if e.decl().kind() == ITE: it[0] += 1
            if e.sort().kind() == Z3_BOOL_SORT: bo[0] += 1
        except Exception:
            pass
        for c in e.children(): walk(c)
    for c in solver.assertions(): walk(c)
    return it[0], bo[0]

# ---------------- Z3 projective formula builders (RCB) ----------------
def rcb_dbl_z(ctx, X, Y, Z, a, b3):
    bv = ctx.bv
    t0 = ctx.fmul(X, X)
    t1 = ctx.fmul(Y, Y)
    t2 = ctx.fmul(Z, Z)
    t3 = ctx.fmul(X, Y)
    t3 = ctx.fadd(t3, t3)
    Z3 = ctx.fmul(X, Z)
    Z3 = ctx.fadd(Z3, Z3)
    X3 = ctx.fmul(a, Z3)
    Y3 = ctx.fmul(b3, t2)
    Y3 = ctx.fadd(X3, Y3)
    X3 = ctx.fsub(t1, Y3)
    Y3 = ctx.fadd(t1, Y3)
    Y3 = ctx.fmul(X3, Y3)
    X3 = ctx.fmul(t3, X3)
    Z3 = ctx.fmul(b3, Z3)
    t2 = ctx.fmul(a, t2)
    t3 = ctx.fsub(t0, t2)
    t3 = ctx.fmul(a, t3)
    t3 = ctx.fadd(t3, Z3)
    Z3 = ctx.fadd(t0, t0)
    t0 = ctx.fadd(Z3, t0)
    t0 = ctx.fadd(t0, t2)
    t0 = ctx.fmul(t0, t3)
    Y3 = ctx.fadd(Y3, t0)
    t2 = ctx.fmul(Y, Z)
    t2 = ctx.fadd(t2, t2)
    t0 = ctx.fmul(t2, t3)
    X3 = ctx.fsub(X3, t0)
    Z3 = ctx.fmul(t2, t1)
    Z3 = ctx.fadd(Z3, Z3)
    Z3 = ctx.fadd(Z3, Z3)
    return X3, Y3, Z3

def rcb_madd_z(ctx, X, Y, Z, cx, cy, a, b3):
    bv = ctx.bv
    t0 = ctx.fmul(X, cx)
    t1 = ctx.fmul(Y, cy)
    t3 = ctx.fmul(ctx.fadd(cx, cy), ctx.fadd(X, Y))
    t4 = ctx.fadd(t0, t1)
    t3 = ctx.fsub(t3, t4)                    # X1Y2 + X2Y1
    t4 = ctx.fadd(ctx.fmul(cx, Z), X)        # X1Z2 + X2Z1
    t5 = ctx.fadd(ctx.fmul(cy, Z), Y)        # Y1Z2 + Y2Z1
    Z3 = ctx.fmul(a, t4)
    X3 = ctx.fmul(b3, Z)
    Z3 = ctx.fadd(X3, Z3)
    X3 = ctx.fsub(t1, Z3)
    Z3 = ctx.fadd(t1, Z3)
    Y3 = ctx.fmul(X3, Z3)
    t1 = ctx.fadd(t0, t0)
    t1 = ctx.fadd(t1, t0)                    # 3X1X2
    t2 = ctx.fmul(a, Z)
    t4 = ctx.fmul(b3, t4)
    t1 = ctx.fadd(t1, t2)
    t2 = ctx.fsub(t0, t2)
    t2 = ctx.fmul(a, t2)
    t4 = ctx.fadd(t4, t2)
    t0 = ctx.fmul(t1, t4)
    Y3 = ctx.fadd(Y3, t0)
    t0 = ctx.fmul(t5, t4)
    X3 = ctx.fmul(t3, X3)
    X3 = ctx.fsub(X3, t0)
    t0 = ctx.fmul(t3, t1)
    Z3 = ctx.fmul(t5, Z3)
    Z3 = ctx.fadd(Z3, t0)
    return X3, Y3, Z3

def rcb_add_z(ctx, X1, Y1, Z1, X2, Y2, Z2, a, b3):
    t0 = ctx.fmul(X1, X2)
    t1 = ctx.fmul(Y1, Y2)
    t2 = ctx.fmul(Z1, Z2)
    t3 = ctx.fmul(ctx.fadd(X1, Y1), ctx.fadd(X2, Y2))
    t4 = ctx.fadd(t0, t1)
    t3 = ctx.fsub(t3, t4)                    # X1Y2 + X2Y1
    t4 = ctx.fmul(ctx.fadd(X1, Z1), ctx.fadd(X2, Z2))
    t5 = ctx.fadd(t0, t2)
    t4 = ctx.fsub(t4, t5)                    # X1Z2 + X2Z1
    t5 = ctx.fmul(ctx.fadd(Y1, Z1), ctx.fadd(Y2, Z2))
    X3 = ctx.fadd(Y2, Z2)
    t5 = ctx.fsub(t5, ctx.fadd(t1, t2))      # Y1Z2 + Y2Z1
    Z3 = ctx.fmul(a, t4)
    X3 = ctx.fmul(b3, t2)
    Z3 = ctx.fadd(X3, Z3)
    X3 = ctx.fsub(t1, Z3)
    Z3 = ctx.fadd(t1, Z3)
    Y3 = ctx.fmul(X3, Z3)
    t1 = ctx.fadd(t0, t0)
    t1 = ctx.fadd(t1, t0)                    # 3X1X2
    t2 = ctx.fmul(a, t2)
    t4 = ctx.fmul(b3, t4)
    t1 = ctx.fadd(t1, t2)
    t2 = ctx.fsub(t0, t2)
    t2 = ctx.fmul(a, t2)
    t4 = ctx.fadd(t4, t2)
    t0 = ctx.fmul(t1, t4)
    Y3 = ctx.fadd(Y3, t0)
    t0 = ctx.fmul(t5, t4)
    X3 = ctx.fmul(t3, X3)
    X3 = ctx.fsub(X3, t0)
    t0 = ctx.fmul(t3, t1)
    Z3 = ctx.fmul(t5, Z3)
    Z3 = ctx.fadd(Z3, t0)
    return X3, Y3, Z3

# ---------------- Z3 projective formula builders (BL 2007, control C) ----------------
def bl_dbl_z(ctx, X, Y, Z, a):
    XX = ctx.fmul(X, X)
    ZZ = ctx.fmul(Z, Z)
    w = ctx.fadd(ctx.fmul(a, ZZ), ctx.fmul(ctx.bv(3), XX))
    s = ctx.fmul(ctx.fmul(ctx.bv(2), Y), Z)
    ss = ctx.fmul(s, s)
    sss = ctx.fmul(s, ss)
    R = ctx.fmul(Y, s)
    RR = ctx.fmul(R, R)
    XpR = ctx.fadd(X, R)
    B = ctx.fsub(ctx.fsub(ctx.fmul(XpR, XpR), XX), RR)
    h = ctx.fsub(ctx.fmul(w, w), ctx.fmul(ctx.bv(2), B))
    X3 = ctx.fmul(h, s)
    Y3 = ctx.fsub(ctx.fmul(w, ctx.fsub(B, h)), ctx.fmul(ctx.bv(2), RR))
    Z3 = sss
    return X3, Y3, Z3

def bl_add_m1_z(ctx, X1, Y1, Z1, cx, cy, a):
    """bl_add with Z2=1 (affine addend)."""
    U1 = X1
    U2 = ctx.fmul(cx, Z1)
    S1 = Y1
    S2 = ctx.fmul(cy, Z1)
    ZZ = Z1
    T = ctx.fadd(U1, U2)
    TT = ctx.fmul(T, T)
    M = ctx.fadd(S1, S2)
    R = ctx.fsub(ctx.fadd(TT, ctx.fmul(a, ctx.fmul(ZZ, ZZ))), ctx.fmul(U1, U2))
    F = ctx.fmul(ZZ, M)
    L = ctx.fmul(M, F)
    LL = ctx.fmul(L, L)
    TpL = ctx.fadd(T, L)
    G = ctx.fsub(ctx.fsub(ctx.fmul(TpL, TpL), TT), LL)
    W = ctx.fsub(ctx.fmul(ctx.bv(2), ctx.fmul(R, R)), G)
    X3 = ctx.fmul(ctx.fmul(ctx.bv(2), F), W)
    Y3 = ctx.fsub(ctx.fmul(R, ctx.fsub(G, ctx.fmul(ctx.bv(2), W))), ctx.fmul(ctx.bv(2), LL))
    Z3 = ctx.fmul(ctx.fmul(ctx.bv(4), F), ctx.fmul(F, F))
    return X3, Y3, Z3

def bl_add_z(ctx, X1, Y1, Z1, X2, Y2, Z2, a):
    U1 = ctx.fmul(X1, Z2)
    U2 = ctx.fmul(X2, Z1)
    S1 = ctx.fmul(Y1, Z2)
    S2 = ctx.fmul(Y2, Z1)
    ZZ = ctx.fmul(Z1, Z2)
    T = ctx.fadd(U1, U2)
    TT = ctx.fmul(T, T)
    M = ctx.fadd(S1, S2)
    R = ctx.fsub(ctx.fadd(TT, ctx.fmul(a, ctx.fmul(ZZ, ZZ))), ctx.fmul(U1, U2))
    F = ctx.fmul(ZZ, M)
    L = ctx.fmul(M, F)
    LL = ctx.fmul(L, L)
    TpL = ctx.fadd(T, L)
    G = ctx.fsub(ctx.fsub(ctx.fmul(TpL, TpL), TT), LL)
    W = ctx.fsub(ctx.fmul(ctx.bv(2), ctx.fmul(R, R)), G)
    X3 = ctx.fmul(ctx.fmul(ctx.bv(2), F), W)
    Y3 = ctx.fsub(ctx.fmul(R, ctx.fsub(G, ctx.fmul(ctx.bv(2), W))), ctx.fmul(ctx.bv(2), LL))
    Z3 = ctx.fmul(ctx.fmul(ctx.bv(4), F), ctx.fmul(F, F))
    return X3, Y3, Z3

# ---------------- variant A: guarded affine (B10 baseline) ----------------
def build_a(ctx, a, Pt, P2, Q2, nbits):
    bv = ctx.bv
    s = Solver()
    k1 = BitVec('k1', nbits); k2 = BitVec('k2', nbits)
    def chain(kk, base):
        x, y, inf = bv(0), bv(0), True
        for i in range(nbits - 1, -1, -1):
            num = ctx.fadd(ctx.fmul(ctx.fmul(bv(3), x), x), bv(a))
            den = ctx.fmul(bv(2), y)
            sl = ctx.fmul(num, ctx.finv(den))
            dx = ctx.fsub(ctx.fmul(sl, sl), ctx.fmul(bv(2), x))
            dy = ctx.fsub(ctx.fmul(sl, ctx.fsub(x, dx)), y)
            dinf = Or(inf, y == bv(0))
            cx, cy = bv(base[0]), bv(base[1])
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
            cond = Extract(i, i, kk) == 1
            x = If(cond, If(inf, cx, If(is_neg, bv(0), If(is_eq, bx, ax))), dx)
            y = If(cond, If(inf, cy, If(is_neg, bv(0), If(is_eq, by, ay))), dy)
            inf = If(cond, If(inf, False, If(is_neg, True, If(is_eq, binf, False))), dinf)
        return x, y, inf
    x1, y1, i1 = chain(k1, Pt)
    x2, y2, i2 = chain(k2, P2)
    den = ctx.fsub(x2, x1); num = ctx.fsub(y2, y1)
    sl = ctx.fmul(num, ctx.finv(den))
    xf = ctx.fsub(ctx.fsub(ctx.fmul(sl, sl), x1), x2)
    yf = ctx.fsub(ctx.fmul(sl, ctx.fsub(x1, xf)), y1)
    is_neg = And(x1 == x2, y1 == ctx.fsub(bv(0), y2))
    is_eq = And(x1 == x2, y1 == y2)
    num2 = ctx.fadd(ctx.fmul(ctx.fmul(bv(3), x1), x1), bv(a))
    den2 = ctx.fmul(bv(2), y1)
    sl3 = ctx.fmul(num2, ctx.finv(den2))
    bx = ctx.fsub(ctx.fsub(ctx.fmul(sl3, sl3), x1), x2)
    by = ctx.fsub(ctx.fmul(sl3, ctx.fsub(x1, bx)), y1)
    XF = If(i1, x2, If(i2, x1, If(is_neg, bv(0), If(is_eq, bx, xf))))
    YF = If(i1, y2, If(i2, y1, If(is_neg, bv(0), If(is_eq, by, yf))))
    IF_ = If(i1, i2, If(i2, i1, If(is_neg, True, False)))
    s.add(Not(IF_)); s.add(XF == bv(Q2[0])); s.add(YF == bv(Q2[1]))
    s.add(UGE(k1, BitVecVal(1, nbits))); s.add(UGE(k2, BitVecVal(1, nbits)))
    return s, (k1, k2)

# ---------------- variant C: guarded projective (BL-2007 control) ----------------
def build_c(ctx, a, Pt, P2, Q2, nbits):
    bv = ctx.bv
    s = Solver()
    k1 = BitVec('k1', nbits); k2 = BitVec('k2', nbits)
    def chain(kk, base):
        X, Y, Z = bv(0), bv(1), bv(0)   # O = (0:1:0)
        inf = True
        for i in range(nbits - 1, -1, -1):
            dX, dY, dZ = bl_dbl_z(ctx, X, Y, Z, bv(a))
            dinf = Or(inf, Y == bv(0))
            cx, cy = bv(base[0]), bv(base[1])
            aX, aY, aZ = bl_add_m1_z(ctx, dX, dY, dZ, cx, cy, bv(a))
            ex = ctx.fmul(cx, dZ); ey = ctx.fmul(cy, dZ)
            is_eq = And(dX == ex, dY == ey)
            is_neg = And(dX == ex, dY == ctx.fsub(bv(0), ey))
            bX, bY, bZ = bl_dbl_z(ctx, dX, dY, dZ, bv(a))
            binf = Or(inf, dY == bv(0))
            cond = Extract(i, i, kk) == 1
            X = If(cond, If(inf, cx, If(is_neg, bv(0), If(is_eq, bX, aX))), dX)
            Y = If(cond, If(inf, cy, If(is_neg, bv(0), If(is_eq, bY, aY))), dY)
            Z = If(cond, If(inf, bv(1), If(is_neg, bv(0), If(is_eq, bZ, aZ))), dZ)
            inf = If(cond, If(inf, False, If(is_neg, True, If(is_eq, binf, False))), dinf)
        return X, Y, Z, inf
    X1, Y1, Z1, i1 = chain(k1, Pt)
    X2, Y2, Z2, i2 = chain(k2, P2)
    FX, FY, FZ = bl_add_z(ctx, X1, Y1, Z1, X2, Y2, Z2, bv(a))
    u1 = ctx.fmul(X1, Z2); u2 = ctx.fmul(X2, Z1)
    v1 = ctx.fmul(Y1, Z2); v2 = ctx.fmul(Y2, Z1)
    is_eq = And(u1 == u2, v1 == v2)
    is_neg = And(u1 == u2, v1 == ctx.fsub(bv(0), v2))
    bX, bY, bZ = bl_dbl_z(ctx, X1, Y1, Z1, bv(a))
    XF = If(i1, X2, If(i2, X1, If(is_neg, bv(0), If(is_eq, bX, FX))))
    YF = If(i1, Y2, If(i2, Y1, If(is_neg, bv(0), If(is_eq, bY, FY))))
    ZF = If(i1, Z2, If(i2, Z1, If(is_neg, bv(0), If(is_eq, bZ, FZ))))
    IF_ = If(i1, i2, If(i2, i1, If(is_neg, True, False)))
    s.add(Not(IF_))
    s.add(XF == ctx.fmul(bv(Q2[0]), ZF))
    s.add(YF == ctx.fmul(bv(Q2[1]), ZF))
    s.add(ZF != bv(0))
    s.add(UGE(k1, BitVecVal(1, nbits))); s.add(UGE(k2, BitVecVal(1, nbits)))
    return s, (k1, k2)

# ---------------- variant B: RCB complete strongly-unified, guard-free ----------------
def build_b(ctx, a, b3, Pt, P2, Q2, nbits):
    """Multi-scalar B10 instance with RCB formulas, no guards, no flags.
    b3 = (3*b) mod p, pre-reduced to fit the BV width."""
    bv = ctx.bv
    a_z = bv(a)
    b3_z = bv(b3)
    s = Solver()
    k1 = BitVec('k1', nbits); k2 = BitVec('k2', nbits)
    def chain(kk, base):
        X, Y, Z = bv(0), bv(1), bv(0)   # O = (0:1:0)
        for i in range(nbits - 1, -1, -1):
            dX, dY, dZ = rcb_dbl_z(ctx, X, Y, Z, a_z, b3_z)
            aX, aY, aZ = rcb_madd_z(ctx, dX, dY, dZ, bv(base[0]), bv(base[1]), a_z, b3_z)
            cond = Extract(i, i, kk) == 1
            X = If(cond, aX, dX)
            Y = If(cond, aY, dY)
            Z = If(cond, aZ, dZ)
        return X, Y, Z
    X1, Y1, Z1 = chain(k1, Pt)
    X2, Y2, Z2 = chain(k2, P2)
    FX, FY, FZ = rcb_add_z(ctx, X1, Y1, Z1, X2, Y2, Z2, a_z, b3_z)
    s.add(FX == ctx.fmul(bv(Q2[0]), FZ))
    s.add(FY == ctx.fmul(bv(Q2[1]), FZ))
    s.add(FZ != bv(0))
    s.add(UGE(k1, BitVecVal(1, nbits))); s.add(UGE(k2, BitVecVal(1, nbits)))
    return s, (k1, k2), (FX, FY, FZ)

def build_b2(ctx, a, b, Pt, P2, Q2, nbits):
    """B + final on-curve predicate strengthening (connects to B5).
    FY^2*FZ == FX^3 + a*FX*FZ^2 + b*FZ^3 at the unknown+unknown output."""
    bv = ctx.bv
    a_z = bv(a)
    b3_z = bv((3 * b) % ctx.p)
    b_z = bv(b % ctx.p)
    s = Solver()
    k1 = BitVec('k1', nbits); k2 = BitVec('k2', nbits)
    def chain(kk, base):
        X, Y, Z = bv(0), bv(1), bv(0)
        for i in range(nbits - 1, -1, -1):
            dX, dY, dZ = rcb_dbl_z(ctx, X, Y, Z, a_z, b3_z)
            aX, aY, aZ = rcb_madd_z(ctx, dX, dY, dZ, bv(base[0]), bv(base[1]), a_z, b3_z)
            cond = Extract(i, i, kk) == 1
            X = If(cond, aX, dX)
            Y = If(cond, aY, dY)
            Z = If(cond, aZ, dZ)
        return X, Y, Z
    X1, Y1, Z1 = chain(k1, Pt)
    X2, Y2, Z2 = chain(k2, P2)
    FX, FY, FZ = rcb_add_z(ctx, X1, Y1, Z1, X2, Y2, Z2, a_z, b3_z)
    s.add(FX == ctx.fmul(bv(Q2[0]), FZ))
    s.add(FY == ctx.fmul(bv(Q2[1]), FZ))
    s.add(FZ != bv(0))
    # on-curve predicate at the final point (B5-style strengthening)
    FX2 = ctx.fmul(FX, FX)
    FX3 = ctx.fmul(FX2, FX)
    FZ2 = ctx.fmul(FZ, FZ)
    FZ3 = ctx.fmul(FZ2, FZ)
    lhs = ctx.fmul(ctx.fmul(FY, FY), FZ)
    rhs = ctx.fadd(ctx.fadd(FX3, ctx.fmul(ctx.fmul(a_z, FX), FZ2)), ctx.fmul(b_z, FZ3))
    s.add(lhs == rhs)
    s.add(UGE(k1, BitVecVal(1, nbits))); s.add(UGE(k2, BitVecVal(1, nbits)))
    return s, (k1, k2), (FX, FY, FZ)

def build_b3_fresh(ctx, a, b3, Pt, P2, Q2, nbits):
    """B + B9-style fresh-variable transition encoding (Tseitin/BMC form):
    X_i,Y_i,Z_i fresh per step per chain + equality-chain transition
    constraints. Tests whether the wall-time gap of nested B comes from
    cone depth (B9 showed depth collapses 6x in the fresh form)."""
    bv = ctx.bv
    a_z = bv(a)
    b3_z = bv(b3)
    w = ctx.w
    s = Solver()
    k1 = BitVec('k1', nbits); k2 = BitVec('k2', nbits)
    Xs = [[BitVec(f'X{c}_{i}', w) for i in range(nbits + 1)] for c in (1, 2)]
    Ys = [[BitVec(f'Y{c}_{i}', w) for i in range(nbits + 1)] for c in (1, 2)]
    Zs = [[BitVec(f'Z{c}_{i}', w) for i in range(nbits + 1)] for c in (1, 2)]
    bases = (Pt, P2)
    for c in (0, 1):
        s.add(Xs[c][0] == bv(0)); s.add(Ys[c][0] == bv(1)); s.add(Zs[c][0] == bv(0))
    kk = (k1, k2)
    for i in range(nbits):
        bit = nbits - 1 - i                      # MSB-first
        for c in (0, 1):
            X, Y, Z = Xs[c][i], Ys[c][i], Zs[c][i]
            dX, dY, dZ = rcb_dbl_z(ctx, X, Y, Z, a_z, b3_z)
            aX, aY, aZ = rcb_madd_z(ctx, dX, dY, dZ, bv(bases[c][0]), bv(bases[c][1]), a_z, b3_z)
            cond = Extract(bit, bit, kk[c]) == 1
            s.add(Xs[c][i + 1] == If(cond, aX, dX))
            s.add(Ys[c][i + 1] == If(cond, aY, dY))
            s.add(Zs[c][i + 1] == If(cond, aZ, dZ))
    FX, FY, FZ = rcb_add_z(ctx, Xs[0][nbits], Ys[0][nbits], Zs[0][nbits],
                           Xs[1][nbits], Ys[1][nbits], Zs[1][nbits], a_z, b3_z)
    s.add(FX == ctx.fmul(bv(Q2[0]), FZ))
    s.add(FY == ctx.fmul(bv(Q2[1]), FZ))
    s.add(FZ != bv(0))
    s.add(UGE(k1, BitVecVal(1, nbits))); s.add(UGE(k2, BitVecVal(1, nbits)))
    return s, (k1, k2), (FX, FY, FZ)

def build_b_single(ctx, a, b3, P, Q, nbits):
    """Single-chain [k]P == Q with RCB formulas (p=101 clean domain)."""
    bv = ctx.bv
    a_z = bv(a)
    b3_z = bv(b3)
    s = Solver()
    k = BitVec('k', nbits)
    X, Y, Z = bv(0), bv(1), bv(0)   # O = (0:1:0)
    for i in range(nbits - 1, -1, -1):
        dX, dY, dZ = rcb_dbl_z(ctx, X, Y, Z, a_z, b3_z)
        aX, aY, aZ = rcb_madd_z(ctx, dX, dY, dZ, bv(P[0]), bv(P[1]), a_z, b3_z)
        cond = Extract(i, i, k) == 1
        X = If(cond, aX, dX)
        Y = If(cond, aY, dY)
        Z = If(cond, aZ, dZ)
    s.add(X == ctx.fmul(bv(Q[0]), Z))
    s.add(Y == ctx.fmul(bv(Q[1]), Z))
    s.add(Z != bv(0))
    s.add(UGE(k, BitVecVal(1, nbits)))
    return s, (k,), (X, Y, Z)

# ---------------- main ----------------
def run_multi(name, build, ctx, a, Pt, P2, Q2, nbits, timeout_ms=180000):
    res = build(ctx)
    s, ks = res[0], res[1]
    def rb(model):
        vals = [model.eval(k, model_completion=True).as_long() for k in ks]
        if len(vals) == 2:
            return padd(pmul(vals[0], Pt, a, 97), pmul(vals[1], P2, a, 97), a, 97) == Q2
        return verify(vals[0], Pt, Q2, a, 97)
    st, dt, aggs, ok = bench(name, lambda: (s, rb), timeout_ms)
    it, bo = machinery(s)
    print(f"  [{name}] ite_nodes={it} bool_nodes={bo} ops={ctx.total()} {ctx.ops}")
    return st, dt, aggs, ok, it, bo

def main():
    a97, b97, Pt, r97, d97 = I97['a'], I97['b'], (I97['Px'], I97['Py']), I97['r'], I97['d']
    p = 97
    Q97 = pmul(d97, Pt, a97, p)
    P2 = pmul(7, Pt, a97, p)
    Q2 = padd(pmul(13, Pt, a97, p), pmul(29, P2, a97, p), a97, p)
    nbits = max(4, r97.bit_length())
    print(f"instance p=97: a={a97} b={b97} P={Pt} true_order={r97} Q={Q97}")
    print(f"B10 multi-scalar: P2=[7]P={P2}  Q2=[13]P+[29]P2={Q2}  nbits={nbits}")

    # ---------- formula census ----------
    census(a97, b97, p, "p=97 (even order 48)")
    a101, b101, P101, r101, d101 = I101['a'], I101['b'], (I101['Px'], I101['Py']), I101['r'], I101['d']
    Q101 = pmul(d101, P101, a101, 101)
    census(a101, b101, 101, "p=101 (prime order 31)")

    # ---------- B10 true-path aliveness (RCB reference chains) ----------
    print("\n=== B10 true-path aliveness (RCB reference) ===")
    (fx, fy, fz), exc1 = chain_rcb_ref(13, Pt, a97, b97, p)
    (gx, gy, gz), exc2 = chain_rcb_ref(29, P2, a97, b97, p)
    R1 = dehomog(fx, fy, fz, p); R2 = dehomog(gx, gy, gz, p)
    sum_ref = padd(R1, R2, a97, p) if (R1 and R2) else None
    print(f"  k1=13 chain: exceptional_hits={exc1}  R1={R1}")
    print(f"  k2=29 chain: exceptional_hits={exc2}  R2={R2}")
    print(f"  R1+R2 == Q2: {sum_ref == Q2}   (Q2={Q2})")
    assert exc1 == 0 and exc2 == 0 and sum_ref == Q2, "true path not alive!"

    # ---------- encodings on p=97 ----------
    print("\n=== B11 encodings on the B10 p=97 instance ===")
    ctxA = Ctx(p)
    run_multi("A  guarded affine (B10 baseline)",
              lambda ctx: build_a(ctx, a97, Pt, P2, Q2, nbits), ctxA, a97, Pt, P2, Q2, nbits)
    ctxC = Ctx(p)
    run_multi("C  guarded projective (BL-2007)",
              lambda ctx: build_c(ctx, a97, Pt, P2, Q2, nbits), ctxC, a97, Pt, P2, Q2, nbits)
    ctxB = Ctx(p)
    run_multi("B  RCB complete (guard-free)",
              lambda ctx: build_b(ctx, a97, (3 * b97) % 97, Pt, P2, Q2, nbits), ctxB, a97, Pt, P2, Q2, nbits)
    ctxB2 = Ctx(p)
    run_multi("B2 RCB complete +oncurve (B5 link)",
              lambda ctx: build_b2(ctx, a97, b97, Pt, P2, Q2, nbits), ctxB2, a97, Pt, P2, Q2, nbits)

    # ---------- clean domain: p=101 prime order, single chain ----------
    print("\n=== B11 clean-domain run: p=101 prime-order single chain ===")
    print(f"instance p=101: a={a101} b={b101} P={P101} true_order={r101} d={d101} Q={Q101}")
    nbits101 = max(4, r101.bit_length())
    ctxB1 = Ctx(101)
    res = build_b_single(ctxB1, a101, (3 * b101) % 101, P101, Q101, nbits101)
    s, ks = res[0], res[1]
    def rb1(model):
        kv = model.eval(ks[0], model_completion=True).as_long()
        return verify(kv, P101, Q101, a101, 101)
    st, dt, aggs, ok = bench("B  RCB single-chain p=101", lambda: (s, rb1), 180000)
    it, bo = machinery(s)
    print(f"  [B p=101] ite_nodes={it} bool_nodes={bo} ops={ctxB1.total()} {ctxB1.ops}")

if __name__ == "__main__":
    main()
