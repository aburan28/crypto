#!/usr/bin/env python3
"""B11 tranche 2b — multi-scalar relations in CNF: RCB guard-free vs guarded Jacobian.

CNF-1 (exp_b11_cnf.py) compared single-scalar chains, where ecdlp_cnf's
scalar-bound argument already minimises guards to one inf boolean. The
scalar-bound trick does NOT extend to two independent unknown scalars: the
final unknown+unknown addition R1 + R2 = Q must handle R1 = O, R2 = O,
R1 = ±R2 explicitly. In Jacobian that means the full add-2007-bl formula plus
is_neg/is_eq cross-multiplied equality guards plus O muxes; in RCB the same
addition is add-2015-rcb with NO guards at all (odd order ⇒ no exceptional
pairs; the Z≠0 target clause covers the degenerate output class).

Instances (same domain as the word-level B10 experiment):
  - p=97 B10 ground instance (EVEN order 48; P2=[7]P1, k1=13, k2=29,
    Q2=(44,0)): soundness via the tranche-1 census (exceptional ⟺ (0:0:0),
    dead absorbing, Z≠0 clause, true path alive).
  - p=251 'easy' curve, multi-scalar lift (PRIME order 79 — RCB's complete
    domain): P2=[7]P1, same scalars k1=13, k2=29, Q2 computed by reference.
  Scalars: 6-bit, k ≥ 1 (one clause), no upper bound — identical to the
  word-level B10 domain. Gate: [k1]P1+[k2]P2 == Q2 from coordinates.

Both encoders share the right-to-left fixed-base chain structure (T_i = [2^i]
base, per-bit Mux), the field bit-blast primitives from ecdlp_cnf, and the
cross-multiplied target (Jacobian: X == Qx·Z², Y == Qy·Z³; RCB: X == Qx·Z,
Y == Qy·Z in standard projective).

Usage:  ../.venv/bin/python exp_b11_multiscalar_cnf.py [--timeout SEC]
"""
import argparse, json, os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, HERE)

from ecdlp_cnf import (NEG, Circuit, const_vec, zero, is_zero, addmod, submod,
                       negmod, mulmod, mulmod_c, eq_vec,
                       write_dimacs, run_solver, _dbl, _add, _mul)
from exp_b11_cnf import CADICAL, k_from_model_fixed
from exp_b11_cnf import rcb_madd_const

WK = 6  # scalar width, identical to the word-level B10 experiment


# ------------------------------------------------------- RCB full addition --
def rcb_add_full(C, R1, R2, av, b3v, pbits, p, w):
    """add-2015-rcb, projective-projective, both operands unknown.
    R = (X,Y,Z) w-bit lists, x = X/Z, y = Y/Z. EFD-verbatim transcription."""
    X1, Y1, Z1 = R1
    X2, Y2, Z2 = R2
    t0 = mulmod(C, X1, X2, pbits, p, w)
    t1 = mulmod(C, Y1, Y2, pbits, p, w)
    t2 = mulmod(C, Z1, Z2, pbits, p, w)
    t3 = mulmod(C, addmod(C, X1, Y1, pbits, p, w),
                   addmod(C, X2, Y2, pbits, p, w), pbits, p, w)
    t4 = addmod(C, t0, t1, pbits, p, w)
    t3 = submod(C, t3, t4, pbits, p, w)                 # X1Y2 + X2Y1
    t4 = mulmod(C, addmod(C, X1, Z1, pbits, p, w),
                   addmod(C, X2, Z2, pbits, p, w), pbits, p, w)
    t5 = addmod(C, t0, t2, pbits, p, w)
    t4 = submod(C, t4, t5, pbits, p, w)                 # X1Z2 + X2Z1
    t5 = mulmod(C, addmod(C, Y1, Z1, pbits, p, w),
                   addmod(C, Y2, Z2, pbits, p, w), pbits, p, w)
    X3 = addmod(C, Y2, Z2, pbits, p, w)
    t5 = submod(C, t5, addmod(C, t1, t2, pbits, p, w), pbits, p, w)  # Y1Z2+Y2Z1
    Z3 = mulmod_c(C, t4, av, pbits, p, w)
    X3 = mulmod_c(C, t2, b3v, pbits, p, w)
    Z3 = addmod(C, X3, Z3, pbits, p, w)
    X3 = submod(C, t1, Z3, pbits, p, w)
    Z3 = addmod(C, t1, Z3, pbits, p, w)
    Y3 = mulmod(C, X3, Z3, pbits, p, w)
    t1 = addmod(C, addmod(C, t0, t0, pbits, p, w), t0, pbits, p, w)  # 3t0
    t2 = mulmod_c(C, t2, av, pbits, p, w)
    t4 = mulmod_c(C, t4, b3v, pbits, p, w)
    t1 = addmod(C, t1, t2, pbits, p, w)
    t2 = submod(C, t0, t2, pbits, p, w)
    t2 = mulmod_c(C, t2, av, pbits, p, w)
    t4 = addmod(C, t4, t2, pbits, p, w)
    t0 = mulmod(C, t1, t4, pbits, p, w)
    Y3 = addmod(C, Y3, t0, pbits, p, w)
    t0 = mulmod(C, t5, t4, pbits, p, w)
    X3 = mulmod(C, t3, X3, pbits, p, w)
    X3 = submod(C, X3, t0, pbits, p, w)
    t0 = mulmod(C, t3, t1, pbits, p, w)
    Z3 = mulmod(C, t5, Z3, pbits, p, w)
    Z3 = addmod(C, Z3, t0, pbits, p, w)
    return (X3, Y3, Z3)


# ------------------------------------------------- Jacobian full addition ---
def bl_add_full(C, R1, R2, av, pbits, p, w):
    """add-2007-bl, projective-projective (Jacobian x=X/Z^2, y=Y/Z^3).
    EFD-verbatim; incomplete (the multi-scalar guard wrapper handles the
    exception classes, as in the word-level C variant)."""
    X1, Y1, Z1 = R1
    X2, Y2, Z2 = R2
    U1 = mulmod(C, X1, Z2, pbits, p, w)
    U2 = mulmod(C, X2, Z1, pbits, p, w)
    S1 = mulmod(C, Y1, Z2, pbits, p, w)
    S2 = mulmod(C, Y2, Z1, pbits, p, w)
    ZZ = mulmod(C, Z1, Z2, pbits, p, w)
    T = addmod(C, U1, U2, pbits, p, w)
    TT = mulmod(C, T, T, pbits, p, w)
    M = addmod(C, S1, S2, pbits, p, w)
    R = addmod(C, submod(C, TT, mulmod(C, U1, U2, pbits, p, w), pbits, p, w),
                  mulmod_c(C, mulmod(C, ZZ, ZZ, pbits, p, w), av, pbits, p, w),
                  pbits, p, w)
    F = mulmod(C, ZZ, M, pbits, p, w)
    L = mulmod(C, M, F, pbits, p, w)
    LL = mulmod(C, L, L, pbits, p, w)
    TpL = addmod(C, T, L, pbits, p, w)
    G = submod(C, submod(C, mulmod(C, TpL, TpL, pbits, p, w), TT, pbits, p, w),
                  LL, pbits, p, w)
    W = submod(C, mulmod_c(C, mulmod(C, R, R, pbits, p, w), 2, pbits, p, w),
                  G, pbits, p, w)
    X3 = mulmod_c(C, mulmod(C, F, W, pbits, p, w), 2, pbits, p, w)
    Y3 = submod(C, mulmod(C, R, submod(C, G, mulmod_c(C, W, 2, pbits, p, w),
                                           pbits, p, w), pbits, p, w),
                   mulmod_c(C, LL, 2, pbits, p, w), pbits, p, w)
    Z3 = mulmod_c(C, mulmod(C, F, mulmod(C, F, F, pbits, p, w), pbits, p, w),
                     4, pbits, p, w)
    return (X3, Y3, Z3)


def bl_add_m1_full(C, R1, tx, ty, av, pbits, p, w):
    """bl_add_full specialized to an affine addend (Z2=1): U1=X1, S1=Y1,
    ZZ=Z1, U2=tx*Z1, S2=ty*Z1 (constant mults). Same semantics as
    bl_add_full with (X2,Y2,Z2)=(tx,ty,1); saves 3 full mults per call."""
    X1, Y1, Z1 = R1
    U1 = X1
    U2 = mulmod_c(C, Z1, tx, pbits, p, w)
    S1 = Y1
    S2 = mulmod_c(C, Z1, ty, pbits, p, w)
    ZZ = Z1
    T = addmod(C, U1, U2, pbits, p, w)
    TT = mulmod(C, T, T, pbits, p, w)
    M = addmod(C, S1, S2, pbits, p, w)
    R = addmod(C, submod(C, TT, mulmod(C, U1, U2, pbits, p, w), pbits, p, w),
                  mulmod_c(C, mulmod(C, ZZ, ZZ, pbits, p, w), av, pbits, p, w),
                  pbits, p, w)
    F = mulmod(C, ZZ, M, pbits, p, w)
    L = mulmod(C, M, F, pbits, p, w)
    LL = mulmod(C, L, L, pbits, p, w)
    TpL = addmod(C, T, L, pbits, p, w)
    G = submod(C, submod(C, mulmod(C, TpL, TpL, pbits, p, w), TT, pbits, p, w),
                  LL, pbits, p, w)
    W = submod(C, mulmod_c(C, mulmod(C, R, R, pbits, p, w), 2, pbits, p, w),
                  G, pbits, p, w)
    X3 = mulmod_c(C, mulmod(C, F, W, pbits, p, w), 2, pbits, p, w)
    Y3 = submod(C, mulmod(C, R, submod(C, G, mulmod_c(C, W, 2, pbits, p, w),
                                           pbits, p, w), pbits, p, w),
                   mulmod_c(C, LL, 2, pbits, p, w), pbits, p, w)
    Z3 = mulmod_c(C, mulmod(C, F, mulmod(C, F, F, pbits, p, w), pbits, p, w),
                     4, pbits, p, w)
    return (X3, Y3, Z3)


def bl_dbl_full(C, R1, av, pbits, p, w):
    """dbl-2007-bl (Jacobian doubling) for the is_eq branch."""
    X1, Y1, Z1 = R1
    XX = mulmod(C, X1, X1, pbits, p, w)
    ZZ = mulmod(C, Z1, Z1, pbits, p, w)
    wv = addmod(C, mulmod_c(C, ZZ, av, pbits, p, w),
                   mulmod_c(C, XX, 3, pbits, p, w), pbits, p, w)
    s = mulmod_c(C, mulmod(C, Y1, Z1, pbits, p, w), 2, pbits, p, w)
    ss = mulmod(C, s, s, pbits, p, w)
    sss = mulmod(C, s, ss, pbits, p, w)
    Rr = mulmod(C, Y1, s, pbits, p, w)
    RR = mulmod(C, Rr, Rr, pbits, p, w)
    XpR = addmod(C, X1, Rr, pbits, p, w)
    B = submod(C, submod(C, mulmod(C, XpR, XpR, pbits, p, w), XX, pbits, p, w),
                  RR, pbits, p, w)
    h = submod(C, mulmod(C, wv, wv, pbits, p, w),
                  mulmod_c(C, B, 2, pbits, p, w), pbits, p, w)
    X3 = mulmod(C, h, s, pbits, p, w)
    Y3 = submod(C, mulmod(C, wv, submod(C, B, h, pbits, p, w), pbits, p, w),
                   mulmod_c(C, RR, 2, pbits, p, w), pbits, p, w)
    Z3 = sss
    return (X3, Y3, Z3)


# ------------------------------------------------------------- chain pieces --
def sp_chain(C, pbits, p, w, T, kbits, av):
    """Standard-projective (x=X/Z, y=Y/Z) LSB-first fixed-base chain with
    full per-step guards (the multi-scalar generalisation of ecdlp_cnf's
    inf-flag chain; word-level C variant's guard set):
      R <- k_i ? guarded_add(R, T_i) : R,  T_i = [2^i]P affine public
      guarded_add: bl_add_m1 formula output, intercepted by
        inf  (R is O; formula gives garbage at O)      -> T_i
        is_neg (R == -T_i; BL formula outputs (0:0:0)) -> dead, flag O
        is_eq  (R ==  T_i; BL formula outputs (0:0:0)) -> dbl(R)
      flag = 'R is O', updated per build_c semantics (dead states self-heal
      to flag=True via the is_eq path, since dead has RY==0).
    Returns (R, inf). NOTE: ecdlp_cnf's chain is JACOBIAN (x=X/Z^2); mixing
    it with these standard-projective formulas made the first control unsound.
    NOTE 2: no doubling in the loop — the T-table already carries [2^i]P;
    doubling here (MSB-first structure) mis-computes the scalar."""
    X = zero(C, w)
    Y = const_vec(C, 1, w)
    Z = zero(C, w)                     # O = (0:1:0)
    inf = C.TRUE
    zero_vec = zero(C, w)
    one0 = [C.TRUE] + [C.FALSE] * (w - 1)
    for i in range(len(T)):
        tx, ty = T[i]
        tbx = const_vec(C, tx, w)
        tby = const_vec(C, ty, w)
        aX, aY, aZ = bl_add_m1_full(C, (X, Y, Z), tx, ty, av, pbits, p, w)
        # guards vs the affine T_i (Z2=1): equality via constant-mult tests
        ex = eq_vec(C, X, mulmod_c(C, Z, tx, pbits, p, w))
        ey = mulmod_c(C, Z, ty, pbits, p, w)
        is_eq = C.And(ex, eq_vec(C, Y, ey))
        is_neg = C.And(ex, eq_vec(C, Y, negmod(C, ey, pbits, p, w)))
        bX, bY, bZ = bl_dbl_full(C, (X, Y, Z), av, pbits, p, w)   # is_eq branch
        o2 = eq_vec(C, Y, zero_vec)                    # R is 2-torsion -> dbl(R)=O
        kb = kbits[i]
        # result mux (cond=1): inf ? T_i : is_neg ? dead : is_eq ? b : a
        def muxv(vd, va, vb, vt):
            r = C.Mux(is_eq, vb, va)
            r = C.Mux(is_neg, C.FALSE, r)              # dead sentinel (0,...)
            r = C.Mux(inf, vt, r)
            return C.Mux(kb, r, vd)
        # flag update (cond=1): inf ? F : is_neg ? T : is_eq ? o2 : F
        nf = C.Mux(inf, C.FALSE,
                   C.Mux(is_neg, C.TRUE, C.Mux(is_eq, o2, C.FALSE)))
        ninf = C.Mux(kb, nf, inf)
        X = [muxv(X[j], aX[j], bX[j], tbx[j]) for j in range(w)]
        Y = [muxv(Y[j], aY[j], bY[j], tby[j]) for j in range(w)]
        Z = [muxv(Z[j], aZ[j], bZ[j], one0[j]) for j in range(w)]
        inf = ninf
    return (X, Y, Z), inf


def rcb_chain(C, pbits, p, w, T, kbits, av, b3v):
    """Right-to-left fixed-base RCB chain; O start handled natively, no flags."""
    X = zero(C, w)
    Y = const_vec(C, 1, w)
    Z = zero(C, w)
    for i in range(len(T)):
        tx, ty = T[i]
        Rn = rcb_madd_const(C, (X, Y, Z), tx, ty, av, b3v, pbits, p, w)
        kb = kbits[i]
        X = [C.Mux(kb, Rn[0][j], X[j]) for j in range(w)]
        Y = [C.Mux(kb, Rn[1][j], Y[j]) for j in range(w)]
        Z = [C.Mux(kb, Rn[2][j], Z[j]) for j in range(w)]
    return (X, Y, Z)


# ---------------------------------------------------------------- encoders --
def encode_rcb_multi(p, a, b, P1, P2, Q2, wk=WK):
    """RCB guard-free multi-scalar relation [k1]P1 + [k2]P2 == Q2 in CNF."""
    w = max(2, (p - 1).bit_length())
    if (1 << w) <= p:
        w += 1
    C = Circuit()
    pbits = const_vec(C, p, w)
    av = a % p
    b3v = (3 * b) % p
    T1, T2 = [], []
    for table, base in ((T1, P1), (T2, P2)):
        cur = (base[0] % p, base[1] % p)
        for _ in range(wk):
            table.append(cur)
            cur = _dbl(cur, a, p)
    k1 = [C.new_var() for _ in range(wk)]
    k2 = [C.new_var() for _ in range(wk)]
    R1 = rcb_chain(C, pbits, p, w, T1, k1, av, b3v)
    R2 = rcb_chain(C, pbits, p, w, T2, k2, av, b3v)
    FX, FY, FZ = rcb_add_full(C, R1, R2, av, b3v, pbits, p, w)
    C.clause([eq_vec(C, FX, mulmod_c(C, FZ, Q2[0], pbits, p, w))])
    C.clause([eq_vec(C, FY, mulmod_c(C, FZ, Q2[1], pbits, p, w))])
    if is_zero(C, FZ):
        C.clause([C.FALSE])
    else:
        C.clause(list(FZ))
    for kb in (k1, k2):
        C.clause(list(kb))          # k >= 1 (at least one bit)
    meta = dict(w=w, wk=wk, kbits=(k1, k2), nvars=C.nvars,
                nclauses=len(C.clauses))
    return C, meta


def encode_jacobian_multi(p, a, b, P1, P2, Q2, wk=WK):
    """Guarded Jacobian control: two inf-flagged chains + add-2007-bl with
    is_neg/is_eq cross-multiplied equality guards + O muxes (the word-level
    C variant's structure, in CNF)."""
    w = max(2, (p - 1).bit_length())
    if (1 << w) <= p:
        w += 1
    C = Circuit()
    pbits = const_vec(C, p, w)
    av = a % p
    T1, T2 = [], []
    for table, base in ((T1, P1), (T2, P2)):
        cur = (base[0] % p, base[1] % p)
        for _ in range(wk):
            table.append(cur)
            cur = _dbl(cur, a, p)
    k1 = [C.new_var() for _ in range(wk)]
    k2 = [C.new_var() for _ in range(wk)]
    R1, i1 = sp_chain(C, pbits, p, w, T1, k1, av)
    R2, i2 = sp_chain(C, pbits, p, w, T2, k2, av)
    X1, Y1, Z1 = R1
    X2, Y2, Z2 = R2
    # cross-multiplied equality guards (shared X-test between is_eq/is_neg)
    x12 = eq_vec(C, mulmod(C, X1, Z2, pbits, p, w),
                    mulmod(C, X2, Z1, pbits, p, w))
    y_eq = eq_vec(C, mulmod(C, Y1, Z2, pbits, p, w),
                     mulmod(C, Y2, Z1, pbits, p, w))
    y_neg = eq_vec(C, mulmod(C, Y1, Z2, pbits, p, w),
                      negmod(C, mulmod(C, Y2, Z1, pbits, p, w), pbits, p, w))
    is_eq = C.And(x12, y_eq)
    is_neg = C.And(x12, y_neg)
    FX, FY, FZ = bl_add_full(C, R1, R2, av, pbits, p, w)
    bX, bY, bZ = bl_dbl_full(C, R1, av, pbits, p, w)
    # IF_ = i1&i2 | ~i1&~i2&is_neg   (result-is-O flag, as the word-level B10)
    not_i1 = C.And(NEG(i1), NEG(i2))
    IF_ = C.Or(C.And(i1, i2), C.And(not_i1, is_neg))
    C.clause([NEG(IF_)])
    # per-coordinate nested muxes: If(i1, R2, If(i2, R1, If(is_neg, dead,
    #                                  If(is_eq, dbl, add))))
    def mux4(idx):
        ci, j = idx // w, idx % w
        bvec = bX if ci == 0 else (bY if ci == 1 else bZ)
        fvec = FX if ci == 0 else (FY if ci == 1 else FZ)
        c1 = X1 if ci == 0 else (Y1 if ci == 1 else Z1)
        c2 = X2 if ci == 0 else (Y2 if ci == 1 else Z2)
        r = C.Mux(is_eq, bvec[j], fvec[j])
        r = C.Mux(is_neg, C.FALSE, r)   # dead sentinel (0:0:0); killed by ¬IF_
        r = C.Mux(i2, c1[j], r)         # i2 (R2 = O): result = R1
        r = C.Mux(i1, c2[j], r)         # i1 (R1 = O): result = R2
        return r
    XF = [mux4(j) for j in range(w)]
    YF = [mux4(w + j) for j in range(w)]
    ZF = [mux4(2 * w + j) for j in range(w)]
    # standard-projective target: X == Qx*Z, Y == Qy*Z, and Z != 0
    # (Z != 0 also excludes dead (0:0:0) formula-garbage states, which would
    #  otherwise satisfy the cross-multiplied target vacuously)
    C.clause([eq_vec(C, XF, mulmod_c(C, ZF, Q2[0], pbits, p, w))])
    C.clause([eq_vec(C, YF, mulmod_c(C, ZF, Q2[1], pbits, p, w))])
    if is_zero(C, ZF):
        C.clause([C.FALSE])
    else:
        C.clause(list(ZF))
    for kb in (k1, k2):
        C.clause(list(kb))          # k >= 1
    meta = dict(w=w, wk=wk, kbits=(k1, k2), nvars=C.nvars,
                nclauses=len(C.clauses),
                wires=dict(X1=X1, Y1=Y1, Z1=Z1, X2=X2, Y2=Y2, Z2=Z2,
                           XF=XF, YF=YF, ZF=ZF, i1=i1, i2=i2,
                           is_eq=is_eq, is_neg=is_neg))
    return C, meta


# ------------------------------------------------------------------- driver --
def gate_multi(kv, P1, P2, a, p, Q2):
    k1, k2 = kv
    return _add(_mul(k1, P1, a, p), _mul(k2, P2, a, p), a, p) == Q2


def run_cell(name, inst, encoder, tag, outdir, timeout):
    p, a, b = inst["p"], inst["a"], inst["b"]
    P1, P2, Q2 = inst["P1"], inst["P2"], inst["Q2"]
    t0 = time.time()
    C, meta = encoder(p, a, b, P1, P2, Q2)
    gen = time.time() - t0
    path = os.path.join(outdir, f"{name}_{tag}.cnf")
    write_dimacs(C, path, comment=f"B11 tranche2b {tag} {name}: p={p}")
    st, lits, dt, tail = run_solver(CADICAL, path, timeout=timeout,
                                    extra=["--modelalllits=true"])
    kv = gate = None
    if st == "sat":
        k1 = k_from_model_fixed(lits, meta["kbits"][0])
        k2 = k_from_model_fixed(lits, meta["kbits"][1])
        kv = (k1, k2)
        gate = gate_multi(kv, P1, P2, a, p, Q2)
    return dict(name=name, tag=tag, p=p, nvars=meta["nvars"],
                nclauses=meta["nclauses"], gen_s=round(gen, 2), status=st,
                solve_s=round(dt, 2), k=kv, gate=gate)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--timeout", type=int, default=300)
    ap.add_argument("--outdir", default=os.path.join(HERE, "b11_cnf"))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    # instance 1: p=97 B10 ground (even order 48; P2=[7]P1; k1=13, k2=29)
    a97, b97 = 73, 68
    P1_97 = (4, 6)
    P2_97 = _mul(7, P1_97, a97, 97)
    Q2_97 = _add(_mul(13, P1_97, a97, 97), _mul(29, P2_97, a97, 97), a97, 97)
    # instance 2: p=251 'easy' curve, prime order 79, same scalars
    P1_251 = (21, 29)
    P2_251 = _mul(7, P1_251, 177, 251)
    Q2_251 = _add(_mul(13, P1_251, 177, 251), _mul(29, P2_251, 177, 251), 177, 251)

    instances = [
        dict(name="ms97", p=97, a=a97, b=b97, P1=P1_97, P2=P2_97, Q2=Q2_97,
             order="48 (even)"),
        dict(name="ms251", p=251, a=177, b=162, P1=P1_251, P2=P2_251, Q2=Q2_251,
             order="79 (prime)"),
    ]
    rows = []
    for inst in instances:
        print(f"\n=== {inst['name']}: p={inst['p']} order={inst['order']} "
              f"P2={inst['P2']} Q2={inst['Q2']} ===")
        for enc, tag in ((encode_rcb_multi, "rcb"),
                         (encode_jacobian_multi, "jacobian-guarded")):
            row = run_cell(inst["name"], inst, enc, tag, args.outdir, args.timeout)
            rows.append(row)
            print(f"  [{tag:17s}] nvars={row['nvars']} nclauses={row['nclauses']} "
                  f"gen={row['gen_s']}s status={row['status']} "
                  f"solve={row['solve_s']}s k={row['k']} gate={row['gate']}")
    print("\n=== summary ===")
    by_name = {}
    for row in rows:
        by_name.setdefault(row["name"], {})[row["tag"]] = row
    for name, pair in by_name.items():
        j, r_ = pair.get("jacobian-guarded"), pair.get("rcb")
        if j and r_:
            cr = r_["nclauses"] / j["nclauses"] if j["nclauses"] else float("nan")
            print(f"  {name}: clauses {j['nclauses']} (guarded) -> {r_['nclauses']} "
                  f"(rcb), ratio x{cr:.2f} | time {j['status']}@{j['solve_s']}s vs "
                  f"{r_['status']}@{r_['solve_s']}s | gates {j['gate']}/{r_['gate']}")
    out = os.path.join(args.outdir, "receipt_multiscalar.json")
    json.dump(rows, open(out, "w"), indent=1)
    print(f"\nreceipt: {out}")


if __name__ == "__main__":
    main()
