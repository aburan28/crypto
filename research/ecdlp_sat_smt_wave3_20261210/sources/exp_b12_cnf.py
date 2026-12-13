#!/usr/bin/env python3
"""B12 tranche 2 — x-only LadderPrime ladder in CNF vs RCB/Jacobian encoders.

The word-level B12 experiment (exp_b12_ladder.py) showed the x-only
LadderPrime ladder has the smallest encoding on both toy instances. This
script measures whether that structural advantage survives Tseitin
bit-blasting on the campaign's scaling metric (CNF -> CaDiCaL), on the
D-bench ladder (easy..vhard, prime order).

Encoder (encode_ladder): Algorithm 1 of LadderPrime (Hisil–Pala, IJISS 2026)
with the additive dbladd (Thm 3, eq 6) and dbl (Thm 1, eq 5), transcribed to
the ecdlp_cnf bit-blast primitives. Per bit: cswap (4w Mux literals) +
dbladd (~10 full mulmod + ~6 mulmod_c — the base point P and curve constants
are public, so those collapse to constant multiplications). Target:
cross-multiplied X2 == Qx*Z2, Z2 != 0, and the on-curve predicate at the
final x (existential y: y^2 Z^3 = X^3 + a X Z^2 + b Z^3) to exclude twist
solutions. No inf flag, no inversions, no exception booleans — same
guard-free domain as RCB (odd order).

Comparison: same D-bench instances fed to three encoders —
  jacobian  ecdlp_cnf.encode (the campaign default, scalar-bound inf flag);
  rcb       exp_b11_cnf.encode_rcb (B11's complete-formula madd chain);
  ladder    encode_ladder (this file).
Gate: every recovered k verified [k]P == Q from coordinates (ecdlp_cnf._mul).

Usage:  ../.venv/bin/python exp_b12_cnf.py [--timeout SEC] [--only easy,small]
"""
import argparse, json, os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, HERE)

from ecdlp_cnf import (NEG, Circuit, const_vec, zero, is_zero, addmod, submod,
                       mulmod, mulmod_c, eq_vec, less_than, write_dimacs,
                       encode as jacobian_encode, _dbl, _mul)
from exp_b11_cnf import encode_rcb, run_cell


def lp_add_cnf(C, X3, Z3, X2, Z2, Px, av, bv_, pbits, p, w):
    """LadderPrime additive dbladd (Thm 3, eq 6), short Weierstrass.
    P2=(X3:Z3), P3=(X2:Z2), P1=(Px:1)=P2-P3 (base point, public constant).
    Returns (X5, Z5) = (X(P2+P3) : Z(P2+P3))."""
    D = submod(C, mulmod(C, X2, Z3, pbits, p, w),
                  mulmod(C, Z2, X3, pbits, p, w), pbits, p, w)
    Z2sq = mulmod(C, Z2, Z2, pbits, p, w)
    Z3sq = mulmod(C, Z3, Z3, pbits, p, w)
    # t1 = 4b * Z1 * Z2^2 * Z3^2 with Z1 = 1 (constant)
    t1 = mulmod_c(C, mulmod(C, Z2sq, Z3sq, pbits, p, w), (4 * bv_) % p,
                  pbits, p, w)
    # t2 = X1 * D^2 with X1 = Px (constant)
    t2 = mulmod_c(C, mulmod(C, D, D, pbits, p, w), Px, pbits, p, w)
    u = addmod(C, mulmod(C, X2, X3, pbits, p, w),
                  mulmod_c(C, mulmod(C, Z2, Z3, pbits, p, w), av, pbits, p, w),
                  pbits, p, w)
    v = addmod(C, mulmod(C, X2, Z3, pbits, p, w),
                  mulmod(C, Z2, X3, pbits, p, w), pbits, p, w)
    # t3 = 2 * Z1 * u * v with Z1 = 1
    t3 = mulmod_c(C, mulmod(C, u, v, pbits, p, w), 2, pbits, p, w)
    X5 = addmod(C, submod(C, t1, t2, pbits, p, w), t3, pbits, p, w)
    Z5 = mulmod(C, D, D, pbits, p, w)     # Z5 = Z1 * D^2, Z1 = 1
    return X5, Z5


def lp_dbl_cnf(C, X, Z, av, bv_, pbits, p, w):
    """LadderPrime dbl (Thm 1, eq 5), short Weierstrass."""
    X2 = mulmod(C, X, X, pbits, p, w)
    Z2 = mulmod(C, Z, Z, pbits, p, w)
    t = submod(C, X2, mulmod_c(C, Z2, av, pbits, p, w), pbits, p, w)
    t2 = mulmod(C, t, t, pbits, p, w)
    XZ3 = mulmod(C, X, mulmod(C, Z2, Z, pbits, p, w), pbits, p, w)
    X4 = submod(C, t2,
                   mulmod_c(C, mulmod_c(C, XZ3, bv_, pbits, p, w), 8,
                            pbits, p, w), pbits, p, w)
    X3Z = mulmod(C, mulmod(C, X2, X, pbits, p, w), Z, pbits, p, w)
    Z4v = mulmod(C, Z2, Z2, pbits, p, w)
    Z4 = mulmod_c(C,
                  addmod(C, addmod(C, X3Z,
                                      mulmod_c(C, XZ3, av, pbits, p, w),
                                      pbits, p, w),
                            mulmod_c(C, Z4v, bv_, pbits, p, w), pbits, p, w),
                  4, pbits, p, w)
    return X4, Z4


def encode_ladder(p, a, b, Px, Py, Qx, Qy, r, fixed=None, bound_k=True,
                  exclude_k=None):
    """x-only LadderPrime ladder in CNF; mirrors ecdlp_cnf.encode's API."""
    fixed = dict(fixed or {})
    w = max(2, (p - 1).bit_length())
    if (1 << w) <= p:
        w += 1
    wk = max(1, r.bit_length())
    C = Circuit()
    pbits = const_vec(C, p, w)
    av = a % p
    bv_ = b % p

    kbits = []
    for i in range(wk):
        if i in fixed:
            kbits.append(C.TRUE if fixed[i] else C.FALSE)
        else:
            kbits.append(C.new_var())

    if exclude_k is not None:
        lits = [kbits[i] if not ((exclude_k >> i) & 1) else NEG(kbits[i])
                for i in range(wk)]
        if not C.clause(lits):
            raise ValueError("exclude_k collides with the pinned bits")

    # state: (X3:Z3) = (Px, 1) = P; (X2:Z2) = (1, 0) = O
    X3 = const_vec(C, Px, w)
    Z3 = const_vec(C, 1, w)
    X2 = const_vec(C, 1, w)
    Z2 = zero(C, w)
    prevbit = C.FALSE
    for i in range(wk - 1, -1, -1):
        kb = kbits[i]
        swap = C.Xor(kb, prevbit)          # bit XOR prevbit (Bool literal)
        prevbit = kb
        nX3 = [C.Mux(swap, X2[j], X3[j]) for j in range(w)]
        nX2 = [C.Mux(swap, X3[j], X2[j]) for j in range(w)]
        nZ3 = [C.Mux(swap, Z2[j], Z3[j]) for j in range(w)]
        nZ2 = [C.Mux(swap, Z3[j], Z2[j]) for j in range(w)]
        X3, Z3, X2, Z2 = nX3, nZ3, nX2, nZ2
        sX3, sZ3 = lp_add_cnf(C, X3, Z3, X2, Z2, Px, av, bv_, pbits, p, w)
        dX2, dZ2 = lp_dbl_cnf(C, X2, Z2, av, bv_, pbits, p, w)
        X3, Z3, X2, Z2 = sX3, sZ3, dX2, dZ2

    # final cswap with m_0 = kbits[0]
    last = kbits[0]
    X3, Z3, X2, Z2 = ([C.Mux(last, X2[j], X3[j]) for j in range(w)],
                      [C.Mux(last, Z2[j], Z3[j]) for j in range(w)],
                      [C.Mux(last, X3[j], X2[j]) for j in range(w)],
                      [C.Mux(last, Z3[j], Z2[j]) for j in range(w)])

    # target: X2 == Qx*Z2, Z2 != 0, on-curve predicate at the final x
    C.clause([eq_vec(C, X2, mulmod_c(C, Z2, Qx, pbits, p, w))])
    if is_zero(C, Z2):
        C.clause([C.FALSE])
    else:
        C.clause(list(Z2))
    # on-curve: y^2 * Z^3 == X^3 + a X Z^2 + b Z^3, y = fresh w-bit vector
    yv = [C.new_var() for _ in range(w)]
    Z3v = mulmod(C, Z2, mulmod(C, Z2, Z2, pbits, p, w), pbits, p, w)
    lhs = mulmod(C, mulmod(C, yv, yv, pbits, p, w), Z3v, pbits, p, w)
    X3v = mulmod(C, X2, mulmod(C, X2, X2, pbits, p, w), pbits, p, w)
    rhs = addmod(C,
                 addmod(C, X3v,
                        mulmod(C, mulmod_c(C, X2, av, pbits, p, w),
                               mulmod(C, Z2, Z2, pbits, p, w), pbits, p, w),
                        pbits, p, w),
                 mulmod_c(C, Z3v, bv_, pbits, p, w), pbits, p, w)
    C.clause([eq_vec(C, lhs, rhs)])
    if bound_k:
        C.clause([less_than(C, kbits, r, wk)])

    meta = dict(p=p, a=a, b=b, P=(Px, Py), Q=(Qx, Qy), r=r, w=w, wk=wk,
                kbits=kbits, fixed=fixed, nvars=C.nvars,
                nclauses=len(C.clauses))
    return C, meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--timeout", type=int, default=300)
    ap.add_argument("--only", default=None)
    ap.add_argument("--outdir", default=os.path.join(HERE, "b11_cnf"))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    manifest = json.load(open(os.path.join(HERE, "bench", "manifest.json")))
    only = set(args.only.split(",")) if args.only else None
    rows = []
    for inst in manifest:
        if only and inst["name"] not in only:
            continue
        name = inst["name"]
        print(f"\n=== {name}: p={inst['p']} r={inst['r']} d={inst['d']} "
              f"wk={inst['wk']} ===")
        for enc, tag in ((jacobian_encode, "jacobian"),
                         (encode_rcb, "rcb"),
                         (encode_ladder, "ladder")):
            row = run_cell(name, inst, enc, tag, args.outdir, args.timeout)
            rows.append(row)
            print(f"  [{tag:8s}] nvars={row['nvars']} nclauses={row['nclauses']} "
                  f"gen={row['gen_s']}s status={row['status']} "
                  f"solve={row['solve_s']}s k={row['k']} gate={row['gate']}")
    print("\n=== summary (clause ratios vs jacobian) ===")
    by_name = {}
    for row in rows:
        by_name.setdefault(row["name"], {})[row["tag"]] = row
    for name, pair in by_name.items():
        j = pair.get("jacobian")
        for tag in ("rcb", "ladder"):
            r_ = pair.get(tag)
            if j and r_:
                cr = r_["nclauses"] / j["nclauses"] if j["nclauses"] else float("nan")
                tr = (r_["solve_s"] / j["solve_s"]) if j["solve_s"] else float("nan")
                print(f"  {name} [{tag}]: clauses x{cr:.2f} | "
                      f"time {j['status']}@{j['solve_s']}s -> "
                      f"{r_['status']}@{r_['solve_s']}s (x{tr:.2f}) | "
                      f"gates {j['gate']}/{r_['gate']}")
    out = os.path.join(args.outdir, "receipt_b12_cnf.json")
    json.dump(rows, open(out, "w"), indent=1)
    print(f"\nreceipt: {out}")


if __name__ == "__main__":
    main()
