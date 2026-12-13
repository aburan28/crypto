#!/usr/bin/env python3
"""B11 tranche 2 — RCB complete-formula CNF encoding vs the Jacobian encoder.

The campaign's scaling metric (A6/A6b, D-batch) is Tseitin CNF -> CaDiCaL.
`ecdlp_cnf.py` already minimises guards via the scalar-bound argument (one
`inf` boolean, no is_neg/is_eq) on its right-to-left fixed-base chain. This
script builds the RCB counterpart with the SAME chain structure, same field
bit-blast primitives, same bounds/fixed-bit handling — and ZERO exception
booleans: madd-2015-rcb handles the O start natively (madd(O, T) = T), and
the odd-order bench instances have no exceptional pairs at all (census:
pursuit/lead-B11.md), so the only "guard" left is the scalar bound k < r and
the Z != 0 target clause (which also excludes k = 0).

Encoding (encode_rcb):
  R_0 = O = (0:1:0) in standard projective (x = X/Z, y = Y/Z — the RCB
  convention; note ecdlp_cnf's Jacobian uses x = X/Z^2);
  for i = 0..wk-1:  Rn = madd-2015-rcb(R_i, T_i)   [T_i = [2^i]P affine public]
                    R_{i+1} = k_i ? Rn : R_i        [per-coordinate Mux]
  final:  X == Qx*Z, Y == Qy*Z  (cross-multiplied, mulmod_c)  AND  Z != 0
          (single clause: at least one Z bit true; also kills k=0 -> R=O)
  bound:  k < r (less_than, as ecdlp_cnf)

Formula cost per bit (EFD): madd-2015-rcb = 11M + 2*b3 + 3a + 17add, of which
with the affine-constant addend most constant multiplications collapse to
mulmod_c (set-bits-only Horner, no per-bit muxes): ~6 full mulmod + ~10
mulmod_c. Jacobian pt_add_const: ~9 full mulmod + 2 mulmod_c + 2 squarings +
inf And + 4 Mux. Prediction: RCB slightly LARGER in clauses (more mults) but
structurally simpler; measurement decides.

Gate: every recovered k verified [k]P == Q from coordinates (ecdlp_cnf._mul).
Instances: experiments/bench/manifest.json (all prime order — RCB's complete
domain), identical parameters fed to both encoders.

Usage:  ../.venv/bin/python exp_b11_cnf.py [--timeout SEC] [--only easy,small]
"""
import argparse, json, os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, HERE)

from ecdlp_cnf import (NEG, Circuit, const_vec, zero, is_zero, addmod, submod,
                       mulmod, mulmod_c, reduce_mod, eq_vec, less_than,
                       write_dimacs, run_solver, k_from_model,
                       encode as jacobian_encode, _dbl, _mul)

CADICAL = os.path.join(ROOT, "bin", "cadical")
if not os.path.exists(CADICAL):
    CADICAL = "cadical"


def k_from_model_fixed(lits, kbits):
    """Correct scalar extraction: ecdlp_cnf.k_from_model keys negative
    literals at abs(l)-1 but positive ones at abs(l), so a FALSE bit of
    variable i can clobber the key of variable i-1 (literal-order
    dependent misreads). Key every literal at its variable index."""
    assign = {}
    for l in lits:
        assign[abs(l)] = l > 0
    val = 0
    for i, kb in enumerate(kbits):
        v = kb if kb >= 0 else NEG(kb)
        if assign.get(v, False):
            val |= (1 << i)
    return val


def rcb_madd_const(C, R, tx, ty, av, b3v, pbits, p, w):
    """RCB madd-2015-rcb with affine public addend (tx, ty): R' = R + (tx,ty).
    R = (X,Y,Z) w-bit literal lists, x = X/Z, y = Y/Z. EFD-verbatim
    transcription (t3 = (X1+Y1)(X2+Y2) - X1X2 - Y1Y2 step included)."""
    X, Y, Z = R
    t0 = mulmod_c(C, X, tx, pbits, p, w)              # X1*x2   (const mult)
    t1 = mulmod_c(C, Y, ty, pbits, p, w)              # Y1*y2   (const mult)
    u = addmod(C, X, Y, pbits, p, w)                  # X1+Y1
    t3 = mulmod_c(C, u, (tx + ty) % p, pbits, p, w)   # (X1+Y1)(X2+Y2)
    v = addmod(C, t0, t1, pbits, p, w)                # X1X2 + Y1Y2
    t3 = submod(C, t3, v, pbits, p, w)                # t3 = X1Y2 + X2Y1
    t4 = addmod(C, mulmod_c(C, Z, tx, pbits, p, w), X, pbits, p, w)   # X1Z2+X2Z1
    t5 = addmod(C, mulmod_c(C, Z, ty, pbits, p, w), Y, pbits, p, w)   # Y1Z2+Y2Z1
    Z3 = mulmod_c(C, t4, av, pbits, p, w)
    X3 = mulmod_c(C, Z, b3v, pbits, p, w)
    Z3 = addmod(C, X3, Z3, pbits, p, w)
    X3 = submod(C, t1, Z3, pbits, p, w)
    Z3 = addmod(C, t1, Z3, pbits, p, w)
    Y3 = mulmod(C, X3, Z3, pbits, p, w)               # full mult
    t1 = addmod(C, addmod(C, t0, t0, pbits, p, w), t0, pbits, p, w)   # 3*t0
    t2 = mulmod_c(C, Z, av, pbits, p, w)
    t4 = mulmod_c(C, t4, b3v, pbits, p, w)
    t1 = addmod(C, t1, t2, pbits, p, w)
    t2 = submod(C, t0, t2, pbits, p, w)
    t2 = mulmod_c(C, t2, av, pbits, p, w)
    t4 = addmod(C, t4, t2, pbits, p, w)
    t0 = mulmod(C, t1, t4, pbits, p, w)               # full mult
    Y3 = addmod(C, Y3, t0, pbits, p, w)
    t0 = mulmod(C, t5, t4, pbits, p, w)               # full mult
    X3 = mulmod(C, t3, X3, pbits, p, w)               # full mult
    X3 = submod(C, X3, t0, pbits, p, w)
    t0 = mulmod(C, t3, t1, pbits, p, w)               # full mult
    Z3 = mulmod(C, t5, Z3, pbits, p, w)               # full mult
    Z3 = addmod(C, Z3, t0, pbits, p, w)
    return (X3, Y3, Z3)


def encode_rcb(p, a, b, Px, Py, Qx, Qy, r, fixed=None, bound_k=True, exclude_k=None):
    """RCB-complete CNF encoding; mirrors ecdlp_cnf.encode's chain/bounds API.
    Returns (Circuit, meta)."""
    fixed = dict(fixed or {})
    w = max(2, (p - 1).bit_length())
    if (1 << w) <= p:
        w += 1
    wk = max(1, r.bit_length())
    C = Circuit()
    pbits = const_vec(C, p, w)
    av = a % p
    b3v = (3 * b) % p

    T = []
    cur = (Px % p, Py % p)
    for _ in range(wk):
        T.append(cur)
        cur = _dbl(cur, a, p)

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

    # R = O = (0:1:0); no inf boolean — madd handles O natively.
    X = zero(C, w)
    Y = const_vec(C, 1, w)
    Z = zero(C, w)
    for i in range(wk):
        tx, ty = T[i]
        Rn = rcb_madd_const(C, (X, Y, Z), tx, ty, av, b3v, pbits, p, w)
        kb = kbits[i]
        X = [C.Mux(kb, Rn[0][j], X[j]) for j in range(w)]
        Y = [C.Mux(kb, Rn[1][j], Y[j]) for j in range(w)]
        Z = [C.Mux(kb, Rn[2][j], Z[j]) for j in range(w)]

    # target: (X:Y:Z) == (Qx:Qy:1); Z != 0 (single clause; also excludes k=0)
    C.clause([eq_vec(C, X, mulmod_c(C, Z, Qx, pbits, p, w))])
    C.clause([eq_vec(C, Y, mulmod_c(C, Z, Qy, pbits, p, w))])
    if is_zero(C, Z):
        C.clause([C.FALSE])            # degenerate: Z pinned 0 -> UNSAT by construction
    else:
        C.clause(list(Z))
    if bound_k:
        C.clause([less_than(C, kbits, r, wk)])

    meta = dict(p=p, a=a, b=b, P=(Px, Py), Q=(Qx, Qy), r=r, w=w, wk=wk,
                T=T, kbits=kbits, fixed=fixed, nvars=C.nvars,
                nclauses=len(C.clauses))
    return C, meta


def run_cell(name, inst, encoder, tag, outdir, timeout):
    p, a, b = inst["p"], inst["a"], inst["b"]
    Px, Py = inst["P"]
    Qx, Qy = inst["Q"]
    r, d = inst["r"], inst["d"]
    t0 = time.time()
    C, meta = encoder(p, a, b, Px, Py, Qx, Qy, r)
    gen = time.time() - t0
    path = os.path.join(outdir, f"{name}_{tag}.cnf")
    write_dimacs(C, path, comment=f"B11 tranche2 {tag} {name}: p={p} r={r}")
    # --modelalllits=true: CaDiCaL's default model is REDUCED (some variables
    # unassigned); unassigned kbits would default to False in extraction.
    # A6/A6b used this flag; without it gates misread (hard: 564 vs d=565).
    st, lits, dt, tail = run_solver(CADICAL, path, timeout=timeout,
                                    extra=["--modelalllits=true"])
    gate = None
    kv = None
    if st == "sat":
        kv = k_from_model_fixed(lits, meta["kbits"])
        gate = _mul(kv, (Px, Py), a, p) == (Qx, Qy)
    return dict(name=name, tag=tag, p=p, r=r, wk=meta["wk"], w=meta["w"],
                nvars=meta["nvars"], nclauses=meta["nclauses"],
                gen_s=round(gen, 2), status=st, solve_s=round(dt, 2),
                k=kv, gate=gate, d=d)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--timeout", type=int, default=300)
    ap.add_argument("--only", default=None, help="comma list of instance names")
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
              f"wk={inst['wk']} (manifest jacobian: {inst['nclauses']} clauses) ===")
        for enc, tag in ((jacobian_encode, "jacobian"), (encode_rcb, "rcb")):
            row = run_cell(name, inst, enc, tag, args.outdir, args.timeout)
            rows.append(row)
            print(f"  [{tag:8s}] nvars={row['nvars']} nclauses={row['nclauses']} "
                  f"gen={row['gen_s']}s status={row['status']} "
                  f"solve={row['solve_s']}s k={row['k']} gate={row['gate']}")
    print("\n=== summary (clause ratio RCB/Jacobian, time ratio) ===")
    by_name = {}
    for row in rows:
        by_name.setdefault(row["name"], {})[row["tag"]] = row
    for name, pair in by_name.items():
        j, r_ = pair.get("jacobian"), pair.get("rcb")
        if j and r_:
            cr = r_["nclauses"] / j["nclauses"] if j["nclauses"] else float("nan")
            tr = (r_["solve_s"] / j["solve_s"]) if j["solve_s"] else float("nan")
            print(f"  {name}: clauses {j['nclauses']} -> {r_['nclauses']} (x{cr:.2f}) | "
                  f"time {j['status']}@{j['solve_s']}s -> {r_['status']}@{r_['solve_s']}s "
                  f"(x{tr:.2f}) | gates {j['gate']}/{r_['gate']}")
    out = os.path.join(args.outdir, "receipt.json")
    json.dump(rows, open(out, "w"), indent=1)
    print(f"\nreceipt: {out}")


if __name__ == "__main__":
    main()
