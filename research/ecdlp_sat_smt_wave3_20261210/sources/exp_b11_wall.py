#!/usr/bin/env python3
"""B11 tranche 3 — multi-scalar relations at the K-batch clause wall.

Tranche 2b showed RCB guard-free complete addition halves the clause count of
the guarded BL control on multi-scalar relations (x0.45-0.50 at wk=6). This
script pushes the same comparison into the wall regime (wk=8-10, where the
single-scalar ladder hit ~1M clauses / CaDiCaL timeouts) to answer: at what
relation width does each encoder die, and does the clause halving buy the
guarded control ~2x the width headroom?

Instances: the bench curves (easy/small/med/hard parameters) lifted to
multi-scalar: P2 = [7]P1, Q2 = [d1]P1 + [d2]P2 with fixed witnesses
(d1,d2) = (123,77) < 2^8; scalars k1,k2 in [1, 2^wk), k >= 1, no upper bound
(the word-level B10 domain; guards/RCB-completeness cover everything else).

| instance    | p    | w  | r    | wk | est. RCB clauses | est. guarded |
| ms251_wk8   | 251  | 8  | 79   | 8  | ~0.7M            | ~1.4M        |
| ms509_wk10  | 509  | 9  | 179  | 10 | ~1.05M           | ~2.1M        |
| ms1021_wk10 | 1021 | 10 | 263  | 10 | ~1.4M            | ~2.7M        |
| ms2053_wk10 | 2053 | 11 | 1031 | 10 | ~1.7M            | ~3.3M        |

Gate: free-solve models verified [k1]P1+[k2]P2 == Q2 from coordinates
(encoders themselves pin-test-verified in tranche 2b). CaDiCaL 3.1.0,
--modelalllits=true, 300 s cap (matches the tranche-2 ladder).

Usage:  ../.venv/bin/python exp_b11_wall.py [--timeout SEC] [--only name,...]
"""
import argparse, json, os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, HERE)

from ecdlp_cnf import _dbl, _add, _mul, run_solver, write_dimacs
from exp_b11_cnf import CADICAL, k_from_model_fixed
from exp_b11_multiscalar_cnf import (encode_rcb_multi, encode_jacobian_multi,
                                     gate_multi)

D1, D2 = 123, 77  # fixed witnesses, < 2^8 <= 2^wk for all ladder rungs

# (name, p, a, b, P1, r, wk) — bench-curve parameters
LADDER = [
    ("ms251_wk8",   251,  177, 162,  (21, 29),    79,   8),
    ("ms509_wk10",  509,  446, 410,  (242, 299),  179,  10),
    ("ms1021_wk10", 1021, 275, 872,  (550, 671),  263,  10),
    ("ms2053_wk10", 2053, 648, 351,  (1504, 253), 1031, 10),
]


def run_cell(name, p, a, b, P1, wk, encoder, tag, outdir, timeout, keep_cnf=False):
    P2 = _mul(7, P1, a, p)
    Q2 = _add(_mul(D1, P1, a, p), _mul(D2, P2, a, p), a, p)
    t0 = time.time()
    C, meta = encoder(p, a, b, P1, P2, Q2, wk=wk)
    gen = time.time() - t0
    path = os.path.join(outdir, f"{name}_{tag}.cnf")
    write_dimacs(C, path, comment=f"B11 tranche3 {tag} {name}: p={p} wk={wk}")
    st, lits, dt, tail = run_solver(CADICAL, path, timeout=timeout,
                                    extra=["--modelalllits=true"])
    kv = gate = None
    if st == "sat":
        k1 = k_from_model_fixed(lits, meta["kbits"][0])
        k2 = k_from_model_fixed(lits, meta["kbits"][1])
        kv = (k1, k2)
        gate = gate_multi(kv, P1, P2, a, p, Q2)
    if not keep_cnf:
        os.unlink(path)   # wall-scale files are large; receipts, not DIMACS
    return dict(name=name, tag=tag, p=p, wk=wk, nvars=meta["nvars"],
                nclauses=meta["nclauses"], gen_s=round(gen, 2), status=st,
                solve_s=round(dt, 2), k=kv, gate=gate,
                Q2=Q2, P2=P2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--timeout", type=int, default=300)
    ap.add_argument("--only", default=None)
    ap.add_argument("--outdir", default=os.path.join(HERE, "b11_cnf"))
    ap.add_argument("--keep-cnf", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    only = set(args.only.split(",")) if args.only else None
    rows = []
    for (name, p, a, b, P1, r, wk) in LADDER:
        if only and name not in only:
            continue
        print(f"\n=== {name}: p={p} r={r} wk={wk} witnesses=({D1},{D2}) ===")
        for enc, tag in ((encode_rcb_multi, "rcb"),
                         (encode_jacobian_multi, "jacobian-guarded")):
            row = run_cell(name, p, a, b, P1, wk, enc, tag, args.outdir,
                           args.timeout, keep_cnf=args.keep_cnf)
            rows.append(row)
            print(f"  [{tag:17s}] nvars={row['nvars']} nclauses={row['nclauses']} "
                  f"gen={row['gen_s']}s status={row['status']} "
                  f"solve={row['solve_s']}s k={row['k']} gate={row['gate']}")
    print("\n=== summary (wall ladder) ===")
    by_name = {}
    for row in rows:
        by_name.setdefault(row["name"], {})[row["tag"]] = row
    for name, pair in by_name.items():
        j, r_ = pair.get("jacobian-guarded"), pair.get("rcb")
        if j and r_:
            cr = r_["nclauses"] / j["nclauses"] if j["nclauses"] else float("nan")
            print(f"  {name}: clauses {j['nclauses']} (guarded) vs {r_['nclauses']} "
                  f"(rcb, x{cr:.2f}) | guarded {j['status']}@{j['solve_s']}s | "
                  f"rcb {r_['status']}@{r_['solve_s']}s | gates {j['gate']}/{r_['gate']}")
    out = os.path.join(args.outdir, "receipt_wall.json")
    json.dump(rows, open(out, "w"), indent=1)
    print(f"\nreceipt: {out}")


if __name__ == "__main__":
    main()
