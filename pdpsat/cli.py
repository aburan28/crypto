"""Command line: solve one instance, run a benchmark grid, or render a report.

    python3 -m pdpsat.cli solve --bits 16 --ell 8 --m 2 [--solver cadical195] [--modular witness] ...
    python3 -m pdpsat.cli job '<json>'          # one benchmark job, JSON result on stdout
    python3 -m pdpsat.cli bench GRID [--workers 4] [--out results/]
    python3 -m pdpsat.cli report results/*.jsonl > results/REPORT.md
"""

from __future__ import annotations

import argparse
import json
import sys
import time

from .encode import Options, encode
from .instances import instance
from .solve import solve
from .truth import decompositions

TRUTH_LIMIT = 2 ** 20  # brute force is attempted when 2^((m-1) ell) is below this


def run_job(job: dict) -> dict:
    inst = instance(job["bits"], job.get("prime", "random"), job["target"])
    ell, m = job["ell"], job["m"]
    raw_options = dict(job.get("options", {}))
    square_witness = raw_options.pop("square_witness", False)
    opts = Options(**raw_options)
    solver = job.get("solver", "cadical195")
    head = {
        "instance": inst.name, "bits": inst.bits, "prime": inst.prime, "target": inst.target,
        "p": inst.E.p, "a": inst.E.a, "b": inst.E.b, "N": inst.N, "R": list(inst.R), "k": inst.k,
        "ell": ell, "m": m, "options": job.get("options", {}), "solver": solver,
    }
    if solver in ("cpsat", "cpsat-table"):
        # Idea: a word-level (integer) model instead of a bit-blasted one.
        from .cpsat import solve_cpsat

        r = solve_cpsat(inst.E, inst.R, ell, time_limit=job.get("timeout"), table=solver == "cpsat-table")
        out = {**head, "build_time": 0.0, "status": r["status"], "xs": r["xs"], "solve_time": r["wall_time"],
               "conflicts": r["conflicts"], "decisions": r["branches"], "propagations": 0, "restarts": 0,
               "nvars": 0, "nclauses": 0, "spurious": 0, "solutions": [list(r["xs"])] if r["xs"] else []}
        res = None
    elif solver.startswith("cubes"):
        # Idea: cube-and-conquer on the top bits of x_1 across four cores. "cubes4" = 2^4 cubes.
        from .parallel import solve_parallel

        k = int(solver[5:] or 4)
        t0 = time.perf_counter()
        enc = encode(inst.E, inst.R, ell, m, opts)
        build = time.perf_counter() - t0
        r = solve_parallel(enc, k=k, workers=4, solver="cadical195")
        out = {**head, "build_time": build, "status": r.status, "xs": r.xs, "solve_time": r.wall_time,
               "cpu_time": r.cpu_time, "cubes": r.cubes, "conflicts": r.conflicts, "decisions": 0,
               "propagations": 0, "restarts": 0, "nvars": enc.cnf.nvars, "nclauses": len(enc.cnf.clauses),
               "spurious": 0, "solutions": [list(r.xs)] if r.xs else []}
        res = None
    else:
        t0 = time.perf_counter()
        enc = encode(inst.E, inst.R, ell, m, opts)
        if square_witness:
            from .primefield_extra import add_square_witness

            add_square_witness(enc, inst.E, opts.modular)
        build = time.perf_counter() - t0
        res = solve(enc, solver, timeout=job.get("timeout"))
        out = {**head, "build_time": build, **res.as_dict()}
    if job.get("truth", True) and 2 ** ((m - 1) * ell) <= TRUTH_LIMIT:
        t0 = time.perf_counter()
        truth = decompositions(inst.E, inst.R, ell, m)
        out["brute_force_time"] = time.perf_counter() - t0
        out["truth"] = [list(t) for t in truth]
        out["truth_status"] = "sat" if truth else "unsat"
        if out["status"] != "timeout":
            xs = out.get("xs")
            out["agrees"] = (out["status"] == "sat") == bool(truth) and (xs is None or tuple(sorted(xs)) in truth)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="pdpsat")
    sub = ap.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("solve", help="encode and solve one instance")
    s.add_argument("--bits", type=int, required=True)
    s.add_argument("--prime", default="random", choices=["random", "pm"])
    s.add_argument("--target", type=int, default=0)
    s.add_argument("--ell", type=int, required=True)
    s.add_argument("--m", type=int, default=2)
    s.add_argument("--solver", default="cadical195")
    s.add_argument("--timeout", type=float)
    s.add_argument("--modular", default="witness", choices=["witness", "restoring", "fold"])
    s.add_argument("--reduce", default="lazy")
    s.add_argument("--no-symmetry", action="store_true")
    s.add_argument("--table", action="store_true")
    s.add_argument("--plain", action="store_true", help="S_3 in x1, x2 rather than e1, e2")
    s.add_argument("--dimacs", help="write the formula to this file and exit")

    j = sub.add_parser("job", help="run one benchmark job given as JSON")
    j.add_argument("json")

    b = sub.add_parser("bench", help="run a benchmark grid")
    b.add_argument("grid")
    b.add_argument("--workers", type=int, default=4)
    b.add_argument("--out", default="results")

    r = sub.add_parser("report", help="render results as Markdown")
    r.add_argument("files", nargs="+")

    args = ap.parse_args(argv)

    if args.cmd == "solve":
        options = {"modular": args.modular, "reduce": args.reduce, "symmetry": not args.no_symmetry,
                   "table": args.table, "symmetric": not args.plain}
        if args.dimacs:
            inst = instance(args.bits, args.prime, args.target)
            enc = encode(inst.E, inst.R, args.ell, args.m, Options(**options))
            with open(args.dimacs, "w") as f:
                f.write(enc.cnf.dimacs())
            print(f"{inst.name}: {enc.cnf.nvars} variables, {len(enc.cnf.clauses)} clauses -> {args.dimacs}")
            return 0
        out = run_job({"bits": args.bits, "prime": args.prime, "target": args.target, "ell": args.ell,
                       "m": args.m, "solver": args.solver, "timeout": args.timeout, "options": options})
        print(json.dumps(out, indent=1))
        return 0
    if args.cmd == "job":
        print(json.dumps(run_job(json.loads(args.json))))
        return 0
    if args.cmd == "bench":
        from .bench import run_grid
        run_grid(args.grid, args.workers, args.out)
        return 0
    if args.cmd == "report":
        from .bench import report
        sys.stdout.write(report(args.files))
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
