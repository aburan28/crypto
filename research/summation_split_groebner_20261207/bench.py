"""Run paired local timings for complete reduced lex Gröbner bases."""

import argparse
import json
import os
import random
import sys
from pathlib import Path
from time import perf_counter_ns, process_time_ns

from cysignals.alarm import AlarmInterrupt, alarm, cancel_alarm
from sage.all import GF, PolynomialRing
from sage.version import version

from fixtures import decode, encode, fingerprint

CAS = {"std": "std", "slimgb": "slimgb", "groebner": "groebner",
       "stdfglm": "stdfglm", "domain-fglm": "stdfglm"}


def solve_cas(method, generators):
    poly, *domain = generators
    ring = poly.parent()
    if method == "domain-fglm":
        # The pure powers are pairwise coprime, so domain is already a GB.
        generators = [poly.reduce(domain), *domain]
    return ring.ideal(generators).groebner_basis("libsingular:" + CAS[method])


def canonical_hash(basis):
    return fingerprint(sorted(encode(poly) for poly in basis if poly))


def run_case(case, args):
    fixture_hash = case["sha256"]
    if fixture_hash != fingerprint({k: v for k, v in case.items() if k != "sha256"}):
        raise ValueError(f"fixture digest changed: {case['seed']}")
    n = case["order"] - 1
    ring = PolynomialRing(GF(case["prime"]), [f"x{i}" for i in range(1, n + 1)],
                          order="lex")
    generators = [decode(ring, terms) for terms in case["generators"]]
    if case["witness"] is not None and any(f(*case["witness"]) for f in generators):
        raise ValueError(f"bad witness: {case['seed']}")
    expected = None
    valid = True
    rng = random.Random(args.order_seed + case["seed"])
    for trial in range(args.repeats + 1):
        methods = args.methods.copy()
        rng.shuffle(methods)
        for method in methods:
            row = {"seed": case["seed"], "fixture": fixture_hash, "method": method,
                   "trial": trial, "warmup": trial == 0}
            alarm(args.timeout)
            start_cpu = process_time_ns()
            start_wall = perf_counter_ns()
            try:
                if method in CAS:
                    result = solve_cas(method, generators)
                    detail = {}
                else:
                    from candidates import solve_grid
                    result, detail = solve_grid(method, case, generators)
                wall = perf_counter_ns() - start_wall
                cpu = process_time_ns() - start_cpu
            except AlarmInterrupt:
                valid = False
                row.update(status="timeout")
            except Exception as exc:
                valid = False
                row.update(status="error", error=repr(exc))
            else:
                digest = canonical_hash(result)
                if expected is None:
                    expected = digest
                valid &= digest == expected
                row.update(status="ok" if digest == expected else "mismatch",
                           wall_ns=wall, cpu_ns=cpu, basis=digest,
                           basis_size=len(result), **detail)
            finally:
                cancel_alarm()
            print(json.dumps(row), flush=True)
    return valid


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--split", choices=["tune", "holdout", "all"], required=True)
    parser.add_argument("--methods", required=True, type=lambda s: s.split(","))
    parser.add_argument("--repeats", type=int, default=9)
    parser.add_argument("--timeout", type=float, default=8)
    parser.add_argument("--order-seed", type=int, default=20261207)
    parser.add_argument("--seeds", type=int, nargs="+")
    args = parser.parse_args()
    print(json.dumps({"kind": "header", "sage": version, "args": vars(args),
                      "affinity": sorted(os.sched_getaffinity(0))}), flush=True)
    valid = True
    for case in json.loads(Path("fixtures.json").read_text()):
        if args.split != "all" and case["split"] != args.split:
            continue
        if args.seeds and case["seed"] not in args.seeds:
            continue
        valid &= run_case(case, args)
    return 0 if valid else 1


if __name__ == "__main__":
    sys.exit(main())
