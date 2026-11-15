"""The gap to Pollard rho: the standing yardstick for every decomposer in this package.

Conflicts, decisions and conflicts per candidate say how a solver behaves; they do not
say whether the attack is any good. The only question that matters for the ECDLP is how
the whole attack compares with Pollard rho on the same curve. This module answers it
for any decomposer, in two units:

- curve additions, counted for both sides by `attack.CountingCurve` (rho's r-adding
  walk with setup; the attack's walk, shared tables, verification and any additions the
  decomposer itself performs). A SAT decomposer does no curve additions inside the
  solver, so for CNF decomposers this unit flatters the attack; read the time column.
- wall time, both sides in the same Python process on the same machine.

gap = attack / rho. A gap below 1 would mean the attack beats rho at that size; a gap
that grows with the field means it never will. Every job runs in a subprocess with a
hard time limit; a job that hits it reports the limit as a lower bound on the time gap.

Usage:
    python3 -m pdpsat.rhogap grid                  # every registered decomposer
    python3 -m pdpsat.rhogap one NAME BITS ELL M K # one cell, printed as JSON
    python3 -m pdpsat.rhogap report [file]         # results/RHOGAP.md
New decomposers are added to DECOMPOSERS and to GRID; see CLAUDE.md in this directory.
"""

from __future__ import annotations

import json
import math
import statistics
import subprocess
import sys
import time
from pathlib import Path
from typing import Callable

from .attack import CountingCurve, ksum_table, mitm_decomposer, pollard_rho, propagator_decomposer
from .ecc import Curve, Point, factor_base, random_prime_order_curve
from .index_calculus import index_calculus
from .rng import Rng

LABEL = "pdpsat/attack"  # same curves as attack.py


def cnf_decomposer(E: Curve, fb, ell: int, m: int, k, table, direct: bool = False):
    from .encode import Options, encode
    from .solve import solve

    opts = Options(table=True, direct=direct)

    def decompose(R: Point):
        res = solve(encode(E, R, ell, m, opts), "cadical195")
        return (tuple(res.xs), tuple(res.signs)) if res.status == "sat" else None

    return decompose


# name -> (factory(E, fb, ell, m, k, table) -> decompose, needs a k-sum table)
DECOMPOSERS: dict[str, tuple[Callable, bool]] = {
    "cnf": (cnf_decomposer, False),
    "cnf-direct-s4": (lambda E, fb, ell, m, k, t: cnf_decomposer(E, fb, ell, m, k, t, direct=True), False),
    "prop-enum": (lambda E, fb, ell, m, k, t: propagator_decomposer(E, fb, ell, m, None, None), False),
    "prop-mitm": (propagator_decomposer, True),
    "py-mitm": (lambda E, fb, ell, m, k, t: mitm_decomposer(E, fb, m, k, t), True),
}


def curve(bits: int):
    rng = Rng(f"{LABEL}/{bits}")
    E, N, G = random_prime_order_curve(bits, rng)
    kQ = rng.between(2, N - 1)
    return E, N, G, kQ


def rho_baseline(bits: int, reps: int = 5) -> dict:
    E, N, G, kQ = curve(bits)
    Q = E.mul(kQ, G)
    runs = [pollard_rho(E, N, G, Q, Rng(f"{LABEL}/{bits}/rho/{i}")) for i in range(reps)]
    assert all(r["k"] == kQ for r in runs)
    return {"adds": statistics.fmean(r["adds"] for r in runs),
            "time": statistics.fmean(r["time"] for r in runs),
            "adds_expected": math.sqrt(math.pi * N / 2), "reps": reps}


def attack(name: str, bits: int, ell: int, m: int, k: int | None) -> dict:
    factory, needs_table = DECOMPOSERS[name]
    E0, N, G, kQ = curve(bits)
    Q = E0.mul(kQ, G)
    E = CountingCurve.of(E0)
    fb = factor_base(E0, ell)
    t0 = time.perf_counter()
    table = ksum_table(E, fb, k) if needs_table else None
    dec = factory(E, fb, ell, m, k, table)
    res = index_calculus(E, N, G, Q, ell, m, rng=Rng(f"{LABEL}/{bits}/walk"), decomposer=dec, walk=True)
    assert res["k_verified"] and res["k"] == kQ
    return {"adds": E.adds, "time": time.perf_counter() - t0, "fb": len(fb), "N": N,
            "relations": res["relations"], "attempts": res["attempts"]}


def one(name: str, bits: int, ell: int, m: int, k: int | None) -> dict:
    rho = rho_baseline(bits)
    att = attack(name, bits, ell, m, k)
    return {"name": name, "bits": bits, "ell": ell, "m": m, "k": k, "status": "done",
            "attack_adds": att["adds"], "attack_time": att["time"], "fb": att["fb"], "N": att["N"],
            "rho_adds": rho["adds"], "rho_time": rho["time"],
            "gap_adds": att["adds"] / rho["adds"], "gap_time": att["time"] / rho["time"],
            "bound_2sqrtFN_over_rho": 2 * math.sqrt(att["fb"] * att["N"]) / rho["adds"]}


def one_subprocess(name: str, bits: int, ell: int, m: int, k: int | None, limit: float) -> dict:
    cmd = [sys.executable, "-m", "pdpsat.rhogap", "one", name, str(bits), str(ell), str(m), str(k or 0)]
    t0 = time.perf_counter()
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=limit,
                           cwd=Path(__file__).resolve().parent.parent)
    except subprocess.TimeoutExpired:
        rho = rho_baseline(bits)
        return {"name": name, "bits": bits, "ell": ell, "m": m, "k": k, "status": "timeout",
                "attack_time": limit, "rho_adds": rho["adds"], "rho_time": rho["time"],
                "gap_time": limit / rho["time"]}
    if p.returncode != 0:
        return {"name": name, "bits": bits, "ell": ell, "m": m, "k": k, "status": "error",
                "stderr": p.stderr[-800:], "wall": time.perf_counter() - t0}
    return json.loads(p.stdout)


# (name, bits, ell, m, k). CNF cells are kept small: they are the slow ones.
GRID = (
    [("cnf", b, l, 2, None) for b, l in [(12, 5), (14, 6), (16, 7)]]
    + [("cnf-direct-s4", b, l, 3, None) for b, l in [(12, 4), (14, 5), (16, 5)]]
    + [("prop-enum", b, l, 3, None) for b, l in [(14, 5), (16, 6), (18, 7), (20, 7), (22, 7)]]
    + [(n, b, l, 3, 2) for n in ("prop-mitm", "py-mitm") for b, l in [(14, 5), (16, 6), (18, 7), (20, 7), (22, 7), (24, 8)]]
)


def grid(out_path: str = "results/rhogap.jsonl", limit: float = 900, log=print) -> None:
    done = set()
    if Path(out_path).exists():
        done = {(r["name"], r["bits"], r["ell"], r["m"], r["k"]) for r in map(json.loads, open(out_path))}
    with open(out_path, "a") as f:
        for cell in GRID:
            if cell in done:
                continue
            r = one_subprocess(*cell, limit=limit)
            f.write(json.dumps(r) + "\n")
            f.flush()
            log(f"{r['name']:>14} {r['bits']}b l={r['ell']} m={r['m']} k={r['k']}: {r['status']}, "
                f"gap {r.get('gap_adds', float('nan')):.1f}x adds, {r.get('gap_time', float('nan')):.0f}x time")


def report(rows: list[dict]) -> str:
    lines = ["Gap to Pollard rho on the same curve (attack / rho; rho = mean of 5 runs). "
             "Below 1 would beat rho. A timeout gives a lower bound on the time gap.", "",
             "| decomposer | bits | ell, m, k | F | status | attack adds | rho adds | gap (adds) | "
             "attack time | rho time | gap (time) | 2 sqrt(FN) / rho |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in sorted(rows, key=lambda r: (r["name"], r["bits"])):
        if r["status"] == "error":
            continue
        t = r["status"] == "timeout"
        lines.append(
            f"| {r['name']} | {r['bits']} | {r['ell']}, {r['m']}, {r['k'] or '-'} | {r.get('fb', '-')} | {r['status']} | "
            + (f"- | {r['rho_adds']:,.0f} | - | > {r['attack_time']:.0f} s | {r['rho_time'] * 1e3:.1f} ms | "
               f"> {r['gap_time']:,.0f} | - |" if t else
               f"{r['attack_adds']:,} | {r['rho_adds']:,.0f} | {r['gap_adds']:.1f} | {r['attack_time']:.2f} s | "
               f"{r['rho_time'] * 1e3:.1f} ms | {r['gap_time']:,.0f} | {r['bound_2sqrtFN_over_rho']:.1f} |"))
    return "\n".join(lines)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "one":
        name, bits, ell, m, k = sys.argv[2], *map(int, sys.argv[3:7])
        print(json.dumps(one(name, bits, ell, m, k or None)))
    elif cmd == "grid":
        grid()
        print("GRID-DONE rhogap", flush=True)
    elif cmd == "report":
        path = sys.argv[2] if len(sys.argv) > 2 else "results/rhogap.jsonl"
        print(report([json.loads(l) for l in open(path)]))
