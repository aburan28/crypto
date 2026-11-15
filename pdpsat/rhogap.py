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

from .attack import (CountingCurve, enum_decomposer, ksum_table, ksum_table_naive, mitm_decomposer, mitm_decomposer_v2, pollard_rho,
                     pollard_rho_neg, propagator_decomposer)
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


def rr_counted(E, fb, ell: int, m: int, k, table, mode: str = "enum"):
    """rr.rr_decomposer with its field work (I = 10 M, addition = I + 3 M) added to the
    CountingCurve's counter in affine-addition equivalents; it performs no curve additions."""
    from .rr import rr_decomposer

    dec = rr_decomposer(E, fb, m, k, mode=mode)
    state = {"charged": 0}

    def decompose(R: Point):
        out = dec(R)
        total = int(dec.ops.add_eq())
        E.adds += total - state["charged"]
        state["charged"] = total
        return out

    decompose.ops = dec.ops
    return decompose


# name -> (factory(E, fb, ell, m, k, table) -> decompose, table builder or None, early-stop interval or None).
# The v1 entries keep the naive table and full relation count so their gaps stay reproducible.
DECOMPOSERS: dict[str, tuple[Callable, Callable | None, int | None]] = {
    "cnf": (cnf_decomposer, None, None),
    "cnf-direct-s4": (lambda E, fb, ell, m, k, t: cnf_decomposer(E, fb, ell, m, k, t, direct=True), None, None),
    "prop-enum": (lambda E, fb, ell, m, k, t: propagator_decomposer(E, fb, ell, m, None, None), None, None),
    "prop-mitm": (propagator_decomposer, ksum_table_naive, None),
    "py-mitm": (lambda E, fb, ell, m, k, t: mitm_decomposer(E, fb, m, k, t), ksum_table_naive, None),
    # v2: 2 additions per table pair, early stop; the Python one also matches unordered suffixes.
    "prop-mitm-v2": (propagator_decomposer, ksum_table, 4),
    "py-mitm-v2": (lambda E, fb, ell, m, k, t: mitm_decomposer_v2(E, fb, m, k, t), ksum_table, 4),
    # The index-calculus baseline: textbook exhaustive decomposition, a fresh scalar
    # multiplication per target (no walk), the full relation count (no early stop).
    "ic-baseline": (lambda E, fb, ell, m, k, t: enum_decomposer(E, fb, m), None, None),
    # Riemann-Roch / Abel decomposition (rr.py): the same sorted signed subsets as the baseline,
    # the last point read off the function in L((m+1) O) through -R and the chosen points
    # instead of a curve addition. Same target generation and relation count as the baseline,
    # so the speedup isolates the decomposer.
    "rr-mk": (rr_counted, None, None),
}
NO_WALK = {"ic-baseline", "rr-mk"}


def curve(bits: int, label: str = LABEL):
    rng = Rng(f"{label}/{bits}")
    E, N, G = random_prime_order_curve(bits, rng)
    kQ = rng.between(2, N - 1)
    return E, N, G, kQ


def rho_baseline(bits: int, reps: int = 5) -> dict:
    """Plain rho and rho with the negation map, mean of `reps` runs each. `adds` and
    `time` are the better of the two, which is what every gap is measured against."""
    E, N, G, kQ = curve(bits)
    Q = E.mul(kQ, G)
    plain = [pollard_rho(E, N, G, Q, Rng(f"{LABEL}/{bits}/rho/{i}")) for i in range(reps)]
    neg = [pollard_rho_neg(E, N, G, Q, Rng(f"{LABEL}/{bits}/rhoneg/{i}")) for i in range(reps)]
    assert all(r["k"] == kQ for r in plain + neg)
    pa, pt = statistics.fmean(r["adds"] for r in plain), statistics.fmean(r["time"] for r in plain)
    na, nt = statistics.fmean(r["adds"] for r in neg), statistics.fmean(r["time"] for r in neg)
    return {"adds": min(pa, na), "time": min(pt, nt), "plain_adds": pa, "plain_time": pt,
            "neg_adds": na, "neg_time": nt, "adds_expected": math.sqrt(math.pi * N / 2), "reps": reps}


def attack(name: str, bits: int, ell: int, m: int, k: int | None, label: str = LABEL, rep: int = 0) -> dict:
    """One full attack. rep 0 is the curve's standard target; rep i > 0 a fresh target and walk."""
    factory, builder, check_every = DECOMPOSERS[name]
    E0, N, G, kQ = curve(bits, label)
    walk_label = f"{label}/{bits}/walk"
    if rep:
        kQ = Rng(f"{label}/{bits}/target/{rep}").between(2, N - 1)
        walk_label += f"/{rep}"
    Q = E0.mul(kQ, G)
    E = CountingCurve.of(E0)
    fb = factor_base(E0, ell)
    t0 = time.perf_counter()
    table = builder(E, fb, k) if builder else None
    dec = factory(E, fb, ell, m, k, table)
    res = index_calculus(E, N, G, Q, ell, m, rng=Rng(walk_label), decomposer=dec, walk=name not in NO_WALK,
                         check_every=check_every, max_attempts=200 * (len(fb) + 1))
    assert res["k_verified"] and res["k"] == kQ
    return {"adds": E.adds, "time": time.perf_counter() - t0, "fb": len(fb), "N": N,
            "relations": res["relations"], "attempts": res["attempts"]}


def one(name: str, bits: int, ell: int, m: int, k: int | None, reps: int = 1) -> dict:
    """The gap for one cell; with reps > 1 the attack cost is the mean over reps targets."""
    rho = rho_baseline(bits)
    runs = [attack(name, bits, ell, m, k, rep=i) for i in range(reps)]
    att = {"adds": statistics.fmean(r["adds"] for r in runs), "time": statistics.fmean(r["time"] for r in runs),
           "fb": runs[0]["fb"], "N": runs[0]["N"]}
    return {"name": name, "bits": bits, "ell": ell, "m": m, "k": k, "status": "done", "reps": reps,
            "attack_adds_runs": [r["adds"] for r in runs],
            "attack_adds": att["adds"], "attack_time": att["time"], "fb": att["fb"], "N": att["N"],
            "rho_adds": rho["adds"], "rho_time": rho["time"],
            "rho_plain_adds": rho["plain_adds"], "rho_neg_adds": rho["neg_adds"],
            "gap_adds": att["adds"] / rho["adds"], "gap_time": att["time"] / rho["time"],
            "bound_2sqrtFN_over_rho": 2 * math.sqrt(att["fb"] * att["N"]) / rho["adds"]}


def one_subprocess(name: str, bits: int, ell: int, m: int, k: int | None, limit: float, reps: int = 1) -> dict:
    cmd = [sys.executable, "-m", "pdpsat.rhogap", "one", name, str(bits), str(ell), str(m), str(k or 0), str(reps)]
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


TUNED = [("py-mitm-v2", b) for b in range(14, 31, 2)] + [("prop-mitm-v2", b) for b in range(14, 25, 2)]


def grid_tuned(out_path: str = "results/rhogap.jsonl", limit: float = 1800, log=print) -> None:
    """Cells whose parameters are chosen by tune.tune on a separate curve."""
    from .tune import tune

    done = set()
    if Path(out_path).exists():
        done = {(r["name"], r["bits"]) for r in map(json.loads, open(out_path)) if r.get("tuned")}
    with open(out_path, "a") as f:
        for name, bits in TUNED:
            if (name, bits) in done:
                continue
            ell, m, k = tune(name, bits, log=log)
            r = one_subprocess(name, bits, ell, m, k, limit=limit, reps=3)
            r["tuned"] = True
            f.write(json.dumps(r) + "\n")
            f.flush()
            log(f"{name:>14} {bits}b tuned l={ell} m={m} k={k}: {r['status']}, "
                f"gap {r.get('gap_adds', float('nan')):.1f}x adds, {r.get('gap_time', float('nan')):.0f}x time")


RHO_TABLE = "results/rho_baseline.json"


def rho_table(bits_list=range(12, 31, 2), reps: int = 20, path: str = RHO_TABLE) -> dict:
    """One shared rho baseline per field size (plain and with the negation map, `reps` runs
    each); the report recomputes every gap against it, so all rows share one yardstick."""
    out = {}
    for bits in bits_list:
        r = rho_baseline(bits, reps=reps)
        out[str(bits)] = r
        print(f"rho {bits}b: plain {r['plain_adds']:,.0f}, negation map {r['neg_adds']:,.0f}, "
              f"expected plain {r['adds_expected']:,.0f}", flush=True)
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    return out


def rebase(rows: list[dict], path: str = RHO_TABLE) -> list[dict]:
    """Recompute rho_* and gap_* from the shared baseline, where it covers the row's size."""
    if not Path(path).exists():
        return rows
    table = json.load(open(path))
    out = []
    for r in rows:
        b = table.get(str(r["bits"]))
        if b and r["status"] in ("done", "timeout"):
            r = dict(r, rho_adds=b["adds"], rho_time=b["time"], rho_plain_adds=b["plain_adds"],
                     rho_neg_adds=b["neg_adds"])
            r["gap_time"] = r["attack_time"] / b["time"]
            if r["status"] == "done":
                r["gap_adds"] = r["attack_adds"] / b["adds"]
                r["bound_2sqrtFN_over_rho"] = 2 * math.sqrt(r["fb"] * r["N"]) / b["adds"]
        out.append(r)
    return out


def report(rows: list[dict]) -> str:
    rows = rebase(rows)
    lines = ["Gap to Pollard rho on the same curve (attack / rho; rho = the better of plain rho and rho "
             "with the negation map, mean of 20 runs each, from results/rho_baseline.json; tuned rows are "
             "the mean of 3 targets with parameters chosen on two other curves). "
             "Below 1 would beat rho. A timeout gives a lower bound on the time gap.", "",
             "| decomposer | bits | ell, m, k | F | status | attack adds | rho adds | gap (adds) | "
             "attack time | rho time | gap (time) | 2 sqrt(FN) / rho |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in sorted(rows, key=lambda r: (r["name"], r.get("tuned", False), r["bits"])):
        if r["status"] == "error":
            continue
        t = r["status"] == "timeout"
        lines.append(
            f"| {r['name']}{' (tuned)' if r.get('tuned') else ''} | {r['bits']} | {r['ell']}, {r['m']}, {r['k'] or '-'} | {r.get('fb', '-')} | {r['status']} | "
            + (f"- | {r['rho_adds']:,.0f} | - | > {r['attack_time']:.0f} s | {r['rho_time'] * 1e3:.1f} ms | "
               f"> {r['gap_time']:,.0f} | - |" if t else
               f"{r['attack_adds']:,} | {r['rho_adds']:,.0f} | {r['gap_adds']:.1f} | {r['attack_time']:.2f} s | "
               f"{r['rho_time'] * 1e3:.1f} ms | {r['gap_time']:,.0f} | {r['bound_2sqrtFN_over_rho']:.1f} |"))
    return "\n".join(lines)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "one":
        name, bits, ell, m, k = sys.argv[2], *map(int, sys.argv[3:7])
        reps = int(sys.argv[7]) if len(sys.argv) > 7 else 1
        print(json.dumps(one(name, bits, ell, m, k or None, reps)))
    elif cmd == "grid":
        grid()
        print("GRID-DONE rhogap", flush=True)
    elif cmd == "rho-table":
        rho_table()
    elif cmd == "grid-tuned":
        grid_tuned()
        print("GRID-DONE tuned", flush=True)
    elif cmd == "report":
        path = sys.argv[2] if len(sys.argv) > 2 else "results/rhogap.jsonl"
        print(report([json.loads(l) for l in open(path)]))
