"""The m-dependence at a fixed field and factor base: m = 4 .. 9.

The diagonal grid (ell ~ L/m) stops at m = 4, 12-bit fields and m = 5, 13 bits:
everything larger times out at 1200 s. This sweep holds p and ell fixed and moves
only m, so every extra point adds exactly one witness and one S_3 equation.

Ground truth for any m. The curves have prime order N ~ 2^L, so each factor-base
point P_i = k_i G. A decomposition into m distinct points with signs is a signed
subset of the k_i summing to k_R mod N, which a dynamic program over
(points used, residue) counts exactly in O(|FB| m N) time; no enumeration of
m-tuples. That gives the number of solutions S for every (target, m).

Baseline. Random sampling of sorted, signed m-subsets succeeds with probability
S_signed / (C(|FB|, m) 2^m), so it needs C(|FB|, m) 2^m / S_signed trials on
average. That is the generic cost a SAT decomposition has to beat; reporting
SAT conflicts next to it shows whether the solver uses the structure at all.
"""

from __future__ import annotations

import json
import math
import statistics
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from .instances import instance
from .multim import _subprocess


def factor_base(E, ell: int) -> list[tuple[int, tuple[int, int]]]:
    out = []
    for x in range(2 ** ell):
        P = E.lift_x(x)
        if P is not None and P[1] != 0:
            out.append((x, P))
    return out


def dlog_table(E, G, N) -> dict:
    table, Q = {}, None
    for k in range(N):
        table[Q] = k
        Q = E.add(Q, G)
    return table


def count_solutions(bits: int, target: int, ell: int, ms: list[int]) -> dict:
    """Exact signed and unsigned solution counts for every m in ms."""
    inst = instance(bits, "random", target)
    E, N, G, R = inst.E, inst.N, inst.G, inst.R
    logs = dlog_table(E, G, N)
    fb = factor_base(E, ell)
    ks = [logs[P] for _, P in fb]
    kR = logs[R]
    M = max(ms)
    # dp[j][r]: number of signed j-subsets of the points seen so far with sum r.
    dp = [[0] * N for _ in range(M + 1)]
    dp[0][0] = 1
    for k in ks:
        for j in range(M, 0, -1):
            prev, cur = dp[j - 1], dp[j]
            for r in range(N):
                c = prev[r]
                if c:
                    cur[(r + k) % N] += c
                    cur[(r - k) % N] += c
    out = {"bits": bits, "target": target, "ell": ell, "p": E.p, "N": N, "fb": len(fb), "counts": {}}
    for m in ms:
        signed = dp[m][kR]
        space = math.comb(len(fb), m) * 2 ** m
        out["counts"][m] = {"signed": signed, "space": space,
                            "random_trials": space / signed if signed else None}
    return out


def sweep(fields: list[tuple[int, int]], ms: list[int], variants: dict, out_path: str,
          targets: int = 4, timeout: int = 300, workers: int = 3, log=print) -> None:
    done = set()
    if Path(out_path).exists():
        for line in open(out_path):
            r = json.loads(line)
            if "variant" in r:
                done.add((r["m"], r["bits"], r["ell"], r["variant"], r["target"]))
    with open(out_path, "a") as f:
        for bits, ell in fields:
            truths = {t: count_solutions(bits, t, ell, ms) for t in range(targets)}
            for t, tr in truths.items():
                f.write(json.dumps({"truth": tr}) + "\n")
            alive = set(variants)
            for m in ms:
                jobs = [{"m": m, "bits": bits, "ell": ell, "target": t, "variant": v, "options": o,
                         "timeout": timeout} for v, o in variants.items() if v in alive
                        for t in range(targets) if (m, bits, ell, v, t) not in done
                        and truths[t]["fb"] >= m]
                if not jobs:
                    continue
                with ThreadPoolExecutor(workers) as pool:
                    results = list(pool.map(_subprocess, jobs))
                for r in results:
                    c = truths[r["target"]]["counts"][m]
                    r["signed_solutions"] = c["signed"]
                    r["random_trials"] = c["random_trials"]
                    f.write(json.dumps(r) + "\n")
                    f.flush()
                    log(f"{bits}b ell={ell} m={m} {r['variant']:>7} t{r['target']} {r['status']:>7} "
                        f"{r.get('solve_time', 0):7.1f}s {r.get('conflicts', 0):>9} conflicts "
                        f"S={c['signed']} random={c['random_trials'] or 0:.0f}")
                for v in list(alive):
                    rs = [r for r in results if r["variant"] == v]
                    if rs and all(r["status"] == "timeout" for r in rs):
                        alive.discard(v)
                        log(f"{bits}b: {v} timed out on every target at m={m}; skipping larger m")


def report(rows: list[dict]) -> str:
    geo = lambda xs: math.exp(statistics.fmean(math.log(max(x, 1)) for x in xs)) if xs else None
    runs = [r for r in rows if "variant" in r]
    truths = [r["truth"] for r in rows if "truth" in r]
    lines = ["| bits | ell | FB | m | variant | sat / unsat / timeout | median time (s) | geo-mean conflicts | geo-mean signed solutions | geo-mean random trials | conflicts / random trials |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for bits, ell, m, v in sorted({(r["bits"], r["ell"], r["m"], r["variant"]) for r in runs}):
        g = [r for r in runs if (r["bits"], r["ell"], r["m"], r["variant"]) == (bits, ell, m, v)]
        fin = [r for r in g if r["status"] in ("sat", "unsat")]
        fb = statistics.median(t["fb"] for t in truths if t["bits"] == bits and t["ell"] == ell)
        sat = sum(r["status"] == "sat" for r in g)
        uns = sum(r["status"] == "unsat" for r in g)
        c = geo([r["conflicts"] for r in fin])
        s = geo([r["signed_solutions"] for r in g])
        rt = geo([r["random_trials"] for r in g if r["random_trials"]])
        med = f"{statistics.median(r['solve_time'] for r in fin):.1f}" if fin else "-"
        ratio = f"{c / rt:.2g}" if c and rt else "-"
        lines.append(f"| {bits} | {ell} | {fb:.0f} | {m} | {v} | {sat} / {uns} / {len(g) - sat - uns} | {med} | "
                     f"{c:,.0f} | " if c else f"| {bits} | {ell} | {fb:.0f} | {m} | {v} | {sat} / {uns} / {len(g) - sat - uns} | {med} | - | ")
        lines[-1] += f"{s:,.1f} | " + (f"{rt:,.0f} | " if rt else "- | ") + ratio + " |"
    return "\n".join(lines)


FIELDS = [(10, 5), (12, 5)]
MS = [4, 5, 6, 7, 8, 9]

if __name__ == "__main__":
    if sys.argv[1] == "grid":
        sweep(FIELDS, MS, {"tree": {}, "lookup": {"encoding": "lookup"}}, "results/msweep.jsonl")
        print("GRID-DONE msweep", flush=True)
    elif sys.argv[1] == "report":
        print(report([json.loads(l) for f in sys.argv[2:] for l in open(f)]))
