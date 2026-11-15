"""Semaev's split summation system under F4: the 2015 first-fall-degree claim, measured.

Semaev (2015) proposed replacing S_{m+1} by a chain of S_3 equations with m - 2 auxiliary
unknowns T_i,
    S_3(x_1, x_2, T_1) = 0, S_3(T_1, x_3, T_2) = 0, ..., S_3(T_{m-2}, x_m, x_R) = 0,
with the x_i restricted to a factor base, and conjectured that Groebner bases solve such
systems at a low degree of regularity (which would make the decomposition subexponential).
Later work questioned that heuristic. Here the chain is solved by msolve with the x_i
restricted by the towers of pkm2.py (V = mu_{2^a 3^b}, size about p^(1/m)), planted
decompositions, m = 3 and 4; recorded: F4 max degree, time, largest matrix.

    python3 -m pdpsat.semaev_chain      # results/semaev_chain.jsonl
"""

from __future__ import annotations

import json
from pathlib import Path

import sympy as sp

from .pkm import S3, run_msolve, to_msolve
from .pkm2 import instance


def system(inst: dict, m: int):
    E, steps = inst["E"], inst["steps"]
    names, polys, xs = [], [], []
    for i in range(m):
        ts = sp.symbols(f"t{i}_0:{len(steps)}")
        names += [str(t) for t in ts]
        for j, d in enumerate(steps):
            nxt = 1 if j == len(steps) - 1 else ts[j + 1]
            polys.append(ts[j] ** d - nxt)
        xs.append(ts[0])
    Ts = sp.symbols(f"T0:{m - 2}")
    names += [str(T) for T in Ts]
    chain = [xs[0]] + list(Ts)
    eqs = []
    prev = xs[0]
    for i in range(1, m):
        nxt = Ts[i - 1] if i < m - 1 else inst["R"][0]
        eqs.append(sp.expand(S3(prev, xs[i], nxt, E.a, E.b)))
        prev = nxt
    return names, eqs + polys


def run(out="results/semaev_chain.jsonl", timeout=600, log=print):
    done = set()
    if Path(out).exists():
        done = {(r["m"], r["n"]) for r in map(json.loads, open(out))}
    with open(out, "a") as f:
        for m, ns in ((3, range(2, 9)), (4, range(2, 7))):
            for n in ns:
                if (m, n) in done:
                    continue
                inst = instance("mixed", m, n, seed="chain")
                names, polys = system(inst, m)
                r = run_msolve(to_msolve(names, polys, inst["p"]), timeout)
                row = {"m": m, "n": n, "p": inst["p"], "p_bits": inst["p"].bit_length(), "V": len(inst["V"]),
                       "fb": inst["fb"], "nvars": len(names), **r}
                f.write(json.dumps(row) + "\n")
                f.flush()
                log(f"chain m={m} n={n} |V|={row['V']:5d} p={row['p_bits']}b vars={row['nvars']:3d} {row['status']:7s} "
                    f"max_deg={row.get('max_deg', row.get('max_deg_reached'))} t={row['time']:.2f}s")
                if row["status"] == "timeout":
                    break


if __name__ == "__main__":
    run()
    print("GRID-DONE chain", flush=True)
