"""Other towers for the Petit-Kosters-Messeng factor base, under msolve's F4.

pkm.py measured the multiplicative 2-power tower t_{j+1} = t_j^2 (V = mu_{2^n}). The
subexponential hope in that line rests on a factor base with "virtual dimension": a set
cut out by a tower of low-degree maps. This module measures other towers at equal
factor-base size and field size, m = 2 and 3, planted decompositions:

- "tower2":  t_{j+1} = t_j^2,          t_{n-1}^2 = 1           V = mu_{2^n},    p = 1 mod 2^n
- "tower3":  t_{j+1} = t_j^3,          t_{n-1}^3 = 1           V = mu_{3^n},    p = 1 mod 3^n
- "cheb":    t_{j+1} = 2 t_j^2 - 1,    t_{n-1}^2 = 1           V = {x : T_{2^n}(x) = 1}
             (x = (z + 1/z) / 2 with z^(2^n) = 1; p = -1 mod 2^n, a prime family the
             multiplicative tower cannot use)
- "mixed":   squarings then cubings,   V = mu_{2^a 3^b},       p = 1 mod 2^a 3^b

Recorded: F4 max degree, time, largest matrix; 600 s limit.
    python3 -m pdpsat.pkm2 grid      # results/pkm2.jsonl
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import sympy as sp

from .ecc import Curve, is_prime
from .pkm import run_msolve, summation, to_msolve
from .rng import Rng


def _plant(E, pts, m, rng):
    while True:
        idx = sorted({rng.between(0, len(pts) - 1) for _ in range(m)})
        if len(idx) < m:
            continue
        R = None
        for i in idx:
            R = E.add(R, pts[i])
        if R is not None:
            return R


def instance(kind: str, m: int, n: int, seed: str = "0"):
    """(p, curve, V, R, steps) with steps the tower degrees (each 2 or 3; 'cheb' uses 2)."""
    rng = Rng(f"pkm2/{kind}/{seed}/{m}/{n}")
    if kind == "tower2":
        steps, order, sign = [2] * n, 2 ** n, 1
    elif kind == "tower3":
        steps, order, sign = [3] * n, 3 ** n, 1
    elif kind == "mixed":
        a, b = (n + 1) // 2, n // 2
        steps, order, sign = [2] * a + [3] * b, 2 ** a * 3 ** b, 1
    elif kind == "cheb":
        steps, order, sign = [2] * n, 2 ** n, -1
    else:
        raise ValueError(kind)
    target_bits = m * max(1, (order.bit_length() - (1 if kind == "cheb" else 0))) + 2
    while True:
        c = rng.between(max(2, 2 ** (target_bits - order.bit_length()) // 2), 2 ** (target_bits - order.bit_length() + 1))
        p = c * order + sign
        if 3 < p < 2 ** 31 and is_prime(p):
            break
    if kind == "cheb":
        # x = (z + 1/z)/2, z in the norm-1 subgroup of F_{p^2} of order 2^n: x = T-values;
        # equivalently the roots of T_{2^n}(x) = 1 in F_p, found by iterating the tower backwards.
        V = {1, p - 1}  # t_{n-1}^2 = 1
        for _ in range(n - 1):
            nxt = set()
            for t in V:
                # 2 s^2 - 1 = t  ->  s = +-sqrt((t + 1) / 2)
                from .ecc import sqrt_mod

                r = sqrt_mod((t + 1) * pow(2, -1, p) % p, p)
                if r is not None:
                    nxt |= {r, (-r) % p}
            V = nxt
        V = sorted(V)
    else:
        while True:
            g = pow(rng.between(2, p - 2), (p - 1) // order, p)
            if all(pow(g, order // q, p) != 1 for q in {s for s in steps}):
                break
        V = sorted({pow(g, i, p) for i in range(order)})
    while True:
        E = Curve(p, rng.between(1, p - 1), rng.between(1, p - 1))
        if (4 * E.a ** 3 + 27 * E.b ** 2) % p == 0:
            continue
        pts = [P for P in (E.lift_x(x) for x in V) if P is not None]
        if len(pts) >= m:
            return {"p": p, "E": E, "V": V, "fb": len(pts), "R": _plant(E, pts, m, rng), "steps": steps}


def system(kind: str, m: int, inst: dict):
    p, E, steps = inst["p"], inst["E"], inst["steps"]
    names, polys, xs = [], [], []
    for i in range(m):
        ts = sp.symbols(f"t{i}_0:{len(steps)}")
        names += [str(t) for t in ts]
        for j, d in enumerate(steps):
            nxt = 1 if j == len(steps) - 1 else ts[j + 1]
            if kind == "cheb":
                polys.append(2 * ts[j] ** 2 - 1 - nxt if j < len(steps) - 1 else ts[j] ** 2 - 1)
            else:
                polys.append(ts[j] ** d - nxt)
        xs.append(ts[0])
    polys.insert(0, summation(m, xs, inst["R"][0], E.a, E.b, p))
    return names, polys


def measure(kind: str, m: int, n: int, timeout: float = 600) -> dict:
    inst = instance(kind, m, n)
    names, polys = system(kind, m, inst)
    r = run_msolve(to_msolve(names, polys, inst["p"]), timeout)
    return {"kind": kind, "m": m, "n": n, "p": inst["p"], "p_bits": inst["p"].bit_length(), "fb": inst["fb"],
            "V": len(inst["V"]), "nvars": len(names), **r}


def grid(out="results/pkm2.jsonl", log=print):
    done = set()
    if Path(out).exists():
        done = {(r["kind"], r["m"], r["n"]) for r in map(json.loads, open(out))}
    plan = {("tower2", 2): range(3, 11), ("cheb", 2): range(3, 11), ("tower3", 2): range(2, 7),
            ("mixed", 2): range(2, 9), ("tower2", 3): range(2, 7), ("cheb", 3): range(2, 7),
            ("tower3", 3): range(2, 5), ("mixed", 3): range(2, 6)}
    with open(out, "a") as f:
        for (kind, m), ns in plan.items():
            for n in ns:
                if (kind, m, n) in done:
                    continue
                r = measure(kind, m, n)
                f.write(json.dumps(r) + "\n")
                f.flush()
                log(f"{kind:6s} m={m} n={n} |V|={r['V']:5d} fb={r['fb']:4d} p={r['p_bits']}b vars={r['nvars']:3d} "
                    f"{r['status']:7s} max_deg={r.get('max_deg', r.get('max_deg_reached'))} t={r['time']:.2f}s")
                if r["status"] in ("timeout", "crash"):
                    break


if __name__ == "__main__":
    grid()
    print("GRID-DONE pkm2", flush=True)
