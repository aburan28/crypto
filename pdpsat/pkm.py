"""Degree of regularity of point-decomposition systems: the Petit-Kosters-Messeng route.

The only published line toward a subexponential decomposition over prime fields
(Petit, Kosters, Messeng, PKC 2016) replaces Weil descent by a factor base with algebraic
structure: V = {x : x^(2^n) = 1}, a subgroup of F_p^* of order 2^n (p = 1 mod 2^n), with
membership written as a tower of squarings
    t_0 = x,  t_{j+1} = t_j^2,  t_{n-1}^2 = 1,
so that the decomposition system S_{m+1}(x_1, .., x_m, x_R) = 0 plus m towers is a system
of many low-degree equations, like the systems that Weil descent produces over binary
fields. A Groebner-basis algorithm on such a system costs about C(v + D, D)^omega with v
variables and D the degree of regularity; the decomposition is subexponential only if D
grows slowly enough as n (and p ~ 2^(m n)) grows. That growth is what this module
measures, with msolve's F4 (the largest degree of any F4 round, "max_deg").

Control: the interval factor base x < 2^n written in bits, x = sum 2^j b_j with
b_j^2 = b_j, the same factor-base size and the same S_{m+1}.

Each instance has a planted decomposition (R = P_1 + ... + P_m with x(P_i) in the factor
base), so the system is consistent. SAT solving of the same tower system was measured in
algfb.py ("c-power": 19 to 111 times worse than the interval factor base).

    python3 -m pdpsat.pkm grid      # results/pkm.jsonl
    python3 -m pdpsat.pkm report    # results/PKM.md
"""

from __future__ import annotations

import json
import re
import subprocess
import sys
import tempfile
import time
from functools import lru_cache
from pathlib import Path

import sympy as sp

from .ecc import Curve, is_prime, sqrt_mod
from .rng import Rng

X1, X2, X3, X4, XX, A, B = sp.symbols("X1 X2 X3 X4 XX A B")


def S3(u, v, w, a=A, b=B):
    return (u - v) ** 2 * w ** 2 - 2 * ((u + v) * (u * v + a) + 2 * b) * w + (u * v - a) ** 2 - 4 * b * (u + v)


@lru_cache(maxsize=None)
def S4_symbolic():
    """S_4(X1, X2, X3, X4) = Res_XX(S_3(X1, X2, XX), S_3(X3, X4, XX)), in A, B."""
    return sp.expand(sp.resultant(S3(X1, X2, XX), S3(X3, X4, XX), XX))


def summation(m: int, xs: list, xR: int, a: int, b: int, p: int):
    if m == 2:
        return sp.expand(S3(xs[0], xs[1], xR, a, b))
    if m == 3:
        return sp.expand(S4_symbolic().subs({X1: xs[0], X2: xs[1], X3: xs[2], X4: xR, A: a, B: b}))
    raise ValueError("m must be 2 or 3")


def make_instance(m: int, n: int, seed: str):
    """p = 1 mod 2^n with p ~ 2^(m n + 2); a curve; a planted R = P_1 + .. + P_m with x in V and
    a planted R' with x in the interval [0, 2^n)."""
    rng = Rng(f"pkm/{seed}/{m}/{n}")
    bits = m * n + 2
    while True:
        c = rng.between(2 ** (bits - n - 1), 2 ** (bits - n) - 1)
        p = c * 2 ** n + 1
        if p < 2 ** 31 and is_prime(p):
            break
    # generator of the 2^n-torsion of F_p^*
    while True:
        g = pow(rng.between(2, p - 2), (p - 1) >> n, p)
        if pow(g, 1 << (n - 1), p) != 1:
            break
    V = [pow(g, i, p) for i in range(1 << n)]
    while True:
        E = Curve(p, rng.between(1, p - 1), rng.between(1, p - 1))
        if (4 * E.a ** 3 + 27 * E.b ** 2) % p == 0:
            continue
        ptsV = [E.lift_x(x) for x in V]
        ptsV = [P for P in ptsV if P is not None]
        ptsI = [E.lift_x(x) for x in range(1 << n)]
        ptsI = [P for P in ptsI if P is not None]
        if len(ptsV) >= m and len(ptsI) >= m:
            break

    def plant(pts):
        while True:
            idx = sorted({rng.between(0, len(pts) - 1) for _ in range(m)})
            if len(idx) < m:
                continue
            R = None
            for i in idx:
                R = E.add(R, pts[i])
            if R is not None:
                return R

    return {"p": p, "a": E.a, "b": E.b, "g": g, "RV": plant(ptsV), "RI": plant(ptsI),
            "fbV": len(ptsV), "fbI": len(ptsI)}


def system(m: int, n: int, inst: dict, kind: str) -> tuple[list[str], list]:
    p, a, b = inst["p"], inst["a"], inst["b"]
    polys, names = [], []
    xs = []
    for i in range(m):
        if kind == "tower":
            ts = sp.symbols(f"t{i}_0:{n}")
            names += [str(t) for t in ts]
            polys += [ts[j + 1] - ts[j] ** 2 for j in range(n - 1)] + [ts[n - 1] ** 2 - 1]
            xs.append(ts[0])
        elif kind == "bits":
            bs = sp.symbols(f"b{i}_0:{n}")
            names += [str(v) for v in bs]
            polys += [v ** 2 - v for v in bs]
            xs.append(sum(2 ** j * bs[j] for j in range(n)))
        else:
            raise ValueError(kind)
    xR = (inst["RV"] if kind == "tower" else inst["RI"])[0]
    polys.insert(0, summation(m, xs, xR, a, b, p))
    return names, polys


def to_msolve(names, polys, p: int) -> str:
    def fmt(poly):
        P = sp.Poly(poly, *sp.symbols(names), modulus=p)
        terms = []
        for mon, c in P.terms():
            c = int(c) % p
            if c == 0:
                continue
            mono = "*".join(f"{v}^{e}" if e > 1 else v for v, e in zip(names, mon) if e)
            terms.append(f"{c}*{mono}" if mono else f"{c}")
        return "+".join(terms) if terms else "0"

    return ",".join(names) + "\n" + str(p) + "\n" + ",\n".join(fmt(q) for q in polys) + "\n"


def run_msolve(text: str, timeout: float) -> dict:
    with tempfile.TemporaryDirectory() as d:
        fin, fout = Path(d) / "in.ms", Path(d) / "out.ms"
        fin.write_text(text)
        t0 = time.perf_counter()
        try:
            proc = subprocess.run(["msolve", "-v", "2", "-g", "1", "-f", str(fin), "-o", str(fout)],
                                  capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired as e:
            log = (e.stdout or b"").decode() if isinstance(e.stdout, bytes) else (e.stdout or "")
            degs = [int(x) for x in re.findall(r"^\s*(\d+)\s+\d+\s+\d+\s+\d+ x \d+", log, re.M)]
            return {"status": "timeout", "time": timeout, "max_deg_reached": max(degs) if degs else None}
        dt = time.perf_counter() - t0
    if proc.returncode != 0:
        return {"status": "crash", "time": dt, "returncode": proc.returncode}
    log = proc.stdout
    degs = [int(x) for x in re.findall(r"^\s*(\d+)\s+\d+\s+\d+\s+\d+ x \d+", log, re.M)]
    mats = [(int(r), int(c)) for r, c in re.findall(r"^\s*\d+\s+\d+\s+\d+\s+(\d+) x (\d+)", log, re.M)]
    return {"status": "done", "time": dt, "max_deg": max(degs) if degs else None, "rounds": len(degs),
            "max_matrix": max(mats, key=lambda rc: rc[0] * rc[1]) if mats else None}


def measure(m: int, n: int, kind: str, seed: str = "0", timeout: float = 600) -> dict:
    inst = make_instance(m, n, seed)
    t0 = time.perf_counter()
    names, polys = system(m, n, inst, kind)
    text = to_msolve(names, polys, inst["p"])
    build = time.perf_counter() - t0
    r = run_msolve(text, timeout)
    return {"m": m, "n": n, "kind": kind, "seed": seed, "p": inst["p"], "p_bits": inst["p"].bit_length(),
            "nvars": len(names), "neqs": len(polys), "fb": inst["fbV" if kind == "tower" else "fbI"],
            "build_time": build, **r}


GRID = [(2, n) for n in range(2, 15)] + [(3, n) for n in range(2, 10)]


def grid(out="results/pkm.jsonl", timeout=600, log=print):
    done = set()
    if Path(out).exists():
        done = {(r["m"], r["n"], r["kind"]) for r in map(json.loads, open(out))}
    with open(out, "a") as f:
        for kind in ("tower", "bits"):
            for m in (2, 3):
                for mm, n in GRID:
                    if mm != m or (m, n, kind) in done:
                        continue
                    if kind == "bits" and m == 3 and n > 5:
                        continue  # building S_4 over bit-sums in sympy becomes the bottleneck
                    r = measure(m, n, kind, timeout=timeout)
                    for seed in ("1", "2"):  # msolve 0.6.5 segfaults on some inputs; try fresh instances
                        if r["status"] != "crash":
                            break
                        log(f"m={m} n={n} {kind}: msolve crashed (rc {r.get('returncode')}), new instance")
                        r = measure(m, n, kind, seed=seed, timeout=timeout)
                    f.write(json.dumps(r) + "\n")
                    f.flush()
                    log(f"m={m} n={n:2d} {kind:5s} p={r['p_bits']}b vars={r['nvars']:3d} {r['status']:7s} "
                        f"max_deg={r.get('max_deg', r.get('max_deg_reached'))} t={r['time']:.2f}s")
                    if r["status"] == "timeout":
                        break


def report(path="results/pkm.jsonl") -> str:
    rows = [json.loads(l) for l in open(path)]
    lines = ["| m | n (|FB| ~ 2^n) | p bits | factor base | variables | F4 max degree | time (s) | largest matrix |",
             "|---|---|---|---|---|---|---|---|"]
    for r in sorted(rows, key=lambda r: (r["m"], r["kind"], r["n"])):
        md = (r.get("max_deg") if r["status"] == "done" else
              f">= {r.get('max_deg_reached')} (timeout)" if r["status"] == "timeout" else "crash")
        mat = "x".join(map(str, r["max_matrix"])) if r.get("max_matrix") else "-"
        lines.append(f"| {r['m']} | {r['n']} | {r['p_bits']} | {r['kind']} | {r['nvars']} | {md} | "
                     f"{r['time']:.2f} | {mat} |")
    return "\n".join(lines)


if __name__ == "__main__":
    if sys.argv[1] == "grid":
        grid()
        print("GRID-DONE pkm", flush=True)
    elif sys.argv[1] == "report":
        print(report())
    elif sys.argv[1] == "one":
        print(json.dumps(measure(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])))
