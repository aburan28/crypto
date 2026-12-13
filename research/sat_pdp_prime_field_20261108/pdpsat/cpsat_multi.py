"""CP-SAT model of the point decomposition problem for any m >= 2.

Leaves x_1..x_m are integers below 2^ell. They are combined by a witness
tree (or a left-deep chain); each internal node (u, v) with output w asserts
S_3(u, v, w) = 0 mod p in the symmetric form (e1 = u + v, e2 = u v). Every
product is reduced mod p as it is built, so each intermediate is < p and
each product of two reduced values is < p^2 (< 2^48 for p < 2^24). The root's
output is the constant x_R, folded into the coefficients.

Soundness: with table=True every leaf is the abscissa of a rational point,
hence every witness is the abscissa of a rational point (the sum of two
rational points), and a model is a genuine decomposition. With table=False a
leaf may be the abscissa of a twist point; then a model need not be a
decomposition. Such a model is reported as status "spurious" instead of
raising (the solver's answer says nothing about the real instance then).
"""

from __future__ import annotations

import json
import math
import os
import statistics
import time

from ortools.sat.python import cp_model

from .ecc import Curve, legendre
from .semaev import S3_SYMMETRIC, coefficient_mod
from .truth import decompositions, signed_decomposition

LIMIT = 1 << 62


class _Builder:
    def __init__(self, E: Curve, ell: int, table: bool):
        self.E, self.p = E, E.p
        self.model = cp_model.CpModel()
        self.n = 0
        self.table, self.ell = table, ell

    def var(self, hi: int, name: str = "v"):
        if hi >= LIMIT:
            raise OverflowError(f"bound {hi.bit_length()} bits exceeds 2^62 ({name})")
        self.n += 1
        return self.model.NewIntVar(0, hi, f"{name}{self.n}")

    def mulmod(self, a, b):
        """(a * b) mod p for (var, max) pairs; returns (var, max)."""
        (x, xm), (y, ym) = a, b
        prod_max = xm * ym
        if prod_max >= LIMIT:
            raise OverflowError(f"product bound {prod_max.bit_length()} bits exceeds 2^62")
        prod = self.var(prod_max, "prod")
        self.model.AddMultiplicationEquality(prod, [x, y])
        if prod_max < self.p:
            return prod, prod_max
        r = self.var(self.p - 1, "red")
        self.model.AddModuloEquality(r, prod, self.p)
        return r, self.p - 1

    def reduce(self, a):
        x, xm = a
        if xm < self.p:
            return a
        r = self.var(self.p - 1, "red")
        self.model.AddModuloEquality(r, x, self.p)
        return r, self.p - 1

    def node(self, u, v, w):
        """Assert S_3(u, v, w) = 0 mod p. w is a (var, max) pair or an int constant."""
        p, E = self.p, self.E
        e1v = self.var(u[1] + v[1], "e1")
        self.model.Add(e1v == u[0] + v[0])
        e1 = self.reduce((e1v, u[1] + v[1]))
        e2 = self.mulmod(u, v)
        pe = {(0, 0): None, (1, 0): e1, (0, 1): e2}
        pe[(2, 0)] = self.mulmod(e1, e1)
        pe[(1, 1)] = self.mulmod(e1, e2)
        pe[(0, 2)] = self.mulmod(e2, e2)
        const = isinstance(w, int)
        coeffs: dict[tuple[int, int, int], int] = {}
        for c, (i, j, k) in S3_SYMMETRIC:
            cm = coefficient_mod(c, E.a, E.b, p)
            if const:
                cm = cm * pow(w, k, p) % p
                key = (i, j, 0)
            else:
                key = (i, j, k)
            coeffs[key] = (coeffs.get(key, 0) + cm) % p
        coeffs = {k: c for k, c in coeffs.items() if c}
        pw = {0: None}
        if not const:
            pw[1] = w
            pw[2] = self.mulmod(w, w)
        terms, total_max = [], 0
        cache = {}
        for (i, j, k), c in coeffs.items():
            if (i, j) == (0, 0) and k == 0:
                terms.append(c)
                total_max += c
                continue
            a, b = pe[(i, j)], pw[k]
            if a is None:
                mono = b
            elif b is None:
                mono = a
            else:
                mono = cache.setdefault((i, j, k), self.mulmod(a, b))
            terms.append(c * mono[0])
            total_max += c * mono[1]
        q_max = total_max // p
        q = self.var(q_max, "q")
        self.model.Add(sum(terms) == p * q)


def solve_cpsat_multi(E: Curve, R: tuple[int, int], ell: int, m: int, shape: str = "tree",
                      time_limit: float | None = None, workers: int = 1, table: bool = True,
                      strict: bool = True) -> dict:
    """Decide the m-point instance with CP-SAT. Status is "sat", "unsat", "timeout", or
    (table=False only) "spurious" when the model's solution is not a real decomposition."""
    if m < 2:
        raise ValueError("m must be at least 2")
    if shape not in ("tree", "chain"):
        raise ValueError("shape must be 'tree' or 'chain'")
    p = E.p
    if table and not any(legendre(E.rhs(x), p) != -1 for x in range(min(1 << ell, p))):
        # no admissible leaf at all: an empty domain is an invalid CP-SAT model, but the answer is unsat
        return {"status": "unsat", "xs": None, "wall_time": 0.0, "conflicts": 0, "branches": 0}
    bld = _Builder(E, ell, table)
    top = min((1 << ell) - 1, p - 1)
    if table:
        valid = [x for x in range(min(1 << ell, p)) if legendre(E.rhs(x), p) != -1]
        dom = cp_model.Domain.FromValues(valid)
        leaves_v = [bld.model.NewIntVarFromDomain(dom, f"x{i + 1}") for i in range(m)]
        top = max(valid) if valid else 0
    else:
        leaves_v = [bld.model.NewIntVar(0, top, f"x{i + 1}") for i in range(m)]
    for a, b in zip(leaves_v, leaves_v[1:]):
        bld.model.Add(a < b if strict else a <= b)
    leaves = [(v, top) for v in leaves_v]

    def combine(u, v, w):
        bld.node(u, v, w)

    def witness():
        return bld.var(p - 1, "t")

    def build(items, out):
        # returns nothing; asserts the node over `items` with output `out`
        if len(items) == 2:
            combine(items[0], items[1], out)
            return
        h = len(items) // 2
        parts = []
        for part in (items[:h], items[h:]):
            if len(part) == 1:
                parts.append(part[0])
            else:
                t = (witness(), p - 1)
                build(part, t)
                parts.append(t)
        combine(parts[0], parts[1], out)

    if shape == "tree":
        build(leaves, R[0])
    else:
        cur = leaves[0]
        for i in range(1, m):
            nxt = R[0] if i == m - 1 else (witness(), p - 1)
            combine(cur, leaves[i], nxt)
            cur = nxt

    solver = cp_model.CpSolver()
    solver.parameters.num_workers = workers
    if time_limit is not None:
        solver.parameters.max_time_in_seconds = time_limit
    start = time.perf_counter()
    code = solver.Solve(bld.model)
    wall = time.perf_counter() - start
    if code == cp_model.MODEL_INVALID:
        raise RuntimeError("CP-SAT reports MODEL_INVALID: " + bld.model.Validate())
    status = {cp_model.OPTIMAL: "sat", cp_model.FEASIBLE: "sat", cp_model.INFEASIBLE: "unsat"}.get(code, "timeout")
    xs = None
    if status == "sat":
        xs = tuple(solver.Value(v) for v in leaves_v)
        if signed_decomposition(E, R, xs) is None:
            if table:
                raise AssertionError(f"CP-SAT solution {xs} is not a decomposition")
            status = "spurious"
    return {"status": status, "xs": xs, "wall_time": wall,
            "conflicts": solver.NumConflicts(), "branches": solver.NumBranches()}


def brute_status(E: Curve, R, ell: int, m: int) -> str:
    ds = [d for d in decompositions(E, R, ell, m) if len(set(d)) == m]
    return "sat" if ds else "unsat"


def measure(ms_and_bits, targets: int = 6, time_limit: float = 900, out_path: str | None = None,
            workers: int = 1) -> list[dict]:
    """For each (m, bits) with ell = bits // m, solve (tree, table, strict) on
    instance(bits, "random", t), t < targets; append JSON lines to out_path. Sizes of one m
    are visited in the order given; once every target at a size times out, larger sizes of
    that m are skipped."""
    from .instances import instance

    if out_path is None:
        out_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                "results", "cpsat_multi.jsonl")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    rows: list[dict] = []
    dead: set[int] = set()
    for m, bits in ms_and_bits:
        if m in dead:
            continue
        ell = bits // m
        n_timeout = 0
        for t in range(targets):
            inst = instance(bits, "random", t)
            r = solve_cpsat_multi(inst.E, inst.R, ell, m, "tree", time_limit, workers, True, True)
            row = {"m": m, "bits": bits, "ell": ell, "n": m * ell, "p": inst.E.p, "target": t,
                   "status": r["status"], "wall_time": r["wall_time"],
                   "conflicts": r["conflicts"], "branches": r["branches"], "brute": None}
            if (1 << ell) ** (m - 1) <= 1 << 20:
                row["brute"] = brute_status(inst.E, inst.R, ell, m)
            n_timeout += r["status"] == "timeout"
            rows.append(row)
            with open(out_path, "a") as f:
                f.write(json.dumps(row) + "\n")
            print(json.dumps(row), flush=True)
        if n_timeout == targets:
            dead.add(m)
    return rows


MEASURE_CONFIG = [(4, 12), (4, 16), (4, 20), (5, 10), (5, 15), (5, 20), (6, 12), (6, 18),
                  (7, 14), (7, 21), (8, 16), (9, 18)]

if __name__ == "__main__":
    measure(MEASURE_CONFIG)
