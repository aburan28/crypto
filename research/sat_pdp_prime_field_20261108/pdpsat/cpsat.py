"""A word-level CP-SAT model of the m = 2 decomposition equation.

The unknowns are integers x1 <= x2 in [0, 2^ell). With e1 = x1 + x2 and
e2 = x1 x2 (a multiplication constraint), the value
V = c00 + c10 e1 + c20 e1^2 + c01 e2 + c11 e1 e2 + c02 e2^2 is a linear
combination of products of bounded variables, and S_3 = 0 mod p becomes
V = q p for an integer q in [0, V_max / p]. The coefficients are those of
S_3 in (e1, e2, x_R) with the constant x_R folded in, reduced into [0, p).
Unlike the CNF, the solver sees whole integers and can propagate bounds on
partial assignments; this module exists to measure whether that helps.
"""

from __future__ import annotations

import time

from ortools.sat.python import cp_model

from .ecc import Curve
from .semaev import S3_SYMMETRIC, coefficient_mod
from .truth import signed_decomposition

LIMIT = 1 << 62


def folded_coefficients(E: Curve, xr: int) -> dict[tuple[int, int], int]:
    """c[(i, j)]: the coefficient of e1^i e2^j in S_3(e1, e2, x_R) mod p."""
    p = E.p
    out: dict[tuple[int, int], int] = {}
    for coeff, (i, j, k) in S3_SYMMETRIC:
        c = coefficient_mod(coeff, E.a, E.b, p) * pow(xr, k, p) % p
        out[(i, j)] = (out.get((i, j), 0) + c) % p
    return out


def solve_cpsat(E: Curve, R: tuple[int, int], ell: int, time_limit: float | None = None,
                workers: int = 1, table: bool = False) -> dict:
    """Decide the m = 2 instance with CP-SAT. With `table`, the domains of x1 and
    x2 are restricted to the x-coordinates of points (the factor base as a domain)."""
    p = E.p
    coeffs = {k: c for k, c in folded_coefficients(E, R[0]).items() if c}
    e1_max, e2_max = (1 << (ell + 1)) - 2, ((1 << ell) - 1) ** 2
    max_mono = {(i, j): e1_max ** i * e2_max ** j for (i, j) in coeffs}
    v_max = sum(c * max_mono[k] for k, c in coeffs.items())
    if v_max >= LIMIT:
        raise OverflowError(f"polynomial bound {v_max.bit_length()} bits exceeds the int64 range")

    m = cp_model.CpModel()
    if table:
        valid = [x for x in range(1 << ell) if E.lift_x(x) is not None]
        domain = cp_model.Domain.FromValues(valid)
        x1 = m.NewIntVarFromDomain(domain, "x1")
        x2 = m.NewIntVarFromDomain(domain, "x2")
    else:
        x1 = m.NewIntVar(0, (1 << ell) - 1, "x1")
        x2 = m.NewIntVar(0, (1 << ell) - 1, "x2")
    m.Add(x1 <= x2)
    e1 = m.NewIntVar(0, e1_max, "e1")
    m.Add(e1 == x1 + x2)
    e2 = m.NewIntVar(0, e2_max, "e2")
    m.AddMultiplicationEquality(e2, [x1, x2])
    base = {(1, 0): e1, (0, 1): e2}
    for key, (u, v) in {(2, 0): (e1, e1), (1, 1): (e1, e2), (0, 2): (e2, e2)}.items():
        if key in coeffs:
            w = m.NewIntVar(0, max_mono[key], f"m{key[0]}{key[1]}")
            m.AddMultiplicationEquality(w, [u, v])
            base[key] = w
    terms = [c if k == (0, 0) else c * base[k] for k, c in coeffs.items()]
    q = m.NewIntVar(0, v_max // p, "q")
    m.Add(sum(terms) == p * q)

    solver = cp_model.CpSolver()
    solver.parameters.num_workers = workers
    if time_limit is not None:
        solver.parameters.max_time_in_seconds = time_limit
    start = time.perf_counter()
    code = solver.Solve(m)
    wall = time.perf_counter() - start
    status = {cp_model.OPTIMAL: "sat", cp_model.FEASIBLE: "sat", cp_model.INFEASIBLE: "unsat"}.get(code, "timeout")
    xs = None
    if status == "sat":
        xs = (solver.Value(x1), solver.Value(x2))
        if signed_decomposition(E, R, xs) is None:
            raise AssertionError(f"CP-SAT solution {xs} is not a decomposition")
    return {"status": status, "xs": xs, "wall_time": wall,
            "conflicts": solver.NumConflicts(), "branches": solver.NumBranches()}
