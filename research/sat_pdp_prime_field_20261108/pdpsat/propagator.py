"""Leaf-only SAT search with the group law in an external propagator (IPASIR-UP).

The CNF encodings (encode.py, multim.py, lookup.py) make the solver branch on
L-bit witnesses or on the wires of point additions. Here the formula holds
only the leaves: each of the m leaves picks a factor-base point by a w-bit
binary index (w = ceil(log2 |FB|), indices >= |FB| excluded by clauses) and a
sign bit; the indices are strictly increasing (a CNF comparator); the first
sign is fixed, so the target is +-R (a global sign flip maps one to the
other) and the models are in bijection with the signed decompositions of R.
The space is C(|FB|, m) 2^(m-1) leaf assignments.

The group law lives in CaDiCaL 1.9.5's external propagator, reached through
PySAT's `Solver.connect_propagator` (pysat.engines.Propagator). It observes
the leaf variables only and implements two rules:

* enumeration ("enum"): when any m - 1 leaves are fully assigned, the last
  leaf q must satisfy s_q P_q = +-R - (sum of the others). The candidates
  (index, sign) are computed by point arithmetic and filtered by the
  ordering against q's neighbours. No candidate -> conflict clause = the
  negation of the m - 1 complete leaves' literals. Otherwise every literal
  of leaf q on which all candidates agree is propagated with that same
  clause as reason (plus q's own assigned literals if the candidates had to
  be filtered by them). Expected work: about C(|FB|, m-1) 2^(m-2) conflicts,
  exponent (m - 1)/m in m*ell.
* meet-in-the-middle ("mitm", parameter k): a table maps every signed,
  strictly ordered k-subset sum of the factor base (as a point) to its
  assignments. When the first m - k leaves are complete, D = +-R - S_prefix
  is looked up; candidates must start above the last prefix index. No
  candidate -> conflict on the prefix literals; otherwise common literals of
  the k suffix leaves are propagated (the enumeration rule is also active
  and settles the rest). The propagator also steers decisions to the prefix
  leaves (`decide`). Expected work: C(|FB|, m-k) 2^(m-k-1) conflicts plus a
  table of C(|FB|, k) 2^k points.

Every model is re-verified by point arithmetic outside the solver
(truth.signed_decomposition), as solve.py does.

A wall-clock deadline is enforced from inside the propagator: past it,
`add_clause` returns the empty clause, the solver stops with UNSAT, and the
run is reported as a timeout (CaDiCaL itself cannot be interrupted from
Python).
"""

from __future__ import annotations

import json
import math
import subprocess
import sys
import time
from itertools import combinations, product
from pathlib import Path

from pysat.engines import Propagator
from pysat.solvers import Solver

from .cnf import CNF
from .ecc import Curve, factor_base
from .truth import signed_decomposition

Point = tuple[int, int]


# ---------------------------------------------------------------------------
# The leaf-only formula


class LeafFormula:
    """Index bits and sign bits for m leaves; ordering and range clauses."""

    def __init__(self, nfb: int, m: int) -> None:
        if nfb < m:
            raise ValueError("fewer factor-base points than m")
        self.nfb, self.m = nfb, m
        self.w = max(1, (nfb - 1).bit_length())
        cnf = CNF()
        self.idx = [cnf.vars(self.w) for _ in range(m)]
        self.sign = [None] + [cnf.var() for _ in range(m - 1)]  # first sign fixed to +
        self.nleaf = cnf.nvars  # leaf vars are 2 .. nleaf (var 1 is the constant TRUE)
        for bits in self.idx:
            for v in range(nfb, 1 << self.w):
                cnf.exclude(bits, v)
        for lo, hi in zip(self.idx, self.idx[1:]):
            cnf.assert_true(cnf.less_than(lo, hi))
        self.cnf = cnf
        self.leafvars = [self.idx[i] + ([self.sign[i]] if self.sign[i] else []) for i in range(m)]

    def assignment_lits(self, leaf: int, j: int, s: int) -> dict[int, bool]:
        """var -> value for leaf choosing index j and sign s (+1/-1)."""
        d = {v: bool(j >> b & 1) for b, v in enumerate(self.idx[leaf])}
        if self.sign[leaf]:
            d[self.sign[leaf]] = s < 0
        elif s < 0:
            return None  # the first leaf's sign is fixed to +
        return d

    def decode(self, model) -> tuple[list[int], list[int]]:
        pos = {l for l in model if l > 0}
        js = [sum(1 << b for b, v in enumerate(bits) if v in pos) for bits in self.idx]
        ss = [1] + [(-1 if self.sign[i] in pos else 1) for i in range(1, self.m)]
        return js, ss

    def block(self, model) -> list[int]:
        pos = {l for l in model if l > 0}
        return [(-v if v in pos else v) for vs in self.leafvars for v in vs]


# ---------------------------------------------------------------------------
# The propagator


class GroupLawPropagator(Propagator):
    def __init__(self, E: Curve, R: Point, fb: list[Point], lf: LeafFormula, mode: str = "enum",
                 k: int | None = None, deadline: float | None = None, steer: bool | None = None,
                 table: dict | None = None) -> None:
        super().__init__()
        self.E, self.R, self.fb, self.lf, self.m = E, R, fb, lf, lf.m
        self.negR = E.neg(R)
        self.x2i = {P[0]: i for i, P in enumerate(fb)}
        self.mode = mode
        self.deadline = deadline
        self.timed_out = False
        n = lf.nleaf + 1
        self.val: list = [None] * n
        self.isfixed = [False] * n
        self.var2leaf = [-1] * n
        for i, vs in enumerate(lf.leafvars):
            for v in vs:
                self.var2leaf[v] = i
        self.nass = [0] * self.m
        self.trail: list[int] = []
        self.lim: list[int] = []
        self.phase = [False] * n
        self.reasons: dict[int, list[int]] = {}
        self.pending: set[int] = set()
        self.clauses: list[list[int]] = []
        self.stats = {"cb_assign": 0, "cb_new_level": 0, "cb_backtrack": 0, "cb_propagate": 0,
                      "cb_reason": 0, "cb_has_clause": 0, "cb_add_clause": 0, "cb_decide": 0,
                      "cb_check_model": 0, "ext_conflicts": 0, "ext_propagations": 0,
                      "group_ops": 0, "decide_returned": 0}
        self.table = None
        self.k = 0
        if mode == "mitm":
            self.k = k if k is not None else self.m // 2
            if not 1 <= self.k < self.m:
                raise ValueError("need 1 <= k < m")
            t0 = time.perf_counter()
            # The table depends only on the factor base and k, so a caller decomposing many
            # targets builds it once and passes it in (see attack.py).
            self.table = table if table is not None else self._build_table()
            self.table_time = time.perf_counter() - t0
            self.table_size = sum(len(v) for v in self.table.values())
        self.steer = (mode == "mitm") if steer is None else steer
        a = self.m - self.k if mode == "mitm" else self.m
        self.prefix_vars = [v for i in range(a) for v in lf.leafvars[i]]

    # -- table for meet-in-the-middle ------------------------------------------------

    def _build_table(self) -> dict:
        """sum point of the last k leaves -> list of (first index, [(j, s), ...])."""
        E, fb, k = self.E, self.fb, self.k
        table: dict = {}
        for js in combinations(range(len(fb)), k):
            for ss in product((1, -1), repeat=k):
                T = None
                for j, s in zip(js, ss):
                    T = E.add(T, fb[j] if s == 1 else E.neg(fb[j]))
                table.setdefault(T, []).append(tuple(zip(js, ss)))
        return table

    # -- IPASIR-UP callbacks -----------------------------------------------------------

    def on_assignment(self, lit, fixed=False):
        self.stats["cb_assign"] += 1
        v = abs(lit)
        if self.val[v] is None:
            self.val[v] = lit > 0
            self.phase[v] = lit > 0
            leaf = self.var2leaf[v]
            if leaf >= 0:
                self.nass[leaf] += 1
            if fixed:
                self.isfixed[v] = True
            else:
                self.trail.append(v)
        elif fixed:
            self.isfixed[v] = True
        self.pending.discard(lit)

    def on_new_level(self):
        self.stats["cb_new_level"] += 1
        self.lim.append(len(self.trail))

    def on_backtrack(self, to):
        self.stats["cb_backtrack"] += 1
        if to < len(self.lim):
            n = self.lim[to]
            del self.lim[to:]
            while len(self.trail) > n:
                v = self.trail.pop()
                if self.isfixed[v] or self.val[v] is None:
                    continue
                self.val[v] = None
                leaf = self.var2leaf[v]
                if leaf >= 0:
                    self.nass[leaf] -= 1
        self.pending.clear()

    def decide(self):
        self.stats["cb_decide"] += 1
        if self.steer:
            for v in self.prefix_vars:
                if self.val[v] is None:
                    self.stats["decide_returned"] += 1
                    return v if self.phase[v] else -v
        return 0

    def provide_reason(self, lit):
        self.stats["cb_reason"] += 1
        return self.reasons[lit]

    def has_clause(self):
        self.stats["cb_has_clause"] += 1
        return bool(self.clauses)

    def add_clause(self):
        self.stats["cb_add_clause"] += 1
        return self.clauses.pop(0)

    def check_model(self, model):
        self.stats["cb_check_model"] += 1
        js, ss = self.lf.decode(model)
        if self._valid_full(js, ss):
            return True
        # cannot happen if propagation is complete; block the assignment anyway
        self.clauses.append(self.lf.block(model))
        self.stats["ext_conflicts"] += 1
        return False

    def propagate(self):
        self.stats["cb_propagate"] += 1
        if self.deadline is not None and time.perf_counter() > self.deadline:
            if not self.timed_out:
                self.timed_out = True
                self.clauses.append([])
            return []
        if self.clauses:
            return []
        out: list[int] = []
        m = self.m
        complete = [i for i in range(m) if self.nass[i] == len(self.lf.leafvars[i])]
        if len(complete) == m:
            js, ss = self._leaf_values(range(m))
            if not self._valid_full(js, ss):
                self._conflict(self._neg_leaves(range(m)))
            return out
        if self.mode == "mitm":
            a = m - self.k
            if all(self.nass[i] == len(self.lf.leafvars[i]) for i in range(a)):
                self._mitm_rule(a, out)
                if self.clauses:
                    return []
        if len(complete) == m - 1:
            q = next(i for i in range(m) if i not in complete)
            self._enum_rule(q, out)
            if self.clauses:
                return []
        return out

    # -- rules ---------------------------------------------------------------------------

    def _lit(self, v: int) -> int:
        return v if self.val[v] else -v

    def _neg_leaves(self, leaves) -> list[int]:
        return [-self._lit(v) for i in leaves for v in self.lf.leafvars[i]]

    def _leaf_values(self, leaves):
        js, ss = [], []
        for i in leaves:
            js.append(sum(1 << b for b, v in enumerate(self.lf.idx[i]) if self.val[v]))
            sv = self.lf.sign[i]
            ss.append(-1 if (sv and self.val[sv]) else 1)
        return js, ss

    def _conflict(self, clause: list[int]) -> None:
        self.stats["ext_conflicts"] += 1
        self.clauses.append(clause)

    def _valid_full(self, js, ss) -> bool:
        if any(j >= len(self.fb) for j in js) or any(a >= b for a, b in zip(js, js[1:])):
            return False
        T = self._sum(js, ss)
        return T is not None and T[0] == self.R[0]

    def _sum(self, js, ss):
        E, T = self.E, None
        for j, s in zip(js, ss):
            T = E.add(T, self.fb[j] if s == 1 else E.neg(self.fb[j]))
        self.stats["group_ops"] += len(js)
        return T

    def _apply(self, G: list[int], Q: list[int], cands: list[dict], out: list[int]) -> None:
        """Generic rule: the leaves G are complete; the leaves Q must take one of cands
        (var -> bool over Q's variables). Conflict or propagate common literals."""
        negG = self._neg_leaves(G)
        if not cands:
            self._conflict(negG)
            return
        qvars = [v for i in Q for v in self.lf.leafvars[i]]
        assigned = [v for v in qvars if self.val[v] is not None]
        filtered = [c for c in cands if all(c[v] == self.val[v] for v in assigned)]
        if not filtered:
            self._conflict(negG + [-self._lit(v) for v in assigned])
            return
        extra = None
        for v in qvars:
            if self.val[v] is not None:
                continue
            b = filtered[0][v]
            if any(c[v] != b for c in filtered):
                continue
            lit = v if b else -v
            if lit in self.pending:
                continue
            if len(filtered) == len(cands) or all(c[v] == b for c in cands):
                reason = [lit] + negG
            else:
                if extra is None:
                    extra = [-self._lit(u) for u in assigned]
                reason = [lit] + negG + extra
            self.reasons[lit] = reason
            self.pending.add(lit)
            out.append(lit)
            self.stats["ext_propagations"] += 1

    def _enum_rule(self, q: int, out: list[int]) -> None:
        m, lf = self.m, self.lf
        G = [i for i in range(m) if i != q]
        js, ss = self._leaf_values(G)
        lo = js[q - 1] if q > 0 else -1
        hi = js[q] if q < m - 1 else len(self.fb)
        if any(a >= b for a, b in zip(js, js[1:])):
            self._conflict(self._neg_leaves(G))  # cannot happen under the CNF ordering, but stay sound
            return
        S = self._sum(js, ss)
        cands = []
        seen = set()
        for target in (self.R, self.negR):
            D = self.E.sub(target, S)
            self.stats["group_ops"] += 1
            if D is None:
                continue
            j = self.x2i.get(D[0])
            if j is None or not lo < j < hi:
                continue
            s = 1 if D == self.fb[j] else -1
            d = lf.assignment_lits(q, j, s)
            if d is not None and (j, s) not in seen:
                seen.add((j, s))
                cands.append(d)
        self._apply(G, [q], cands, out)

    def _mitm_rule(self, a: int, out: list[int]) -> None:
        G = list(range(a))
        Q = list(range(a, self.m))
        js, ss = self._leaf_values(G)
        if any(x >= y for x, y in zip(js, js[1:])):
            self._conflict(self._neg_leaves(G))
            return
        S = self._sum(js, ss)
        cands = []
        for target in (self.R, self.negR):
            D = self.E.sub(target, S)
            self.stats["group_ops"] += 1
            for combo in self.table.get(D, ()):
                if combo[0][0] <= js[-1]:
                    continue
                d = {}
                for leaf, (j, s) in zip(Q, combo):
                    d.update(self.lf.assignment_lits(leaf, j, s))
                cands.append(d)
        self._apply(G, Q, cands, out)


# ---------------------------------------------------------------------------
# Solving


def solve_prop(E: Curve, R: Point, ell: int, m: int, mode: str = "enum", k: int | None = None,
               timeout: float | None = None, all_solutions: bool = False, steer: bool | None = None,
               fb: list[Point] | None = None, table: dict | None = None) -> dict:
    """Decide (or enumerate) the decompositions of R into m factor-base points.

    `fb` and `table` may be passed in to reuse a factor base and a meet-in-the-middle
    table across targets."""
    t0 = time.perf_counter()
    fb = factor_base(E, ell) if fb is None else fb
    out = {"mode": mode, "m": m, "ell": ell, "p": E.p, "fb": len(fb)}
    if len(fb) < m:
        out.update(status="unsat", trivial=True, solutions=[], conflicts=0, decisions=0,
                   wall_time=time.perf_counter() - t0)
        return out
    lf = LeafFormula(len(fb), m)
    deadline = None if timeout is None else t0 + timeout
    prop = GroupLawPropagator(E, R, fb, lf, mode, k, deadline, steer, table)
    out["build_time"] = time.perf_counter() - t0
    if mode == "mitm":
        out.update(k=prop.k, table_time=prop.table_time, table_size=prop.table_size)
    out["nvars"], out["nclauses"] = lf.cnf.nvars, len(lf.cnf.clauses)
    s = Solver(name="cadical195", bootstrap_with=lf.cnf.clauses)
    s.connect_propagator(prop)
    for vs in lf.leafvars:
        for v in vs:
            s.observe(v)
    sols, signed, spurious = [], [], 0
    status = "unsat"
    ts = time.perf_counter()
    try:
        while s.solve():
            model = s.get_model()
            js, ss = lf.decode(model)
            xs = tuple(fb[j][0] for j in js)
            pts = [fb[j] if g == 1 else E.neg(fb[j]) for j, g in zip(js, ss)]
            T = None
            for P in pts:
                T = E.add(T, P)
            if T == E.neg(R):
                ss = [-g for g in ss]
            ok = T in (R, E.neg(R)) and signed_decomposition(E, R, xs) is not None
            if not ok:
                spurious += 1
            else:
                status = "sat"
                sols.append(xs)
                signed.append((xs, tuple(ss)))
                if not all_solutions:
                    break
            s.add_clause(lf.block(model))
        st = s.accum_stats() or {}
    finally:
        s.delete()
    if prop.timed_out:
        status = "timeout"
    out.update(status=status, solve_time=time.perf_counter() - ts, wall_time=time.perf_counter() - t0,
               conflicts=st.get("conflicts", 0), decisions=st.get("decisions", 0),
               propagations=st.get("propagations", 0), restarts=st.get("restarts", 0),
               spurious=spurious, solutions=[list(x) for x in sols], signed=[[list(a), list(b)] for a, b in signed],
               **prop.stats)
    out["callbacks"] = sum(v for kk, v in prop.stats.items() if kk.startswith("cb_"))
    return out


# ---------------------------------------------------------------------------
# Pure-Python baselines on the same space (sorted indices, first sign +, target +-R)


def py_enum(E: Curve, R: Point, fb: list[Point], m: int, deadline: float | None = None) -> dict:
    """Enumerate the first m - 1 leaves with incremental partial sums; look the last one up."""
    t0 = time.perf_counter()
    x2i = {P[0]: i for i, P in enumerate(fb)}
    negR = E.neg(R)
    n = len(fb)
    count = [0]
    found = []

    class Stop(Exception):
        pass

    def rec(depth, start, S):
        if depth == m - 1:
            count[0] += 1
            if count[0] & 0xFFF == 0 and deadline and time.perf_counter() > deadline:
                raise Stop
            for tgt in (R, negR):
                D = E.sub(tgt, S)
                if D is not None:
                    j = x2i.get(D[0])
                    if j is not None and j >= start:
                        found.append(1)
                        raise Stop
            return
        for j in range(start, n - (m - 1 - depth) + 1):
            P = fb[j]
            rec(depth + 1, j + 1, E.add(S, P))
            if depth > 0:
                rec(depth + 1, j + 1, E.sub(S, P))

    timed_out = False
    try:
        if m == 1:
            found.append(1) if R[0] in x2i else None
        else:
            rec(0, 0, None)
    except Stop:
        timed_out = not found
    return {"status": "timeout" if timed_out else ("sat" if found else "unsat"),
            "time": time.perf_counter() - t0, "trials": count[0]}


def py_mitm(E: Curve, R: Point, fb: list[Point], m: int, k: int, deadline: float | None = None) -> dict:
    t0 = time.perf_counter()
    table: dict = {}
    for js in combinations(range(len(fb)), k):
        for ss in product((1, -1), repeat=k):
            T = None
            for j, s in zip(js, ss):
                T = E.add(T, fb[j] if s == 1 else E.neg(fb[j]))
            first = js[0]
            if table.get(T, -1) < first:
                table[T] = first  # keep the largest first index: enough to test "exists, starts above"
    ttable = time.perf_counter() - t0
    negR = E.neg(R)
    n, a = len(fb), m - k
    count = [0]
    found = []

    class Stop(Exception):
        pass

    def rec(depth, start, S, last):
        if depth == a:
            count[0] += 1
            if count[0] & 0xFFF == 0 and deadline and time.perf_counter() > deadline:
                raise Stop
            for tgt in (R, negR):
                f = table.get(E.sub(tgt, S))
                if f is not None and f > last:
                    found.append(1)
                    raise Stop
            return
        for j in range(start, n - (m - 1 - depth) + 1):
            P = fb[j]
            rec(depth + 1, j + 1, E.add(S, P), j)
            if depth > 0:
                rec(depth + 1, j + 1, E.sub(S, P), j)

    timed_out = False
    try:
        rec(0, 0, None, -1)
    except Stop:
        timed_out = not found
    return {"status": "timeout" if timed_out else ("sat" if found else "unsat"),
            "time": time.perf_counter() - t0, "table_time": ttable, "trials": count[0],
            "table_size": C(len(fb), k) * 2 ** k}


def C(n, r):
    return math.comb(n, r) if 0 <= r <= n else 0


# ---------------------------------------------------------------------------
# Exact counts for large N (numpy version of msweep.count_solutions)

_logs: dict = {}


def signed_count(inst, ell: int, m: int) -> int:
    import numpy as np

    E, N, G, R = inst.E, inst.N, inst.G, inst.R
    key = (E.p, E.a, E.b, G)
    if key not in _logs:
        table, Q = {}, None
        for kk in range(N):
            table[Q] = kk
            Q = E.add(Q, G)
        _logs[key] = table
    logs = _logs[key]
    ks = [logs[P] for P in factor_base(E, ell)]
    dp = [np.zeros(N, dtype=np.int64) for _ in range(m + 1)]
    dp[0][0] = 1
    for kk in ks:
        for j in range(m, 0, -1):
            prev = dp[j - 1]
            if not prev.any():
                continue
            dp[j] += np.roll(prev, kk) + np.roll(prev, -kk)
    return int(dp[m][logs[R]])


# ---------------------------------------------------------------------------
# Jobs and grid


def run_job(job: dict) -> dict:
    from .instances import instance

    inst = instance(job["bits"], "random", job["target"])
    m, ell = job["m"], job["ell"]
    kind = job["variant"]
    t = job["timeout"]
    out = {**job, "instance": inst.name, "p": inst.E.p, "N": inst.N}
    if kind in ("enum", "mitm", "enum_all", "mitm_all"):
        mode = kind.split("_")[0]
        r = solve_prop(inst.E, inst.R, ell, m, mode, job.get("k"), timeout=t, all_solutions=kind.endswith("_all"))
        r.pop("signed", None)
        r.pop("mode", None)
        out.update(r)
        out["nsolutions"] = len(r["solutions"])
        out["xs"] = r["solutions"][0] if r["solutions"] else None
        out.pop("solutions", None)
    elif kind in ("py_enum", "py_mitm"):
        fb = factor_base(inst.E, ell)
        out["fb"] = len(fb)
        if len(fb) < m:
            out.update(status="unsat", time=0.0, trials=0)
        else:
            dl = time.perf_counter() + t
            r = py_enum(inst.E, inst.R, fb, m, dl) if kind == "py_enum" else py_mitm(inst.E, inst.R, fb, m, job["k"], dl)
            out.update(r)
        out["wall_time"] = out["time"]
    return out


def _subprocess(job: dict) -> dict:
    cmd = [sys.executable, "-m", "pdpsat.propagator", "job", json.dumps(job)]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=job["timeout"] + 120,
                              cwd=Path(__file__).resolve().parent.parent)
    except subprocess.TimeoutExpired:
        return {**job, "status": "timeout", "wall_time": job["timeout"], "hard_kill": True}
    if proc.returncode != 0:
        return {**job, "status": "error", "stderr": proc.stderr[-1500:]}
    return json.loads(proc.stdout)


# The index-calculus diagonal (about one expected signed decomposition, E = C(|FB|, m) 2^m / N
# between 0.4 and 6 on target 0's curve), including the CNF diagonal sizes of multim.DIAGONAL.
DIAGONAL = {
    2: [(10, 5), (12, 6), (14, 7), (16, 8), (18, 9), (20, 10)],
    3: [(12, 5), (14, 6), (17, 7), (20, 8)],
    4: [(10, 4), (12, 4), (14, 5), (16, 5), (17, 6), (20, 6)],
    5: [(10, 4), (13, 4), (14, 4), (18, 5), (20, 5)],
    6: [(11, 4), (14, 4), (16, 4), (20, 5)],
}
# msweep.FIELDS, m = 2 .. 9, targets 0 .. 3 as in results/msweep.jsonl.
FIXED = [(10, 5), (12, 5)]
FIXED_MS = list(range(2, 10))
# Beyond 20 bits, same rule. Variants whose expected UNSAT work is far past 300 s are left out
# (enum at m = 5, 32 bits: ~8e7 conflicts; m = 6, 32 bits: ~1.2e8), as are tables above ~1e6 points.
_ALL = ["enum", "mitm:F", "mitm:C", "py_enum", "py_mitm:F"]


def _vs(m, names):
    return [v.replace("F", str(m // 2)).replace("C", str((m + 1) // 2)) for v in names
            if not (v == "mitm:C" and m % 2 == 0)]


EXTDIAG = {
    2: [(b, l, _vs(2, ["enum", "py_enum"])) for b, l in [(24, 12), (28, 14), (32, 16)]],
    3: [(b, l, _vs(3, _ALL)) for b, l in [(22, 8), (26, 9), (28, 10), (32, 11)]],
    4: [(b, l, _vs(4, _ALL)) for b, l in [(24, 7), (28, 8), (32, 9)]],
    5: [(24, 6, _vs(5, _ALL)), (28, 7, _vs(5, _ALL)), (32, 8, _vs(5, ["mitm:F", "py_enum", "py_mitm:F"]))],
    6: [(26, 6, _vs(6, _ALL)), (32, 7, _vs(6, ["mitm:F", "py_mitm:F"]))],
}
# Exhaustive enumeration (all solutions, the cost of an UNSAT proof) at a fixed 20-bit field, ell swept.
EXHAUST = {2: [6, 7, 8, 9, 10, 11], 3: [5, 6, 7, 8, 9], 4: [4, 5, 6, 7, 8], 5: [4, 5, 6, 7], 6: [4, 5, 6]}

# The same at a 32-bit field, where almost every size has no solution, so the run is an UNSAT proof.
EXHAUST32 = {
    2: [("enum_all", [8, 10, 12, 14, 16])],
    3: [("enum_all", [5, 6, 7, 8, 9, 10]), ("mitm_all:2", [5, 6, 7, 8, 9, 10])],
    4: [("enum_all", [4, 5, 6, 7, 8]), ("mitm_all:2", [4, 5, 6, 7, 8, 9, 10])],
    5: [("enum_all", [4, 5, 6, 7]), ("mitm_all:2", [4, 5, 6, 7, 8]), ("mitm_all:3", [4, 5, 6, 7])],
    6: [("enum_all", [4, 5, 6]), ("mitm_all:3", [4, 5, 6, 7])],
}


def jobs_for(grid: str) -> list[dict]:
    jobs = []
    if grid == "diagonal":
        for m, sizes in DIAGONAL.items():
            for bits, ell in sizes:
                for t in range(6):
                    jobs.append({"m": m, "bits": bits, "ell": ell, "target": t, "variant": "enum"})
                    jobs.append({"m": m, "bits": bits, "ell": ell, "target": t, "variant": "mitm", "k": m // 2})
                    if m % 2:
                        jobs.append({"m": m, "bits": bits, "ell": ell, "target": t, "variant": "mitm", "k": (m + 1) // 2})
                    jobs.append({"m": m, "bits": bits, "ell": ell, "target": t, "variant": "py_enum"})
                    jobs.append({"m": m, "bits": bits, "ell": ell, "target": t, "variant": "py_mitm", "k": m // 2})
    elif grid == "fixed":
        for bits, ell in FIXED:
            for m in FIXED_MS:
                for t in range(4):
                    for v, k in [("enum", None), ("mitm", m // 2), ("py_enum", None), ("py_mitm", m // 2)]:
                        j = {"m": m, "bits": bits, "ell": ell, "target": t, "variant": v}
                        if k:
                            j["k"] = k
                        jobs.append(j)
    elif grid == "cnfcmp":
        # the remaining sizes of results/multim_fixed_ell.jsonl and multim_fixed_p.jsonl (m = 4)
        for bits, ell in [(8, 4), (14, 4), (16, 4), (10, 3), (10, 5), (10, 6)]:
            for t in range(6):
                jobs.append({"m": 4, "bits": bits, "ell": ell, "target": t, "variant": "enum"})
                jobs.append({"m": 4, "bits": bits, "ell": ell, "target": t, "variant": "mitm", "k": 2})
    elif grid == "extdiag":
        for m, sizes in EXTDIAG.items():
            for bits, ell, variants in sizes:
                for t in range(6):
                    for v in variants:
                        name, _, k = v.partition(":")
                        j = {"m": m, "bits": bits, "ell": ell, "target": t, "variant": name}
                        if k:
                            j["k"] = int(k)
                        jobs.append(j)
    elif grid == "exhaust32":
        for m, vs in EXHAUST32.items():
            for v, ells in vs:
                name, _, k = v.partition(":")
                for ell in ells:
                    j = {"m": m, "bits": 32, "ell": ell, "target": 0, "variant": name}
                    if k:
                        j["k"] = int(k)
                    jobs.append(j)
    elif grid == "exhaust":
        for m, ells in EXHAUST.items():
            for ell in ells:
                for v, k in [("enum_all", None), ("mitm_all", m // 2)]:
                    j = {"m": m, "bits": 20, "ell": ell, "target": 0, "variant": v}
                    if k:
                        j["k"] = k
                    jobs.append(j)
    return jobs


def _key(r):
    return (r["grid"], r["m"], r["bits"], r["ell"], r["target"], r["variant"], r.get("k"))


def run_grid(grid: str, out_path: str = "results/propagator.jsonl", timeout: int = 300, log=print) -> None:
    """Serial (one core): every job in its own subprocess. Skips a (variant, k) at larger sizes of
    the same m once all its targets at one size timed out."""
    from .instances import instance

    done = set()
    if Path(out_path).exists():
        for line in open(out_path):
            r = json.loads(line)
            if "grid" in r:
                done.add(_key(r))
    dead = set()
    truth_cache = {}
    with open(out_path, "a") as f:
        for job in jobs_for(grid):
            job = {**job, "grid": grid, "timeout": timeout}
            if _key(job) in done:
                continue
            dk = (grid, job["m"], job["variant"], job.get("k"))
            if dk in dead:
                r = {**job, "status": "skipped"}
            else:
                r = _subprocess(job)
            tk = (job["bits"], job["target"], job["ell"], job["m"])
            if tk not in truth_cache:
                inst = instance(job["bits"], "random", job["target"])
                nfb = len(factor_base(inst.E, job["ell"]))
                space = C(nfb, job["m"]) * 2 ** job["m"]
                if job["bits"] > 22:
                    truth_cache[tk] = (None, float(inst.N))  # proxy: space / (space / N)
                else:
                    S = signed_count(inst, job["ell"], job["m"]) if nfb >= job["m"] else 0
                    truth_cache[tk] = (S, space / S if S else None)
            r["signed_solutions"], r["random_trials"] = truth_cache[tk]
            f.write(json.dumps(r) + "\n")
            f.flush()
            log(f"{grid} m={job['m']} {job['bits']}b ell={job['ell']} t{job['target']} {job['variant']:>9}"
                f"{'' if job.get('k') is None else ' k=' + str(job['k'])} {r['status']:>7} "
                f"{r.get('wall_time', 0):8.2f}s conf={r.get('conflicts', '-')} trials={r.get('trials', '-')} "
                f"S={r['signed_solutions']}", flush=True)
            # skip rule: all targets of this size timed out
            same = [x for x in [r] if x["status"] == "timeout"]
            if same:
                group = [json.loads(l) for l in open(out_path) if '"grid"' in l]
                g = [x for x in group if x.get("grid") == grid and x["m"] == job["m"] and x["bits"] == job["bits"]
                     and x["ell"] == job["ell"] and x["variant"] == job["variant"] and x.get("k") == job.get("k")]
                ntargets = 1 if grid.startswith("exhaust") else (4 if grid == "fixed" else 6)
                g = [x for x in g if x["status"] != "skipped"]
                if len(g) == ntargets and all(x["status"] == "timeout" for x in g):
                    dead.add(dk)


# ---------------------------------------------------------------------------
# (C) Partial-information pruning: is there any cheap, sound early conflict?


def pruning_demo(bits: int = 17, ell: int = 7, m: int = 3, target: int = 0) -> dict:
    """Three candidate rules for refuting a partial leaf assignment before m - 1 leaves are complete.

    1. Residues. E(F_p) has prime order N, so no nontrivial homomorphism to a small group exists and
       no residue of the *points* is an invariant; residues of the integer x-coordinates would have to
       be predictable from the summands. Chi-square of x(P + Q) mod r against (x_P mod r, x_Q mod r).
    2. Bounds. With the first m - 2 leaves complete and the top t bits of leaf m - 2 assigned
       (an interval of 2^(w - t) indices), the last leaf must have x(+-R - S - s P) < 2^ell. A bound
       on that x over the interval would refute it at once; we measure the fraction of the range
       [0, p) spanned by the required x over the interval, against the uniform-random expectation.
    3. Sound refutability. The fraction of such subtrees with no completion, against the independent
       model (1 - q)^(#leaves in the subtree), q = success probability of one complete prefix.
    """
    import random as _r

    from .instances import instance

    inst = instance(bits, "random", target)
    E, R = inst.E, inst.R
    p = E.p
    fb = factor_base(E, ell)
    rng = _r.Random(1)
    out = {"bits": bits, "ell": ell, "m": m, "fb": len(fb), "p": p}
    # 1. residues: every unordered pair of distinct points of a larger base, both signs, once
    res = {}
    base = factor_base(E, ell + 2)
    sums = []
    for i in range(len(base)):
        for j in range(i + 1, len(base)):
            P, Q = base[i], base[j]
            for s in (1, -1):
                sums.append((P[0], Q[0], E.add(P, Q if s == 1 else E.neg(Q))[0]))
    for r in (2, 3, 4, 5, 8):
        cnt = {}
        for xp, xq, xt in sums:
            key = (min(xp % r, xq % r), max(xp % r, xq % r))
            cnt.setdefault(key, [0] * r)[xt % r] += 1
        tot = [0] * r
        for row in cnt.values():
            for i, c in enumerate(row):
                tot[i] += c
        marg = [c / sum(tot) for c in tot]  # p mod r makes the marginal of x mod r slightly non-uniform
        chi, dof = 0.0, 0
        for row in cnt.values():
            n = sum(row)
            chi += sum((c - n * f) ** 2 / (n * f) for c, f in zip(row, marg))
            dof += r - 1
        res[r] = {"chi2": round(chi, 1), "dof": dof, "z": round((chi - dof) / math.sqrt(2 * dof), 2)}
    out["residue_pairs"] = len(sums)
    out["residues"] = res
    # 2./3. subtrees: first m - 2 leaves complete, leaf m - 2 restricted to an aligned index interval
    w = max(1, (len(fb) - 1).bit_length())
    negR = E.neg(R)
    x2i = {P[0]: i for i, P in enumerate(fb)}
    spans, refut = {}, {}
    q_hits, q_total = 0, 0
    for _ in range(1500):
        js = sorted(rng.sample(range(len(fb) - 2), m - 2))
        ss = [1] + [rng.choice((1, -1)) for _ in range(m - 3)]
        S = None
        for j, s in zip(js, ss):
            S = E.add(S, fb[j] if s == 1 else E.neg(fb[j]))
        start = (js[-1] + 1) if js else 0
        # per index j >= start: required last points for both signs of leaf m-2 and both +-R
        per = []
        for j in range(start, len(fb)):
            xs, hit = [], False
            for sg in ((1, -1) if m > 2 else (1,)):
                Sj = E.add(S, fb[j] if sg == 1 else E.neg(fb[j]))
                for tgt in (R, negR):
                    D = E.sub(tgt, Sj)
                    if D is None:
                        continue
                    xs.append(D[0])
                    jj = x2i.get(D[0])
                    hit |= jj is not None and jj > j
            per.append((j, xs, hit))
            q_total += 1
            q_hits += hit
        for t in range(1, w + 1):
            size = 1 << (w - t)
            for blk in range(start // size, (len(fb) - 1) // size + 1):
                sub = [e for e in per if e[0] // size == blk]
                if not sub:
                    continue
                allx = [x for e in sub for x in e[1]]
                if len(allx) > 1:
                    kx = len(allx)
                    spans.setdefault(size, []).append(((max(allx) - min(allx)) / p, (kx - 1) / (kx + 1)))
                refut.setdefault(size, [0, 0, 0.0])
                refut[size][0] += 1
                refut[size][1] += not any(e[2] for e in sub)
                refut[size][2] += len(sub)
    q = q_hits / q_total
    out["q_per_leaf_index"] = q
    out["subtrees"] = []
    for size in sorted(spans):
        n, nr, tot = refut[size]
        out["subtrees"].append({"interval": size, "mean_span": round(statistics_mean([a for a, _ in spans[size]]), 3),
                                "uniform_span": round(statistics_mean([b for _, b in spans[size]]), 3),
                                "refutable": round(nr / n, 3),
                                "independent_model": round((1 - q) ** (tot / n), 3)})
    return out


def statistics_mean(xs):
    return sum(xs) / len(xs) if xs else float("nan")


# ---------------------------------------------------------------------------
# Report


def _geo(xs):
    xs = [max(x, 1) for x in xs]
    return math.exp(sum(math.log(x) for x in xs) / len(xs)) if xs else None


def _median(xs):
    xs = sorted(xs)
    if not xs:
        return None
    n = len(xs)
    return xs[n // 2] if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2


def _slope(pts):
    xs = {x for x, _ in pts}
    if len(xs) < 2:
        return None
    mx = sum(x for x, _ in pts) / len(pts)
    my = sum(y for _, y in pts) / len(pts)
    return sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, _ in pts)


def _vname(r):
    return r["variant"] + (f" k={r['k']}" if r.get("k") is not None else "")


def _f(x, fmt="{:,.0f}"):
    return "-" if x is None else fmt.format(x)


def report(rows: list[dict], cnf_rows: list[dict]) -> str:
    runs = [r for r in rows if "grid" in r and r["status"] != "skipped"]
    L = []
    cnf = {}
    for r in cnf_rows:
        if "variant" not in r:
            continue
        cnf.setdefault((r["m"], r["bits"], r["ell"], r["variant"]), []).append(r)

    def cnf_cell(m, bits, ell, v):
        g = cnf.get((m, bits, ell, v))
        if not g:
            return "-"
        fin = [r for r in g if r["status"] in ("sat", "unsat")]
        c = _geo([r["conflicts"] for r in fin])
        return f"{len(fin)}/{len(g)}, {_f(c)}" + (f", {_median([r['solve_time'] for r in fin]):.1f}s" if fin else "")

    def cell_rows(grid):
        keys = sorted({(r["m"], r["bits"], r["ell"]) for r in runs if r["grid"] == grid})
        return keys

    for grid, title in [("diagonal", "Index-calculus diagonal (about one expected signed decomposition), 6 targets"),
                        ("extdiag", "Extended diagonal beyond 20 bits (same rule for ell, from |FB| ~ 2^(ell-1)), 6 targets; "
                                    "random trials ~ N (no exact count: the discrete-log DP is O(N))"),
                        ("cnfcmp", "m = 4 at the other sizes of the CNF witness-tree runs, 6 targets"),
                        ("fixed", "Fixed field and factor base (msweep.FIELDS), 4 targets")]:
        keys = cell_rows(grid)
        if not keys:
            continue
        L += [f"### {title}", "",
              "Per cell: solved/total; geo-mean conflicts (finished runs); median wall time. `py_*` is pure Python on the same "
              "space (trials = prefixes enumerated). Random = C(|FB|, m) 2^m / S signed (msweep's blind sampler, geo-mean). "
              "CNF tree / lookup: solved/total, geo-mean conflicts, median time from results/multim_*.jsonl and results/msweep.jsonl "
              "(1200 s limit on the diagonal, 300 s on msweep; where both files have the cell, e.g. m = 4, 10 bits, ell = 5, "
              "their runs are pooled). sat/unsat/to is taken from enum (else the first variant run).", "",
              "| m | bits | ell | FB | sat/unsat/to | enum: conflicts, time | mitm k=floor: conflicts, time | mitm k=ceil: conflicts, time | "
              "py_enum: trials, time | py_mitm: trials, time | random trials | CNF tree | CNF lookup |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for m, bits, ell in keys:
            g = [r for r in runs if r["grid"] == grid and (r["m"], r["bits"], r["ell"]) == (m, bits, ell)]
            fb = _median([r["fb"] for r in g if "fb" in r])
            def sat_cell(v, k=None):
                gg = [r for r in g if r["variant"] == v and (k is None or r.get("k") == k)]
                return gg
            e = sat_cell("enum") or sat_cell("mitm") or sat_cell("py_enum") or sat_cell("py_mitm")
            st = f"{sum(r['status']=='sat' for r in e)}/{sum(r['status']=='unsat' for r in e)}/{sum(r['status']=='timeout' for r in e)}"
            cells = []
            for col, (v, k, key) in enumerate([("enum", None, "conflicts"), ("mitm", m // 2, "conflicts"),
                                               ("mitm", (m + 1) // 2, "conflicts"),
                                               ("py_enum", None, "trials"), ("py_mitm", m // 2, "trials")]):
                if col == 2 and m % 2 == 0:
                    cells.append("=")
                    continue
                gg = sat_cell(v, k)
                fin = [r for r in gg if r["status"] in ("sat", "unsat")]
                if not gg:
                    cells.append("-")
                    continue
                to = len(gg) - len(fin)
                c = _geo([r[key] for r in fin])
                t = _median([r["wall_time"] for r in fin])
                cells.append((f"{_f(c)}, {t:.2f}s" if fin else "-") + (f" ({to} to)" if to else ""))
            rt = _geo([r["random_trials"] for r in g if r.get("random_trials")])
            L.append(f"| {m} | {bits} | {ell} | {_f(fb)} | {st} | " + " | ".join(cells) +
                     f" | {_f(rt)} | {cnf_cell(m, bits, ell, 'tree')} | {cnf_cell(m, bits, ell, 'lookup')} |")
        L.append("")
    for gname, gbits in [("exhaust", 20), ("exhaust32", 32)]:
      ex = [r for r in runs if r["grid"] == gname]
      if ex:
        L += [f"### Exhaustive enumeration at a fixed {gbits}-bit field (all solutions; the cost of an UNSAT proof), target 0", "",
              "Prefixes = C(|FB|, a) 2^(a-1), the number of signed, ordered first-a-leaf assignments (a = m - 1 for enum, m - k for mitm). "
              "Table = C(|FB|, k) 2^k points.", "",
              "| m | ell | FB | m*ell | variant | status | conflicts | prefixes | conflicts / prefixes | solutions | table | callbacks | wall (s) |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for r in sorted(ex, key=lambda r: (r["m"], r["variant"], r.get("k") or 0, r["ell"])):
            m, fb = r["m"], r.get("fb")
            a = m - 1 if r["variant"].startswith("enum") else m - r["k"]
            pre = C(fb, a) * 2 ** (a - 1) if fb else None
            conf = r.get("conflicts")
            ratio = f"{conf / pre:.2f}" if conf and pre and r["status"] != "timeout" else "-"
            L.append(f"| {m} | {r['ell']} | {_f(fb)} | {m * r['ell']} | {_vname(r)} | {r['status']} | {_f(conf)} | {_f(pre)} | {ratio} | "
                     f"{_f(r.get('nsolutions'))} | {_f(r.get('table_size'))} | {_f(r.get('callbacks'))} | {_f(r.get('wall_time'), '{:.1f}')} |")
        L.append("")
    # exponents
    L += ["### Fitted exponents", "",
          "Least-squares slope of log2(conflicts) and log2(wall time) against m*ell. Diagonal: UNSAT runs only (an UNSAT run "
          "exhausts the space; SAT runs stop at a random point). Exhaust: the fixed-field all-solutions runs that finished. "
          "Wall time for mitm includes building the table. Expected: enum (m-1)/m, mitm (m-k)/m for the search "
          "(the table costs k/m), generic MITM 1/2; index calculus beats rho only below 1/2 - 1/m. 'e prefixes' is the slope "
          "of log2 C(|FB|, a) 2^(a-1) itself over the exhaust-32b sizes: at |FB| = 7 .. 127 the binomial and the "
          "factor-base density are far from their asymptotics, so this, not the asymptotic value, is what a search that "
          "visits every prefix once should show at these sizes.", "",
          "Columns marked eff use m*log2(2|FB|) in place of m*ell (the diagonal mixes fields at which the same ell gives "
          "different |FB|). diag+ext pools the 10-20-bit diagonal with the extended diagonal (timeouts excluded, so the "
          "largest sizes are missing where a variant timed out on every UNSAT target).", "",
          "| m | variant | diag sizes / UNSAT runs | e conf (diag) | e conf eff (diag) | e time eff (diag) | diag+ext sizes / runs | e conf eff (diag+ext) | e time eff (diag+ext) | exhaust-20b sizes | e conf | e time | exhaust-32b sizes | e conf | e time | e prefixes | asymptotic | 1/2 | 1/2 - 1/m |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for m in sorted({r["m"] for r in runs}):
        for col, (v, k) in enumerate([("enum", None), ("mitm", m // 2), ("mitm", (m + 1) // 2), ("py_enum", None),
                                      ("py_mitm", m // 2)]):
            if col == 2 and m % 2 == 0:
                continue
            key = "trials" if v.startswith("py") else "conflicts"
            d = [r for r in runs if r["grid"] == "diagonal" and r["m"] == m and r["variant"] == v
                 and (k is None or r.get("k") == k) and r["status"] == "unsat" and not r.get("trivial") and r.get(key)]
            dx = d + [r for r in runs if r["grid"] == "extdiag" and r["m"] == m and r["variant"] == v
                      and (k is None or r.get("k") == k) and r["status"] == "unsat" and r.get(key)]
            eff = lambda r: m * math.log2(2 * r["fb"])
            e = [r for r in runs if r["grid"] == "exhaust" and r["m"] == m and r["variant"] == v + "_all"
                 and (k is None or r.get("k") == k) and r["status"] in ("sat", "unsat")]
            e32 = [r for r in runs if r["grid"] == "exhaust32" and r["m"] == m and r["variant"] == v + "_all"
                   and (k is None or r.get("k") == k) and r["status"] in ("sat", "unsat")]
            sc32 = _slope([(m * r["ell"], math.log2(max(r["conflicts"], 1))) for r in e32])
            a_ = m - 1 if v == "enum" else m - (k or 0)
            sp32 = _slope([(m * r["ell"], math.log2(C(r["fb"], a_) * 2 ** (a_ - 1))) for r in e32]) if v in ("enum", "mitm") else None
            st32 = _slope([(m * r["ell"], math.log2(max(r["wall_time"], 1e-4))) for r in e32])
            if not dx and not e and not e32:
                continue
            sc = _slope([(m * r["ell"], math.log2(max(r[key], 1))) for r in d])
            sce_d = _slope([(eff(r), math.log2(max(r[key], 1))) for r in d])
            stt = _slope([(eff(r), math.log2(max(r["wall_time"], 1e-4))) for r in d])
            scx = _slope([(eff(r), math.log2(max(r[key], 1))) for r in dx])
            stx = _slope([(eff(r), math.log2(max(r["wall_time"], 1e-4))) for r in dx])
            sce = _slope([(m * r["ell"], math.log2(max(r["conflicts"], 1))) for r in e])
            ste = _slope([(m * r["ell"], math.log2(max(r["wall_time"], 1e-4))) for r in e])
            exp = (m - 1) / m if v in ("enum", "py_enum") else (m - k) / m
            L.append(f"| {m} | {v}{'' if k is None else ' k=' + str(k)} | {len({(r['bits'], r['ell']) for r in d})} / {len(d)} | "
                     f"{_f(sc, '{:.2f}')} | {_f(sce_d, '{:.2f}')} | {_f(stt, '{:.2f}')} | "
                     f"{len({(r['bits'], r['ell']) for r in dx})} / {len(dx)} | {_f(scx, '{:.2f}')} | {_f(stx, '{:.2f}')} | "
                     f"{len({r['ell'] for r in e})} | {_f(sce, '{:.2f}')} | "
                     f"{_f(ste, '{:.2f}')} | {len({r['ell'] for r in e32})} | {_f(sc32, '{:.2f}')} | {_f(st32, '{:.2f}')} | {_f(sp32, '{:.2f}')} | "
                     f"{exp:.2f} | 0.50 | {0.5 - 1 / m:.2f} |")
    L.append("")
    return "\n".join(L)


if __name__ == "__main__":
    if sys.argv[1] == "job":
        print(json.dumps(run_job(json.loads(sys.argv[2]))))
    elif sys.argv[1] == "grid":
        for g in sys.argv[2:]:
            run_grid(g)
            print(f"GRID-DONE {g}", flush=True)
    elif sys.argv[1] == "pruning":
        with open("results/propagator.jsonl", "a") as f:
            for args in [(17, 7, 3), (20, 6, 4)]:
                f.write(json.dumps({"pruning_demo": pruning_demo(*args)}) + "\n")
    elif sys.argv[1] == "report":
        rows = [json.loads(l) for l in open("results/propagator.jsonl")]
        cnf_rows = [json.loads(l) for f in ["results/multim_diagonal.jsonl", "results/multim_fixed_p.jsonl",
                                             "results/multim_fixed_ell.jsonl", "results/msweep.jsonl"] for l in open(f)]
        print(report(rows, cnf_rows))
