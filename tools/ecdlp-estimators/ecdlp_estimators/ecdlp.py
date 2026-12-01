"""ECDLP problem and attack algorithms, in the lab's GAE unit.

Basic operation: one group addition (GAE, docs/ic/FRAMEWORK.md section 2).
Native work that is not a group addition (table lookups, monomial row
operations, sparse matrix multiply-adds) is counted in its own unit and priced
at ``native_gae`` GAE per operation. Report the AGENTS.md section 5a band by
evaluating at native_gae = 0, 0.1 and 1 (see ``ECDLPEstimator.band``).

The headline metric S = GAE / sqrt(r) is ``time - log2_r / 2`` in log2.

These are desk models. Nothing they print is a measurement, a validated row
or a leaderboard entry; cite them as unverified estimates.
"""

from __future__ import annotations

import math
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from .base import (INF, BaseAlgorithm, BaseEstimator, BaseProblem, Phase, Result,
                   log2_factorial, log2sum)
from .hilbert import monomials_up_to, semi_regular_dreg

L2 = math.log2


def frange(lo: float, hi: float, step: float) -> List[float]:
    out, k = [], 0
    while lo + k * step <= hi + 1e-9:
        out.append(round(lo + k * step, 6))
        k += 1
    return out


class ECDLPProblem(BaseProblem):
    """ECDLP in a subgroup of prime order r of E(F_q), q = p^n.

    Args:
        log2_r: log2 of the prime subgroup order.
        log2_q: log2 of the field size (defaults to log2_r).
        char: 'p' (prime field, n = 1) or 2 (binary field F_{2^n}).
        n: extension degree over the prime field (binary: n = log2_q).
        automorphisms: size of the automorphism group rho can quotient by
            (2 for the negation map; 2n for a Koblitz curve with Frobenius).
        mults_per_gae: field multiplications per group addition, for the bit
            conversion only (default 6: affine addition with batched inversion).
        memory_bound: log2 elements.
    """

    def __init__(self, log2_r: float, log2_q: Optional[float] = None, char="p",
                 n: Optional[int] = None, automorphisms: int = 2,
                 mults_per_gae: float = 6.0, memory_bound: float = INF):
        super().__init__(memory_bound)
        self.log2_r = float(log2_r)
        self.log2_q = float(log2_q if log2_q is not None else log2_r)
        self.char = char
        if char == 2:
            self.n = int(n if n is not None else round(self.log2_q))
        else:
            self.n = int(n if n is not None else 1)
        self.automorphisms = automorphisms
        self.mults_per_gae = mults_per_gae

    def to_bitcomplexity_time(self, gae: float) -> float:
        # schoolbook field multiplication: (log2 q)^2 bit operations
        return gae + L2(self.mults_per_gae) + 2 * L2(self.log2_q)

    def to_bitcomplexity_memory(self, elements: float) -> float:
        return elements + L2(2 * self.log2_q)  # one affine point

    def __repr__(self):
        f = f"F_2^{self.n}" if self.char == 2 else f"F_p (log2 p = {self.log2_q:g})"
        return f"ECDLP over {f}, log2 r = {self.log2_r:g}, |Aut| = {self.automorphisms}"


class ECDLPAlgorithm(BaseAlgorithm):
    def __init__(self, problem: ECDLPProblem, memory_access=0, native_gae: float = 0.1, **kw):
        super().__init__(problem, memory_access=memory_access, **kw)
        self.native_gae = native_gae

    def native(self, log2_count: float) -> float:
        """log2 GAE for 2^log2_count native operations at the configured price."""
        return -INF if self.native_gae <= 0 else log2_count + L2(self.native_gae)


# --------------------------------------------------------------------------
class PollardRho(ECDLPAlgorithm):
    """Parallel-collision rho with distinguished points (van Oorschot-Wiener).

    Expected walk length sqrt(pi r / (2 |Aut|)). Parameter: dp_bits, the log2
    of the mean distance between distinguished points. Only one step in 2^dp
    touches the DP table, so the memory-access charge applies to those steps
    only; with dp_bits = 0 this is the CryptographicEstimators upper bound.
    """

    name = "pollard_rho"

    def walk(self) -> float:
        p = self.problem
        return 0.5 * (L2(math.pi) + p.log2_r - 1 - L2(p.automorphisms))

    def parameter_ranges(self):
        return {"dp_bits": range(0, int(self.walk()) + 1)}

    def memory(self, prm):
        return max(self.walk() - prm["dp_bits"], 0.0)

    def phases(self, prm):
        t = self.walk()
        d = prm["dp_bits"]
        return [Phase("walk", log2sum(t, d), mem=self.memory(prm), touches=t - d)]


class BSGS(ECDLPAlgorithm):
    """Baby-step giant-step on the quotient by the automorphism group."""

    name = "bsgs"

    def space(self) -> float:
        p = self.problem
        return p.log2_r - L2(p.automorphisms)

    def parameter_ranges(self):
        return {"baby_bits": frange(1, math.ceil(self.space()), 1)}

    def memory(self, prm):
        return prm["baby_bits"]

    def phases(self, prm):
        b = prm["baby_bits"]
        g = max(self.space() - b, 0.0)
        return [Phase("baby", b, mem=b), Phase("giant", g, mem=b)]


# --------------------------------------------------------------------------
Oracle = Callable[[int, float, float], Tuple[float, float, float]]


def ksum_oracle(m: int, beta: float, log2_r: float) -> Tuple[float, float, float]:
    """Generic k-SUM decomposition of one residual over a factor base of 2^beta points.

    Precompute all floor(m/2)-sums (table 2^{floor(m/2) beta}); per residual,
    enumerate the ceil(m/2)-sums (one group addition each) and look each up.
    Returns (log2 GAE per residual, log2 native lookups per residual,
    log2 table size). m = 4 gives the pair-spectrum scan, D = B^2 per residual
    (research/fp_ic_p25_20261129, X34).
    """
    lo, hi = m // 2, m - m // 2
    scan = hi * beta - log2_factorial(hi)
    table = lo * beta - log2_factorial(lo)
    return scan, scan, table


def polylog_oracle(m: int, beta: float, log2_r: float) -> Tuple[float, float, float]:
    """Hypothetical engine answering a residual in (log2 r)^2 group operations.

    This is the missing piece of the p^(2/5) goal (docs/ACTIVE.md); it is a
    what-if, not a known algorithm.
    """
    c = 2 * L2(max(log2_r, 2))
    return c, -INF, beta


class PrimeFieldIC(ECDLPAlgorithm):
    """Summation-polynomial index calculus on E(F_p) with a pluggable decomposition oracle.

    Factor base of B = 2^beta points; a random combination decomposes into m
    factor-base points with probability about B^m / (m! r). Collect about B
    relations, then sparse linear algebra costs about m B^2 native
    multiply-adds (Wiedemann). With the k-SUM oracle the optimum is
    r^(2/3) at m = 4; with a polylog oracle it is r^(2/5) (REPORT.md section 2).
    """

    name = "prime_field_ic"

    def __init__(self, problem, oracle: Optional[Oracle] = None, m_range: Sequence[int] = (2, 3, 4, 5, 6),
                 beta_step: float = 0.25, returns_all: bool = False, **kw):
        super().__init__(problem, **kw)
        self.oracle = oracle or ksum_oracle
        # X1 convention switch (REPORT.md section 2): does one attempt return
        # every decomposition of its residual (each one a relation)?
        self.returns_all = returns_all
        self.m_range = m_range
        self.beta_step = beta_step

    def parameter_ranges(self):
        return {"m": self.m_range, "beta": frange(1, self.problem.log2_r / 2, self.beta_step)}

    def valid(self, prm):
        return self.problem.char == "p"

    def _parts(self, prm):
        m, beta, r = int(prm["m"]), prm["beta"], self.problem.log2_r
        gae, lookups, table = self.oracle(m, beta, r)
        # log2 of the expected number of decompositions of one residual
        decomps = m * beta - log2_factorial(m) - r
        if decomps < 0 or self.returns_all:
            attempts = max(beta - decomps, 0.0)  # B relations; with returns_all, 2^decomps per attempt
        else:
            # every residual decomposes; a scanning oracle stops at its first hit
            attempts = beta
            if self.oracle is ksum_oracle:
                gae = max(0.0, gae - decomps)
                lookups = max(0.0, lookups - decomps)
        return m, beta, attempts, gae, lookups, table

    def memory(self, prm):
        m, beta, _, _, _, table = self._parts(prm)
        return max(beta + L2(m), table)

    def phases(self, prm):
        m, beta, attempts, gae, lookups, table = self._parts(prm)
        relation = log2sum(attempts, attempts + gae, self.native(attempts + lookups))
        touches = attempts + (lookups if lookups != -INF else 0.0)
        return [
            Phase("factor_base", beta),
            Phase("table", table if table > beta else -INF, mem=table),  # one addition per stored sum
            Phase("relations", relation, mem=table, touches=touches),
            Phase("linear_algebra", self.native(L2(m) + 2 * beta), mem=beta + L2(m)),
        ]


# --------------------------------------------------------------------------
class BinaryWeilDescentIC(ECDLPAlgorithm):
    """Semaev / Weil-descent index calculus on E(F_{2^n}) (Diem, FPPR, Petit-Quisquater).

    Factor base: points whose x lies in an F_2-subspace V of dimension l
    (about 2^(l-1) points up to sign). Decomposition probability about
    2^(m l) / (m! 2^n). Each attempt solves the chained Weil-descended system
    for S_(m+1) as in LEAD-07: N = m l + (m-2) n Boolean unknowns, n quadratic
    and (m-2) n cubic equations. Solving cost: hybrid approach, guess k
    variables, then a dense linear-algebra Groebner step at degree D,
    2^k * C(N-k, <= D)^omega native operations.

    dreg: 'semi_regular' (Hilbert series, default), an int (fixed degree, e.g.
    the F4 degree the repository measures) or a callable (N, degrees) -> D.
    """

    name = "binary_weil_descent_ic"

    def __init__(self, problem, m_range: Sequence[int] = (2, 3, 4), omega: float = 2.0,
                 dreg="semi_regular", max_guess: int = 40, **kw):
        super().__init__(problem, **kw)
        self.m_range = m_range
        self.omega = omega
        self.dreg = dreg
        self.max_guess = max_guess
        self._dreg_cache: Dict[Tuple[int, int, int], Optional[int]] = {}

    def parameter_ranges(self):
        n = self.problem.n
        return {"m": self.m_range, "l": range(2, n // 2 + 1), "k": range(0, self.max_guess + 1)}

    def system(self, m: int, l: int):
        n = self.problem.n
        if m == 2:
            return m * l, [2] * n  # S_3 directly: quadratic in the 2l summand bits
        return m * l + (m - 2) * n, [2] * n + [3] * ((m - 2) * n)

    def degree(self, n_vars: int, degrees: List[int]) -> Optional[int]:
        if callable(self.dreg):
            return self.dreg(n_vars, degrees)
        if isinstance(self.dreg, int):
            return self.dreg
        key = (n_vars, len(degrees), sum(degrees))
        if key not in self._dreg_cache:
            self._dreg_cache[key] = semi_regular_dreg(n_vars, degrees)
        return self._dreg_cache[key]

    def valid(self, prm):
        m, l, k = int(prm["m"]), int(prm["l"]), int(prm["k"])
        n_vars, _ = self.system(m, l)
        return self.problem.char == 2 and m * l <= self.problem.n and k < n_vars

    def _solve(self, m, l, k):
        n_vars, degs = self.system(m, l)
        d = self.degree(n_vars - k, degs)
        if d is None:
            return INF, INF
        cols = L2(monomials_up_to(n_vars - k, d))
        return k + self.omega * cols, 2 * cols  # (native ops, dense matrix entries)

    def memory(self, prm):
        m, l, k = int(prm["m"]), int(prm["l"]), int(prm["k"])
        _, mat = self._solve(m, l, k)
        return max(mat, l - 1 + L2(m))

    def phases(self, prm):
        m, l, k = int(prm["m"]), int(prm["l"]), int(prm["k"])
        n = self.problem.n
        B = l - 1
        log2_prob = min(0.0, m * l - log2_factorial(m) - n)
        attempts = B - log2_prob
        ops, mat = self._solve(m, l, k)
        if self.native_gae <= 0:
            solve = attempts  # band floor: one GAE per attempt to form the residual
        else:
            solve = log2sum(attempts, self.native(attempts + ops))
        return [
            Phase("factor_base", l),
            Phase("relations", solve, mem=mat, touches=self.native(attempts + ops) if self.native_gae > 0 else None),
            Phase("linear_algebra", self.native(L2(m) + 2 * B), mem=B + L2(m)),
        ]


# --------------------------------------------------------------------------
class ECDLPEstimator(BaseEstimator):
    """Hardness of an ECDLP instance = cheapest of rho, BSGS and index calculus."""

    algorithms = (PollardRho, BSGS, PrimeFieldIC, BinaryWeilDescentIC)

    def __init__(self, problem: ECDLPProblem, excluded=(), memory_access=0, native_gae=0.1, **kw):
        excl = list(excluded)
        excl.append(PrimeFieldIC if problem.char == 2 else BinaryWeilDescentIC)
        super().__init__(problem, excluded=excl, memory_access=memory_access, native_gae=native_gae, **kw)
        self.memory_access = memory_access
        self.native_gae = native_gae
        self.kwargs = dict(kw)
        self.excluded = tuple(excluded)

    def s_metric(self, res: Result) -> float:
        """log2 S, S = GAE / sqrt(r) (docs/ic/FRAMEWORK.md)."""
        return res.time - self.problem.log2_r / 2

    def table(self, precision: int = 1, bits: bool = False) -> str:
        rows = [("algorithm", "log2 time", "log2 S", "log2 mem", "parameters")]
        if bits:
            rows[0] = ("algorithm", "time (bits)", "log2 S", "mem (bits)", "parameters")
        best = self.fastest_algorithm()
        for a in self.algs:
            r = a.optimize()
            if r is None:
                rows.append((a.name, "-", "-", "-", "infeasible under constraints"))
                continue
            t = self.problem.to_bitcomplexity_time(r.time) if bits else r.time
            mem = self.problem.to_bitcomplexity_memory(r.memory) if bits else r.memory
            prm = ", ".join(f"{k}={v:g}" for k, v in r.parameters.items())
            mark = " *" if best is a else ""
            rows.append((a.name + mark, f"{t:.{precision}f}", f"{self.s_metric(r):+.{precision}f}",
                         f"{mem:.{precision}f}", prm))
        w = [max(len(r[i]) for r in rows) for i in range(5)]
        lines = [" | ".join(c.ljust(w[i]) for i, c in enumerate(r)) for r in rows]
        lines.insert(1, "-+-".join("-" * x for x in w))
        unit = "bit operations / bits" if bits else "GAE / points"
        lines.append(f"(* fastest; unit {unit}; memory access model {self.memory_access}; unverified desk estimate)")
        return "\n".join(lines)

    def band(self, prices: Sequence[float] = (0.0, 0.1, 1.0)) -> Dict[float, Dict[str, float]]:
        """AGENTS.md section 5a: re-price native work at each price; rank only where order holds."""
        out = {}
        for price in prices:
            est = ECDLPEstimator(self.problem, excluded=self.excluded, memory_access=self.memory_access,
                                native_gae=price, **self.kwargs)
            out[price] = {a.name: a.time_complexity() for a in est.algs}
        return out

    @staticmethod
    def stable_order(band: Dict[float, Dict[str, float]], a: str, b: str) -> Optional[str]:
        """'<' or '>' if a vs b keeps one order at every price in the band, else None."""
        signs = {(v[a] < v[b]) for v in band.values() if v[a] != v[b]}
        if len(signs) == 1 and all(v[a] != v[b] for v in band.values()):
            return "<" if signs.pop() else ">"
        return None


def oracle_budget(log2_r: float, m: int, target: float, native_gae: float = 0.1,
                  memory_access=0, beta_step: float = 0.125, returns_all: bool = False) -> Optional[float]:
    """Largest per-residual oracle cost (log2 GAE) for which m-term IC costs <= 2^target GAE.

    Answers "how fast must the decomposition engine be?" for a target exponent,
    e.g. target = 0.4 * log2_r for the p^(2/5) goal. None if even a free oracle misses.
    """
    def total(c):
        alg = PrimeFieldIC(ECDLPProblem(log2_r), oracle=lambda mm, b, r: (c, -INF, b),
                           m_range=(m,), beta_step=beta_step, native_gae=native_gae,
                           memory_access=memory_access, returns_all=returns_all)
        return alg.time_complexity()

    if total(0.0) > target:
        return None
    lo, hi = 0.0, log2_r
    for _ in range(50):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if total(mid) <= target else (lo, mid)
    return lo
