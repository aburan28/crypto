"""Problem / algorithm / estimator framework for ECDLP hardness estimation.

The design follows CryptographicEstimators (Esser, Verbel, Zweydinger, Bellini;
NIST PQC seminar, Nov. 2023; https://github.com/Crypto-TII/CryptographicEstimators):

* A *problem* fixes the instance and defines the basic operation (here one
  group addition, the lab's GAE unit) and the basic element (one point), plus
  their conversion to bit operations and bits.
* An *algorithm* exposes a time and memory formula over a set of optimisation
  parameters. The framework enumerates parameter choices, applies the memory
  bound and the memory-access cost model, and keeps the cheapest.
* An *estimator* runs every algorithm on the problem; the hardness of the
  instance is the cost of the fastest one.

This module is a clean reimplementation, not a dependency: it uses only the
standard library and runs no third-party code. Every cost is a log2 value.

Memory-access cost (deck, "Memory Access Costs"): in the RAM model an access
costs one operation. With an access to memory M costing f(M) operations
(f = log, sqrt, cbrt), the real cost C satisfies T <= C <= T * f(M).
CryptographicEstimators charges the upper bound T * f(M) to every
operation. Here an algorithm may instead split its work into phases that say
how many of their operations actually touch the large memory (the "advanced
memory access" item the deck lists as future work). The default phase list is
one phase that touches memory on every operation, which reproduces the
CryptographicEstimators upper bound.
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, field
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple, Union

INF = math.inf

MemoryAccess = Union[int, Callable[[float], float]]


def log2sum(*terms: float) -> float:
    """log2(sum 2^t) for log2 terms, ignoring -inf."""
    finite = [t for t in terms if t != -INF]
    if not finite:
        return -INF
    top = max(finite)
    return top + math.log2(sum(2.0 ** (t - top) for t in finite))


def log2_factorial(m: int) -> float:
    return math.lgamma(m + 1) / math.log(2)


def access_cost(model: MemoryAccess, log2_mem: float) -> float:
    """log2 of the per-access cost f(M) for memory 2^log2_mem (in elements or bits).

    0 constant, 1 logarithmic, 2 square root, 3 cube root, or a callable taking
    log2 M and returning log2 f(M); same convention as CryptographicEstimators.
    """
    if callable(model):
        return float(model(log2_mem))
    if model == 0 or log2_mem <= 0:
        return 0.0
    if model == 1:
        return math.log2(max(log2_mem, 1.0))
    if model == 2:
        return log2_mem / 2
    if model == 3:
        return log2_mem / 3
    raise ValueError("memory_access must be 0, 1, 2, 3 or a callable")


@dataclass
class Phase:
    """A block of work: 2^ops basic operations, of which 2^touches access 2^mem elements."""

    name: str
    ops: float
    mem: float = -INF
    touches: Optional[float] = None  # None: every operation touches memory

    def cost(self, model: MemoryAccess) -> float:
        if self.mem == -INF or model == 0:
            return self.ops
        touches = self.ops if self.touches is None else self.touches
        extra = touches + access_cost(model, self.mem)
        # Each touching operation is replaced by an access of cost f(M) >= 1.
        return log2sum(self.ops, extra) if self.touches is not None else extra


@dataclass
class Result:
    algorithm: str
    time: float  # log2 basic operations (GAE), memory-access cost included
    time_ram: float  # log2 basic operations in the RAM model (lower bound)
    memory: float  # log2 basic elements (points / table entries)
    parameters: Dict[str, float]
    phases: Dict[str, float] = field(default_factory=dict)
    notes: str = ""


class BaseProblem:
    """An instance plus the basic-op and basic-element conversions."""

    def __init__(self, memory_bound: float = INF):
        if memory_bound < 0:
            raise ValueError("memory_bound must be inf or >= 0 (log2 elements)")
        self.memory_bound = memory_bound

    def to_bitcomplexity_time(self, basic_operations: float) -> float:
        raise NotImplementedError

    def to_bitcomplexity_memory(self, elements: float) -> float:
        raise NotImplementedError


class BaseAlgorithm:
    """One attack with parameters to optimise.

    Subclasses define ``name``, ``parameter_ranges()`` (name -> iterable),
    ``phases(params)`` (list of Phase) and ``memory(params)`` (log2 elements),
    and may override ``valid(params)``.
    """

    name = "base"

    def __init__(self, problem: BaseProblem, memory_access: MemoryAccess = 0, **kwargs):
        self.problem = problem
        self.memory_access = memory_access
        self.options = kwargs
        self._ranges_override: Dict[str, Sequence[float]] = {}
        self._fixed: Dict[str, float] = {}
        self._best: Optional[Result] = None

    # -- parameter handling (mirrors set_parameter_ranges / optimal_parameters) --
    def parameter_ranges(self) -> Dict[str, Iterable[float]]:
        return {}

    def set_parameter_ranges(self, name: str, values: Sequence[float]) -> None:
        self._ranges_override[name] = list(values)
        self._best = None

    def fix_parameter(self, name: str, value: float) -> None:
        self._fixed[name] = value
        self._best = None

    def valid(self, params: Dict[str, float]) -> bool:
        return True

    def phases(self, params: Dict[str, float]) -> List[Phase]:
        raise NotImplementedError

    def memory(self, params: Dict[str, float]) -> float:
        raise NotImplementedError

    def _choices(self):
        ranges = dict(self.parameter_ranges())
        ranges.update(self._ranges_override)
        for k, v in self._fixed.items():
            ranges[k] = [v]
        names = list(ranges)
        for combo in itertools.product(*(list(ranges[n]) for n in names)):
            yield dict(zip(names, combo))

    def evaluate(self, params: Dict[str, float]) -> Optional[Result]:
        if not self.valid(params):
            return None
        mem = self.memory(params)
        if mem > self.problem.memory_bound:
            return None
        phases = self.phases(params)
        t_ram = log2sum(*(p.ops for p in phases))
        t = log2sum(*(p.cost(self.memory_access) for p in phases))
        return Result(self.name, t, t_ram, mem, dict(params),
                      {p.name: p.cost(self.memory_access) for p in phases})

    def optimize(self) -> Optional[Result]:
        if self._best is None:
            best = None
            for params in self._choices():
                r = self.evaluate(params)
                if r is not None and (best is None or (r.time, r.memory) < (best.time, best.memory)):
                    best = r
            self._best = best
        return self._best

    def time_complexity(self) -> float:
        r = self.optimize()
        return INF if r is None else r.time

    def memory_complexity(self) -> float:
        r = self.optimize()
        return INF if r is None else r.memory

    def optimal_parameters(self) -> Dict[str, float]:
        r = self.optimize()
        return {} if r is None else r.parameters


class BaseEstimator:
    """Runs every registered algorithm; hardness = fastest algorithm."""

    algorithms: Tuple[type, ...] = ()

    def __init__(self, problem: BaseProblem, excluded: Sequence[type] = (),
                 memory_access: MemoryAccess = 0, **kwargs):
        self.problem = problem
        self.kwargs = kwargs
        self.algs = [A(problem, memory_access=memory_access, **kwargs)
                     for A in self.algorithms if A not in excluded]

    def estimate(self) -> Dict[str, Optional[Result]]:
        return {a.name: a.optimize() for a in self.algs}

    def fastest_algorithm(self) -> Optional[BaseAlgorithm]:
        live = [a for a in self.algs if a.optimize() is not None]
        return min(live, key=lambda a: a.time_complexity()) if live else None
