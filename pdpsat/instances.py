"""Deterministic benchmark instances.

An instance is named by (bits, prime kind, target index). The curve for a
given (bits, kind) is always the same, so every run over the same size shares
the curve and the targets, and a number in the results can be re-derived
from the name alone.
"""

from __future__ import annotations

from dataclasses import dataclass

from .ecc import Curve, pseudo_mersenne_prime, random_prime_order_curve
from .rng import Rng

Point = tuple[int, int]


@dataclass
class Instance:
    bits: int
    prime: str  # "random" or "pm" (pseudo-Mersenne, p = 2^bits - c)
    target: int
    E: Curve
    N: int
    G: Point
    k: int
    R: Point

    @property
    def name(self) -> str:
        return f"{self.bits}b-{self.prime}-t{self.target}"


_curves: dict[tuple[int, str], tuple[Curve, int, Point]] = {}


def curve_for(bits: int, prime: str = "random") -> tuple[Curve, int, Point]:
    key = (bits, prime)
    if key not in _curves:
        rng = Rng(f"pdpsat/curve/{bits}/{prime}")
        p = pseudo_mersenne_prime(bits) if prime == "pm" else None
        _curves[key] = random_prime_order_curve(bits, rng, p=p)
    return _curves[key]


def instance(bits: int, prime: str, target: int) -> Instance:
    E, N, G = curve_for(bits, prime)
    rng = Rng(f"pdpsat/target/{bits}/{prime}/{target}")
    while True:
        k = rng.between(1, N - 1)
        R = E.mul(k, G)
        if R is not None and R[1] != 0:
            return Instance(bits, prime, target, E, N, G, k, R)
