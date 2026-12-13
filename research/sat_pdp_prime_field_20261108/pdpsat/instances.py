"""Deterministic benchmark instances.

An instance is named by (bits, prime kind, target index). The curve for a
given (bits, kind) is always the same, so every run over the same size shares
the curve and the targets, and a number in the results can be re-derived
from the name alone.
"""

from __future__ import annotations

from dataclasses import dataclass

from .ecc import Curve, curve_order, is_prime, pseudo_mersenne_prime, random_prime, random_prime_order_curve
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


SMALLB_LIMIT = 200


def smallb_curve(bits: int) -> tuple[Curve, int, Point]:
    """y^2 = x^3 + b over a random prime p = 1 mod 3, with the smallest b >= 1 giving prime order N != p."""
    rng = Rng(f"pdpsat/curve/{bits}/smallb")
    while True:
        p = random_prime(bits, rng)
        if p % 3 != 1:
            continue
        for b in range(1, min(p, SMALLB_LIMIT + 1)):  # only six twist classes exist, so a long search is pointless
            E = Curve(p, 0, b)  # p > 3 and b != 0, so nonsingular
            N = curve_order(E, rng)
            if N != p and is_prime(N):
                return E, N, E.random_point(rng)
        # no admissible b <= SMALLB_LIMIT for this p (all six twist orders composite, most likely): redraw p


def curve_for(bits: int, prime: str = "random") -> tuple[Curve, int, Point]:
    key = (bits, prime)
    if key not in _curves:
        if prime == "smallb":
            _curves[key] = smallb_curve(bits)
            return _curves[key]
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
