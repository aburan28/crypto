"""Deterministic randomness: SHA-256 in counter mode under a label.

Every experiment in this package draws from this generator rather than from
`random`, so an instance is reproduced exactly by its label and index on any
Python version, and a reported number can be re-derived from the code alone.
This is the same construction the site's worked examples use.
"""

from __future__ import annotations

import hashlib


class Rng:
    def __init__(self, label: str) -> None:
        self.label = label.encode()
        self.counter = 0

    def _block(self) -> int:
        digest = hashlib.sha256(self.label + self.counter.to_bytes(8, "big")).digest()
        self.counter += 1
        return int.from_bytes(digest, "big")

    def below(self, n: int) -> int:
        """Uniform in [0, n), by rejection."""
        if n <= 0:
            raise ValueError("n must be positive")
        bits = max(1, (n - 1).bit_length())
        while True:
            value = self._block() >> (256 - bits)
            if value < n:
                return value

    def between(self, lo: int, hi: int) -> int:
        """Uniform in [lo, hi]."""
        return lo + self.below(hi - lo + 1)

    def bits(self, k: int) -> int:
        """A uniform k-bit integer (top bit not forced)."""
        return self.below(1 << k)
