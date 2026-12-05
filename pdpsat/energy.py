"""Additive energy of cheap factor bases in E(F_p), against random sets of the same size.

The barrier in THEORY.md §4 is that a factor base F defined by a cheap coordinate
condition has no more additive structure in the group than a random set of its size. The
Fourier test measured the largest character coefficient; this measures the whole thing:
the additive energy
    E(A) = #{(a, b, c, d) in A^4 : a + b = c + d},
and the distribution of the representation function r(s) = #{(a, b) in A^2 : a + b = s},
for A = +-F (so that a + b runs over the signed 2-sums that D_2 consists of).

For a random symmetric A of size n in Z/N, E(A) is about n^3 (the trivial coincidences
a = c, b = d and a = -b... ) plus n^4 / N. A structured A (a progression, a subgroup
coset, a Bohr set) has E(A) much larger, up to n^3 at the extreme n = N^(1/2) regime of
interest here. The ratio E(F) / mean E(random) is the figure of merit; a value near 1
means F is as unstructured as a random set, and index calculus on it is generic.

Factor bases compared (same size on the same curve): interval x < 2^ell; multiplicative
subgroup x^k = 1 (k | p - 1, the Petit-Kosters-Messeng set); x with a B-smooth integer
value (B chosen for the same size); and, as a positive control, an arithmetic progression
in the group {iG : |i| < n/2}, which no attacker can build without discrete logs.

    python3 -m pdpsat.energy    # results/energy.json
"""

from __future__ import annotations

import json
import math

import numpy as np

from .ecc import factor_base, random_prime_order_curve
from .informative_integer import factor, spf_table
from .rng import Rng


def log_table(E, G, N):
    logs = {}
    Q = None
    for k in range(N):
        if Q is not None:
            logs[Q] = k
        Q = E.add(Q, G)
    return logs


def energy(ks: np.ndarray, N: int) -> tuple[float, np.ndarray]:
    """E(A) and the representation counts r(s), for A given by its logs (already signed)."""
    s = (ks[:, None] + ks[None, :]).ravel() % N
    r = np.bincount(s, minlength=N)
    return float((r.astype(np.float64) ** 2).sum()), r


def signed(logs_of_points: list[int], N: int) -> np.ndarray:
    ks = set()
    for k in logs_of_points:
        ks.add(k % N)
        ks.add((-k) % N)
    return np.array(sorted(ks), dtype=np.int64)


def subgroup_fb(E, size: int):
    """Points with x in the subgroup of F_p^* whose order is the divisor of p - 1 closest to 2*size."""
    p = E.p
    # about half the elements of the subgroup are abscissas of points, so aim for order 2*size
    divs = [d for d in range(2, 8 * size + 1) if (p - 1) % d == 0 and size <= d <= 4 * size]
    if not divs:
        return None
    best = min(divs, key=lambda d: abs(d - 2 * size))
    g = next(pow(h, (p - 1) // best, p) for h in range(2, p) if pow(h, (p - 1) // best, p) != 1)
    xs = {pow(g, i, p) for i in range(best)}
    return [P for P in (E.lift_x(x) for x in sorted(xs)) if P is not None]


def smooth_fb(E, size: int):
    """Points whose x is B-smooth as an integer, B chosen so that about `size` points qualify."""
    p = E.p
    spf = spf_table(p)
    lpf = [0, 1] + [max(factor(n, spf)) for n in range(2, p)]
    order = sorted(range(1, p), key=lambda n: lpf[n])
    pts, B = [], None
    for n in order:
        P = E.lift_x(n)
        if P is not None:
            pts.append(P)
            B = lpf[n]
            if len(pts) >= size:
                break
    return pts, B


def run(bits: int = 18, seeds=range(0, 6), ell: int = 9, trials: int = 40, log=print) -> list[dict]:
    rows = []
    for seed in seeds:
        E, N, G = random_prime_order_curve(bits, Rng(f"informative/{bits}/{seed}"))
        logs = log_table(E, G, N)
        rng = np.random.default_rng(seed)
        fbs = {}
        fbs["interval"] = factor_base(E, ell)
        n = len(fbs["interval"])
        fbs["subgroup"] = subgroup_fb(E, n)
        fbs["smooth"], B = smooth_fb(E, n)
        for name, fb in fbs.items():
            if fb is None or len(fb) < 8:
                log(f"{bits}b seed {seed} {name:9s}: no factor base of a usable size on this curve, skipped")
                continue
            ks = signed([logs[P] for P in fb], N)
            e, r = energy(ks, N)
            m = len(ks)
            # random symmetric sets of the same size
            rand = []
            for _ in range(trials):
                half = rng.choice(np.arange(1, (N + 1) // 2), size=m // 2, replace=False)
                rand.append(energy(signed(list(half), N), N)[0])
            # positive control: progression of the same size
            prog = signed(list(range(1, m // 2 + 1)), N)
            e_prog = energy(prog, N)[0]
            row = {"bits": bits, "seed": seed, "N": N, "factor_base": name, "points": len(fb), "signed_size": m,
                   "energy": e, "random_mean": float(np.mean(rand)), "random_sd": float(np.std(rand, ddof=1)),
                   "ratio": e / float(np.mean(rand)), "z": (e - float(np.mean(rand))) / (float(np.std(rand, ddof=1)) or float("nan")),
                   "progression_energy": e_prog, "progression_ratio": e_prog / float(np.mean(rand)),
                   "max_representations": int(r.max()), "random_expected_max_repr_note": "see report",
                   "smooth_bound_B": B if name == "smooth" else None}
            rows.append(row)
            log(f"{bits}b seed {seed} {name:9s} n={m:4d}: E={e:.3e} random {row['random_mean']:.3e} "
                f"ratio {row['ratio']:.4f} (z {row['z']:+.2f}); progression ratio {row['progression_ratio']:.1f}; "
                f"max r(s) {r.max()}")
    with open("results/energy.json", "w") as f:
        json.dump(rows, f, indent=1)
    return rows


if __name__ == "__main__":
    run()
