#!/usr/bin/env python3
"""Doubling quotient of factor-base families (lead L4).

Theorem 2 and Theorem 5 of the note both rest on the factor base being
"nearly Sidon": kappa(V) = |V+V| / C(|V|+1, 2) close to 1. That is a measured
hypothesis, so this script measures it across the factor-base families the
repository actually uses, plus two controls:

- `x_interval`  — 1 <= x <= B (the standard prime-field base);
- `x_ap`        — x = a0 + i*q (an arithmetic progression in x);
- `x_mu`        — x in mu_d, a multiplicative subgroup of order d;
- `x_dickson`   — x = D_5(t), a Dickson polynomial image;
- `x_random`    — B random x (the null);
- `log_interval`— the points [i]G for 1 <= i <= B (defined in the *exponent*).

The last row is the positive control: it is built from the discrete logs, so it
must show Freiman structure. If it does, the instrument works; if every
constructible family is Sidon-like, Theorem 5's hypothesis holds for exactly
the bases an attacker can build.

Usage: python3 doubling.py     (one instance, a few seconds)
Writes doubling_results.json.
"""

from __future__ import annotations

import hashlib
import json
import random
from pathlib import Path

import screen as base


def divisor_near(p: int, target: int, slack: int = 30):
    """Largest divisor of p-1 not exceeding target + slack."""
    n = p - 1
    best = None
    for d in range(2, target + slack + 1):
        if n % d == 0:
            best = d
    return best


def dickson(n: int, t: int, a: int = 1):
    """Dickson polynomial D_n(t, a) by recurrence: D_0=2, D_1=t."""
    if n == 0:
        return 2
    d0, d1 = 2, t
    for _ in range(n - 1):
        d0, d1 = d1, (t * d1 - a * d0)
    return d1


def points_from_xs(E, xs, both_signs=True):
    V = []
    for x in xs:
        P = E.lift_x(x % E.p)
        if P is None:
            continue
        V.append(P)
        if both_signs and P[1] != 0:
            V.append((P[0], E.p - P[1]))
    return V


def prime_factors(n: int):
    fs = set()
    d = 2
    while d * d <= n:
        while n % d == 0:
            fs.add(d)
            n //= d
        d += 1
    if n > 1:
        fs.add(n)
    return fs


def field_generator(p: int) -> int:
    fs = prime_factors(p - 1)
    g = 2
    while any(pow(g, (p - 1) // r, p) == 1 for r in fs):
        g += 1
    return g


def doubling(E, V):
    seen = set()
    n = len(V)
    for i in range(n):
        for j in range(i, n):
            seen.add(E.add(V[i], V[j]))
    cap = n * (n + 1) // 2
    return len(seen), cap, (len(seen) / cap if cap else float("nan"))


def main() -> int:
    import sys
    p = 100003
    alpha = 1.0 / 3.0
    if "--p" in sys.argv:
        p = int(sys.argv[sys.argv.index("--p") + 1])
    if "--alpha" in sys.argv:
        alpha = float(sys.argv[sys.argv.index("--alpha") + 1])
    name = f"p{p}"
    inst = base.make_instance(p, name)
    E, G, n = inst["curve"], inst["G"], inst["n"]
    B = max(3, round(p ** alpha))
    rnd = random.Random(hashlib.sha256(f"doubling/{name}/{alpha}".encode()).digest())

    a0 = rnd.randrange(1, p)
    q = max(1, p // B)

    xs_interval = list(range(1, B + 1))
    xs_ap = [(a0 + i * q) % p for i in range(B)]
    d = divisor_near(p, B)
    gd = pow(field_generator(p), (p - 1) // d, p)
    assert pow(gd, d, p) == 1 and gd != 1, (gd, d)
    xs_mu = [pow(gd, j, p) for j in range(d)]
    xs_dickson = [dickson(5, t) % p for t in range(1, B + 1)]
    xs_random = [rnd.randrange(1, p) for _ in range(B)]

    families = {
        "x_interval": points_from_xs(E, xs_interval),
        "x_ap": points_from_xs(E, xs_ap),
        "x_mu": points_from_xs(E, xs_mu),
        "x_dickson": points_from_xs(E, xs_dickson),
        "x_random": points_from_xs(E, xs_random),
        "log_interval": [E.mul(i, G) for i in range(1, B + 1)],
    }

    rows = []
    print(f"p={p} n={n} B={B} (mu_d with d={d})")
    print(f"{'family':15s} {'|V|':>4s} {'|V+V|':>7s} {'cap':>6s} {'kappa':>7s}")
    for fam, V in families.items():
        s, cap, kappa = doubling(E, V)
        rows.append({"family": fam, "size": len(V), "sumset": s,
                     "cap": cap, "kappa": kappa})
        print(f"{fam:15s} {len(V):4d} {s:7d} {cap:6d} {kappa:7.3f}")

    out = {
        "protocol": "smoothness-doubling-20261210/v1",
        "instance": {"p": p, "n": n, "a": inst["a"], "b": inst["b"], "B": B,
                     "alpha": alpha, "mu_order": d, "ap_step": q},
        "families": rows,
    }
    suffix = "" if (p == 100003 and abs(alpha - 1/3) < 1e-9) else f"_p{p}_a{alpha:.3f}"
    path = Path(__file__).with_name(f"doubling_results{suffix}.json")
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(f"\nwrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
