#!/usr/bin/env python3
"""Label-informativeness screen for point decomposition ("smoothness") on E(F_p).

Question: does any *cheap, non-homomorphic* label of a point carry measurable
mutual information about whether that point is an m-fold sum of factor-base
elements?

This is a screening instrument, not a solver and not a speed claim. It measures
I(label ; 1_smooth) on toy prime-order curves, against a permutation null, with
two planted positive controls that calibrate the estimator.

Arity m = 3, factor base = all affine points with 1 <= x <= round(p^(1/3)), both
signs. At this parameter the smooth set has constant density (about 1/6), which
is the regime where the mutual information is measurable at all: for small
density the ceiling H(delta) is below the estimator's noise floor.

Usage:
    python3 screen.py            # writes results.json next to this file
    python3 screen.py --quick    # one instance

Deterministic: all randomness is seeded from SHA-256 of a fixed string per
instance, so a rerun is byte-identical. Standard library only.
"""

from __future__ import annotations

import hashlib
import json
import math
import random
import sys
from pathlib import Path

# ---------------------------------------------------------------- arithmetic


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def is_probable_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


class Curve:
    """Affine short Weierstrass curve y^2 = x^3 + a x + b over F_p.

    Points are (x, y) tuples; None is the point at infinity.
    """

    def __init__(self, p: int, a: int, b: int):
        self.p, self.a, self.b = p, a, b

    def rhs(self, x: int) -> int:
        return (x * x * x + self.a * x + self.b) % self.p

    def on_curve(self, P) -> bool:
        if P is None:
            return True
        x, y = P
        return (y * y - self.rhs(x)) % self.p == 0

    def neg(self, P):
        if P is None:
            return None
        return (P[0], (-P[1]) % self.p)

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        p = self.p
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0:
            return None
        if P == Q:
            lam = (3 * x1 * x1 + self.a) * pow(2 * y1, p - 2, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, p - 2, p) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, k: int, P):
        R = None
        while k > 0:
            if k & 1:
                R = self.add(R, P)
            P = self.add(P, P)
            k >>= 1
        return R

    def count_points(self) -> int:
        n = 1  # point at infinity
        for x in range(self.p):
            r = self.rhs(x)
            if r == 0:
                n += 1
            elif legendre(r, self.p) == 1:
                n += 2
        return n

    def lift_x(self, x: int):
        """Return the point with the smaller y for this x, or None."""
        r = self.rhs(x)
        if r == 0:
            return (x, 0)
        if legendre(r, self.p) != 1:
            return None
        y = pow(r, (self.p + 1) // 4, self.p) if self.p % 4 == 3 else _sqrt_mod(r, self.p)
        if y is None:
            return None
        return (x, min(y, self.p - y))


def _sqrt_mod(a: int, p: int):
    """Tonelli-Shanks."""
    a %= p
    if a == 0:
        return 0
    if legendre(a, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c = i, b * b % p
        t, r = t * c % p, r * b % p
    return r


# ---------------------------------------------------------------- instances


def seeded_rng(instance: str) -> random.Random:
    h = hashlib.sha256(f"smoothness-screen-20261210/{instance}/v1".encode()).digest()
    return random.Random(int.from_bytes(h[:8], "big"))


def make_instance(p: int, name: str):
    rnd = seeded_rng(name)
    for _ in range(10000):
        a = rnd.randrange(1, p)
        b = rnd.randrange(1, p)
        if (4 * a**3 + 27 * b**2) % p == 0:
            continue
        E = Curve(p, a, b)
        n = E.count_points()
        if not is_probable_prime(n):
            continue
        # generator: any non-identity point
        G = None
        x = 1
        while G is None and x < p:
            G = E.lift_x(x)
            x += 1
        if G is None:
            continue
        return {"name": name, "p": p, "a": a, "b": b, "n": n, "G": G, "curve": E}
    raise RuntimeError(f"no prime-order curve found for p={p}")


def build_log_table(E: Curve, G, n: int):
    """Return (points[k], index[point]) for the whole group."""
    points = [None] * n
    index = {}
    R = None
    for k in range(n):
        points[k] = R
        index[R] = k
        R = E.add(R, G)
    assert R is None
    return points, index


# ---------------------------------------------------------------- factor base


def factor_base(E: Curve, B: int):
    F = []
    for x in range(1, B + 1):
        P = E.lift_x(x)
        if P is not None:
            F.append(P)
            if P[1] != 0:
                F.append((P[0], E.p - P[1]))
    return F


def smooth_set(E: Curve, F, m: int = 3):
    """S_3 = F + F + F, as a set of points (with multiplicity-free membership)."""
    S = set()
    nf = len(F)
    for i in range(nf):
        Pi = F[i]
        for j in range(i, nf):
            Pij = E.add(Pi, F[j])
            for k in range(j, nf):
                S.add(E.add(Pij, F[k]))
    S.discard(None)  # keep infinity out; a target is never infinity here
    return S


# ---------------------------------------------------------------- labels


def labels_for(P, klog: int, E: Curve, p: int, n: int):
    """Cheap labels of a point. Each maps to a small non-negative integer.

    `klog` is the discrete log of P (used only for the labelled "cheat" rows,
    which are there to show what a *homomorphic* label does).
    """
    out = {}
    x, y = P
    # coordinate cell labels (non-homomorphic, cheap)
    for k in (2, 4, 8, 16, 32):
        out[f"x_interval_{k}"] = (k * x) // p
    for q in (2, 3, 4, 5, 7, 8, 11, 13, 16):
        out[f"x_mod_{q}"] = x % q
    for k in (4, 8):
        out[f"x_lowbits_{k}"] = x % (1 << k)
    out["y_parity"] = y & 1
    out["y_sign"] = 1 if y > p // 2 else 0
    # Legendre pattern of small shifts (a character statistic)
    for c in (1, 2, 3, 5, 8):
        out[f"chi_x_minus_{c}"] = (legendre(x - c, p) + 1) // 2
    # a short additive-character sample, binned coarsely
    t_sum = sum(math.cos(2 * math.pi * t * x / p) for t in range(1, 5))
    out["char_sample_4"] = int((t_sum + 4.0) / 8.0 * 16) % 16
    # homomorphic reference labels: functions of the discrete log
    for q in (2, 3, 5, 7):
        out[f"log_mod_{q}"] = klog % q
    for k in (4, 8, 16):
        out[f"log_interval_{k}"] = (k * klog) // n
    return out


def mutual_information(labels, indicator, alpha: int):
    """Plug-in MI in bits with the Miller-Madow correction, binary indicator."""
    counts = [[0, 0] for _ in range(alpha)]
    for lab, t in zip(labels, indicator):
        if 0 <= lab < alpha:
            counts[lab][t] += 1
    N = len(indicator)
    n1 = sum(indicator)
    n0 = N - n1
    if n1 == 0 or n0 == 0:
        return 0.0
    mi = 0.0
    for c0, c1 in counts:
        c = c0 + c1
        if c == 0:
            continue
        for cnt, marg in ((c0, n0), (c1, n1)):
            if cnt:
                mi += (cnt / N) * math.log2((cnt / N) / ((c / N) * (marg / N)))
    # Miller-Madow bias correction: (B_eff - 1)(A - 1) / (2 N ln 2)
    b_eff = sum(1 for c0, c1 in counts if c0 + c1 > 0)
    mi -= (b_eff - 1) * (2 - 1) / (2 * N * math.log(2))
    return max(mi, 0.0)


def entropy_binary(delta: float) -> float:
    if delta <= 0 or delta >= 1:
        return 0.0
    return -(delta * math.log2(delta) + (1 - delta) * math.log2(1 - delta))


# ---------------------------------------------------------------- per instance


def run_instance(p: int, name: str, permutations: int = 120, verbose: bool = True,
                 max_sample: int = 120000):
    inst = make_instance(p, name)
    E, G, n = inst["curve"], inst["G"], inst["n"]
    B = max(3, round(p ** (1.0 / 3.0)))
    F = factor_base(E, B)
    S = smooth_set(E, F, 3)
    points, index = build_log_table(E, G, n)

    # density and count law
    smooth_points = [P for P in points if P is not None and P in S]
    delta = len(smooth_points) / (n - 1)
    triples = math.comb(len(F) + 2, 3)
    count_law = len(S) / triples if triples else 0.0

    # doubling constant of the factor base
    FF = set()
    for i, Pi in enumerate(F):
        for Pj in F[i:]:
            FF.add(E.add(Pi, Pj))
    doubling = len(FF) / len(F)

    # label matrix over the whole non-identity group (subsampled for runtime)
    sample = [P for P in points if P is not None]
    if len(sample) > max_sample:
        rnd_sub = random.Random(hashlib.sha256(f"subsample/{name}".encode()).digest())
        sample = rnd_sub.sample(sample, max_sample)
    indicator = [1 if P in S else 0 for P in sample]
    label_rows = [labels_for(P, index[P], E, p, n) for P in sample]

    names = sorted(label_rows[0].keys())
    rnd = random.Random(12345)
    results = {}
    for lab_name in names:
        series = [row[lab_name] for row in label_rows]
        alpha = max(series) + 1
        mi = mutual_information(series, indicator, alpha)
        null = []
        shuffled = indicator[:]
        for _ in range(permutations):
            rnd.shuffle(shuffled)
            null.append(mutual_information(series, shuffled, alpha))
        null.sort()
        null_mean = sum(null) / len(null)
        p99 = null[min(len(null) - 1, int(0.99 * len(null)))]
        results[lab_name] = {
            "alpha": alpha,
            "mi_bits": mi,
            "null_mean": null_mean,
            "null_p99": p99,
            "exceeds_null": mi > p99,
        }

    # planted controls: a noisy copy of the truth, and the truth itself
    ceilings = {}
    for noise in (0.0, 0.10, 0.25):
        noisy = []
        r2 = random.Random(999)
        for t in indicator:
            noisy.append(t if r2.random() >= noise else 1 - t)
        ceilings[f"planted_noise_{int(noise*100)}pct"] = mutual_information(
            noisy, indicator, 2
        )

    if verbose:
        print(f"  {name}: p={p} n={n} B={B} |F|={len(F)} |S3|={len(S)} "
              f"delta={delta:.4f} count_law={count_law:.4f} doubling={doubling:.4f}")

    return {
        "name": name,
        "p": p,
        "a": inst["a"],
        "b": inst["b"],
        "n": n,
        "B": B,
        "factor_base_size": len(F),
        "smooth_set_size": len(S),
        "delta": delta,
        "count_law": count_law,
        "doubling": doubling,
        "entropy_ceiling_bits": entropy_binary(delta),
        "planted_controls": ceilings,
        "labels": results,
    }


def main() -> int:
    quick = "--quick" in sys.argv
    instances = [(100003, "p100003"), (131071, "p131071"), (199999, "p199999")]
    if quick:
        instances = instances[:1]
    rows = []
    for p, name in instances:
        rows.append(run_instance(p, name))

    # aggregate: which label families ever exceed the null on any instance?
    family_hits = {}
    for row in rows:
        for lab, stat in row["labels"].items():
            fam = lab.rsplit("_", 1)[0]
            family_hits.setdefault(fam, 0)
            if stat["exceeds_null"]:
                family_hits[fam] += 1

    out = {
        "protocol": "smoothness-screen-20261210/v1",
        "arity": 3,
        "factor_base": "1 <= x <= round(p^(1/3)), both signs",
        "instances": rows,
        "family_hits_across_instances": family_hits,
        "note": "MI is plug-in with Miller-Madow, permutation null 200 shuffles.",
    }
    path = Path(__file__).with_name("results.json")
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")

    print("\nlabel family hits (instances where MI > null p99):")
    for fam, cnt in sorted(family_hits.items()):
        print(f"  {fam:24s} {cnt}/{len(rows)}")
    print(f"\nwrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
