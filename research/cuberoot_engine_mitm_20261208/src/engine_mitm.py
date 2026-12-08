"""Balanced 3+3 meet-in-the-middle decomposition engine for the m=6 lane.

Two engines are implemented against the same factor base and the same
residuals (paired inputs):

  * ``mitm``        -- table of all 3-sums (|V|^3/6 entries); a residual is
                       answered by scanning 3-sums until R - s3 is in the
                       table.  Expected per-residual scans are compared with
                       the cube-root envelope B^2 = 9 p^{1/3}.
  * ``baby_giant``  -- the lane's earlier candidate (DECODER_BG.md): table
                       of all 2-sums (|V|^2 entries) and a scan of 4-sums.

Cost unit: one call to the lane's affine ``add`` (one field inversion
inside it).  Table probes and stored entries are counted separately.

Provenance: arithmetic is the lane's own ``curve.py``, copied verbatim to
``lane_curve.py`` at commit 62fd5bf3e7fb612f15685d363b75004b946ae204
(sha256 3e92094e609a7afcb54d8f3d9c1a7d10b0a2a3470698505c078fc5650fe1c8e1).
"""

from __future__ import annotations

import hashlib
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from lane_curve import Counter, CurveFp, add, neg, point_eq, QRsqrt  # noqa: E402

STUDY = "cuberoot-engine-mitm-20261208"


def ec_add(curve, P, Q, cnt):
    """One curve addition, counted exactly once.

    The lane's ``add`` bumps ``cnt.add`` only when an operand is the
    identity (the callers in ``solver.py`` do their own counting), so we
    normalise here: every call costs exactly one ``add`` and keeps the
    field-multiplication count that ``add`` records internally.
    """
    before = cnt.add
    R = add(curve, P, Q, cnt)
    cnt.add = before + 1
    return R


# ---------------------------------------------------------------- instances


def stream_seed(study, instance, phase, index):
    """Stable stream identity: first 8 bytes of sha256(study|instance|phase|index)."""
    key = f"{study}|{instance}|{phase}|{index}".encode()
    return int.from_bytes(hashlib.sha256(key).digest()[:8], "big")


_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64."""
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for q in small:
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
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


def previous_prime(n):
    q = n - 1
    while not is_prime(q):
        q -= 1
    return q


def curve_order_bounds(p):
    """Hasse interval for a curve over F_p (informational only)."""
    s = int((4 * p) ** 0.5)
    return p + 1 - s, p + 1 + s


def generate_instance(k, study=STUDY):
    """Deterministic curve + factor base for one bit size k (protocol.json)."""
    p = previous_prime(1 << k)
    rnd = random.Random(stream_seed(study, k, "curve", 0))
    while True:
        a = 1 + rnd.randrange(p - 1)
        b = 1 + rnd.randrange(p - 1)
        if (4 * a * a * a + 27 * b * b) % p != 0:
            break
    start = rnd.randrange(p)
    gen = None
    for step in range(4096):
        x = (start + step) % p
        y = QRsqrt(p, (x * x * x + a * x + b) % p)
        if y is not None:
            gen = (x, y)
            break
    if gen is None:
        raise RuntimeError("no base point found in 4096 candidate x values")
    curve = CurveFp(p, a, b, None, gen)
    B = max(2, 3 * int(round(p ** (1.0 / 6.0))) + 3)
    V = factor_base(curve, B)
    return curve, B, V


def factor_base(curve, B):
    """Points with 0 <= x < B, both signs of y (lane factor-base convention)."""
    V = []
    p = curve.p
    for x in range(B):
        rhs = (x * x * x + curve.a * x + curve.b) % p
        y = QRsqrt(p, rhs)
        if y is None:
            continue
        V.append((x, y))
        if y % p != 0:
            V.append((x, (-y) % p))
    return V


def planted_residual(curve, study, k, r, V):
    """Sum of six factor-base points drawn with replacement (target stream)."""
    rnd = random.Random(stream_seed(study, k, "target", r))
    idx = [rnd.randrange(len(V)) for _ in range(6)]
    cnt = Counter()
    R = None
    for i in idx:
        R = V[i] if R is None else ec_add(curve, R, V[i], cnt)
    return R, idx, cnt.add


# --------------------------------------------------------------- engines


class EngineResult(dict):
    """Plain dict subclass so JSON serialisation needs no adapter."""


def mitm_build(curve, V, cnt):
    """Table of all 3-sums; returns (table, pair_sums, entries)."""
    n = len(V)
    pair = [[None] * n for _ in range(n)]
    for i in range(n):
        vi = V[i]
        for j in range(i, n):
            pair[i][j] = ec_add(curve, vi, V[j], cnt)
    table = {}
    entries = 0
    for i in range(n):
        for j in range(i, n):
            pij = pair[i][j]
            if pij is None:
                continue
            for k in range(j, n):
                s = ec_add(curve, pij, V[k], cnt)
                if s is not None and s not in table:
                    table[s] = (i, j, k)
                    entries += 1
    return table, pair, entries


def mitm_query(curve, V, table, R, cnt, max_probes=None):
    """Scan 3-sums in lexicographic order; return (indices, probes) or (None, probes)."""
    n = len(V)
    # A_i = R - V_i  (n adds), B_ij = A_i - V_j  (|V|^2/2 adds), then
    # u = B_ij - V_k is one add per 3-sum probed.
    A = [ec_add(curve, R, neg(curve, V[i]), cnt) if R is not None else None for i in range(n)]
    probes = 0
    for i in range(n):
        ai = A[i]
        if ai is None:
            continue
        for j in range(i, n):
            bij = ec_add(curve, ai, neg(curve, V[j]), cnt)
            if bij is None:
                continue
            for k in range(j, n):
                u = ec_add(curve, bij, neg(curve, V[k]), cnt)
                probes += 1
                hit = table.get(u)
                if hit is not None:
                    return (i, j, k) + hit, probes
                if max_probes is not None and probes >= max_probes:
                    return None, probes
    return None, probes


def bg_build(curve, V, cnt):
    """Table of all 2-sums; returns (table, pair_sums)."""
    n = len(V)
    pair = [[None] * n for _ in range(n)]
    table = {}
    for i in range(n):
        vi = V[i]
        for j in range(i, n):
            s = ec_add(curve, vi, V[j], cnt)
            pair[i][j] = s
            if s is not None:
                table.setdefault(s, (i, j))
    return table, pair


def bg_query(curve, V, table, pair, R, cnt, max_probes=None):
    """Scan 4-sums; return (indices, probes) or (None, probes)."""
    n = len(V)
    probes = 0
    for i in range(n):
        for j in range(i, n):
            pij = pair[i][j]
            if pij is None:
                continue
            for k in range(j, n):
                pk = pair[k]
                for l in range(k, n):
                    s4 = ec_add(curve, pij, pk[l], cnt)
                    if s4 is None:
                        continue
                    u = ec_add(curve, R, neg(curve, s4), cnt) if R is not None else None
                    probes += 1
                    hit = table.get(u)
                    if hit is not None:
                        return (i, j, k, l) + hit, probes
                    if max_probes is not None and probes >= max_probes:
                        return None, probes
    return None, probes


def sum_indices(curve, V, indices):
    """Exact sum of V[i] over ``indices``, with no counter bookkeeping."""
    cnt = Counter()
    R = None
    for i in indices:
        R = V[i] if R is None else ec_add(curve, R, V[i], cnt)
    return R


def verify(curve, V, indices, R):
    """True iff the six returned points sum exactly to R."""
    return len(indices) == 6 and point_eq(sum_indices(curve, V, indices), R)
