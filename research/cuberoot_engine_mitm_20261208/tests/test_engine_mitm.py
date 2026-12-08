"""Tests for the balanced 3+3 MITM decomposition engine (m=6 lane).

Run:  python3 -m pytest research/cuberoot_engine_mitm_20261208/tests -q
"""

from __future__ import annotations

import hashlib
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(os.path.dirname(HERE), "src")
sys.path.insert(0, SRC)

from engine_mitm import (  # noqa: E402
    Counter,
    bg_build,
    bg_query,
    factor_base,
    generate_instance,
    mitm_build,
    mitm_query,
    planted_residual,
    stream_seed,
    sum_indices,
    verify,
)
from lane_curve import CurveFp, QRsqrt  # noqa: E402

LANE_CURVE_SHA256 = "3e92094e609a7afcb54d8f3d9c1a7d10b0a2a3470698505c078fc5650fe1c8e1"


def test_lane_curve_copy_is_pinned():
    path = os.path.join(SRC, "lane_curve.py")
    with open(path, "rb") as f:
        digest = hashlib.sha256(f.read()).hexdigest()
    assert digest == LANE_CURVE_SHA256, "vendored lane arithmetic drifted"


def test_stream_seeds_are_stable_and_distinct():
    a = stream_seed("cuberoot-engine-mitm-20261208", 24, "target", 3)
    b = stream_seed("cuberoot-engine-mitm-20261208", 24, "target", 3)
    c = stream_seed("cuberoot-engine-mitm-20261208", 24, "target", 4)
    d = stream_seed("cuberoot-engine-mitm-20261208", 24, "curve", 3)
    assert a == b and a != c and a != d


def test_factor_base_convention():
    curve, B, V = generate_instance(16)
    assert all(0 <= x < B for x, _ in V)
    assert all(curve.is_on_curve(P) for P in V)
    keys = set(V)
    assert len(keys) == len(V)
    # both signs of y are present whenever y != 0
    for x, y in V:
        if y % curve.p != 0:
            assert (x, (-y) % curve.p) in keys


def test_mitm_recovers_and_verifies_planted_residuals():
    curve, _B, V = generate_instance(16)
    cnt = Counter()
    table, _pair, entries = mitm_build(curve, V, cnt)
    assert entries > 0
    for r in range(3):
        R, _planted, _ = planted_residual(curve, "cuberoot-engine-mitm-20261208", 16, r, V)
        qc = Counter()
        idx, probes = mitm_query(curve, V, table, R, qc)
        assert idx is not None and probes > 0
        assert verify(curve, V, idx, R)
        assert sum_indices(curve, V, idx) == R


def test_baby_giant_recovers_and_verifies_planted_residuals():
    curve, _B, V = generate_instance(16)
    cnt = Counter()
    table, pair = bg_build(curve, V, cnt)
    for r in range(2):
        R, _planted, _ = planted_residual(curve, "cuberoot-engine-mitm-20261208", 16, r, V)
        qc = Counter()
        idx, probes = bg_query(curve, V, table, pair, R, qc)
        assert idx is not None and probes > 0
        assert verify(curve, V, idx, R)


def test_negative_control_exhausts_and_returns_none():
    curve, _B, V = generate_instance(16)
    small = V[:5]
    R, _planted, _ = planted_residual(curve, "cuberoot-engine-mitm-20261208", 16, 99, V)
    cnt = Counter()
    table, _pair, _entries = mitm_build(curve, small, cnt)
    qc = Counter()
    idx, probes = mitm_query(curve, small, table, R, qc)
    assert idx is None
    assert probes == math.comb(len(small) + 2, 3)


def test_verify_rejects_wrong_six_tuple():
    curve, _B, V = generate_instance(16)
    R, _planted, _ = planted_residual(curve, "cuberoot-engine-mitm-20261208", 16, 0, V)
    assert not verify(curve, V, (0, 0, 0, 0, 0, 0), R)
    assert not verify(curve, V, (0, 1, 2, 3, 4), R)


def test_build_cost_bounds():
    curve, _B, V = generate_instance(16)
    n = len(V)
    cnt = Counter()
    mitm_build(curve, V, cnt)
    # pair sums are always paid; each non-identity pair triggers (n - j) triple adds
    assert math.comb(n + 1, 2) <= cnt.add <= math.comb(n + 1, 2) + math.comb(n + 2, 3)
    bg = Counter()
    bg_build(curve, V, bg)
    assert bg.add == math.comb(n + 1, 2)


def test_factor_base_matches_a_direct_enumeration():
    p, a, b = 101, 2, 3
    x0 = next(x for x in range(1, 30) if QRsqrt(p, (x**3 + a * x + b) % p) is not None)
    y = QRsqrt(p, (x0**3 + a * x0 + b) % p)
    assert y is not None
    curve = CurveFp(p, a, b, None, (x0, y))
    V = factor_base(curve, 12)
    direct = []
    for x in range(12):
        rhs = (x**3 + a * x + b) % p
        yy = QRsqrt(p, rhs)
        if yy is not None:
            direct.append((x, yy))
            if yy % p:
                direct.append((x, (-yy) % p))
    assert V == direct
