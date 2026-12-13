#!/usr/bin/env python3
"""Iteration 47 cross-check: native engine_count (m=2 counting oracle) vs the
reference brute-force generic count, for ALL curve points at p=37/13/101, m=2.

The native m=2 counting oracle Zc(R) = |{(P0,P1) in F^2 : P0+P1 = R,
x(P0) != x(P1)}| (factor-base enumeration + elliptic group law) must equal the
reference's len(gen[R]) (brute_force.distribution) for every curve point R.

Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
"""
import subprocess
import sys
from pathlib import Path

NET = Path("/home/adamburan/work/crypto/research/prime_cube_threshold_20261207/"
           "upstream_fast_ecdlp/scripts/network")
sys.path.insert(0, str(NET))
import brute_force as bf  # noqa: E402

ENG = Path("/home/adamburan/work/wt-repro-20261209/research/kaarelson_mirror_20261210/engine_count")

def native_zc(p, a, b, m, rx, ry):
    out = subprocess.run([str(ENG), str(p), str(a), str(b), str(m), str(rx), str(ry)],
                         capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        if line.startswith("Zc"):
            return int(line.split("=")[1].split()[0])
    raise ValueError(out)

total = 0; mism = 0
for (p, a, b, m) in [(37, 2, 5, 2), (13, 2, 3, 2), (101, 3, 7, 2)]:
    p = bf.next_prime(p)
    B, F, full, gen = bf.distribution(p, a, b, m)
    pts = bf.curve_points(p, a, b)
    checked = 0
    for R in pts:
        ref = len(gen.get(R, []))
        nat = native_zc(p, a, b, m, R[0], R[1])
        total += 1; checked += 1
        if ref != nat:
            mism += 1
            print(f"  MISMATCH p={p} R={R}: ref={ref} native={nat}")
    print(f"m=2 p={p} a={a} b={b}: checked {checked} curve points")

# General-m validation (iteration 48): m=2/3/4 at p=37/101/251, selected R
# (those with nonzero counts + a few zero-count R).
for (p, a, b) in [(37, 2, 5), (101, 3, 7), (251, 1, 9)]:
    p = bf.next_prime(p)
    for m in (2, 3, 4):
        B, F, full, gen = bf.distribution(p, a, b, m)
        pts = bf.curve_points(p, a, b)
        Rs = [R for R in pts if gen.get(R)] + [R for R in pts if not gen.get(R)][:3]
        checked = 0
        for R in Rs:
            ref = len(gen.get(R, []))
            nat = native_zc(p, a, b, m, R[0], R[1])
            total += 1; checked += 1
            if ref != nat:
                mism += 1
                print(f"  MISMATCH p={p} m={m} R={R}: ref={ref} native={nat}")
        print(f"general-m p={p} m={m}: checked {checked} R (|F|={len(F)})")
print(f"TOTAL: {total} checks (m=2 all curve points + general m=2/3/4 selected R), {mism} mismatches")
sys.exit(1 if mism else 0)
