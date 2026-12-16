#!/usr/bin/env python3
"""Iteration 50 cross-check: native coverage_gen (generic decomposition
coverage over dilations, level DP) vs an independent brute-force enumeration
of all generic m-tuples, for small (p, A, B, m, X).

Genericity (paper Theorem 3 proof + reference brute_force): the m-tuple
(P_1..P_m) of box points is generic iff for each i in {2..m} the partial sum
S_{i-1} is affine (not O) and x(S_{i-1}) != x(P_i); the final sum S_m = O is
non-generic (rg(R) vanishes at R = O, so G_u excludes O).

Box_w = {P affine : (w * x(P)) mod p in [1, X]}, w over all squares.
Coverage = |G_u| / n averaged over all dilations; compared to the native
coverage_gen mean (3 decimals).

Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
"""
import subprocess
import sys
from pathlib import Path

NET = Path("/home/adamburan/work/crypto/research/prime_cube_threshold_20261207/"
           "upstream_fast_ecdlp/scripts/network")
sys.path.insert(0, str(NET))
import brute_force as bf  # noqa: E402

GEN = Path("/home/adamburan/work/wt-repro-20261209/research/kaarelson_mirror_20261210/coverage_gen")


def native_gen_mean(p, a, b, m, X):
    out = subprocess.run([str(GEN), str(p), str(a), str(b), str(m), str(X)],
                         capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        if "GENERIC cov mean=" in line:
            return float(line.split("GENERIC cov mean=")[1].split()[0])
    raise ValueError(out)


def ref_gen_mean(p, a, b, m, X):
    p = bf.next_prime(p)
    pts = bf.curve_points(p, a, b)
    n = len(pts) + 1
    squares = sorted({(u * u) % p for u in range(1, p)})
    covs = []
    for w in squares:
        box = [P for P in pts if 1 <= (w * P[0]) % p <= X]
        G = set()
        if m == 2:
            for b1 in box:
                for b2 in box:
                    if b1[0] == b2[0]:
                        continue  # x(S_1) = x(P_2): non-generic
                    R = bf.add(b1, b2, p, a)
                    if R is None:
                        continue  # S_2 = O: non-generic
                    G.add(R)
        elif m == 3:
            for b1 in box:
                for b2 in box:
                    if b1[0] == b2[0]:
                        continue
                    s2 = bf.add(b1, b2, p, a)
                    if s2 is None:
                        continue  # S_2 = O: non-generic
                    for b3 in box:
                        if s2[0] == b3[0]:
                            continue  # x(S_2) = x(P_3): non-generic
                        R = bf.add(s2, b3, p, a)
                        if R is None:
                            continue  # S_3 = O: non-generic
                        G.add(R)
        else:
            raise ValueError("m > 3 not supported in this oracle")
        covs.append(len(G) / n)
    return sum(covs) / len(covs)


cases = [(13, 2, 3, 2, 4), (13, 2, 3, 3, 3), (101, 3, 7, 2, 10),
         (101, 3, 7, 3, 4), (37, 2, 5, 2, 6), (37, 2, 5, 3, 3)]
ok = True
for (p, a, b, m, X) in cases:
    nat = native_gen_mean(p, a, b, m, X)
    ref = ref_gen_mean(p, a, b, m, X)
    match = abs(nat - ref) < 5e-4
    ok &= match
    print(f"p={bf.next_prime(p)} a={a} b={b} m={m} X={X}: native={nat:.3f} "
          f"brute={ref:.3f} {'OK' if match else 'MISMATCH'}")
print("ALL OK" if ok else "FAILURES PRESENT")
sys.exit(0 if ok else 1)
