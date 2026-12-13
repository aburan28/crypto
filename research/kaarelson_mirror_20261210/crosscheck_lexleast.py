#!/usr/bin/env python3
"""Iteration 51 cross-check: native engine_lexleast (lexLeast prefix walk +
prefix-constrained counting oracle) vs brute-force lexLeast enumeration.

For each (p, a, b, m, R): enumerate ALL generic m-tuples of factor-base points
(B = least B with B^m >= p; x(P_i) < B; partial sums affine and x-different;
full sum = R != O), encode each as the reference string (x big-endian in
Nat.size B bits + sign bit [(p-1)/2 < y]), take the lexicographic minimum
(false < true), and compare with the native walk's string + decomposition.
Also test the no-decomposition case (native: "lexLeast = none").

Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
"""
import subprocess
import sys
from pathlib import Path

NET = Path("/home/adamburan/work/crypto/research/prime_cube_threshold_20261207/"
           "upstream_fast_ecdlp/scripts/network")
sys.path.insert(0, str(NET))
import brute_force as bf  # noqa: E402

LL = Path("/home/adamburan/work/wt-repro-20261209/research/kaarelson_mirror_20261210/engine_lexleast")


def native_ll(p, a, b, m, rx, ry):
    out = subprocess.run([str(LL), str(p), str(a), str(b), str(m), str(rx), str(ry)],
                         capture_output=True, text=True, check=True).stdout
    res = {"out": out}
    for line in out.splitlines():
        if line.startswith("lexLeast string"):
            res["string"] = line.split(":", 1)[1].strip()
        if line.startswith("decomposition:"):
            res["pts"] = line.split(":", 1)[1].strip()
        if line.startswith("verified:"):
            res["verified"] = "sum == R: true" in line and "generic: true" in line
    if "lexLeast = none" in out:
        res["none"] = True
    return res


def ref_lexleast(p, a, b, m, rx, ry):
    """Brute force: all generic m-tuples summing to R; lexLeast encoding."""
    B = 1
    while B ** m < p:
        B += 1
    sizeB = B.bit_length()
    pts = [P for P in bf.curve_points(p, a, b) if P[0] < B]
    R = (rx, ry)
    # enumerate all m-tuples (m small), filter generic + sum == R
    def rec(k, S, chosen):
        if k == m:
            if S is not None and S == R:
                yield list(chosen)
            return
        for P in pts:
            if k > 0:
                # partial sum S (after k points) must be affine and x != x(P)
                if S is None or S[0] == P[0]:
                    continue
            S2 = bf.add(S, P, p, a) if k > 0 else P
            if k + 1 == m and S2 is None:
                continue  # full sum O: non-generic (R != O required)
            chosen.append(P)
            yield from rec(k + 1, S2, chosen)
            chosen.pop()
    strings = []
    for tup in rec(0, None, []):
        bits = []
        for (x, y) in tup:
            xv = x
            for j in range(sizeB - 1, -1, -1):
                bits.append(str((xv >> j) & 1))
            bits.append("1" if (p - 1) // 2 < y else "0")
        strings.append(("".join(bits), tuple(tup)))
    if not strings:
        return None, None, B, sizeB
    best = min(strings, key=lambda t: t[0])
    return best[0], best[1], B, sizeB


def decodes(pts_str, p, a, b, sizeB):
    # parse the native pts repr back to points for comparison
    import re
    pairs = re.findall(r"x: (\d+), y: (\d+)", pts_str)
    return [(int(x), int(y)) for x, y in pairs]


cases = []
# p=13 m=2: the four decomposable R + one non-decomposable on-curve R
for R in [(9, 3), (11, 11), (11, 2), (9, 10)]:
    cases.append((13, 2, 3, 2, R[0], R[1]))
# find a non-decomposable on-curve R at p=13 m=2
allpts = bf.curve_points(13, 2, 3)
decomp_rs = {(9, 3), (11, 11), (11, 2), (9, 10)}
for R in allpts:
    if R not in decomp_rs:
        cases.append((13, 2, 3, 2, R[0], R[1]))
        break
# p=13 m=3 (tiny box f=2)
cases.append((13, 2, 3, 3, 9, 3))
# p=37 m=2: (18,8) + others; p=37 m=3
cases.append((37, 2, 5, 2, 18, 8))
for R in bf.curve_points(37, 2, 5)[:6]:
    cases.append((37, 2, 5, 2, R[0], R[1]))
cases.append((37, 2, 5, 3, 18, 8))
# p=101 m=2/3: use actual curve points
pts101 = bf.curve_points(101, 3, 7)
for R in pts101[:5]:
    cases.append((101, 3, 7, 2, R[0], R[1]))
cases.append((101, 3, 7, 3, pts101[0][0], pts101[0][1]))

ok = True
n_cases = 0
for (p, a, b, m, rx, ry) in cases:
    p = bf.next_prime(p)
    nat = native_ll(p, a, b, m, rx, ry)
    lex, tup, B, sizeB = ref_lexleast(p, a, b, m, rx, ry)
    n_cases += 1
    if lex is None:
        match = nat.get("none", False)
        status = "OK (none)" if match else "MISMATCH (expected none)"
    else:
        nat_pts = decodes(nat.get("pts", ""), p, a, b, sizeB) if "pts" in nat else []
        match = (nat.get("string") == lex and nat_pts == list(tup)
                 and nat.get("verified", False))
        status = "OK" if match else f"MISMATCH native={nat.get('string')}/{nat_pts} ref={lex}/{tup}"
    ok &= match
    print(f"p={p} a={a} b={b} m={m} R=({rx},{ry}): {status}")
print(f"\n{n_cases} cases, {'ALL OK' if ok else 'FAILURES PRESENT'}")
sys.exit(0 if ok else 1)
