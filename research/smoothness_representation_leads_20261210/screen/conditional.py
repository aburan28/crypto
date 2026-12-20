#!/usr/bin/env python3
"""Conditional-information screen: does a homomorphic label add anything once a
cheap non-homomorphic label is known?

Theorem 1 of the note says a homomorphic label cannot *decide* smoothness by
itself. The only structural escape is a double exposure: a homomorphic label
`Y` that is uninformative alone but informative *conditional* on a cheap label
`Z`. This script measures

    I(1_smooth ; Y | Z)

with the same instances, factor base, and indicator as `screen.py`, and a null
that permutes `Y` within each `Z` stratum (so P(Y|Z) is preserved and only the
X-Y dependence is broken).

Usage:
    python3 conditional.py                 # p = 100003, 20 pairs, ~2 minutes
    python3 conditional.py --perms 200

Writes `conditional_results.json` next to this file. Deterministic.
"""

from __future__ import annotations

import hashlib
import json
import math
import random
import sys
from pathlib import Path

import screen as base


HOM = ["log_mod_2", "log_mod_3", "log_mod_5", "log_mod_7", "log_interval_16"]
NONHOM = ["x_lowbits_8", "x_interval_32", "char_sample_4", "x_mod_16"]


def conditional_mi(x, y, z, ay, az):
    """Plug-in I(x ; y | z) in bits, x binary, y in [0,ay), z in [0,az)."""
    n = len(x)
    # counts[z][y] -> [c0, c1]
    cells = [[[0, 0] for _ in range(ay)] for _ in range(az)]
    for xi, yi, zi in zip(x, y, z):
        if 0 <= yi < ay and 0 <= zi < az:
            cells[zi][yi][xi] += 1
    # marginals
    cyz = [[sum(c) for c in row] for row in cells]
    cz = [sum(row) for row in cyz]
    cy = [sum(cells[zi][yi][k] for zi in range(az) for k in (0, 1))
          for yi in range(ay)]
    cx = [sum(cells[zi][yi][k] for zi in range(az) for yi in range(ay))
          for k in (0, 1)]
    mi = 0.0
    for zi in range(az):
        for yi in range(ay):
            pz = cz[zi] / n
            py = cy[yi] / n
            pzy = cyz[zi][yi] / n
            if pzy == 0 or pz == 0 or py == 0:
                continue
            for k in (0, 1):
                c = cells[zi][yi][k]
                if c == 0:
                    continue
                px = cx[k] / n
                pxyz = c / n
                mi += pxyz * math.log2((pxyz * pz) / (pzy * (px * pz)))
    return max(mi, 0.0)


def permute_within_strata(y, z, rnd):
    """Shuffle y inside each z stratum."""
    strata = {}
    for i, zi in enumerate(z):
        strata.setdefault(zi, []).append(i)
    out = list(y)
    for idx in strata.values():
        vals = [y[i] for i in idx]
        rnd.shuffle(vals)
        for i, v in zip(idx, vals):
            out[i] = v
    return out


def main() -> int:
    perms = 50
    if "--perms" in sys.argv:
        perms = int(sys.argv[sys.argv.index("--perms") + 1])
    only = None
    if "--only" in sys.argv:
        only = sys.argv[sys.argv.index("--only") + 1].split(":")
    max_sample = 60000
    p = 100003
    if "--p" in sys.argv:
        p = int(sys.argv[sys.argv.index("--p") + 1])
    name = f"p{p}"

    inst = base.make_instance(p, name)
    E, G, n = inst["curve"], inst["G"], inst["n"]
    B = max(3, round(p ** (1.0 / 3.0)))
    F = base.factor_base(E, B)
    S = base.smooth_set(E, F, 3)
    points, index = base.build_log_table(E, G, n)

    sample = [P for P in points if P is not None]
    rnd_sub = random.Random(hashlib.sha256(f"conditional/{name}".encode()).digest())
    if len(sample) > max_sample:
        sample = rnd_sub.sample(sample, max_sample)
    ind = [1 if P in S else 0 for P in sample]
    rows = [base.labels_for(P, index[P], E, p, n) for P in sample]

    rnd = random.Random(4242)
    results = []
    for hn in HOM:
        if only and hn != only[0]:
            continue
        ys = [r[hn] for r in rows]
        ay = max(ys) + 1
        for zn in NONHOM:
            if only and zn != only[1]:
                continue
            zs = [r[zn] for r in rows]
            az = max(zs) + 1
            obs = conditional_mi(ind, ys, zs, ay, az)
            null = []
            for _ in range(perms):
                yp = permute_within_strata(ys, zs, rnd)
                null.append(conditional_mi(ind, yp, zs, ay, az))
            null.sort()
            mean = sum(null) / len(null)
            p99 = null[min(len(null) - 1, int(0.99 * len(null)))]
            results.append({
                "hom": hn, "nonhom": zn, "alpha_y": ay, "alpha_z": az,
                "mi_bits": obs, "null_mean": mean, "null_p99": p99,
                "exceeds": obs > p99,
            })
            print(f"  I(smooth; {hn} | {zn}) = {obs:.5f}  null99 {p99:.5f}"
                  f"  {'KEEP' if obs > p99 else 'null'}")

    out = {
        "protocol": "smoothness-conditional-20261210/v1",
        "instance": {"p": p, "n": n, "a": inst["a"], "b": inst["b"],
                     "B": B, "factor_base_size": len(F),
                     "smooth_set_size": len(S), "sample": len(sample)},
        "perms": perms,
        "results": results,
    }
    suffix = "" if p == 100003 else f"_p{p}"
    if only:
        suffix += f"_only_{only[0]}_{only[1]}_{perms}perms"
    path = Path(__file__).with_name(f"conditional_results{suffix}.json")
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    kept = [r for r in results if r["exceeds"]]
    print(f"\nkept {len(kept)}/{len(results)} pairs; wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
