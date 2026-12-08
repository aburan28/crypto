#!/usr/bin/env python3
"""Regenerate only L_p2013265921_m10_N12_s1k2_r{0,1} with the unchanged gen_mixed/gen_all seeds (same loop body as gen_mixed.main)."""
import os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_mixed as M
GA = M.GA
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
SB = GA.PrimeSetup(M.P1, curve=GA.P1_CURVE)
m, k = 10, 2
depths = [2] * k + [1] * (m - k)
for idx in range(2):
    rng = random.Random(GA.seed_of("L", M.P1, m, tuple(depths), "random", idx))
    xR, yR = GA.random_target(SB, rng)
    name = f"L_p{M.P1}_m{m}_N{sum(depths)}_s1k{k}_r{idx}"
    meta = M.write(out, name, dict(arm="B", kind="random", ladder=m, stage="s1", k=k, idx=idx, yR=yR), SB, depths, xR)
    print(name, meta["sha256"])
