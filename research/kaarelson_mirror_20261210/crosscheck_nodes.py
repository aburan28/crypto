#!/usr/bin/env python3
"""Iteration 32 cross-check: native Rust node_count vs the reference
netlib.topology node count (the mirror's "gates held"), at the mirror sizes.

For each (L, m, D): reference len(nodes) via check_network.build(L, m, D)
versus node_count.rs output. Also checks the ell = ceil(L/m) approximation
against the reference sp.ell. Any mismatch is reported (the Rust counter is
the native extraction; the reference is the fidelity anchor).

Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
"""
import subprocess
import sys
from pathlib import Path

NET = Path("/home/adamburan/work/crypto/research/prime_cube_threshold_20261207/"
           "upstream_fast_ecdlp/scripts/network")
sys.path.insert(0, str(NET))
import check_network as cn  # noqa: E402

HERE = Path(__file__).parent
out = subprocess.run([str(HERE / "node_count"), ], capture_output=True,
                     text=True, check=True).stdout
rust = {}
for line in out.splitlines():
    L, m, D, n = line.split()
    rust[(int(L), int(m), int(D))] = int(n)

mismatches = 0
checked = 0
for L in (64, 256, 1024, 4096, 16384):
    for m in (2, 3):
        for D in (2, 4, 8, 16, 32, 64, 128, 256):
            if D > L + 2:
                continue
            sp, nodes, edges = cn.build(L, m, D)
            ref = len(nodes)
            got = rust.get((L, m, D))
            checked += 1
            ell_ok = sp.ell == -(-L // m)  # ceil(L/m)
            if got != ref or not ell_ok:
                mismatches += 1
                print(f"MISMATCH L={L} m={m} D={D}: ref={ref} rust={got} "
                      f"ell_ref={sp.ell} ell_ceil={-(-L // m)}")
print(f"checked {checked} (L,m,D) cells: {mismatches} mismatches")
sys.exit(1 if mismatches else 0)
