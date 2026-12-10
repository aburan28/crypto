#!/usr/bin/env python3
"""Iteration 32 cross-check: native Rust node_count vs the reference
netlib.topology node count (the mirror's "gates held"), at the mirror sizes.

For each (L, m, D): reference len(nodes) via check_network.build(L, m, D)
versus node_count.rs output. Also checks the ell = ceil(L/m) approximation
against the reference sp.ell. Any mismatch is reported (the Rust counter is
the native extraction; the reference is the fidelity anchor).

Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
"""
import hashlib
import os
import subprocess
import sys
import tempfile
from pathlib import Path

UPSTREAM_COMMIT = "d1deb5abe008e981206ed58cbd83012b6afc3740"
UPSTREAM_SHA256 = {
    "check_network.py": "1c9d9540326ff4fb849a4ecc88349b99582c2e66a28a1a59c259ce5e91de6a34",
    "netlib.py": "0a9e61641464f7ed3a46ab317c4c13d1432a66da457c66b9d88a86e938e60edd",
    "brute_force.py": "ce44ecc08b7bf918192a560a66d690026b056a5c41c9c49f1836dee614a17067",
}

root_arg = os.environ.get("FAST_ECDLP_ROOT")
if not root_arg:
    raise SystemExit(
        "FAST_ECDLP_ROOT must name a checkout of "
        f"https://github.com/kaarelkaarelson/fast-ecdlp at {UPSTREAM_COMMIT}"
    )
ROOT = Path(root_arg).resolve()
head = subprocess.run(
    ["git", "-C", str(ROOT), "rev-parse", "HEAD"],
    capture_output=True,
    text=True,
    check=True,
).stdout.strip()
if head != UPSTREAM_COMMIT:
    raise SystemExit(f"upstream commit mismatch: expected {UPSTREAM_COMMIT}, got {head}")

NET = ROOT / "scripts" / "network"
for name, expected in UPSTREAM_SHA256.items():
    actual = hashlib.sha256((NET / name).read_bytes()).hexdigest()
    if actual != expected:
        raise SystemExit(f"upstream digest mismatch for {name}: expected {expected}, got {actual}")
sys.path.insert(0, str(NET))
import check_network as cn  # noqa: E402

HERE = Path(__file__).parent
with tempfile.TemporaryDirectory(prefix="kaarelson-node-count-") as tmp:
    binary = Path(tmp) / "node_count"
    subprocess.run(
        [os.environ.get("RUSTC", "rustc"), "-O", "--edition", "2021",
         str(HERE / "node_count.rs"), "-o", str(binary)],
        check=True,
    )
    out = subprocess.run([str(binary)], capture_output=True,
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
