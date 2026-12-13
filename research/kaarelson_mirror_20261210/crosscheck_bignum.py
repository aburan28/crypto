#!/usr/bin/env python3
"""Iteration 38 cross-check: native bignum_field (Rust) vs Python
arbitrary-precision arithmetic at the mirror-size parameters.

Test vectors (written to bignum_testvectors.txt, consumed by bignum_field):
  ADD/MUL/SUB/NEG/POW on random field elements mod 2^M+1 at each mirror
  parameter set (M in {72, 80, 96, 288, 1056});
  OM: the om table om[e] = 2^{wexp*e} mod M;
  DFT: dft_const on gadget-scale constants (konst = -b + O*p with
  O = 2^{L+1}, up to ~2^{2L});
  DIGITS: digit decomposition of witness-scale values.

Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
"""
import random
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).parent
# (L, D, M) from the reference choose_par at the mirror sizes
CONFIGS = [(64, 2, 72), (256, 8, 80), (1024, 32, 96), (4096, 32, 288),
           (16384, 32, 1056)]

random.seed(20261210)  # frozen seed for the test vectors

def h(x): return format(x, 'x')

lines = []
for (L, D, M) in CONFIGS:
    mod = (1 << M) + 1
    T = 2 * D
    wexp = M // D
    d = -(-(L + 2) // D)  # cdiv(L+2, D)
    # random field elements
    for _ in range(20):
        x = random.randrange(1, mod)
        y = random.randrange(1, mod)
        lines.append(f"ADD {M} {h(x)} {h(y)} {h((x + y) % mod)}")
        lines.append(f"MUL {M} {h(x)} {h(y)} {h((x * y) % mod)}")
        lines.append(f"SUB {M} {h(x)} {h(y)} {h((x - y) % mod)}")
        lines.append(f"NEG {M} {h(x)} {h((-x) % mod)}")
        e = random.randrange(1, 4 * M)
        lines.append(f"POW {M} {h(x)} {e} {h(pow(x, e, mod))}")
    # om table
    for e in range(T):
        lines.append(f"OM {M} {wexp} {T} {e} {h(pow(2, wexp * e, mod))}")
    # dft_const on a gadget-scale constant: konst = -b + O*p with p = 2^L - 3,
    # O = 2^{L+1}, b = 3 (the mirror build prime family)
    p = (1 << L) - 3
    O = 1 << (L + 1)
    b = 3
    konst = -b + O * p
    assert konst > 0
    dg = [(konst >> (d * i)) & ((1 << d) - 1) for i in range(T)]
    om = [pow(2, wexp * e, mod) for e in range(T)]
    exp = [sum(dg[i] * om[(i * k) % T] for i in range(T)) % mod for k in range(T)]
    lines.append(f"DFT {M} {d} {T} {h(konst)} " + " ".join(h(v) for v in exp))
    # digits of a witness-scale value (qc ~ O*p scale)
    qc = (O * p) // 7 + 12345
    nd = -(-qc.bit_length() // d)  # full digit count for the witness-scale value
    chunks = [(qc >> (d * i)) & ((1 << d) - 1) for i in range(nd)]
    lines.append(f"DIGITS {d} {nd} {h(qc)} " + " ".join(h(c) for c in chunks))

vf = HERE / "bignum_testvectors.txt"
vf.write_text("\n".join(lines) + "\n")
print(f"wrote {len(lines)} test vectors to {vf.name}")

out = subprocess.run([str(HERE / "bignum_field"), str(vf)],
                     capture_output=True, text=True)
print(out.stdout.strip())
if out.returncode != 0:
    print(out.stderr.strip()[:2000])
    sys.exit(1)
print("CROSS-CHECK: native bignum_field matches Python at all mirror parameters")
