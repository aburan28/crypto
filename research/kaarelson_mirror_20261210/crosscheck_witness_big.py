#!/usr/bin/env python3
"""Iteration 41 cross-check: native engine_witness_big (Rust bignum mod p +
Spec.witness) vs Python, on (1) library ops (MUL, exact DIV, MOD, INV) on
random values and (2) the witness on valid decompositions and dx=0 cases.

Test-vector format (consumed by engine_witness_big):
  LIB <op> <p_hex> <a_hex> <b_hex> <expected_hex>   (op in MUL, DIV, MOD, INV)
  WITNESS <p_hex> <a_hex> <b_hex> <m> <d> <Rx_hex> <Ry_hex>
          <x0_hex> <y0_hex> ... <NONE | name=hex ...>

Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
"""
import random
import subprocess
import sys
from pathlib import Path

NET = Path("/home/adamburan/work/crypto/research/prime_cube_threshold_20261207/"
           "upstream_fast_ecdlp/scripts/network")
sys.path.insert(0, str(NET))
import brute_force as bf  # noqa: E402
import netlib as nl  # noqa: E402

HERE = Path(__file__).parent
rng = random.Random(20261210)  # frozen seed

def h(x):
    """hex of a non-negative int (the SB magnitudes are non-negative)."""
    assert x >= 0
    return format(x, 'x')

def is_probable_prime(n, bases=(2,3,5,7,11,13,17,19,23,29,31,37)):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d = n - 1; r = 0
    while d % 2 == 0: d //= 2; r += 1
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True

def prime34(L):
    try:
        import sympy
        p = rng.getrandbits(L) | (1 << (L - 1)) | 3
        for _ in range(100000):
            p = sympy.nextprime(p)
            if p % 4 == 3 and p.bit_length() == L:
                return p
    except ImportError:
        pass
    while True:
        p = rng.getrandbits(L) | (1 << (L - 1)) | 3
        if p % 4 == 3 and is_probable_prime(p):
            return p

def cdiv(a, b): return -(-a // b)

lines = []

# ---- (1) LIB ops on random values (small p for speed) ----
for _ in range(40):
    L = rng.choice([16, 32, 64])
    p = prime34(L)
    # MUL: random non-negative a, b
    a = rng.randrange(0, 1 << L)
    b = rng.randrange(0, 1 << L)
    lines.append(f"LIB MUL {h(p)} {h(a)} {h(b)} {h(a * b)}")
    # DIV (exact): a = k*p
    k = rng.randrange(0, 1 << L)
    a_div = k * p
    lines.append(f"LIB DIV {h(p)} {h(a_div)} {h(p)} {h(k)}")
    # MOD: random a (non-negative), a % p
    a_mod = rng.randrange(0, 1 << (L + 2))
    lines.append(f"LIB MOD {h(p)} {h(a_mod)} {h(p)} {h(a_mod % p)}")
    # INV: random a in [1, p)
    a_inv = rng.randrange(1, p)
    lines.append(f"LIB INV {h(p)} {h(a_inv)} {h(p)} {h(pow(a_inv, -1, p))}")

# ---- (2) WITNESS on valid decompositions + dx=0 cases ----
# prime-sharing: one prime34 per L, shared across m (the L=16384 prime gen
# dominates; sharing halves it). Mirror sizes L=4096, 16384 added.
for L in (32, 64, 4096, 16384):
    p = prime34(L)
    print(f"  L={L}: prime generated", flush=True)
    for m in (2, 3):
        while True:
            a = rng.randrange(p); b = rng.randrange(p)
            if (4 * a ** 3 + 27 * b ** 2) % p != 0:
                break
        par_d = cdiv(L + 2, 2)  # choose_par picks D=2 for small L; d = cdiv(L+2, D)
        # verify choose_par D
        sp_chk = nl.Spec(p, a, b, m, (0, 0), '')
        par_d = sp_chk.par.d
        B = sp_chk.B
        # valid decomposition: m points with distinct x, R = sum
        for attempt in range(20):
            tup = []
            while len(tup) < m:
                x = rng.randrange(B)
                r = (x ** 3 + a * x + b) % p
                y = pow(r, (p + 1) // 4, p)
                if y * y % p == r and all(x != t[0] for t in tup):
                    tup.append((x, y))
            if len(tup) < m:
                continue
            S = None
            for P in tup:
                S = bf.add(S, P, p, a)
            if S is None:
                continue
            # partial-sum distinct-x check
            ok = True
            S = tup[0]
            for kk in range(1, m):
                if S is None or S[0] == tup[kk][0]:
                    ok = False; break
                S = bf.add(S, tup[kk], p, a)
            if not ok or S is None:
                continue
            sp = nl.Spec(p, a, b, m, S, '')
            w = sp.witness(tuple(tup))
            if w is None:
                continue
            # dump: tuple + reference witness (sorted by key, hex)
            wtok = " ".join(f"{k}={h(v)}" for k, v in sorted(w.items()))
            tup_tok = " ".join(h(x) + " " + h(y) for x, y in tup)
            lines.append(f"WITNESS {h(p)} {h(a)} {h(b)} {m} {par_d} {h(S[0])} {h(S[1])} {tup_tok} {wtok}")
            break
        # dx=0 case: two points sharing the same x (the two square roots) ->
        # dx = (bx-ax) % p == 0 at the first chain step -> witness None
        x0 = rng.randrange(B)
        r0 = (x0 ** 3 + a * x0 + b) % p
        y0 = pow(r0, (p + 1) // 4, p)
        if y0 * y0 % p == r0 and y0 != 0:
            tup0 = [(x0, y0), (x0, (p - y0) % p)]  # same x, opposite y
            while len(tup0) < m:
                x = rng.randrange(B)
                if x == x0: continue
                r = (x ** 3 + a * x + b) % p
                y = pow(r, (p + 1) // 4, p)
                if y * y % p == r:
                    tup0.append((x, y))
            if len(tup0) == m:
                sp = nl.Spec(p, a, b, m, (0, 0), '')
                w = sp.witness(tuple(tup0))
                assert w is None, "dx=0 case should give None"
                tup_tok = " ".join(h(x) + " " + h(y) for x, y in tup0)
                lines.append(f"WITNESS {h(p)} {h(a)} {h(b)} {m} {par_d} 0 0 {tup_tok} NONE")

vf = HERE / "witness_big_testvectors.txt"
vf.write_text("\n".join(lines) + "\n")
n_lib = sum(1 for l in lines if l.startswith("LIB"))
n_wit = sum(1 for l in lines if l.startswith("WITNESS"))
print(f"wrote {len(lines)} test vectors ({n_lib} LIB, {n_wit} WITNESS)")

out = subprocess.run([str(HERE / "engine_witness_big"), str(vf)],
                     capture_output=True, text=True)
print(out.stdout.strip())
if out.returncode != 0:
    print(out.stderr.strip()[:3000])
    sys.exit(1)
print("CROSS-CHECK: native bignum mod-p library + witness match Python")
