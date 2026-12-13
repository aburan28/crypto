#!/usr/bin/env python3
"""Iteration 39: dump reference witnesses + gadget structure at the mirror
sizes for the native gate-level Sim cross-check (engine_sim_big).

For each (L, m): prime34(L) (random prime p == 3 mod 4, fast sqrt), random
curve coefficients a, b, m points with x < B and distinct x, group-law sum S
(with the partial-sum distinct-x check), Spec(p,a,b,m,S,''), witness, and
sim.accept. Dumps CONFIG / GADGET / VAR / ACCEPT blocks consumed by
engine_sim_big.

The witness values are dumped as exact integers (hex); the native side runs
digits() on them (the DFT path), matching the reference Sim.gadget_accept.

Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
"""
import random
import sys
from pathlib import Path

NET = Path("/home/adamburan/work/crypto/research/prime_cube_threshold_20261207/"
           "upstream_fast_ecdlp/scripts/network")
sys.path.insert(0, str(NET))
import brute_force as bf  # noqa: E402
import netlib as nl  # noqa: E402

HERE = Path(__file__).parent
rng = random.Random(20261210)  # frozen seed

def is_probable_prime(n):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0: return n == p
    d = n - 1; r = 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True

def prime34(L):
    # sympy fast path (nextprime is C-optimized); fallback to the MR path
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

def h(x): return format(x, 'x')

def dump_block(p, a, b, m, S, out):
    sp = nl.Spec(p, a, b, m, S, '')
    par = sp.par
    sim = nl.Sim(sp)
    # a valid witness: pick a tuple of m points summing to S. We don't have the
    # tuple here; instead reconstruct one via the reference's witness on a
    # planted decomposition. For the dump we need SOME witness the reference
    # accepts — generate one by picking m points and setting S := their sum.
    # (The caller passes S already as the tuple sum; here we just need the
    # witness values, which require the tuple. So the caller must pass it.)
    raise SystemExit("use dump_with_tuple")

def dump_with_tuple(p, a, b, m, tup, out):
    """Dump the witness + gadgets + accept for the tuple tup (S = sum)."""
    S = None
    for P in tup:
        S = bf.add(S, P, p, a)
    if S is None:
        return False
    # partial-sum distinct-x check (the reference's ok_t)
    ok_t = True
    S = tup[0]
    for k in range(1, m):
        if S is None or S[0] == tup[k][0]:
            ok_t = False; break
        S = bf.add(S, tup[k], p, a)
    if not ok_t or S is None:
        return False
    sp = nl.Spec(p, a, b, m, S, '')
    par = sp.par
    sim = nl.Sim(sp)
    w = sp.witness(tuple(tup))
    if w is None:
        return False
    good = sim.accept(w)
    # CONFIG
    out.append(f"CONFIG {sp.L} {m} {par.D} {par.M} {par.d} {h(par.Tinv)}")
    # GADGETs
    for g in sp.G:
        bil = " ".join(f"{sg} {u} {v}" for sg, u, v in g.bil)
        lin = " ".join(f"{sg} {v} {h(c)}" for sg, v, c in g.lin)
        out.append(f"GADGET {g.name} {h(g.const)} {len(g.bil)} {bil} {len(g.lin)} {lin}")
    # VARs
    for name in sorted(sp.V):
        nd = sp.V[name]['nd']
        if name in w:
            out.append(f"VAR {name} {nd} {h(w[name])}")
    out.append(f"ACCEPT {str(bool(good)).lower()}")
    out.append("#")
    # perturbation cases: flip one bit of one witness variable -> reject
    import copy
    qvars = [k for k in w if k.startswith('q')]
    if qvars:
        for _ in range(2):
            v = rng.choice(qvars)
            w2 = dict(w)
            bit = rng.randrange(par.d * sp.V[v]['nd'])
            w2[v] ^= (1 << bit)
            if w2[v] == w[v]:
                continue
            acc2 = sim.accept(w2)
            out.append(f"CONFIG {sp.L} {m} {par.D} {par.M} {par.d} {h(par.Tinv)}")
            for g in sp.G:
                bil = " ".join(f"{sg} {u} {v}" for sg, u, v in g.bil)
                lin = " ".join(f"{sg} {v} {h(c)}" for sg, v, c in g.lin)
                out.append(f"GADGET {g.name} {h(g.const)} {len(g.bil)} {bil} {len(g.lin)} {lin}")
            for name in sorted(sp.V):
                nd = sp.V[name]['nd']
                if name in w2:
                    out.append(f"VAR {name} {nd} {h(w2[name])}")
            out.append(f"ACCEPT {str(bool(acc2)).lower()}")
            out.append("#")
    return True

def gen_case(L, m, out):
    p = prime34(L)
    while True:
        a = rng.randrange(p); b = rng.randrange(p)
        if (4 * a ** 3 + 27 * b * b) % p != 0:
            break
    B = nl.Spec(p, a, b, m, (0, 0), '').B
    tup = []
    tries = 0
    while len(tup) < m and tries < 1000:
        tries += 1
        x = rng.randrange(B)
        r = (x ** 3 + a * x + b) % p
        y = pow(r, (p + 1) // 4, p)
        if y * y % p == r and all(x != t[0] for t in tup):
            tup.append((x, y))
    if len(tup) < m:
        return False
    return dump_with_tuple(p, a, b, m, tup, out)

def main():
    # L=64 first (M=72, carry_ok i128 valid); larger sizes named as the next
    # increment (the bignum carry_ok for M >= 126).
    out = []
    n = 0
    for L in (64, 256, 1024, 4096, 16384):
        reps = 3 if L <= 1024 else 1  # prime generation dominates at large L
        for m in (2, 3):
            for rep in range(reps):
                if gen_case(L, m, out):
                    n += 1
                    print(f"  L={L} m={m} rep={rep}: case dumped", flush=True)
                (HERE / "witness_dump.txt").write_text("\n".join(out) + "\n")  # incremental flush
    (HERE / "witness_dump.txt").write_text("\n".join(out) + "\n")
    print(f"wrote {n} witness cases to witness_dump.txt")

if __name__ == "__main__":
    main()
