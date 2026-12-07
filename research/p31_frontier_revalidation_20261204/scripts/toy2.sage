"""
Toy end-to-end run of the Akshima et al. (2026) index-calculus algorithm for
prime-field ECDLP, with hashed factor bases, general m, integer kernel and
extraction.  The decomposition oracle is a direct m-sum search at toy size;
the paper's subexponential oracle (Boolean tensor contraction) is discussed
in REPORT.md.

Usage:
  sage toy2.sage run <p> <m> <seed> [trials]
  sage toy2.sage coverage <p> <m> <samples> <seed>
"""
import json
import random
import sys
from math import gcd

from sage.all import EllipticCurve, GF, ZZ, QQ, matrix

TRIALS = 200


def enc(P):
    if P.is_zero():
        return 0
    return (int(P[0]) << 1) | (int(P[1]) & 1)


def pick_curve(p, a=-3):
    for b in range(1, 500):
        if (4 * a ** 3 + 27 * b ** 2) % p == 0:
            continue
        E = EllipticCurve(GF(p), [a, b])
        N = E.order()
        if N.is_prime():
            return E, int(N), b
    return None


def seed_bases(E, pts, n, m, L0, rng, h):
    tau = -(-h * L0 // n)
    bases, params = [], []
    for _ in range(m):
        alpha = rng.randrange(1, h)
        beta = rng.randrange(0, h)
        F = [A for A in pts if (alpha * enc(A) + beta) % h < tau]
        bases.append(F)
        params.append((alpha, beta))
    return bases, params, tau


def sum_dict(bases, E, limit=2_000_000):
    """dict: point -> tuple of summands for the first k bases."""
    d = {E(0): ()}
    for F in bases:
        nd = {}
        for Q, tup in d.items():
            for A in F:
                R = Q + A
                if R not in nd:
                    nd[R] = tup + (A,)
        d = nd
        if len(d) > limit:
            raise RuntimeError("sum table too large")
    return d


def decompose(R, bases, E, table):
    for A in bases[-1]:
        rest = R - A
        if rest in table:
            return table[rest] + (A,)
    return None


def small_group(p, n, m):
    # Theorem 2: if L0 > n, exhaustive search is used.
    return max(int(round(n ** (1.0 / m))), 10 * m) > n


def run(p, m, seed, max_trials=TRIALS):
    rng = random.Random(seed)
    got = pick_curve(p)
    if got is None:
        raise SystemExit("no prime-order curve for p=%d" % p)
    E, n, b = got
    P = E.random_point()
    if P.is_zero() or P.order() != n:
        raise SystemExit("bad generator")
    xi = rng.randrange(1, n)
    Q = xi * P
    ell = (p - 1).bit_length()
    h = next(q for q in range(1 << ell, 1 << (ell + 1))
             if ZZ(q).is_prime())
    L0 = max(int(round(n ** (1.0 / m))), 10 * m)
    out = {"p": p, "b": b, "n": n, "m": m, "L0": L0, "xi": xi, "h": h,
           "small_group": L0 > n}
    if L0 > n:
        for j in range(n):
            if j * P == Q:
                out.update({"x": j, "ok": True, "mode": "exhaustive"})
                return True, out
        return False, out
    pts = [A for A in E if not A.is_zero()] or [E(0)]
    pts = list(E)
    trials = 0
    total_attempts = 0
    while trials < max_trials:
        trials += 1
        bases, params, tau = seed_bases(E, pts, n, m, L0, rng, h)
        Ls = [len(F) for F in bases]
        table = sum_dict(bases[:-1], E)
        K = 10 * m * max(Ls) + 1
        B = 20 * K
        rels, attempts = [], 0
        while len(rels) < K and attempts < B:
            attempts += 1
            u = rng.randrange(n)
            v = rng.randrange(n)
            R = u * P + v * Q
            dec = decompose(R, bases, E, table)
            if dec is not None:
                rels.append((u, v, dec))
        total_attempts += attempts
        if len(rels) < K:
            continue
        cols, idx = [], {}
        for u, v, dec in rels:
            for slot, A in enumerate(dec):
                key = (slot, enc(A))
                if key not in idx:
                    idx[key] = len(cols)
                    cols.append(key)
        if len(cols) >= len(rels):
            continue
        M = matrix(ZZ, len(rels), len(cols))
        for k, (u, v, dec) in enumerate(rels):
            for slot, A in enumerate(dec):
                M[k, idx[(slot, enc(A))]] = 1
        ker = M.change_ring(QQ).left_kernel()
        if ker.dimension() == 0:
            continue
        lamq = ker.basis()[0]
        den = 1
        for z in lamq:
            den = den * z.denominator() // gcd(den, z.denominator())
        lam = [int(z * den) for z in lamq]
        g = 0
        for z in lam:
            g = gcd(g, abs(z))
        if g:
            lam = [z // g for z in lam]
        U = sum(lam[k] * rels[k][0] for k in range(len(rels)))
        V = sum(lam[k] * rels[k][1] for k in range(len(rels)))
        if gcd(V % n, n) != 1:
            continue
        x = (-U * pow(V, -1, n)) % n
        ok = (x * P == Q)
        out.update({"trials": trials, "attempts": attempts,
                    "total_attempts": total_attempts, "K": K,
                    "cols": len(cols), "L": Ls, "tau": tau, "x": x,
                    "ok": ok, "mode": "index-calculus"})
        return ok, out
    out.update({"ok": False, "mode": "index-calculus", "trials": trials})
    return False, out


def coverage(p, m, samples, seed):
    """Monte Carlo of Lemma 10: Pr[decomposition exists] per seed."""
    rng = random.Random(seed)
    got = pick_curve(p)
    E, n, b = got
    pts = list(E)
    ell = (p - 1).bit_length()
    h = next(q for q in range(1 << ell, 1 << (ell + 1)) if ZZ(q).is_prime())
    L0 = max(int(round(n ** (1.0 / m))), 10 * m)
    hits = 0
    total = 0
    for _ in range(samples):
        bases, params, tau = seed_bases(E, pts, n, m, L0, rng, h)
        table = sum_dict(bases[:-1], E)
        R = E.random_point()
        total += 1
        if decompose(R, bases, E, table) is not None:
            hits += 1
    return {"p": p, "m": m, "samples": total, "hits": hits,
            "rate": hits / total, "L0": L0, "lower_bound": 0.4}


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "run":
        p, m, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
        mt = int(sys.argv[5]) if len(sys.argv) > 5 else TRIALS
        ok, out = run(p, m, seed, mt)
        print(json.dumps(out, default=int))
        print("SUCCESS" if ok else "FAIL")
    else:
        p, m, samples, seed = (int(sys.argv[2]), int(sys.argv[3]),
                               int(sys.argv[4]), int(sys.argv[5]))
        print(json.dumps(coverage(p, m, samples, seed), default=float))
