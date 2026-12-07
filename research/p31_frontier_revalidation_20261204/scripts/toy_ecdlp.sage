"""
Toy end-to-end run of the index-calculus algorithm of Akshima et al. 2026
(hashed factor bases + decomposition search + integer kernel + extraction),
on a small prime-field curve.  This validates the algorithm's skeleton and
the coverage/extraction lemmas; the asymptotic decomposition oracle (BTN
contraction) is replaced here by direct pair search, as appropriate at toy
size.

Usage: sage toy_ecdlp.sage [p] [m] [seed]
"""
import json
import random
import sys
from math import gcd, isqrt

from sage.all import ZZ, QQ, matrix, vector, lcm

P_DEFAULT = 1009
M_DEFAULT = 2
SEED_DEFAULT = 1


# ---------------------------------------------------------------- curve
def is_prime(n):
    if n < 2:
        return False
    for q in range(2, isqrt(n) + 1):
        if n % q == 0:
            return False
    return True


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # Tonelli-Shanks
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c = i, b * b % p
        t, r = t * c % p, r * b % p
    return r


class Curve:
    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a, b

    def on(self, P):
        if P is None:
            return True
        x, y = P
        return (y * y - (x * x * x + self.a * x + self.b)) % self.p == 0

    def add(self, P, Q):
        p = self.p
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = (3 * x1 * x1 + self.a) * pow(2 * y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, k, P):
        R, Q = None, P
        while k:
            if k & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q)
            k >>= 1
        return R

    def points(self):
        pts, p = [], self.p
        for x in range(p):
            rhs = (x * x * x + self.a * x + self.b) % p
            y = sqrt_mod(rhs, p)
            if y is None:
                continue
            pts.append((x, y))
            if y != 0:
                pts.append((x, p - y))
        return pts


def find_curve(p, a=-3):
    """Return (b, order, points) with prime order."""
    for b in range(1, 200):
        if (4 * a ** 3 + 27 * b ** 2) % p == 0:      # singular
            continue
        C = Curve(p, a, b)
        pts = C.points()
        n = len(pts) + 1
        if is_prime(n):
            return b, n, pts
    return None


def enc(P, _=None):
    """Integer encoding of a point, in [0,2^l)."""
    if P is None:
        return 0
    x, y = P
    return (x << 1) | (y & 1)


def seed_bases(pts, n, ell, m, L0, rng):
    """Hashed factor bases as in Definition 8."""
    h = None
    for cand in range(1 << ell, 1 << (ell + 1)):
        if is_prime(cand):
            h = cand
            break
    tau = -(-h * L0 // n)          # ceil
    bases, params = [], []
    for _ in range(m):
        alpha = rng.randrange(1, h)
        beta = rng.randrange(0, h)
        F = [A for A in pts if (alpha * enc(A, None) + beta) % h < tau]
        bases.append(F)
        params.append((alpha, beta))
    return bases, params, (h, tau)


def decompose(R, A, B, C, curve):
    """Find a1+a2 = R with a1 in A, a2 in B (m=2)."""
    Bset = set(B)
    for A1 in A:
        rest = curve.add(R, neg(A1, curve.p))
        if rest in Bset:
            return (A1, rest)
    return None


def neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def run(p=P_DEFAULT, m=M_DEFAULT, seed=SEED_DEFAULT, verbose=True):
    rng = random.Random(seed)
    found = find_curve(p)
    if found is None:
        raise SystemExit("no prime-order curve found for p=%d" % p)
    b, n, pts = found
    C = Curve(p, -3, b)
    assert n == len(pts) + 1
    P = pts[0]
    assert C.mul(n, P) is None

    xi = rng.randrange(1, n)
    Q = C.mul(xi, P)
    ell = max(1, (p - 1).bit_length())
    L0 = max(int(round(n ** (1.0 / m))), 10 * m)
    K0 = 10 * m * L0 + 1
    log = {"p": p, "b": b, "n": n, "m": m, "L0": L0, "K0": K0, "xi": xi}

    trials = 0
    total_attempts = 0
    while True:
        trials += 1
        bases, params, (h, tau) = seed_bases(pts, n, ell, m, L0, rng)
        L = [len(F) for F in bases]
        K = 10 * m * max(L) + 1
        rows, rels = [], []
        attempts = 0
        B = 20 * K
        while len(rows) < K and attempts < B:
            attempts += 1
            u = rng.randrange(n)
            v = rng.randrange(n)
            R = C.add(C.mul(u, P), C.mul(v, Q))
            dec = decompose(R, bases[0], bases[1], None, C)
            if dec is None:
                continue
            rels.append((u, v, dec))
            rows.append(dec)
        total_attempts += attempts
        if len(rows) < K:
            if verbose:
                print("trial %d: only %d/%d relations, retry" % (trials, len(rows), K))
            continue
        # column set: (slot, point)
        cols, idx = [], {}
        for k, (u, v, dec) in enumerate(rels):
            for slot, A in enumerate(dec):
                key = (slot, A)
                if key not in idx:
                    idx[key] = len(cols)
                    cols.append(key)
        if len(cols) >= len(rels):
            if verbose:
                print("trial %d: |C|=%d >= K=%d, retry" % (trials, len(cols), len(rels)))
            continue
        M = matrix(ZZ, len(rels), len(cols))
        for k, (u, v, dec) in enumerate(rels):
            for slot, A in enumerate(dec):
                M[k, idx[(slot, A)]] = 1
        ker = M.change_ring(QQ).left_kernel()
        if ker.dimension() == 0:
            continue
        lamq = ker.basis()[0]
        den = 1
        for z in lamq:
            den = lcm(den, z.denominator())
        lam = [int(z * den) for z in lamq]
        g = 0
        for z in lam:
            g = gcd(g, abs(z))
        if g:
            lam = [z // g for z in lam]
        U = sum(lam[k] * rels[k][0] for k in range(len(rels)))
        V = sum(lam[k] * rels[k][1] for k in range(len(rels)))
        if gcd(V % n, n) != 1:
            if verbose:
                print("trial %d: gcd(V,n)!=1, retry" % trials)
            continue
        x = (-U * pow(V, -1, n)) % n
        ok = C.mul(x, P) == Q
        log.update({"trials": trials, "attempts_last": attempts,
                    "total_attempts": total_attempts, "K": K, "cols": len(cols),
                    "L": L, "h": h, "tau": tau, "x": x, "ok": ok})
        if verbose:
            print(json.dumps(log, default=int))
        return ok, log


if __name__ == "__main__":
    p = int(sys.argv[1]) if len(sys.argv) > 1 else P_DEFAULT
    m = int(sys.argv[2]) if len(sys.argv) > 2 else M_DEFAULT
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else SEED_DEFAULT
    ok, _ = run(p, m, seed)
    print("SUCCESS" if ok else "FAIL")
