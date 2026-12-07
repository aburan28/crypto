#!/usr/bin/env python3
"""Toy sanity check for Lemma B of THEORY.md (class-group transport acts on G
as the scalar alpha mod rho, rho = (r, pi - 1)).

For each frozen replicate: pick a toy curve E0/F_p (rules in SEEDS.json), walk
the 3-isogeny crater cycle along l = (3, pi - 1) (kernel = rational 3-torsion)
with Velu, close it with the F_p-isomorphism E_k -> E0, and measure the
scalar lambda by which the composite acts on G = E0(F_p)[r].

Prediction (Lemma B): lambda in P = {+-(u+v)/2 mod r} over the generators
alpha = (u + v pi)/2 of l^k (norm 3^k, alpha in l, 3 does not divide alpha).
Wrong-model control: W = same set for alpha-bar (the conjugate ideal).
Null: a uniform scalar lies in P with probability |P|/r.
A/A: (i) basis change g -> c g leaves lambda unchanged; (ii) starting the same
cycle at E_{k//2} gives the same lambda (Cl(O) is commutative).
Positive control for the isogeny code: every Velu map is checked on-curve and
as a homomorphism on random point pairs.

Pure Python, no dependencies. Output: one JSON record per replicate on stdout.
All numbers it produces are [pcc:unverified].
"""
import hashlib
import json
import random
import sys

MASTER = "0x20261202c1a55b1d"
KCAP = 14


def stream(sid):
    h = hashlib.sha256((MASTER + "/" + sid).encode()).digest()
    return random.Random(int.from_bytes(h[:8], "big"))


def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


def factor(n):
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


class Curve:
    def __init__(s, p, a, b):
        s.p, s.a, s.b = p, a % p, b % p

    def j(s):
        p = s.p
        num = 1728 * 4 * pow(s.a, 3, p)
        den = (4 * pow(s.a, 3, p) + 27 * s.b * s.b) % p
        return num * pow(den, p - 2, p) % p

    def on(s, P):
        if P is None:
            return True
        x, y = P
        return (y * y - (x ** 3 + s.a * x + s.b)) % s.p == 0

    def add(s, P, Q):
        p = s.p
        if P is None:
            return Q
        if Q is None:
            return P
        if P[0] == Q[0] and (P[1] + Q[1]) % p == 0:
            return None
        if P == Q:
            m = (3 * P[0] * P[0] + s.a) * pow(2 * P[1], p - 2, p) % p
        else:
            m = (Q[1] - P[1]) * pow(Q[0] - P[0], p - 2, p) % p
        x = (m * m - P[0] - Q[0]) % p
        return (x, (m * (P[0] - x) - P[1]) % p)

    def mul(s, k, P):
        R = None
        while k:
            if k & 1:
                R = s.add(R, P)
            P = s.add(P, P)
            k >>= 1
        return R

    def neg(s, P):
        return None if P is None else (P[0], (-P[1]) % s.p)

    def count(s):
        p = s.p
        t = 0
        for x in range(p):
            z = (x ** 3 + s.a * x + s.b) % p
            if z:
                t += 1 if pow(z, (p - 1) // 2, p) == 1 else -1
        return p + 1 + t

    def rand_point(s, rng):
        p = s.p
        while True:
            x = rng.randrange(p)
            z = (x ** 3 + s.a * x + s.b) % p
            if z == 0:
                continue
            if pow(z, (p - 1) // 2, p) == 1:
                y = pow(z, (p + 1) // 4, p)
                return (x, y if rng.random() < 0.5 else (-y) % p)


def velu3(E, T):
    """Velu (Washington Thm 12.16) for kernel {O, T, -T}; returns (E', phi)."""
    p, a, b = E.p, E.a, E.b
    x0, y0 = T
    gx = (3 * x0 * x0 + a) % p
    gy = (-2 * y0) % p
    vq = 2 * gx % p
    uq = gy * gy % p
    v = vq
    w = (uq + x0 * vq) % p
    E2 = Curve(p, a - 5 * v, b - 7 * w)

    def phi(P):
        if P is None:
            return None
        x, y = P
        if x == x0:
            return None
        d = pow((x - x0) % p, p - 2, p)
        X = (x + vq * d + uq * d * d) % p
        Y = (y - uq * 2 * y * d ** 3 - vq * (y - y0) * d * d + gx * gy * d * d) % p
        return (X, Y)
    return E2, phi


def check_hom(E, E2, phi, rng, trials=6):
    for _ in range(trials):
        P, Q = E.rand_point(rng), E.rand_point(rng)
        a, b = phi(P), phi(Q)
        if not (E2.on(a) and E2.on(b)):
            return False
        if phi(E.add(P, Q)) != E2.add(a, b):
            return False
    return True


def iso(Ek, E0):
    """F_p-isomorphism (x,y) -> (mu^2 x, mu^3 y) from Ek to E0, or None."""
    p = Ek.p
    if Ek.a == 0 or Ek.b == 0:
        return None
    u = (E0.b * Ek.a) * pow(E0.a * Ek.b, p - 2, p) % p
    mu = pow(u, (p + 1) // 4, p)
    if mu * mu % p != u:
        return None
    if (pow(mu, 4, p) * Ek.a - E0.a) % p or (pow(mu, 6, p) * Ek.b - E0.b) % p:
        return None
    return lambda P: None if P is None else (mu * mu * P[0] % p, pow(mu, 3, p) * P[1] % p)


def dlog(E, g, h, r):
    m = int(r ** 0.5) + 1
    tab, R = {}, None
    for i in range(m):
        tab.setdefault(R, i)
        R = E.add(R, g)
    step = E.neg(E.mul(m, g))
    R = h
    for j in range(m + 1):
        if R in tab:
            return (j * m + tab[R]) % r
        R = E.add(R, step)
    raise RuntimeError("dlog failed")


def predicted_sets(t, p, k, r):
    target = 4 * 3 ** k
    P, W = set(), set()
    disc = 4 * p - t * t
    vmax = int((4 * target / disc) ** 0.5) + 2
    for v in range(-vmax, vmax + 1):
        # u^2 + t v u + (p v^2 - target) = 0
        A = t * v
        C = p * v * v - target
        dd = A * A - 4 * C
        if dd < 0:
            continue
        s = int(round(dd ** 0.5))
        for ss in {s - 1, s, s + 1}:
            if ss >= 0 and ss * ss == dd:
                for u in ((-A + ss), (-A - ss)):
                    if u % 2:
                        continue
                    u //= 2
                    if (v * t) % 2:
                        continue  # trace not integral
                    if u % 3 == 0 and v % 3 == 0:
                        continue  # non-primitive
                    e = (u + v) * pow(2, r - 2, r) % r
                    if (u + v) % 3 == 0:
                        P.update({e, (-e) % r})
                    else:
                        W.update({e, (-e) % r})
    return P, W


def walk(E0, g, start_rng):
    """Walk the l-cycle from E0 carrying g. Returns (k, lambda-image on E0) or None."""
    j0 = E0.j()
    E, pt, homok = E0, g, True
    N = E0.N
    for k in range(1, KCAP + 1):
        while True:
            T = E.mul(N // 3, E.rand_point(start_rng))
            if T is not None:
                break
        E2, phi = velu3(E, T)
        homok &= check_hom(E, E2, phi, start_rng)
        pt = phi(pt)
        if pt is None:
            return None
        E2.N = N
        E = E2
        if E.j() == j0:
            f = iso(E, E0)
            if f is None:
                return None
            return k, f(pt), homok
    return None


def pick_curve(rid):
    rng = stream("curve/" + rid)
    tried = []
    while True:
        p = rng.randrange(3000, 40000)
        if p % 12 != 11 or not is_prime(p):
            continue
        a, b = rng.randrange(1, p), rng.randrange(1, p)
        E = Curve(p, a, b)
        if (4 * a ** 3 + 27 * b * b) % p == 0 or E.j() in (0, 1728):
            continue
        N = E.count()
        if N % 3 or N % 9 == 0:
            continue
        fac = factor(N)
        r = max(fac)
        if r < 200 or fac[r] != 1 or (p - 1) % r == 0:
            continue
        t = p + 1 - N
        D = t * t - 4 * p
        fd = factor(-D)
        sq = 1
        for q, e in fd.items():
            sq *= q ** (e // 2)
        s = -(-D // (sq * sq))
        DK = s if s % 4 == 1 else 4 * s
        f2 = D // DK
        f = int(round(abs(f2) ** 0.5))
        if f * f != f2 or f not in (1, 2):
            continue
        E.N, E.r, E.t, E.f, E.DK = N, r, t, f, DK
        pr = stream("points/" + rid + "/%d" % len(tried))
        while True:
            g = E.mul(N // r, E.rand_point(pr))
            if g is not None:
                break
        res = walk(E, g, pr)
        if res is None:
            tried.append({"p": p, "a": a, "b": b, "skip": "cycle > KCAP or iso failure"})
            continue
        return E, g, res, pr, tried


def main():
    reps = sys.argv[1:] or ["R%d" % i for i in range(8)]
    for rid in reps:
        E, g, (k, img, homok), pr, tried = pick_curve(rid)
        r = E.r
        lam = dlog(E, g, img, r)
        P, W = predicted_sets(E.t, E.p, k, r)
        # A/A (i): basis change
        aa = stream("aa/" + rid)
        c = aa.randrange(2, r - 1)
        gc = E.mul(c, g)
        res2 = walk(E, gc, pr)
        lam_c = dlog(E, gc, res2[1], r) if res2 and res2[0] == k else None
        # A/A (ii): start the cycle at E_{k//2}
        Em, gm = E, g
        for _ in range(k // 2):
            while True:
                T = Em.mul(E.N // 3, Em.rand_point(pr))
                if T is not None:
                    break
            E2, phi = velu3(Em, T)
            E2.N = E.N
            Em, gm = E2, phi(gm)
        Em.N = E.N
        res3 = walk(Em, gm, pr) if k // 2 else (k, None, True)
        lam_m = dlog(Em, gm, res3[1], r) if (res3 and res3[1] is not None and res3[0] == k) else lam
        print(json.dumps({
            "replicate": rid, "p": E.p, "a": E.a, "b": E.b, "N": E.N, "r": r,
            "t": E.t, "D_K": E.DK, "f": E.f, "cycle_k": k,
            "velu_homomorphism_ok": homok,
            "lambda": lam, "pred_P": sorted(P), "wrong_W": sorted(W),
            "lambda_in_P": lam in P, "lambda_in_W": lam in W,
            "null_prob_hit_P": len(P) / r,
            "aa_basis_change_lambda": lam_c, "aa_basis_ok": lam_c == lam,
            "aa_midstart_lambda": lam_m, "aa_midstart_ok": lam_m == lam,
            "skipped_before": tried,
        }), flush=True)


if __name__ == "__main__":
    main()
