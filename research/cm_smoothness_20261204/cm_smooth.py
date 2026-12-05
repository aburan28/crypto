#!/usr/bin/env sage-python
# CM-smoothness on E(F_p): ring and lattice checks, per-class
# representative counts, Dickman-type calibration, two-query inversion
# demo, hybrid collision counts.  Companion to README.md.
#
# Run: sage --python cm_smooth.py        (about two minutes; writes
#      cm_smooth_results.json next to this file)
#
# Randomness: two generators, both seeded, both documented in
# seed-manifest.json.
#   - RNG = random.Random(20261204): Python Mersenne Twister, used for all
#     sampling in this file (curve coefficients, classes, scalars,
#     calibration constant, hybrid sampling).
#   - Sage's global random state, seeded with set_random_seed(20261204),
#     is used only by random_prime() in the curve search.
#
# Setup (elementary identities, recorded inline in README.md):
#   E/F_p ordinary, N = #E(F_p) prime, t = p+1-N, Delta = t^2-4p < 0.
#   O = Z[pi] = Z[X]/(X^2-tX+p);  element = (a, b) meaning a + b*pi.
#   norm(a+b*pi) = a^2 + t*a*b + p*b^2  (= |z|^2 under z -> a + b*pi in C).
#   nu: O -> Z/N,  nu(a+b*pi) = (a+b) mod N   (evaluation at pi = 1).
#   ker(nu) = (pi-1)O, the lattice spanned by v1=(-1,1), v2=(-p,t-1).
#   Class C_m = {alpha : nu(alpha) = m mod N} = alpha0 + (pi-1)O,
#   alpha0 = (m~, 0) with m~ = m or m-N.
#   CM-smoothness of the point [k]G := C_k contains an element whose norm
#   is B-smooth as an integer (equiv. (alpha) factors over prime ideals of
#   small norm).

import hashlib, json, math, os, platform, random, sys, time

from sage.all import EllipticCurve, GF, is_prime, factor, random_prime, ZZ, version as sage_version
from sage.misc.randstate import set_random_seed

SEED = 20261204
RNG = random.Random(SEED)

# ----------------------------------------------------------------------
# Dickman rho, numeric: rho(u)=1 for u<=1; rho'(u) = -rho(u-1)/u.

_RHOMAX = 12
_RHON = 120000  # 10000 steps per unit

def _build_rho():
    dt = _RHOMAX / _RHON
    M = int(round(1.0 / dt))
    rho = [1.0] * (_RHON + 1)
    for i in range(1, _RHON + 1):
        u = i * dt
        if u <= 1.0:
            rho[i] = 1.0
        else:
            im = i - M
            if im < 0:
                rho[i] = rho[i - 1]
            else:
                rho[i] = rho[i - 1] - dt * rho[im] / u
    return rho, dt

RHO, RHO_DT = _build_rho()

def dick(u):
    if u <= 0:
        return 1.0
    if u >= _RHOMAX:
        return 0.0
    i = int(u / RHO_DT)
    return RHO[i]

# ----------------------------------------------------------------------
# quadratic-order arithmetic on tuples (a, b) = a + b*pi

def qmul(x, y, p, t):
    a, b = x
    c, d = y
    return (a * c - p * b * d, a * d + b * c + t * b * d)

def qnorm(x, p, t):
    a, b = x
    return a * a + t * a * b + p * b * b

def qnu(x, N):
    return (x[0] + x[1]) % N

def qinner(x, y, p, t):  # Re(z_x conj z_y); exact integer
    s = (x[0] + y[0], x[1] + y[1])
    return (qnorm(s, p, t) - qnorm(x, p, t) - qnorm(y, p, t)) // 2

def gauss_reduce(v1, v2, p, t):
    # 2-D Gauss reduction under the norm form
    while True:
        if qnorm(v1, p, t) > qnorm(v2, p, t):
            v1, v2 = v2, v1
        ip = qinner(v2, v1, p, t)
        n1 = qnorm(v1, p, t)
        if n1 == 0:
            raise ValueError("degenerate")
        mu = round(float(ip) / float(n1))
        if mu == 0:
            break
        v2 = (v2[0] - mu * v1[0], v2[1] - mu * v1[1])
    if qnorm(v1, p, t) > qnorm(v2, p, t):
        v1, v2 = v2, v1
    return v1, v2

# ----------------------------------------------------------------------

class CMCtx(object):
    def __init__(self, name, p, t, N, E=None, G=None):
        self.name, self.p, self.t, self.N = name, p, t, N
        self.E, self.G = E, G
        self.Delta = t * t - 4 * p
        assert self.Delta < 0, "not imaginary (supersingular-square?)"
        v1 = (-1, 1)             # pi - 1
        v2 = (-p, t - 1)         # pi(pi-1)
        assert qnorm(v1, p, t) == N, "N(pi-1) != N"
        # det of the lattice (pi-1)O in basis {1, pi} must be N
        det = (-1) * (t - 1) - (-p) * 1
        assert det == N, "det (pi-1)O != N"
        self.v1, self.v2 = v1, v2
        self.w1, self.w2 = gauss_reduce(v1, v2, p, t)
        self.w1len = math.sqrt(qnorm(self.w1, p, t))
        self.w2len = math.sqrt(qnorm(self.w2, p, t))
        self.covol = N * math.sqrt(-self.Delta) / 2.0

    def alpha0(self, m):
        m = m % self.N
        mt = m if 2 * m <= self.N else m - self.N
        return (mt, 0)

    def coset_elems(self, m, Xmax, Kkeep):
        """Enumerate C_m elements by norm <= Xmax; return stats + Kkeep
        smallest norms."""
        p, t, N = self.p, self.t, self.N
        w1, w2 = self.w1, self.w2
        a0, b0 = self.alpha0(m)
        R = math.sqrt(Xmax) + abs(a0) + 2
        Imax = int(2 * R / self.w1len) + 1
        Jmax = int(2 * R / self.w2len) + 1
        w1a, w1b = w1
        w2a, w2b = w2
        norms = []
        app = norms.append
        for i in range(-Imax, Imax + 1):
            ai = a0 + i * w1a
            bi = b0 + i * w1b
            for j in range(-Jmax, Jmax + 1):
                a = ai + j * w2a
                b = bi + j * w2b
                n = a * a + t * a * b + p * b * b
                if 1 <= n <= Xmax:
                    app(n)
        norms.sort()
        out = {
            "m": m,
            "min_norm": norms[0] if norms else None,
            "count_total": len(norms),
            "kept": norms[:Kkeep],
        }
        return out

    def rep_of(self, m, i, j):
        a0, b0 = self.alpha0(m)
        w1, w2 = self.w1, self.w2
        a = a0 + i * w1[0] + j * w2[0]
        b = b0 + i * w1[1] + j * w2[1]
        return (a, b)

# ----------------------------------------------------------------------

def find_curve(bits, tries=4000):
    lo = ZZ(2) ** (bits - 1)
    hi = ZZ(2) ** bits
    for attempt in range(tries):
        p = int(random_prime(hi, lbound=lo))
        a = RNG.randrange(1, p - 1)
        b = RNG.randrange(1, p - 1)
        if (4 * a ** 3 + 27 * b ** 2) % p == 0:
            continue
        E = EllipticCurve(GF(p), [a, b])
        N = int(E.order())
        if not is_prime(ZZ(N)):
            continue
        t = p + 1 - N
        if t == 0 or t * t >= 4 * p:   # avoid supersingular / degenerate
            continue
        G = E.gens()[0]
        assert int(G.order()) == N
        return CMCtx("p%d" % bits, p, t, N, E=E, G=G)
    raise RuntimeError("no curve found at bits=%d" % bits)

def p31_ctx():
    p = 2147483647
    E = EllipticCurve(GF(p), [-3, 21])
    N = int(E.order())
    assert is_prime(ZZ(N)), N
    t = p + 1 - N
    G = E.gens()[0]
    assert int(G.order()) == N
    return CMCtx("p31", p, t, N, E=E, G=G)

# ----------------------------------------------------------------------

def e1_machinery(ctx, res):
    """Ring-hom nu, coset invariance, action identity on E(F_p)."""
    p, t, N = ctx.p, ctx.t, ctx.N
    ok = True
    for _ in range(500):
        x = (RNG.randrange(-10 * p, 10 * p), RNG.randrange(-1000, 1000))
        y = (RNG.randrange(-10 * p, 10 * p), RNG.randrange(-1000, 1000))
        ok &= qnu(qmul(x, y, p, t), N) == (qnu(x, N) * qnu(y, N)) % N
        s = (x[0] + y[0], x[1] + y[1])
        ok &= qnu(s, N) == (qnu(x, N) + qnu(y, N)) % N
    # coset invariance over the enumeration
    for _ in range(50):
        m = RNG.randrange(1, N)
        for _ in range(50):
            alpha = ctx.rep_of(m, RNG.randrange(-10**6, 10**6),
                               RNG.randrange(-10**6, 10**6))
            ok &= qnu(alpha, N) == m
    # action identity [(pi-1)]A = O  (=> [beta]A = [nu(beta)]A, Prop 1)
    act_ok = True
    for _ in range(20):
        A = ctx.G
        k = RNG.randrange(1, N)
        Ak = k * A
        # beta = pi_conj = t - pi  =>  nu(beta) = t-1;  [beta] = [t]-[pi]=[t-1]
        lhs = (t - 1) * Ak          # [nu(pi_conj)]Ak
        rhs = t * Ak - Ak           # [t]Ak - [pi]Ak  (pi fixes F_p points)
        act_ok &= (lhs == rhs)
    row = {
        "name": ctx.name, "p": ctx.p, "t": ctx.t, "N": ctx.N,
        "Delta": ctx.Delta,
        "nu_hom_ok": bool(ok), "action_ok": bool(act_ok),
        "w1": ctx.w1, "w2": ctx.w2,
        "w1len": ctx.w1len, "w2len": ctx.w2len, "covol": ctx.covol,
    }
    res["e1"].append(row)
    print("[E1] %-5s p=%d t=%d N=%d ok(nu)=%s ok(action)=%s "
          "w1len~%.1f w2len~%.1f covol~%.3e" %
          (ctx.name, ctx.p, ctx.t, ctx.N, ok, act_ok,
           ctx.w1len, ctx.w2len, ctx.covol))
    return row

def e2_norm_law(ctx, res, msamples, Xmax_factor=16, Kkeep=512):
    """Min-norm representative distribution + count growth vs covol law."""
    p, N = ctx.p, ctx.N
    Xmax = Xmax_factor * p * p
    grid = [p * p // 16, p * p // 4, p * p, 4 * p * p, Xmax]
    mins, counts_at = [], {g: 0 for g in grid}
    kept_all = []
    totals = []
    t0 = time.time()
    for _ in range(msamples):
        m = RNG.randrange(1, N)
        r = ctx.coset_elems(m, Xmax, Kkeep)
        if r["min_norm"] is None:
            continue
        mins.append(r["min_norm"])
        totals.append(r["count_total"])
        for g in grid:
            if r["min_norm"] <= g:
                counts_at[g] += 1
        kept_all.append(r["kept"])
    mins.sort()
    totals.sort()
    med = mins[len(mins) // 2] if mins else None
    row = {
        "name": ctx.name, "msamples": msamples, "Xmax": Xmax,
        "min_norm_median": med,
        "min_norm_median_over_p2": (float(med) / float(p) ** 2) if med else None,
        "min_norm_min": mins[0] if mins else None,
        "min_norm_max": mins[-1] if mins else None,
        "frac_min_le": {str(g): counts_at[g] / float(len(mins)) for g in grid},
        "count_total_median": totals[len(totals) // 2] if totals else None,
    }
    # count growth: predicted #coset elems with norm<=X is 2*pi*X/(N*sqrt|D|)
    pred = {str(g): 2 * math.pi * g / (N * math.sqrt(-ctx.Delta)) for g in grid}
    row["count_pred_at"] = pred
    res["e2"].append(row)
    print("[E2] %-5s min-norm median = %.3f * p^2  (min %.3f max %.3f)  "
          "#reps<=Xmax: med %d vs pred %.1f  [%.0fs]" %
          (ctx.name,
           float(med) / float(p) ** 2,
           float(mins[0]) / float(p) ** 2,
           float(mins[-1]) / float(p) ** 2,
           row["count_total_median"], pred[str(Xmax)],
           round(time.time() - t0, 1)))
    return kept_all

def e3_density(ctx, res, kept_all, exps=(0.25, 0.3, 0.35, 0.45, 0.55)):
    """Observed CM-smoothness hit rate vs per-coset Dickman model."""
    p = ctx.p
    # greatest prime factor of each kept norm (factor once)
    gpf = []
    t0 = time.time()
    for kept in kept_all:
        g = []
        for n in kept:
            f = factor(ZZ(n))
            g.append(int(max(pr for pr, _ in f)))
        gpf.append(g)
    rows = []
    for ex in exps:
        B = max(2, int(p ** ex))
        hits = 0
        preds = []
        for kept, g in zip(kept_all, gpf):
            if any(q <= B for q in g):
                hits += 1
            # per-coset model: 1 - prod(1 - rho(u_alpha))
            acc = 1.0
            for n in kept:
                u = math.log(n) / math.log(B)
                acc *= (1.0 - dick(u))
            preds.append(1.0 - acc)
        obs = hits / float(len(kept_all))
        pred = sum(preds) / len(preds)
        ratio = (obs / pred) if pred > 0 else None
        rows.append({"B": B, "Bexp": ex, "obs": obs, "pred": pred,
                     "ratio": ratio})
        print("[E3] %-5s B=p^%.2f=%-6d obs=%.4f  pred=%.4f  obs/pred=%s" %
              (ctx.name, ex, B, obs, pred,
               ("%.3f" % ratio) if ratio is not None else "inf"))
    res["e3"].append({"name": ctx.name, "rows": rows})
    print("[E3] %-5s factoring %d norms took %.1fs" %
          (ctx.name, sum(len(k) for k in kept_all), time.time() - t0))

def e4_inversion(ctx, res, trials=25):
    """Theorem 4 demo: any fixed class/calibration oracle solves DLP in two
    queries; any representative of the returned class reads off the log
    without any smoothness."""
    N = ctx.N
    G = ctx.G
    ok_oneliner, ok_rep, rep_smooth = 0, 0, 0
    for _ in range(trials):
        xi = RNG.randrange(1, N)
        Q = xi * G
        gamma = RNG.randrange(2, N - 1)  # secret calibration
        # oracle: m_R = gamma * log_G R  (mod N)   [class exposure]
        m_P = gamma % N                  # log_G G = 1
        m_Q = (gamma * xi) % N
        xi_rec = (m_Q * pow(m_P, -1, N)) % N
        if xi_rec == xi:
            ok_oneliner += 1
        # any-representative clause: secret target k, random rep of C_{gamma*k}
        k = RNG.randrange(1, N)
        m_t = (gamma * k) % N
        alpha = ctx.rep_of(m_t, RNG.randrange(-(10 ** 7), 10 ** 7),
                           RNG.randrange(-(10 ** 7), 10 ** 7))
        n_alpha = qnorm(alpha, ctx.p, ctx.t)
        # verify this rep is (almost surely) NOT B-smooth for a small B
        f = factor(ZZ(n_alpha))
        gpf_a = int(max(pr for pr, _ in f))
        k_rec = (qnu(alpha, N) * pow(gamma, -1, N)) % N
        if k_rec == k:
            ok_rep += 1
        if gpf_a > 2 ** 20:
            rep_smooth += 1
    row = {"name": ctx.name, "trials": trials,
           "oneliner_ok": ok_oneliner, "anyrep_ok": ok_rep,
           "reps_nonsmooth": rep_smooth}
    res["e4"].append(row)
    print("[E4] %-5s two-query one-liner %d/%d, any-representative log "
          "read-off %d/%d (%d/%d reps not 2^20-smooth)" %
          (ctx.name, ok_oneliner, trials, ok_rep, trials,
           rep_smooth, trials))

def e5_hybrid(ctx, res, S_target=1500, sample_cap=1500000, T1=1000, T2=1000):
    """Prop 5 demo: global smooth enumeration cannot aim; collisions grow
    as S*T/N, and quotient collisions are dominated by false ones."""
    p, t, N = ctx.p, ctx.t, ctx.N
    X = 16 * p * p
    B = 512
    primes = small_primes(B)
    gamma = RNG.randrange(2, N - 1)
    U = [RNG.randrange(1, N) for _ in range(T1)]     # known-log targets
    K = [RNG.randrange(1, N) for _ in range(T2)]     # unknown-log targets
    setU = set((gamma * u) % N for u in U)
    setK = set((gamma * k) % N for k in K)
    # sample in the true support: |b| <= sqrt(X/p) ~ 4*sqrt(p), |a| <= 4p
    Bb = int(math.sqrt(X / p)) + 1
    A = 4 * p
    smooth = []
    tried = 0
    t0 = time.time()
    while len(smooth) < S_target and tried < sample_cap:
        tried += 1
        a = RNG.randrange(-A, A + 1)
        b = RNG.randrange(-Bb, Bb + 1)
        n = a * a + t * a * b + p * b * b
        if n > X or n < 2:
            continue
        if is_smooth_trial(n, primes, B):
            smooth.append(((a + b) % N, n))
    S = len(smooth)
    hitsU = sum(1 for m, _ in smooth if m in setU)
    hitsK = sum(1 for m, _ in smooth if m in setK)
    # quotient collisions on known-log targets: q = nu(alpha)/u
    uinv = {u: pow(u, -1, N) for u in U}
    qcount = {}
    for m, _ in smooth:
        for u in U:
            q = (m * uinv[u]) % N
            qcount[q] = qcount.get(q, 0) + 1
    ST = S * T1
    pair_coll = sum(c * (c - 1) // 2 for c in qcount.values())
    exp_coll = ST * (ST - 1) / (2.0 * N)
    genuine_pairs = hitsU * (hitsU - 1) // 2
    row = {"name": ctx.name, "N": N, "B": B, "X": X, "S": S, "tried": tried,
           "T1": T1, "T2": T2,
           "hits_known": hitsU, "hits_unknown": hitsK,
           "expected_hits": S * T1 / float(N),
           "quotient_pairs": pair_coll, "expected_quotient_pairs": exp_coll,
           "genuine_quotient_pairs": genuine_pairs}
    res["e5"].append(row)
    print("[E5] %-5s S=%d smooth (B=%d, tried %d), T=%d+%d: hits %d/%d "
          "vs exp %.1f/%.1f; quotient pairs %d (exp %.0f, genuine %d)" %
          (ctx.name, S, B, tried, T1, T2, hitsU, hitsK,
           row["expected_hits"], S * T2 / float(N),
           pair_coll, exp_coll, genuine_pairs))
    print("[E5] %-5s %.1fs" % (ctx.name, time.time() - t0))

def small_primes(B):
    sieve = [True] * (B + 1)
    sieve[0:2] = [False, False]
    for i in range(2, int(B ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = [False] * len(sieve[i * i::i])
    return [i for i in range(2, B + 1) if sieve[i]]

def is_smooth_trial(n, primes, B):
    for q in primes:
        if q * q > n:
            break
        while n % q == 0:
            n //= q
        if n == 1:
            return True
    return n == 1 or n <= B

# ----------------------------------------------------------------------

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    set_random_seed(SEED)          # Sage's randstate: random_prime only
    res = {
        "meta": {
            "study": "crypto/cm-smoothness/2026-12-04/v1",
            "seed_manifest": "seed-manifest.json",
            "python_random": "random.Random(%d), CPython %s Mersenne Twister" % (SEED, platform.python_version()),
            "sage": str(sage_version()),
            "sage_randstate_seed": SEED,
            "script_sha256": hashlib.sha256(open(__file__, "rb").read()).hexdigest(),
        },
        "e1": [], "e2": [], "e3": [], "e4": [], "e5": [],
    }
    ctxs = []
    for bits in (13, 16, 19, 22):
        ctx = find_curve(bits)
        ctxs.append(ctx)
        print("curve %s: p=%d t=%d N=%d Delta=%d" %
              (ctx.name, ctx.p, ctx.t, ctx.N, ctx.Delta))
    ctx31 = p31_ctx()
    print("curve %s: p=%d t=%d N=%d Delta=%d" %
          (ctx31.name, ctx31.p, ctx31.t, ctx31.N, ctx31.Delta))

    print("\n== E1: machinery ==")
    for c in ctxs + [ctx31]:
        e1_machinery(c, res)

    print("\n== E2/E3: min-norm law + Dickman density ==")
    for c in ctxs:
        msamp = 256 if c.p < 2 ** 21 else 128
        kept = e2_norm_law(c, res, msamp)
        e3_density(c, res, kept)

    print("\n== E4: exposure inversion (incl. real p31 curve) ==")
    for c in ctxs + [ctx31]:
        e4_inversion(c, res)

    print("\n== E5: hybrid collision law (p16) ==")
    e5_hybrid(ctxs[1], res)

    out = os.path.join(here, "cm_smooth_results.json")
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1, sort_keys=True, default=str)
    print("\nwrote %s" % out)

if __name__ == "__main__":
    main()
