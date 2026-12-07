"""F1: additive-hash z-test on mu_6-orbit labels X=x^3, Y=y^2 of j=0 curves y^2=x^3+b.
Development check on a shared host. Every number [pcc:unverified]."""
import hashlib, math, random, sys, time, json
import numpy as np

T0 = time.process_time()
NPAIRS = 300_000
SEEDS_K = (0, 1)
MS = (2, 4, 16, 64)
ZCUT = 4.0


def seed64(k, cell):
    return int.from_bytes(hashlib.sha256(f"fp_ic_p25:F1:{k}:{cell}".encode()).digest()[:8], "big")


def is_prime(n):
    if n < 2: return False
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True


def mk(p):
    def add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0: return None
            l = 3 * x1 * x1 * pow(2 * y1, p - 2, p) % p
        else:
            l = (y2 - y1) * pow(x2 - x1, p - 2, p) % p
        x3 = (l * l - x1 - x2) % p
        return (x3, (l * (x1 - x3) - y1) % p)
    def mul(k, P):
        R = None
        while k:
            if k & 1: R = add(R, P)
            P = add(P, P); k >>= 1
        return R
    return add, mul


def sqrt_mod(n, p):  # p = 1 mod 3 may be 1 mod 4: use Tonelli-Shanks via sympy-free routine
    n %= p
    if pow(n, (p - 1) // 2, p) != 1: return None
    if p % 4 == 3: return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2 * t2 % p; i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, bb * bb % p, t * bb * bb % p, r * bb % p
    return r


def rand_point(p, b, rng):
    while True:
        x = rng.randrange(p); y = sqrt_mod(x ** 3 + b, p)
        if y is not None and y != 0: return (x, y)


def order_bsgs(p, b, rng):
    """Order candidates via BSGS in the Hasse interval on random points; returns N if unique."""
    add, mul = mk(p)
    lo, hi = p + 1 - 2 * math.isqrt(p) - 2, p + 1 + 2 * math.isqrt(p) + 2
    cands = set(range(lo, hi + 1))
    m = math.isqrt(hi - lo) + 1
    for _ in range(8):
        P = rand_point(p, b, rng)
        base = mul(lo, P)              # lo*P ; want j in [0, hi-lo] with (lo+j)P = O
        baby = {}
        R = None
        for i in range(m):
            baby.setdefault(R, i); R = add(R, P)   # R = i*P ; None = infinity
        mP = R
        neg = lambda Q: None if Q is None else (Q[0], (-Q[1]) % p)
        good = set()
        G = base
        for g in range(m + 1):
            # lo + g*m + i with  base + g*m*P - ... : need (lo+g*m+i)P=O  <=>  G + iP = O <=> G = -iP
            key = neg(G)
            if key in baby:
                good.add(lo + g * m + baby[key])
            G = add(G, mP)
        # also i=0 multiples collide handled by dict; enumerate all matching i for infinity
        cands &= good
        if len(cands) == 1: break
    return cands


def find_curve(p, rng):
    for b in range(1, 200):
        c = order_bsgs(p, b, rng)
        if len(c) == 1:
            N = next(iter(c))
            if is_prime(N) and N != p: return b, N
    return None


def enumerate_group(p, b, N, rng):
    add, mul = mk(p)
    G = rand_point(p, b, rng)
    xs = np.zeros(N, dtype=np.int64); ys = np.zeros(N, dtype=np.int64)
    P = None
    for k in range(1, N):
        P = add(P, G)
        assert P is not None
        xs[k], ys[k] = P
    assert add(P, G) is None, "order mismatch"
    return G, xs, ys, add


def z_of(c2, dof): return (c2 - dof) / math.sqrt(2 * dof)


def hist_chi(vals, k):
    cnt = np.bincount(vals, minlength=k).astype(np.float64)
    e = cnt.sum() / k
    c2 = float(((cnt - e) ** 2 / e).sum())
    return c2, z_of(c2, k - 1)


def hashes(L, p, M, fam):
    """L: integer labels in [0,p). fam 'mod' = L mod M, 'top' = floor(M*L/p)."""
    return (L % M) if fam == "mod" else (M * L) // p


def additive_stat(hs, ht, hu, M):
    d = (hu - hs - ht) % M
    return hist_chi(d, M)


def additive_stat2(hxs, hys, hxt, hyt, hxu, hyu, M):
    d = ((hxu - hxs - hxt) % M) * M + ((hyu - hys - hyt) % M)
    return hist_chi(d, M * M)


def contingency(hs, ht, hu, M):
    """chi2 of independence of hu from (hs,ht), standardized z."""
    tab = np.bincount((hs * M + ht) * M + hu, minlength=M ** 3).reshape(M * M, M).astype(np.float64)
    rs, cs, n = tab.sum(1, keepdims=True), tab.sum(0, keepdims=True), tab.sum()
    e = rs * cs / n
    mask = e > 0
    c2 = float(((tab - e) ** 2 / np.where(mask, e, 1))[mask].sum())
    dof = (M * M - 1) * (M - 1)
    return c2, z_of(c2, dof)


def run_labels(name, LX, LY, s, t, u, p, rows, tag):
    """All cells for one labelling (arrays indexed by point index)."""
    for fam in ("mod", "top"):
        for M in MS:
            hx = hashes(LX, p, M, fam); hy = hashes(LY, p, M, fam)
            c2, z = additive_stat(hx[s], hx[t], hx[u], M); rows.append((tag, "X", fam, M, "add", c2, z))
            c2, z = additive_stat(hy[s], hy[t], hy[u], M); rows.append((tag, "Y", fam, M, "add", c2, z))
            c2, z = additive_stat2(hx[s], hy[s], hx[t], hy[t], hx[u], hy[u], M)
            rows.append((tag, "XY", fam, M, "add", c2, z))
            if M <= 16:
                c2, z = contingency(hx[s], hx[t], hx[u], M); rows.append((tag, "X", fam, M, "cont", c2, z))
                c2, z = contingency(hy[s], hy[t], hy[u], M); rows.append((tag, "Y", fam, M, "cont", c2, z))


def main():
    out = []
    summary = {}
    for bits in (17, 20):
        p = (1 << bits) + 1
        crng = random.Random(seed64(0, f"p{bits}:curve"))
        t1 = time.process_time()
        while True:
            while not (p % 3 == 1 and is_prime(p)): p += 1
            fc = find_curve(p, crng)
            if fc: break
            print(f"p={p}: no prime-order b among b<200, skipping", flush=True); p += 1
        b, N = fc
        G, xs, ys, add = enumerate_group(p, b, N, crng)
        X = (xs ** 3) % p                      # object-dtype safe: values < 2^60? p^3 < 2^63 for p<=2^21
        Y = (ys * ys) % p
        # sanity: Y - X = b on all affine points
        assert (((Y - X) % p)[1:] == b % p).all()
        uq, inv = np.unique(X[1:], return_inverse=True)      # orbit classes (X determines the mu_6 orbit)
        uqY = (uq + b) % p
        def permX(g, uq=uq, inv=inv):
            return np.concatenate(([0], g.permutation(uq)[inv]))
        def permY(g, uqY=uqY, inv=inv):
            return np.concatenate(([0], g.permutation(uqY)[inv]))
        # P+Q direct-addition check vs index arithmetic
        prng = random.Random(seed64(0, f"p{bits}:addcheck")); bad = 0
        for _ in range(3000):
            s_, t_ = prng.randrange(1, N), prng.randrange(1, N)
            R = add((int(xs[s_]), int(ys[s_])), (int(xs[t_]), int(ys[t_])))
            idx = (s_ + t_) % N
            ok = (R is None and idx == 0) or (R is not None and (int(xs[idx]), int(ys[idx])) == R)
            bad += (not ok)
        print(f"p={p} (2^{bits}) b={b} N={N} prime; enumerated; addcheck mismatches={bad}/3000; {time.process_time()-t1:.1f}s", flush=True)
        # orbit sanity: X constant on psi orbit => X multiplicity should be 3 (x -> zeta x) per (X,sign)? record distinct counts
        nX = len(np.unique(X[1:])); nY = len(np.unique(Y[1:]))
        info = dict(p=p, b=b, N=N, addcheck_mismatch=bad, distinct_X=int(nX), distinct_Y=int(nY),
                    curve_seed=seed64(0, f"p{bits}:curve"), addcheck_seed=seed64(0, f"p{bits}:addcheck"))
        rows = []
        for k in SEEDS_K:
            sd = seed64(k, f"p{bits}")
            rng = np.random.default_rng(sd)
            s = rng.integers(1, N, NPAIRS); t = rng.integers(1, N, NPAIRS)
            keep = (s + t) % N != 0
            s, t = s[keep], t[keep]; u = (s + t) % N
            info[f"pair_seed_k{k}"] = sd; info[f"pairs_k{k}"] = int(len(s))
            NCTL = 20
            for j in range(NCTL):
                asd = seed64(k, f"p{bits}:negctlM:{j}"); ar = np.random.default_rng(asd)
                AX = permX(ar); AY = (AX + b) % p   # orbit-permuted X labels, Y = X + b kept
                run_labels("neg", AX, AY, s, t, u, p, rows, f"negctlM{j}/k{k}")
                info[f"negctlM{j}_seed_k{k}"] = asd
            run_labels("true", X, Y, s, t, u, p, rows, f"true/k{k}")
            # independent negative control: iid random X and Y labels
            nsd = seed64(k, f"p{bits}:negctl")
            nr = np.random.default_rng(nsd)
            RX = permX(nr); RY = permY(nr)   # X and Y labels permuted over orbits independently
            info[f"negctl_seed_k{k}"] = nsd
            run_labels("neg", RX, RY, s, t, u, p, rows, f"negctlIndep/k{k}")
            # positive control for homogeneity: labels linear in dlog with Y = X + b
            DX = (np.arange(N) * (p // N + 1) + 7) % p; DY = (DX + b) % p
            run_labels("pos", DX, DY, s, t, u, p, rows, f"poscontrolXY/k{k}")
            # positive controls (dlog-based): additive hash of the index
            for fam in ("floor", "mod"):
                for M in MS:
                    h = (M * np.arange(N)) // N if fam == "floor" else np.arange(N) % M
                    c2, z = additive_stat(h[s], h[t], h[u], M)
                    rows.append((f"poscontrol/k{k}", "dlog", fam, M, "add", c2, z))
                    # dlog-driven labels fed through the same pair statistic
                    c2, z = additive_stat2(h[s], h[s], h[t], h[t], h[u], h[u], M)
                    rows.append((f"poscontrol/k{k}", "dlog2", fam, M, "add", c2, z))
        # empirical (matched-control) z for XY cells: Y = X + b makes the pair label a function of X, so the
        # chi2-vs-uniform z is a deterministic artifact; calibrate against 20 matched random controls.
        emp = []
        for k in SEEDS_K:
            for fam in ("mod", "top"):
                for M in MS:
                    ctl = {r[0]: r[5] for r in rows if r[0].startswith("negctlM") and r[0].endswith(f"/k{k}")
                           and r[1] == "XY" and r[2] == fam and r[3] == M and r[4] == "add"}
                    vals = np.array(list(ctl.values()))
                    for r in rows:
                        if r[1] != "XY" or r[2] != fam or r[3] != M or r[4] != "add" or not r[0].endswith(f"/k{k}"):
                            continue
                        if r[0].startswith("negctlM"):
                            o = np.array([v for t_, v in ctl.items() if t_ != r[0]])   # leave-one-out
                        elif r[0].startswith(("true", "poscontrolXY")):
                            o = vals
                        else:
                            continue
                        emp.append((r[0], "XY", fam, M, "XYemp", r[5], float((r[5] - o.mean()) / o.std(ddof=1))))
        rows.extend(emp)
        summary[bits] = info
        out.append((bits, p, rows))
        print(f"  done p={p}, cpu {time.process_time()-T0:.1f}s", flush=True)
    json.dump({"summary": summary, "rows": [[bits, p, r] for bits, p, r in out],
               "cpu_seconds": time.process_time() - T0}, open("f1_raw.json", "w"))
    # report
    with open("f1_output.txt", "w") as f:
        def w(s=""):
            print(s); f.write(s + "\n")
        w(f"cpu seconds {time.process_time()-T0:.1f}")
        for bits, p, rows in out:
            inf = summary[bits]
            w(f"\n== p={p} b={inf['b']} N={inf['N']} distinct X={inf['distinct_X']} distinct Y={inf['distinct_Y']} addcheck_mismatch={inf['addcheck_mismatch']}")
            w("tag stat label fam M  chi2  z")
            for r in rows:
                w(f"{r[0]} {r[4]} {r[1]} {r[2]} M={r[3]} chi2={r[5]:.2f} z={r[6]:.2f}")


main()
