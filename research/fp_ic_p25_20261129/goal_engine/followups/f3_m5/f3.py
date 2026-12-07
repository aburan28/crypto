#!/usr/bin/env python3
"""F3: Q3 integer-structure tests at m = 5 (+ m = 4 'sum' recheck). All numbers [pcc:unverified].
usage: f3.py <test> <k>      test in height|modq|sqfree|sum, k in 1,2
Seed = first 64 bits of SHA-256("fp_ic_p25:F3:<k>:<test>"); sub-streams derived by string seeding.
Reuses Q3 primitives (read-only import of q3_toy.py)."""
import sys, os, math, time, hashlib, random, json
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, "/home/user/crypto/research/fp_ic_p25_20261129/goal_engine")
import numpy as np
from q3_toy import prime34, sqrtmod, add, shortest2, part_A, factor_base

P = prime34(20_000_000)
X = 1500
QS = (2, 3, 4, 5, 7, 8, 9, 11, 13, 16)

def seed_of(k, test):
    return int(hashlib.sha256(f"fp_ic_p25:F3:{k}:{test}".encode()).hexdigest()[:16], 16)

def stream(seed, name):
    return random.Random(f"{seed}:{name}")

def curves(seed):
    """random model (A,B) and minimal weighted-height model, both derived from the seed."""
    r = stream(seed, "curve")
    while True:
        A = r.randrange(1, P); B = r.randrange(1, P)
        if (4*A**3 + 27*B*B) % P: break
    (_, _), best = part_A(P, stream(seed, "minmodel"))
    _, a, b, _ = best
    return {"random": (A, B), "minimal": (a, b)}

def zW(chi, df):
    return ((chi/df)**(1/3) - (1-2/(9*df))) / math.sqrt(2/(9*df))

def zmax_stat(rel_vals, null_vals):
    """max over q of Wilson-Hilferty z of chi2(counts of rel mod q vs null freq). returns (zmax, qargmax, {q:z})"""
    out = {}
    for q in QS:
        cr = np.bincount(rel_vals % q, minlength=q).astype(float)
        cn = np.bincount(null_vals % q, minlength=q).astype(float)
        e = cn/cn.sum()*cr.sum()
        m = e > 0
        chi = (((cr-e)**2)[m]/e[m]).sum()
        out[q] = zW(chi, q-1)
    qb = max(out, key=out.get)
    return out[qb], qb, out

# ---------------- point tables
def pairtable(pts, a):
    """dict point-key -> packed pair (i*n+j) or list of them on collision (distinct-x pairs only)."""
    n = len(pts); D = {}
    for i in range(n):
        Pi = pts[i]
        for j in range(i+1, n):
            Pj = pts[j]
            if Pi[0] == Pj[0]: continue
            k = add(Pi, Pj, a, P)
            if k is None: continue
            key = k[0]*P + k[1]
            v = D.get(key)
            if v is None: D[key] = i*n+j
            elif isinstance(v, list): v.append(i*n+j)
            else: D[key] = [v, i*n+j]
    return D

def rel4(pts, D):
    """Q3 rule: A+B=C+D with 4 distinct point indices; return set of ((x,x),(x,x)) pairings."""
    n = len(pts); rel = set()
    for v in D.values():
        if not isinstance(v, list): continue
        for u in range(len(v)):
            a1, a2 = divmod(v[u], n)
            for w in range(u+1, len(v)):
                b1, b2 = divmod(v[w], n)
                if len({a1, a2, b1, b2}) < 4: continue
                t1 = tuple(sorted((pts[a1][0], pts[a2][0]))); t2 = tuple(sorted((pts[b1][0], pts[b2][0])))
                rel.add(tuple(sorted((t1, t2))))
    return list(rel)

def rel5(pts, a, D, ntriples, rng):
    """P1+P2+P3 = P4+P5, five distinct x, by sampling ntriples random triples and looking up the 2-sum table."""
    n = len(pts); found = {}; hits = 0
    for _ in range(ntriples):
        i = rng.randrange(n); j = rng.randrange(n); k = rng.randrange(n)
        xi, xj, xk = pts[i][0], pts[j][0], pts[k][0]
        if xi == xj or xi == xk or xj == xk: continue
        S2 = add(pts[i], pts[j], a, P)
        if S2 is None: continue
        S3 = add(S2, pts[k], a, P)
        if S3 is None: continue
        v = D.get(S3[0]*P + S3[1])
        if v is None: continue
        for c in (v if isinstance(v, list) else [v]):
            l, m = divmod(c, n)
            xl, xm = pts[l][0], pts[m][0]
            if len({xi, xj, xk, xl, xm}) < 5: continue
            hits += 1
            key = tuple(sorted((xi, xj, xk, xl, xm)))
            if key not in found: found[key] = ((xi, xj, xk), (xl, xm))
    return found, hits

def rel5_hash(pts, ntriples, rng):
    """random-hash control: group law replaced by independent random keys for 2-sums and 3-sums."""
    n = len(pts); T = {}
    for i in range(n):
        for j in range(i+1, n):
            if pts[i][0] == pts[j][0]: continue
            key = rng.randrange(P)
            v = T.get(key)
            if v is None: T[key] = i*n+j
            elif isinstance(v, list): v.append(i*n+j)
            else: T[key] = [v, i*n+j]
    found = {}
    for _ in range(ntriples):
        i = rng.randrange(n); j = rng.randrange(n); k = rng.randrange(n)
        xi, xj, xk = pts[i][0], pts[j][0], pts[k][0]
        if xi == xj or xi == xk or xj == xk: continue
        v = T.get(rng.randrange(P))
        if v is None: continue
        for c in (v if isinstance(v, list) else [v]):
            l, m = divmod(c, n); xl, xm = pts[l][0], pts[m][0]
            if len({xi, xj, xk, xl, xm}) < 5: continue
            key = tuple(sorted((xi, xj, xk, xl, xm)))
            if key not in found: found[key] = ((xi, xj, xk), (xl, xm))
    return found

# ---------------- statistics on relations vs null
def stats_arr(L, R):
    """L,R: int64 arrays (n,kL),(n,kR) of x values."""
    return {"s": L.sum(1) - R.sum(1),
            "pr": L.prod(1) - R.prod(1),
            "sq": (L*L).sum(1) - (R*R).sum(1),
            "sum": L.sum(1) + R.sum(1),
            "ssq": (L*L).sum(1) + (R*R).sum(1)}

def null_sample(xs, nrow, m, nr, g):
    """random m distinct x from xs, split into first (m-nr) and last nr."""
    xs = np.asarray(xs, dtype=np.int64); out = []; got = 0
    while got < nrow:
        idx = g.integers(0, len(xs), size=(int((nrow-got)*1.2)+10, m))
        s = np.sort(idx, 1)
        ok = (np.diff(s, axis=1) != 0).all(1)
        out.append(idx[ok][:nrow-got]); got += len(out[-1])
    I = np.concatenate(out)[:nrow]
    V = xs[I]
    return V[:, :m-nr], V[:, m-nr:]

def modq_report(label, L, R, xs, g, nnull=400000, reps=30):
    """returns dict stat -> (z, q, null_zmax_mean, null_zmax_max)."""
    m = L.shape[1] + R.shape[1]; nr = R.shape[1]; n = len(L)
    sr = stats_arr(L, R)
    NL, NR = null_sample(xs, nnull, m, nr, g)
    sn = stats_arr(NL, NR)
    res = {}
    # null replicates of the same size
    reps_z = {k: [] for k in sr}
    for _ in range(reps):
        rl, rr = null_sample(xs, n, m, nr, g)
        sx = stats_arr(rl, rr)
        for k in sr: reps_z[k].append(zmax_stat(sx[k], sn[k])[0])
    for k in sr:
        z, q, allq = zmax_stat(sr[k], sn[k])
        res[k] = dict(z=round(z, 2), q=q, null_mean=round(float(np.mean(reps_z[k])), 2),
                      null_max=round(float(np.max(reps_z[k])), 2),
                      z_by_q={str(a): round(b, 2) for a, b in allq.items()})
    # positive control: inject mod-3 filter on the 's' statistic (keep rows with s%3==0)
    keep = sr["s"] % 3 == 0
    ctrl, qc, _ = zmax_stat(sr["s"][keep], sn["s"])
    # weak control: drop 5% of class 1 mod 5
    rr_ = np.random.default_rng(1)
    w = (sr["s"] % 5 != 1) | (rr_.random(n) < 0.95)
    wc, _, _ = zmax_stat(sr["s"][w], sn["s"])
    return res, dict(strong_mod3_z=round(ctrl, 1), kept=int(keep.sum()), weak_5pct_class_z=round(wc, 2))

def fmt_modq(label, n, res, ctrl):
    s = f"[{label}] n={n} | " + " ".join(f"{k}:{v['z']:+.2f}(q={v['q']};null mean {v['null_mean']:+.2f} max {v['null_max']:+.2f})" for k, v in res.items())
    s += f" | control strong-mod3 z={ctrl['strong_mod3_z']:+.1f} (kept {ctrl['kept']}), weak(5% drop) z={ctrl['weak_5pct_class_z']:+.2f}"
    return s

# ---------------- tests
def test_height(k):
    seed = seed_of(k, "height"); out = {"seed": seed, "test": "height", "k": k, "p": P}
    cs = curves(seed); lines = []
    N = 40000
    for model, (a, b) in cs.items():
        pts = factor_base(a, b, P, X); n = len(pts)
        r = stream(seed, "height-" + model)
        def samp(m):
            res = []
            while len(res) < N:
                idx = [r.randrange(n) for _ in range(m)]
                if len({pts[i][0] for i in idx}) < m: continue
                S = pts[idx[0]]
                for i in idx[1:]:
                    S = add(S, pts[i], a, P)
                    if S is None: break
                if S is not None: res.append(S[0])
            return res
        rnd = [r.randrange(P) for _ in range(N)]
        def h(z): return math.log(shortest2(z, P), P)/2
        hr = np.array([h(z) for z in rnd])
        plant = np.array([h(r.randrange(1, int(P**0.3))*pow(r.randrange(1, int(P**0.3)), -1, P) % P) for _ in range(N)])
        def ks(x, y):
            a_ = np.sort(x); b_ = np.sort(y); allv = np.concatenate([a_, b_])
            c1 = np.searchsorted(a_, allv, 'right')/len(a_); c2 = np.searchsorted(b_, allv, 'right')/len(b_)
            return float(np.abs(c1-c2).max())
        nullks = 1.36*math.sqrt(2/N)
        # null-vs-null calibration: random residues vs a fresh independent random-residue sample
        hr2 = np.array([h(r.randrange(P)) for _ in range(N)])
        row = {"model": model, "|V|": n, "random_mean": round(float(hr.mean()), 4), "random_frac<0.40": round(float((hr < .4).mean()), 4),
               "KS_null_vs_null": round(ks(hr, hr2), 4), "KS_5pct_crit": round(nullks, 4),
               "plant_mean": round(float(plant.mean()), 4), "plant_frac<0.40": round(float((plant < .4).mean()), 4)}
        for m in (2, 3):
            hs = np.array([h(z) for z in samp(m)])
            row[f"{m}sum_mean"] = round(float(hs.mean()), 4)
            row[f"{m}sum_frac<0.40"] = round(float((hs < .4).mean()), 4)
            row[f"{m}sum_KS"] = round(ks(hs, hr), 4)
            # sensitivity: 2% planted small rationals mixed into the real sample
            mix = hs.copy(); sel = r.sample(range(N), N//50); mix[sel] = plant[:len(sel)]
            row[f"{m}sum_KS_with_2pct_plant"] = round(ks(mix, hr), 4)
        lines.append(row)
    out["rows"] = lines
    return out

def test_modq(k):
    seed = seed_of(k, "modq"); out = {"seed": seed, "test": "modq", "k": k, "p": P}
    cs = curves(seed); rows = []
    for model, (a, b) in cs.items():
        t0 = time.process_time()
        pts = factor_base(a, b, P, X); n = len(pts)
        r = stream(seed, "rel5-" + model)
        D = pairtable(pts, a)
        found, hits = rel5(pts, a, D, 2_500_000, r)
        xs = sorted({q[0] for q in pts})
        keys = list(found.values())
        L = np.array([f[0] for f in keys], dtype=np.int64); R = np.array([f[1] for f in keys], dtype=np.int64)
        g = np.random.default_rng(seed % (2**63) ^ (1 if model == "random" else 2))
        res, ctrl = modq_report(model, L, R, xs, g)
        rows.append(dict(model=model, V=n, pair_table=len(D), raw_hits=hits, distinct_5relations=len(keys), res=res, ctrl=ctrl,
                         cpu_s=round(time.process_time()-t0, 1)))
        del D
    # random-hash control
    pts = factor_base(*cs["random"], P, X)
    found = rel5_hash(pts, 2_500_000, stream(seed, "hash5"))
    keys = list(found.values()); xs = sorted({q[0] for q in pts})
    L = np.array([f[0] for f in keys], dtype=np.int64); R = np.array([f[1] for f in keys], dtype=np.int64)
    res, ctrl = modq_report("hash", L, R, xs, np.random.default_rng(seed % (2**63) ^ 3))
    rows.append(dict(model="random-hash", V=len(pts), distinct_5relations=len(keys), res=res, ctrl=ctrl))
    out["rows"] = rows
    return out

def test_sum(k):
    """m = 4 recheck of Q3 'sum' statistic, with variants separating the possible causes."""
    seed = seed_of(k, "sum"); out = {"seed": seed, "test": "sum", "k": k, "p": P}
    cs = curves(seed); rows = []
    def variants(rel):
        # raw: Q3 rule (pairing-dedupe, distinct point indices)
        v = {"raw_Q3rule": rel}
        ms = {}
        for r_ in rel: ms.setdefault(tuple(sorted(r_[0]+r_[1])), r_)
        v["dedupe_multiset"] = list(ms.values())
        v["distinct_x_only"] = [r_ for r_ in rel if len(set(r_[0]+r_[1])) == 4]
        dx = {}
        for r_ in v["distinct_x_only"]: dx.setdefault(tuple(sorted(r_[0]+r_[1])), r_)
        v["distinct_x+multiset"] = list(dx.values())
        return v
    def run(label, rel, xs, g):
        for vn, rr in variants(rel).items():
            L = np.array([r_[0] for r_ in rr], dtype=np.int64); R = np.array([r_[1] for r_ in rr], dtype=np.int64)
            res, ctrl = modq_report(label, L, R, xs, g, nnull=300000, reps=20)
            rows.append(dict(model=label, variant=vn, n=len(rr), res=res, ctrl=ctrl))
    for model, (a, b) in cs.items():
        pts = factor_base(a, b, P, X); xs = sorted({q[0] for q in pts})
        D = pairtable(pts, a); rel = rel4(pts, D); del D
        run(model, rel, xs, np.random.default_rng(seed % (2**63) ^ (5 if model == "random" else 6)))
    # random-hash control (m=4)
    pts = factor_base(*cs["random"], P, X); xs = sorted({q[0] for q in pts}); n = len(pts)
    r = stream(seed, "hash4"); T = {}
    for i in range(n):
        for j in range(i+1, n):
            if pts[i][0] == pts[j][0]: continue
            key = r.randrange(P); v = T.get(key)
            if v is None: T[key] = i*n+j
            elif isinstance(v, list): v.append(i*n+j)
            else: T[key] = [v, i*n+j]
    rel = rel4(pts, T); del T
    run("random-hash", rel, xs, np.random.default_rng(seed % (2**63) ^ 7))
    out["rows"] = rows
    return out

def sqfree(n):
    n = abs(n); d = 1; q = 2
    while q*q <= n:
        e = 0
        while n % q == 0: n //= q; e += 1
        if e & 1: d *= q
        q += 1 if q == 2 else 2
    return d*n

def test_sqfree(k):
    seed = seed_of(k, "sqfree"); out = {"seed": seed, "test": "sqfree", "k": k, "p": P}
    cs = curves(seed); rows = []
    def count(sf):
        """sf: list of squarefree parts indexed by x. returns (pairs with f1f2 square, triples with f1f2f3 square (distinct x), triples with some pair square)"""
        from collections import Counter
        c = Counter(sf); pairs = sum(v*(v-1)//2 for v in c.values())
        idx = {}
        for i, s in enumerate(sf): idx.setdefault(s, []).append(i)
        n = len(sf); tri = set()
        for i in range(n):
            si = sf[i]
            for j in range(i+1, n):
                sj = sf[j]; g = math.gcd(si, sj); t = si//g * (sj//g)  # squarefree part of f_i f_j
                for l in idx.get(t, ()):
                    if l != i and l != j: tri.add(tuple(sorted((i, j, l))))
        return pairs, len(tri)
    N = X
    for model, (a, b) in cs.items():
        fv = [x**3 + a*x + b for x in range(1, X+1)]
        fv = [abs(v) for v in fv if v != 0]
        sf = [sqfree(v) for v in fv]
        pairs, tri = count(sf)
        # random-integer null: same count of integers, uniform in [min,max] of the f values (independent samples)
        r = stream(seed, "sqnull-" + model); nulls = []
        lo, hi = min(fv), max(fv)
        for _ in range(3):
            nsf = [sqfree(r.randrange(lo, hi+1)) for _ in range(len(fv))]
            nulls.append(count(nsf))
        # matched-size null: random integral cubics x^3+a'x+b' with |a'|<=2|a|, |b'|<=2|b| (no group law involved)
        mc = []
        for _ in range(5):
            a2 = r.randrange(-2*abs(a)-1, 2*abs(a)+2); b2 = r.randrange(-2*abs(b)-1, 2*abs(b)+2)
            v2 = [abs(x**3 + a2*x + b2) for x in range(1, X+1)]
            mc.append(count([sqfree(v) for v in v2 if v != 0]))
        # planted control: add 30 integers s*t^2 (s = squarefree part of random existing value, t random 2..50) -> expect >= 30 extra same-class pairs
        pl = list(sf); pr = stream(seed, "sqplant-" + model)
        for _ in range(30): pl.append(sqfree(pr.choice(sf) * pr.randrange(2, 51)**2))
        pp, pt = count(pl)
        # planted triple: s1,s2 existing, third = sqfree part of s1*s2 times square
        pl3 = list(sf)
        for _ in range(10):
            s1, s2 = pr.choice(sf), pr.choice(sf); g = math.gcd(s1, s2); pl3.append((s1//g)*(s2//g))
        _, pt3 = count(pl3)
        rows.append(dict(model=model, a=a, b=b, n_f=len(fv), distinct_sqfree=len(set(sf)), pairs_same_class=pairs, triples_square=tri,
                         null_runs=nulls, matched_cubic_null=mc, plant_pairs=pp, plant_triples_from_pairs=pt, plant_triples_10=pt3))
    out["rows"] = rows
    return out

if __name__ == "__main__":
    test, k = sys.argv[1], int(sys.argv[2])
    t0 = time.process_time(); w0 = time.time()
    out = {"height": test_height, "modq": test_modq, "sqfree": test_sqfree, "sum": test_sum}[test](k)
    out["cpu_s"] = round(time.process_time()-t0, 1); out["wall_s"] = round(time.time()-w0, 1)
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), f"out_{test}_k{k}.json")
    json.dump(out, open(fn, "w"), indent=1)
    print(json.dumps(out, indent=1))
