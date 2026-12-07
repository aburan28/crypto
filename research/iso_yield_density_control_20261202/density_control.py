#!/usr/bin/env python3
"""ISO-YIELD density-matched control (PROTOCOL.md, frozen 2026-12-02). All outputs [pcc:unverified].

Exact m = 2 blind coverage (points of the order-r subgroup that are P + Q, P, Q physical base points) for
  - the PKM isogeny-tower abscissa sets dumped by the prior seed-screen studies (t = 5, 4, 3),
  - density-matched random abscissa sets (same |V| = 2^t, same on-curve count c), seed SEED_MAIN,
  - an independent A/A panel (SEED_AA) and planted-bias positive controls (SEED_POS).
Run: python3 -I density_control.py > results.txt   (writes raw.json next to it)
"""
import json, math, os, random, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..")
P, A = 1048573, 926
ORDER, RR = 8 * 131203, 131203
SHIFT = A * pow(3, P - 2, P) % P          # Weierstrass x = Montgomery x + A/3 (dump V values are Weierstrass)
SEED_MAIN, SEED_AA, SEED_POS = 2026120201, 2026120202, 2026120203
K = 400
TARGETS = 20000

def inv(a): return pow(a, P - 2, P)
def rhs(x): return (x * x * x + A * x * x + x) % P
def is_sq(v): v %= P; return v == 0 or pow(v, (P - 1) // 2, P) == 1
def sqrt(v):
    v %= P
    if v == 0: return 0
    # p = 5 mod 8 (Atkin)
    t = pow(2 * v, (P - 5) // 8, P); i = 2 * v * t * t % P; s = v * t * (i - 1) % P
    assert s * s % P == v; return s

O = None
def add(p1, p2):
    if p1 is O: return p2
    if p2 is O: return p1
    x1, y1 = p1; x2, y2 = p2
    if x1 == x2:
        if (y1 + y2) % P == 0: return O
        l = (3 * x1 * x1 + 2 * A * x1 + 1) * inv(2 * y1) % P
    else:
        l = (y2 - y1) * inv(x2 - x1) % P
    x3 = (l * l - A - x1 - x2) % P
    return (x3, (l * (x1 - x3) - y1) % P)
def neg(p1): return O if p1 is O else (p1[0], (-p1[1]) % P)
def mul(p1, n):
    acc, q = O, p1
    while n:
        if n & 1: acc = add(acc, q)
        q = add(q, q); n >>= 1
    return acc

# 8-torsion labelling: [r]P = k * T8 for a fixed point T8 of order 8.
def _find_t8():
    x = 2
    while True:
        if is_sq(rhs(x)):
            q = mul((x, sqrt(rhs(x))), RR)
            if q is not O and mul(q, 4) is not O: return q
        x += 1
T8 = _find_t8()
E8 = {}
acc = O
for k in range(8):
    E8[acc] = k; acc = add(acc, T8)
assert len(E8) == 8
_cls = {}
def point_of(xm):
    y = sqrt(rhs(xm)); return (xm, y)
def cls(pt):
    if pt not in _cls: _cls[pt] = E8[mul(pt, RR)]
    return _cls[pt]

def base_points(xms):
    pts = []
    for xm in xms:
        if is_sq(rhs(xm)):
            pt = point_of(xm); pts.append(pt)
            if pt[1] != 0: pts.append(neg(pt))
    return pts

def coverage(xms, projected=False):
    """(covered subgroup points, base_points, covered_projected) at m = 2."""
    pts = base_points(xms)
    ks = [cls(q) for q in pts]
    sub = set(); proj = set() if projected else None
    for i in range(len(pts)):
        for j in range(i, len(pts)):
            if (ks[i] + ks[j]) % 8 == 0:
                s = add(pts[i], pts[j])
                if s is not O: sub.add(s)
            if projected:
                s = add(pts[i], pts[j])
                if s is not O:
                    pr = mul(s, 8)
                    if pr is not O: proj.add(pr)
    return len(sub), len(pts), (len(proj) if projected else None)

# On-curve / off-curve Montgomery abscissae of F_p (full enumeration, ~1e6 Legendre symbols).
t0 = time.time()
ON, OFF = [], []
for x in range(P):
    (ON if is_sq(rhs(x)) else OFF).append(x)
print("on-curve abscissae %d, off-curve %d (%.1fs)" % (len(ON), len(OFF), time.time() - t0), file=sys.stderr)

def draw_random(rng, n, c):
    on = rng.sample(ON, c)
    return on  # off-curve abscissae add no base points (n - c of them), so they are not materialised

def draw_planted(rng, c, frac):
    """c on-curve abscissae; round(frac*c) of them with [r]P in E[2] (classes 0/4), rest uniform."""
    nb = round(frac * c); chosen = set()
    while len(chosen) < nb:
        x = rng.choice(ON)
        if x in chosen: continue
        if cls(point_of(x)) in (0, 4): chosen.add(x)
    while len(chosen) < c:
        chosen.add(rng.choice(ON))
    return list(chosen)

def panel(seed, t, c, kind="rand", frac=None):
    rng = random.Random("%d:%d:%d:%s:%s" % (seed, t, c, kind, frac))
    out = []
    for _ in range(K):
        xs = draw_random(rng, 1 << t, c) if kind == "rand" else draw_planted(rng, c, frac)
        out.append(coverage(xs)[0])
    return out

def mean_sd(v):
    m = sum(v) / len(v); return m, math.sqrt(sum((a - m) ** 2 for a in v) / (len(v) - 1))

# exact Poisson CI (no scipy): bisection on the regularised gamma via series
def pois_cdf(k, lam):
    if k < 0: return 0.0
    term = math.exp(-lam); s = term
    for i in range(1, k + 1): term *= lam / i; s += term
    return s
def pois_ci(k, alpha=0.05):
    def solve(f, lo, hi):
        for _ in range(200):
            mid = (lo + hi) / 2
            if f(mid): hi = mid
            else: lo = mid
        return (lo + hi) / 2
    lo = 0.0 if k == 0 else solve(lambda l: 1 - pois_cdf(k - 1, l) >= alpha / 2, 0, 10 * k + 10)
    hi = solve(lambda l: pois_cdf(k, l) <= alpha / 2, 0, 10 * k + 50)
    return lo, hi

# ---------------- load towers and engine arms
def load_dump(path):
    return [json.loads(l) for l in open(path)]
dumps = {5: load_dump(os.path.join(R, "curve25519_isogeny_seed_screen_20261115/screen/candidates.jsonl")),
         4: load_dump(os.path.join(R, "curve25519_isogeny_lower_t_20261115/screen/candidates_t4.jsonl")),
         3: load_dump(os.path.join(R, "curve25519_isogeny_lower_t_20261115/screen/candidates_t3.jsonl"))}
arms = []
d5 = os.path.join(R, "curve25519_isogeny_seed_screen_20261115/runs")
for f in sorted(os.listdir(d5)):
    a = json.load(open(os.path.join(d5, f))); arms.append((5, int(f[1:].split("_")[0]), a))
d3 = os.path.join(R, "curve25519_isogeny_lower_t_20261115/runs")
for f in sorted(os.listdir(d3)):
    a = json.load(open(os.path.join(d3, f))); tt, g, s = f[:-5].split("_")
    arms.append((int(tt[1:]), int(s[1:]), a))

raw = {"seeds": {"main": SEED_MAIN, "aa": SEED_AA, "pos": SEED_POS}, "K": K, "towers": [], "arms": [], "panels": {}}
tower = {}
for t, rows in dumps.items():
    for j in rows:
        xms = [(v - SHIFT) % P for v in j["v"]]
        c = sum(1 for x in xms if is_sq(rhs(x)))
        cov, bp, proj = coverage(xms, projected=True)
        ops = j["search_gae"] + j["count_gae"] + j["build_gae"]
        tower[(t, j["seed"])] = dict(t=t, seed=j["seed"], c=c, cov=cov, base_points=bp, proj=proj, tower_ops=ops)
        raw["towers"].append(tower[(t, j["seed"])])
print("towers done (%.1fs)" % (time.time() - t0), file=sys.stderr)

print("== C1 calculator vs engine covered_points, C0 hits vs exact coverage")
c1_ok = 0; obs = 0; exp = 0.0
for t, s, a in arms:
    tw = tower[(t, s)]
    ok = (tw["cov"] == a["covered_points"]) and (tw["base_points"] == a["base_points"])
    c1_ok += ok; obs += a["hits_verified"]; exp += a["covered_points"] / RR * a["targets_done"]
    raw["arms"].append(dict(t=t, seed=s, G=a["guess"], engine_cov=a["covered_points"], calc_cov=tw["cov"],
                            engine_proj=a.get("covered_projected_points"), calc_proj=tw["proj"],
                            hits=a["hits_verified"], targets=a["targets_done"], muladds=a["f4_muladds"],
                            mpt=a["muladds_per_target"]))
print("C1: %d / %d arms match (covered_points and base_points)" % (c1_ok, len(arms)))
lo, hi = pois_ci(obs)
print("C0: hits %d, expected from exact coverage %.1f, ratio %.3f [%.3f, %.3f] -> %s" %
      (obs, exp, obs / exp, lo / exp, hi / exp, "PASS" if lo <= exp <= hi else "FAIL"))

# ---------------- panels
cells = sorted({(tw["t"], tw["c"]) for tw in tower.values()})
pan = {}
for name, seed in (("main", SEED_MAIN), ("aa", SEED_AA)):
    for (t, c) in cells:
        pan[(name, t, c)] = panel(seed, t, c)
    print("panel %s done (%.1fs)" % (name, time.time() - t0), file=sys.stderr)
for frac in (1.0, 0.5):
    for (t, c) in cells:
        if c == 0: continue
        pan[("pos%.1f" % frac, t, c)] = panel(SEED_POS, t, c, kind="planted", frac=frac)
    print("panel pos %.1f done (%.1fs)" % (frac, time.time() - t0), file=sys.stderr)
for k, v in pan.items(): raw["panels"]["%s|%d|%d" % k] = v
ms = {(t, c): mean_sd(pan[("main", t, c)]) for (t, c) in cells}

def z_of(t, c, value):
    m, sd = ms[(t, c)]
    return 0.0 if sd == 0 else (value - m) / sd
def pct_outside(t, c, value):
    v = sorted(pan[("main", t, c)]); lo = v[int(0.025 * K)]; hi = v[int(0.975 * K) - 1]
    return value < lo or value > hi

print("\n== H1 seed-level density null: tower coverage vs density-matched random (same t, c)")
print("t  n   Stouffer Z   mean(cov_tower/mean_rand)  outside central 95%")
allz = []
for t in (5, 4, 3):
    tws = [tw for tw in tower.values() if tw["t"] == t]
    zs = [z_of(t, tw["c"], tw["cov"]) for tw in tws]; allz += zs
    rat = [tw["cov"] / ms[(t, tw["c"])][0] for tw in tws if ms[(t, tw["c"])][0] > 0]
    out = sum(pct_outside(t, tw["c"], tw["cov"]) for tw in tws)
    for tw, z in zip(tws, zs): tw["z"] = z; tw["rand_mean"], tw["rand_sd"] = ms[(t, tw["c"])]
    print("%d %3d  %+8.2f      %.3f                     %d / %d" % (t, len(tws), sum(zs) / math.sqrt(len(zs)), sum(rat) / len(rat), out, len(tws)))
Zp = sum(allz) / math.sqrt(len(allz))
print("pooled n=%d Stouffer Z = %+.2f -> H0 (density only) %s at |Z| < 2.58" % (len(allz), Zp, "SURVIVES" if abs(Zp) < 2.58 else "REJECTED"))

print("\n== A/A: SEED_AA panel means scored against SEED_MAIN as if towers (one pseudo-tower per draw, first 40 draws per cell)")
for t in (5, 4, 3):
    zs = []
    for tw in [tw for tw in tower.values() if tw["t"] == t]:
        # one independent pseudo-tower per real tower, same c: draw index = seed order
        idx = sorted(x["seed"] for x in tower.values() if x["t"] == t).index(tw["seed"])
        zs.append(z_of(t, tw["c"], pan[("aa", t, tw["c"])][idx]))
    print("t=%d A/A Stouffer Z = %+.2f (n=%d) -> %s" % (t, sum(zs) / math.sqrt(len(zs)), len(zs), "PASS" if abs(sum(zs) / math.sqrt(len(zs))) < 2.58 else "FAIL"))

print("\n== Positive control: planted torsion bias at matched c, one pseudo-tower per real tower")
for frac in (1.0, 0.5):
    for t in (5, 4, 3):
        zs = []
        for tw in [tw for tw in tower.values() if tw["t"] == t and tw["c"] > 0]:
            idx = sorted(x["seed"] for x in tower.values() if x["t"] == t).index(tw["seed"])
            zs.append(z_of(t, tw["c"], pan[("pos%.1f" % frac, t, tw["c"])][idx]))
        Z = sum(zs) / math.sqrt(len(zs))
        mr = sum(sum(pan[("pos%.1f" % frac, t, c)]) / K / ms[(t, c)][0] for (tt, c) in cells if tt == t and c > 0 and ms[(t, c)][0] > 0) / max(1, sum(1 for (tt, c) in cells if tt == t and c > 0 and ms[(t, c)][0] > 0))
        print("planted frac=%.1f t=%d Stouffer Z = %+.2f, mean cov ratio planted/random %.2f -> %s" % (frac, t, Z, mr, "DETECTED" if abs(Z) > 3 else "MISSED"))

print("\n== H2 screen reproduction: observed engine hits vs density-matched expectation")
groups = {5: json.load(open(os.path.join(R, "curve25519_isogeny_seed_screen_20261115/groups.json")))}
g4 = {"top": [213, 214, 222, 234], "bottom": [217, 232, 202, 208]}
g3 = {"top": [239, 202, 221, 229], "bottom": [208, 203, 224, 231]}
groups[4] = g4; groups[3] = g3
armd = {(a["t"], a["seed"], a["G"]): a for a in raw["arms"]}
h2 = []
print("t G  group  hits  exp_rand  95%%int(exp)    exp_tower_exact  rand-pred ratio top/bottom vs observed")
for t, G in ((5, 3), (4, 3), (4, 2), (3, 2)):
    res = {}
    for gname in ("top", "bottom"):
        hits = 0; er = 0.0; et = 0.0
        for s in groups[t][gname]:
            a = armd[(t, s, G)]; tw = tower[(t, s)]
            hits += a["hits"]; er += ms[(t, tw["c"])][0] / RR * a["targets"]; et += tw["cov"] / RR * a["targets"]
        lo, hi = pois_ci(hits)
        inside = lo <= er <= hi
        res[gname] = (hits, er, et)
        h2.append(inside)
        print("%d %d  %-6s %4d  %7.1f  %s  %7.1f" % (t, G, gname, hits, er, "inside " if inside else "OUTSIDE", et))
    print("      top/bottom observed %.2f, density-matched predicted %.2f, tower-exact %.2f" %
          (res["top"][0] / res["bottom"][0], res["top"][1] / res["bottom"][1], res["top"][2] / res["bottom"][2]))
print("H2: %d / %d group cells have observed hits consistent with density-matched expectation" % (sum(h2), len(h2)))

print("\n== Charged expected hits per 1e9 operations (t=5 G=3 top/bottom/unscreened; screen ops charged at weight w)")
mpt5 = sum(a["mpt"] for a in raw["arms"] if a["t"] == 5) / 16
screen5 = sum(tw["tower_ops"] for tw in tower.values() if tw["t"] == 5)
for w in (0.0, 0.1, 1.0):
    for gname in ("top", "bottom"):
        covs = [tower[(5, s)]["cov"] for s in groups[5][gname]]
        rnd = [ms[(5, tower[(5, s)]["c"])][0] for s in groups[5][gname]]
        denom = mpt5 + w * (screen5 / 8) / TARGETS
        # random control screening: draws needed to reach the same c by rejection is not modelled; charge 2^t ops per
        # candidate x 40 candidates per selected base, an upper bound on Legendre work
        denom_r = mpt5 + w * (40 * 32 / 8) / TARGETS
        print("w=%.1f %-6s tower %.3f   density-matched random %.3f  per 1e9" % (
            w, gname, sum(covs) / len(covs) / RR / denom * 1e9, sum(rnd) / len(rnd) / RR / denom_r * 1e9))

json.dump(raw, open(os.path.join(HERE, "raw.json"), "w"))
print("\nwall %.1fs" % (time.time() - t0), file=sys.stderr)
