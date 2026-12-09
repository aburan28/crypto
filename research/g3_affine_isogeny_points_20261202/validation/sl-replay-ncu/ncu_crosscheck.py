#!/usr/bin/env python3
"""Independent cross-check of the NC-U analysis (NC_U_PREREG.md section 4 item 5). Shares no code with the crate.
Exact integer / Fraction arithmetic. Every key read from a record is indexed with [] (a missing key raises).
Run: python3 -I ncu_crosscheck.py <repo_root> <sl_out_dir> [<scan.jsonl>]
"""
import hashlib
import json
import math
import sys
from fractions import Fraction

root, sl = sys.argv[1], sys.argv[2]
scan_path = sys.argv[3] if len(sys.argv) > 3 else None
STUDY = root + "/research/g3_affine_isogeny_points_20261202"
PINS = {
    STUDY + "/data/census_main.jsonl": "6724d34b6104fb0abe2ea362cdd6c7d05c4a0f8b5c586213584cf47c7e689584",
    STUDY + "/data/census_aa.jsonl": "020fe39f8374b1b657bb124fbaf2641edee59f97de2e5913805165517dffc343",
    sl + "/R1_P_MAIN.jsonl": "7586cd08ff27dbd7f7cd5f9a29c4bece7b58e309440975a43d81d93e71ff357e",
    sl + "/R1_P_AA.jsonl": "a4db71ce6a1be725c5b933e2c6d4f02664d95371be406419112c608c4f925d92",
    sl + "/NC-U_CENSUS.jsonl": "c777cd79c21f03f07e1ce4329191c6f474ef7367ed58ee42a2b19f7dceb69fc8",
}
for path, want in PINS.items():
    got = hashlib.sha256(open(path, "rb").read()).hexdigest()
    print("pin", "OK  " if got == want else "DIFF", got, path.rsplit("/", 1)[1])
    assert got == want

census = {}
for panel, fn in (("P_MAIN", "census_main.jsonl"), ("P_AA", "census_aa.jsonl")):
    for i, line in enumerate(open(STUDY + "/data/" + fn)):
        census[(panel, i)] = json.loads(line)
r1 = {}
for fn in ("R1_P_MAIN.jsonl", "R1_P_AA.jsonl"):
    for line in open(sl + "/" + fn):
        o = json.loads(line)
        r1[(o["panel"], o["row"], o["L"])] = o["val"]
ks = []
for line in open(sl + "/NC-U_CENSUS.jsonl"):
    o = json.loads(line)
    key = (o["panel"], o["row"], o["L"])
    row = census[(o["panel"], o["row"])]
    p, f, t = row["p"], row["f"], row["t"]
    assert o["p"] == p and o["t"] == t
    rec = [k["val"] for k in row["kernels"] if k["L"] == o["L"]]
    assert len(rec) == 1 and rec[0] == r1[key] == o["val_rec"]
    ev = lambda x: sum(c * pow(x, i, p) for i, c in enumerate(f)) % p
    a, b = ev(t), ev((t + 1) % p)
    assert a == o["c_rec"] and a != 0 and b != 0
    assert o["val"] is not None
    ks.append(dict(key=key, p=p, t=t, a=a, b=b, v=rec[0], w=o["val"], f=f))
print("kernels", len(ks))
elig = [k for k in ks if k["v"] != 0 and k["w"] != 0]
X = sum(1 for k in elig if k["v"] == k["w"])
Xp = sum(1 for k in ks if k["v"] == k["w"])
print("recorded zero", sum(1 for k in ks if k["v"] == 0), "NC-U zero", sum(1 for k in ks if k["w"] == 0),
      "both zero", sum(1 for k in ks if k["v"] == 0 and k["w"] == 0), "eligible", len(elig), "X", X, "X'", Xp)
mean = sum(Fraction(1, k["p"] - 1) for k in elig)
var = sum(Fraction(1, k["p"] - 1) * (1 - Fraction(1, k["p"] - 1)) for k in elig)
print("expected X (sum 1/(p-1) over eligible)", float(mean), "sd", math.sqrt(float(var)))


def binom_poly(n, num, den):
    """Integer coefficients of (num*x + (den-num))^n, i.e. P(X=j) * den^n."""
    out = [0] * (n + 1)
    for j in range(n + 1):
        out[j] = math.comb(n, j) * num ** j * (den - num) ** (n - j)
    return out


def convolve(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


primes = sorted(set(k["p"] for k in ks))
poly = [1]
den_total = 1
per = []
for p in primes:
    n = sum(1 for k in elig if k["p"] == p)
    xp = sum(1 for k in elig if k["p"] == p and k["v"] == k["w"])
    bp = binom_poly(n, 1, p - 1)
    tailp = Fraction(sum(bp[xp:]), (p - 1) ** n)
    per.append((p, n, xp, tailp))
    poly = convolve(poly, bp)
    den_total *= (p - 1) ** n
tail = Fraction(sum(poly[X:]), den_total)
print("exact Poisson-binomial P(X >= %d) = %.6e" % (X, float(tail)))
for xx in (40, 50, 60):
    print("exact Poisson-binomial P(X >= %d) = %.6e" % (xx, float(Fraction(sum(poly[xx:]), den_total))))
order = sorted(range(len(per)), key=lambda i: per[i][3])
holm = [0.0] * len(per)
run = 0.0
for rank, i in enumerate(order):
    run = max(run, min(1.0, float(per[i][3]) * (len(per) - rank)))
    holm[i] = run
for i, (p, n, xp, tl) in enumerate(per):
    print("  p=%d eligible %d X_p %d expected %.3f exact tail %.3e Holm %.3e" % (p, n, xp, n / (p - 1), float(tl), holm[i]))

# q = w/v, s = f(t+1)/f(t)
for k in elig:
    k["q"] = k["w"] * pow(k["v"], -1, k["p"]) % k["p"]
    k["s"] = k["b"] * pow(k["a"], -1, k["p"]) % k["p"]
leg = lambda x, p: pow(x, (p - 1) // 2, p)
print("chi(q) = chi(s) on", sum(1 for k in elig if leg(k["q"], k["p"]) == leg(k["s"], k["p"])), "/", len(elig))
print("q in {1,-1} on", sum(1 for k in elig if k["q"] in (1, k["p"] - 1)), "/", len(elig))
# H1: search e in -60..60
fit = []
for e in range(-60, 61):
    ok = all(pow(k["s"], e % (k["p"] - 1), k["p"]) == k["q"] for k in elig)
    if ok:
        fit.append(e)
print("e in -60..60 with q = s^e on every eligible kernel at every prime:", fit)
best_by_prime = {}
for p in primes:
    sub = [k for k in elig if k["p"] == p]
    best_by_prime[p] = [e for e in range(-60, 61) if all(pow(k["s"], e % (p - 1), p) == k["q"] for k in sub)]
print("per prime fitting e:", best_by_prime)
# decomposition of X by the order of s (q = s^-27)
def order(x, p):
    for d in range(1, p):
        if (p - 1) % d == 0 and pow(x, d, p) == 1:
            return d
dec = {}
for k in elig:
    if k["v"] == k["w"]:
        o = order(k["s"], k["p"])
        dec[o] = dec.get(o, 0) + 1
print("coinciding kernels by multiplicative order of s:", dict(sorted(dec.items())))
print("coinciding kernels with f(t+1) = f(t) (s = 1):", sum(1 for k in elig if k["v"] == k["w"] and k["s"] == 1),
      "; all eligible kernels with s = 1:", sum(1 for k in elig if k["s"] == 1))
print("per prime: coinciding kernels by order of s (order 1 means f(t+1) = f(t)); H0 expected sum 1/(p-1); gcd(27,p-1):")
for p in primes:
    c = {}
    for k in elig:
        if k["p"] == p and k["v"] == k["w"]:
            o_ = order(k["s"], k["p"])
            c[o_] = c.get(o_, 0) + 1
    n = sum(1 for k in elig if k["p"] == p)
    print("  p=%d gcd %d n %d X_p %d by order %s expected_H0 %.3f" % (p, math.gcd(27, p - 1), n, sum(c.values()), dict(sorted(c.items())), n / (p - 1)))
g3 = [p for p in primes if (p - 1) % 3 == 0]
g1 = [p for p in primes if (p - 1) % 3 != 0]
print("primes with 3 | p-1:", g3, "X =", sum(1 for k in elig if k["p"] in g3 and k["v"] == k["w"]), "H0 expected %.3f" % float(sum(Fraction(1, k["p"] - 1) for k in elig if k["p"] in g3)))
print("primes with 3 not dividing p-1:", g1, "X =", sum(1 for k in elig if k["p"] in g1 and k["v"] == k["w"]), "H0 expected %.3f" % float(sum(Fraction(1, k["p"] - 1) for k in elig if k["p"] in g1)))
print("kernels with s^27 = 1:", sum(1 for k in elig if pow(k["s"], 27, k["p"]) == 1), "; w == v:", X)
g = lambda p: math.gcd(27, p - 1)
print("expected X if s were uniform and q = s^-27: sum gcd(27,p-1)/(p-1) =", float(sum(Fraction(g(k["p"]), k["p"] - 1) for k in elig)))
print("per prime gcd(27,p-1):", {p: g(p) for p in primes})
# goodness of fit of the structural model: s uniform in F_p^*, q = s^-27, coincide iff s^27 = 1 (prob gcd(27,p-1)/(p-1))
poly27 = [1]
den27 = 1
for p in primes:
    n = sum(1 for k in elig if k["p"] == p)
    gg = math.gcd(27, p - 1)
    poly27 = convolve(poly27, binom_poly(n, gg, p - 1))
    den27 *= (p - 1) ** n
up = Fraction(sum(poly27[X:]), den27)
lo = Fraction(sum(poly27[:X + 1]), den27)
m27 = sum(Fraction(math.gcd(27, k["p"] - 1), k["p"] - 1) for k in elig)
v27 = sum(Fraction(math.gcd(27, k["p"] - 1), k["p"] - 1) * (1 - Fraction(math.gcd(27, k["p"] - 1), k["p"] - 1)) for k in elig)
print("structural null (s uniform, coincide iff s^27 = 1): mean %.3f sd %.3f; P(X >= %d) = %.4f; P(X <= %d) = %.4f" % (float(m27), math.sqrt(float(v27)), X, float(up), X, float(lo)))
for p in primes:
    n = sum(1 for k in elig if k["p"] == p)
    xp = sum(1 for k in elig if k["p"] == p and k["v"] == k["w"])
    gg = math.gcd(27, p - 1)
    bp = binom_poly(n, gg, p - 1)
    print("  p=%d gcd(27,p-1)=%d eligible %d observed %d expected %.3f P(>=) %.3f P(<=) %.3f" % (p, gg, n, xp, n * gg / (p - 1), float(Fraction(sum(bp[xp:]), (p - 1) ** n)), float(Fraction(sum(bp[:xp + 1]), (p - 1) ** n))))
# post-hoc: structural null at row level (a row is one independent (f, t) draw; its eligible kernels share s)
print("post-hoc row-level structural null (rows with s^27 = 1 against gcd(27,p-1)/(p-1)):")
rows_by_p = {}
for k in elig:
    rows_by_p.setdefault(k["p"], {})[k["key"][:2]] = k["s"]
for p in primes:
    nr = len(rows_by_p[p])
    hit = sum(1 for sv in rows_by_p[p].values() if pow(sv, 27, p) == 1)
    gg = math.gcd(27, p - 1)
    bp = binom_poly(nr, gg, p - 1)
    print("  p=%d rows %d with s^27=1: %d expected %.3f P(>=) %.4f P(<=) %.4f" % (p, nr, hit, nr * gg / (p - 1), float(Fraction(sum(bp[hit:]), (p - 1) ** nr)), float(Fraction(sum(bp[:hit + 1]), (p - 1) ** nr))))
# post-hoc (not in the preregistration): row-clustered null. The two kernels of a row share t and f, so under H0' one ratio
# q is drawn per row, uniform in F_p^*, and both kernels of the row coincide together (weight = eligible kernels of the row).
rowdict = {}
for k in elig:
    rowdict.setdefault(k["key"][:2], []).append(k)
wpoly = {0: 1}
wden = 1
for rk, lst in rowdict.items():
    p = lst[0]["p"]
    c = len(lst)
    new_ = {}
    for x_, cf in wpoly.items():
        new_[x_] = new_.get(x_, 0) + cf * (p - 2)
        new_[x_ + c] = new_.get(x_ + c, 0) + cf * 1
    wpoly = new_
    wden *= (p - 1)
upc = Fraction(sum(cf for x_, cf in wpoly.items() if x_ >= X), wden)
meanc = sum(Fraction(len(l), l[0]["p"] - 1) for l in rowdict.values())
varc = sum(Fraction(len(l) ** 2, l[0]["p"] - 1) * (1 - Fraction(1, l[0]["p"] - 1)) for l in rowdict.values())
print("post-hoc row-clustered null (one uniform q per row): rows %d, mean %.3f sd %.3f, exact P(X >= %d) = %.3e" % (len(rowdict), float(meanc), math.sqrt(float(varc)), X, float(upc)))
# L concordance
rows = {}
for k in elig:
    rows.setdefault(k["key"][:2], {})[k["key"][2]] = k
both = [r for r in rows.values() if 0 in r and 1 in r]
print("rows with both kernels eligible", len(both), "; q(L=0) = q(L=1) on", sum(1 for r in both if r[0]["q"] == r[1]["q"]))
if scan_path:
    scan = {}
    for line in open(scan_path):
        o = json.loads(line)
        scan[(o["panel"], o["row"], o["L"])] = o["vals"]
    bad = 0
    pairs = 0
    zero_ok = 0
    nz_zero = 0
    for k in ks:
        vals = scan[k["key"]]
        assert len(vals) == k["p"]
        p, f, t = k["p"], k["f"], k["t"]
        ev = lambda x: sum(c * pow(x, i, p) for i, c in enumerate(f)) % p
        assert vals[t] == k["v"] and vals[(t + 1) % p] == k["w"]
        if k["v"] == 0:
            zero_ok += all(x == 0 for x in vals)
            continue
        for tp in range(p):
            pairs += 1
            if vals[tp] is None or vals[tp] == 0:
                nz_zero += 1
                continue
            # val(t') = val(t) * (f(t')/f(t))^-27
            want = k["v"] * pow(ev(tp) * pow(ev(t), -1, p) % p, -27, p) % p
            if vals[tp] != want:
                bad += 1
    print("scan: (kernel, t') pairs with recorded non-zero kernels", pairs, "; violations of val(t') = val(t) (f(t')/f(t))^-27:", bad,
          "; zero or null values at non-zero kernels:", nz_zero, "; recorded-zero kernels zero at every t':", zero_ok)
