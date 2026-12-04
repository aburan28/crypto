"""ladder analysis, amendment 1 (amendment-1/AMENDMENT.md). Every output is [pcc:unverified].
As the frozen analyze.py, except: rho is priced per target at b = bits(p), and width-normalized exponents are added.
Usage: python3 -I analyze.py RESULTS_TSV OUT_JSON"""
import json, math, random, sys

TSV, OUT = sys.argv[1:]
rows = [l.rstrip("\n").split("\t") for l in open(TSV)]
h = rows[0]; c = {k: i for i, k in enumerate(h)}; rows = rows[1:]
SIZES = [383, 661, 1009, 1511]; MIN_OK = 12; B = 20000; SEED = 20261208
PH = ["relations", "linear_algebra", "factor_base", "descent", "front", "total"]
L50, EIT50 = 263807419614139553, 4.579e8
def fp_add(b): return 2 * 5 * b + 3 * b
def fp_mul(b): return 2 * (b * b + 5 * b * (b - 1)) + fp_add(b)
def fp_inv(b): return 2 * b * fp_add(b)
BOOK = 6199  # width-independent bookkeeping per step (rho-fold: 338229 - 332030)
RHO = {"rho_neg_b1_registered": lambda b: 245 * fp_mul(b) + 216 * fp_add(b) + fp_inv(b) + BOOK,
       "rho_neg_b1_karatsuba": lambda b: 139 * fp_mul(b) + 261 * fp_add(b) + fp_inv(b) + BOOK}
assert RHO["rho_neg_b1_registered"](10) == 338229 and RHO["rho_neg_b1_karatsuba"](10) == 213699
def bits(p): return p.bit_length()

def rec(r):
    ph = {k: int(r[c[k]]) for k in ["model", "factor_base", "relations", "linear_algebra", "descent", "verification", "unattributed", "walk", "transport"]}
    front = sum(v for k, v in ph.items() if k != "descent")
    return {"l": int(r[c["l"]]), "relations": ph["relations"], "linear_algebra": ph["linear_algebra"], "factor_base": ph["factor_base"],
            "descent": ph["descent"], "front": front, "total": front + ph["descent"], "cpu": float(r[c["cpu_s"]]),
            "b_count": int(r[c["b_count"]]), "rank": int(r[c["rank"]])}

NORM = {p: fp_mul(bits(p)) / fp_mul(10) for p in SIZES}
ok = {p: [] for p in SIZES}; n_all = {p: 0 for p in SIZES}; fails = {p: [] for p in SIZES}
for r in rows:
    p = int(r[c["p"]]); n_all[p] += 1
    if r[c["exit"]] == "0" and r[c["ready"]] == "1":
        ok[p].append(rec(r))
    else:
        fails[p].append({"index": int(r[c["index"]]), "exit": r[c["exit"]], "ready": r[c["ready"]], "b_count": r[c["b_count"]]})
used = [p for p in SIZES if len(ok[p]) >= MIN_OK]

def mean(xs): return sum(xs) / len(xs)
def slope(xs, ys):
    mx, my = mean(xs), mean(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
def stats(sample):
    out = stats_raw(sample)
    ll = {p: math.log(mean([t["l"] for t in sample[p]])) for p in used}
    for k in PH:
        m = {p: math.log(mean([t[k] for t in sample[p]]) / NORM[p]) for p in used}
        out[k + "~norm"] = slope([ll[p] for p in used], [m[p] for p in used])
    return out
def stats_raw(sample):
    out = {}
    ll = {p: math.log(mean([t["l"] for t in sample[p]])) for p in used}
    for k in PH:
        m = {p: math.log(mean([t[k] for t in sample[p]])) for p in used}
        out[k] = slope([ll[p] for p in used], [m[p] for p in used])
        out[k + "@top"] = (m[1511] - m[1009]) / (ll[1511] - ll[1009]) if {1009, 1511} <= set(used) else float("nan")
    return out

res = {"schema": "ladder.analysis.a1/v1", "width_norm": {str(p): NORM[p] for p in SIZES}, "pcc": "unverified", "sizes_used": used,
       "n": {str(p): {"rows": n_all[p], "ok": len(ok[p])} for p in SIZES}, "failures": {str(p): fails[p] for p in SIZES}}
if len(used) < 3:
    res["verdict"] = "INSUFFICIENT"
else:
    point = stats(ok)
    rng = random.Random(SEED); boots = {k: [] for k in point}
    for _ in range(B):
        s = {p: [ok[p][rng.randrange(len(ok[p]))] for _ in ok[p]] for p in used}
        for k, v in stats(s).items(): boots[k].append(v)
    def ci(v):
        v = sorted(x for x in v if not math.isnan(x))
        return [v[int(0.025 * len(v))], v[int(0.975 * len(v)) - 1]] if v else [None, None]
    def cls(lo, hi, t):
        if lo is None: return "NA"
        return "BELOW" if hi < t else ("ABOVE" if lo > t else "CONSISTENT")
    ex = {}
    for k in point:
        lo, hi = ci(boots[k])
        ex[k] = {"point": point[k], "ci95": [lo, hi], "vs_cube_root_1_3": cls(lo, hi, 1 / 3), "vs_rho_1_2": cls(lo, hi, 0.5)}
    res["exponents_in_l"] = ex
    res["alpha_star_phase"] = max(["relations", "linear_algebra", "factor_base", "descent"], key=lambda k: point[k])
    per = {}
    for p in used:
        t = ok[p]; L = mean([x["l"] for x in t])
        e = {"bits_p": bits(p), "rho_step_registered": RHO["rho_neg_b1_registered"](bits(p)), "rho_step_karatsuba": RHO["rho_neg_b1_karatsuba"](bits(p)), "mean_l": L, "mean_cpu_s": mean([x["cpu"] for x in t]), "mean_b_count": mean([x["b_count"] for x in t]), "mean_rank": mean([x["rank"] for x in t])}
        for k in PH: e["mean_" + k] = mean([x[k] for x in t])
        for name, step in RHO.items():
            rho = sum(EIT50 * math.sqrt(x["l"] / L50) * step(bits(p)) for x in t)
            e["distance_total_over_" + name] = sum(x["total"] for x in t) / rho
        e["shares"] = {k: e["mean_" + k] / e["mean_total"] for k in ["relations", "linear_algebra", "factor_base", "descent"]}
        per[str(p)] = e
    res["per_size"] = per
    res["verdict"] = "MEASURED"
json.dump(res, open(OUT, "w"), indent=1)
