"""lacscale analysis (PROTOCOL.md section 5). Every output is [pcc:unverified].
Arm A: the committed rankskip results.tsv. Arm B: this run's results.tsv. Rows are paired by (p, index).
Usage: python3 -I analyze.py A_TSV B_TSV OUT_JSON"""
import json, math, random, sys

TA, TB, OUT = sys.argv[1:]
def load(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    h = {k: i for i, k in enumerate(rows[0])}
    return {(int(r[h["p"]]), int(r[h["index"]])): {k: r[i] for k, i in h.items()} for r in rows[1:]}
A, Bm = load(TA), load(TB)
assert set(A) == set(Bm) and len(A) == 96, "rows are not the 96 ladder rows"
SIZES = [383, 661, 1009, 1511]; NB = 20000; SEED = 20261212
L50, EIT50 = 263807419614139553, 4.579e8
def fp_add(b): return 13 * b
def fp_mul(b): return 2 * (b * b + 5 * b * (b - 1)) + fp_add(b)
def fp_inv(b): return 2 * b * fp_add(b)
RHO = {"rho_neg_b1_registered": lambda b: 245 * fp_mul(b) + 216 * fp_add(b) + fp_inv(b) + 6199,
       "rho_neg_b1_karatsuba": lambda b: 139 * fp_mul(b) + 261 * fp_add(b) + fp_inv(b) + 6199}
assert RHO["rho_neg_b1_registered"](10) == 338229 and RHO["rho_neg_b1_karatsuba"](10) == 213699
NORM = {p: fp_mul(p.bit_length()) / fp_mul(10) for p in SIZES}
K9 = ["model", "factor_base", "relations", "linear_algebra", "descent", "verification", "unattributed", "walk", "transport"]
def rec(r):
    ph = {k: int(r[k]) for k in K9}; front = sum(v for k, v in ph.items() if k != "descent")
    return {"l": int(r["l"]), "linear_algebra": ph["linear_algebra"], "front": front, "total": front + ph["descent"]}
for k in A:
    assert A[k]["exit"] == "0" and A[k]["ready"] == "1" and Bm[k]["exit"] == "0" and Bm[k]["ready"] == "1", k
    assert A[k]["l"] == Bm[k]["l"] and A[k]["public_sha256"] == Bm[k]["public_sha256"], k
    assert all(A[k][f] == Bm[k][f] for f in K9 if f != "linear_algebra"), ("PHASES", k)
pairs = {p: sorted(i for (q, i) in A if q == p) for p in SIZES}
ra = {k: rec(v) for k, v in A.items()}; rb = {k: rec(v) for k, v in Bm.items()}
PH = ["linear_algebra", "front", "total"]
prA = {k: int(v["rank_products_A"]) for k, v in Bm.items()}; prB = {k: int(v["rank_products_B"]) for k, v in Bm.items()}

def mean(xs): return sum(xs) / len(xs)
def slope(xs, ys):
    mx, my = mean(xs), mean(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
def stats(sel):
    out = {}
    keys = [(p, i) for p in SIZES for i in sel[p]]
    for k in PH:
        out[f"R_{k}"] = sum(rb[q][k] for q in keys) / sum(ra[q][k] for q in keys)
    out["R_rank_products"] = sum(prB[q] for q in keys) / sum(prA[q] for q in keys)
    ll = {p: math.log(mean([ra[(p, i)]["l"] for i in sel[p]])) for p in SIZES}
    for arm, R in (("A", ra), ("B", rb)):
        for k in PH:
            m = {p: math.log(mean([R[(p, i)][k] for i in sel[p]])) for p in SIZES}
            out[f"alpha_{k}_{arm}"] = slope([ll[p] for p in SIZES], [m[p] for p in SIZES])
            out[f"alpha_{k}@top_{arm}"] = (m[1511] - m[1009]) / (ll[1511] - ll[1009])
            out[f"alpha_{k}~norm_{arm}"] = slope([ll[p] for p in SIZES], [m[p] - math.log(NORM[p]) for p in SIZES])
    for k in PH:
        out[f"delta_alpha_{k}"] = out[f"alpha_{k}_A"] - out[f"alpha_{k}_B"]
        for p in SIZES:
            out[f"R_{k}@{p}"] = sum(rb[(p, i)][k] for i in sel[p]) / sum(ra[(p, i)][k] for i in sel[p])
    for p in SIZES:
        out[f"R_rank_products@{p}"] = sum(prB[(p, i)] for i in sel[p]) / sum(prA[(p, i)] for i in sel[p])
    return out

point = stats(pairs)
rng = random.Random(SEED); boots = {k: [] for k in point}
for _ in range(NB):
    sel = {p: [pairs[p][rng.randrange(len(pairs[p]))] for _ in pairs[p]] for p in SIZES}
    for k, v in stats(sel).items(): boots[k].append(v)
def ci(v):
    v = sorted(v); return [v[int(0.025 * len(v))], v[int(0.975 * len(v)) - 1]]
def cls(lo, hi, t): return "BELOW" if hi < t else ("ABOVE" if lo > t else "CONSISTENT")
est = {}
for k in point:
    lo, hi = ci(boots[k]); e = {"point": point[k], "ci95": [lo, hi]}
    if k.startswith("alpha_"): e["vs_cube_root_1_3"] = cls(lo, hi, 1 / 3); e["vs_rho_1_2"] = cls(lo, hi, 0.5)
    est[k] = e
lo, hi = est["R_linear_algebra"]["ci95"]
verdict = "MATERIAL-REDUCTION" if hi < 0.8 else "REDUCES" if hi < 1.0 else "INCREASES" if lo > 1.0 else "INCONCLUSIVE"
per = {}
for p in SIZES:
    b = p.bit_length(); e = {"bits_p": b, "n": len(pairs[p]),
        "checks": sum(int(Bm[(p, i)]["n_checks"]) for i in pairs[p]), "prechecks": sum(int(Bm[(p, i)]["n_precheck"]) for i in pairs[p]),
        "lanczos_attempts": sum(int(Bm[(p, i)]["n_attempts"]) for i in pairs[p]),
        "mean_linear_algebra_A": mean([ra[(p, i)]["linear_algebra"] for i in pairs[p]]), "mean_linear_algebra_B": mean([rb[(p, i)]["linear_algebra"] for i in pairs[p]]),
        "mean_total_A": mean([ra[(p, i)]["total"] for i in pairs[p]]), "mean_total_B": mean([rb[(p, i)]["total"] for i in pairs[p]]),
        "mean_cpu_s_A": mean([float(A[(p, i)]["cpu_s"]) for i in pairs[p]]),
        "mean_cpu_s_B_indicative": mean([float(Bm[(p, i)]["cpu_s"]) for i in pairs[p]])}
    e["cpu_ratio_B_over_A_indicative"] = e["mean_cpu_s_B_indicative"] / e["mean_cpu_s_A"]
    for name, step in RHO.items():
        rho = sum(EIT50 * math.sqrt(rb[(p, i)]["l"] / L50) * step(b) for i in pairs[p])
        e["distance_total_B_over_" + name] = sum(rb[(p, i)]["total"] for i in pairs[p]) / rho
    per[str(p)] = e
json.dump({"schema": "lacscale.analysis/v1", "pcc": "unverified", "primary": "R_linear_algebra", "bootstrap_seed": SEED,
           "resamples": NB, "verdict": verdict, "estimates": est, "per_size": per}, open(OUT, "w"), indent=1)
print(verdict)
