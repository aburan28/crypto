#!/usr/bin/env python3
"""Analysis fixed in PROTOCOL.md section 5. Usage:
  analyze.py MAIN1.jsonl[,MAIN2.jsonl...] CLEAN.jsonl|- C3.jsonl|- > analysis.json (also writes analysis.json)
Cost = cantor_mul + 10 cantor_inv + rel_mul + KAPPA*la_mul (la_mul includes la_sge). Rho: cantor_mul + 10 cantor_inv.
Bootstraps (B=2000, seed 20261122): RUN level (keys resampled within q) and CURVE level (curves resampled within q,
all their runs kept). Percentile 95% intervals.
"""
import json, math, random, sys
from collections import defaultdict

mains = sys.argv[1].split(",")
CLEAN = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] != "-" else None
C3 = sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] != "-" else None
A_, SCAN, ALG, FULL, RHO = "Q_diem_2lp+alg+sge(8,3)", "Q_diem_2lp", "Q_diem_2lp+alg", "Q_diem_full", "Q_rho_neg"
ARMS = [A_, SCAN, ALG, FULL]
B = 2000
SQ = math.sqrt(math.pi / 4)

def load(paths):
    rows = []
    for p in paths:
        rows += [json.loads(l) for l in open(p)]
    return rows

rows = load(mains)
inst = {(r["p"], r["curve_seed"]): r for r in rows if r.get("kind") == "instance" and r.get("family") == "quartic"}
runs = [r for r in rows if r.get("kind") == "run" and r.get("family") == "quartic"]
skips = {(r["p"], r["curve_seed"], r["seed"]): r for r in rows if r.get("kind") == "skip"}
key = lambda r: (r["p"], r["curve_seed"], r["seed"])
by = defaultdict(dict)
for r in runs:
    by[r["arm"]][key(r)] = r
keys = sorted(by[A_])
QS = sorted({k[0] for k in keys})
mean = lambda v: sum(v) / len(v)

def pic(r): return r["cantor_mul"] + 10 * r["cantor_inv"]
def cost(r, kap): return pic(r) + r.get("rel_mul", 0) + kap * r.get("la_mul", 0)

# ---- rho: measured where run, expected elsewhere (model fixed before data)
meas = by[RHO]
step_cost = [pic(r) / r["steps"] for k, r in meas.items() if k[0] >= 16411]
step_wall = [r["wall_ns"] / r["steps"] for k, r in meas.items() if k[0] >= 16411]
c_step = mean(step_cost) if step_cost else None
w_step = mean(step_wall) if step_wall else None
def rho_exp_steps(k): return SQ * math.sqrt(inst[(k[0], k[1])]["r"])
rho_val, rho_wall, rho_src = {}, {}, {}
for k in keys:
    if k in meas:
        rho_val[k], rho_wall[k], rho_src[k] = pic(meas[k]), meas[k]["wall_ns"], "measured"
    else:
        rho_val[k] = rho_exp_steps(k) * c_step if c_step else float("nan")
        rho_wall[k] = rho_exp_steps(k) * w_step if w_step else float("nan")
        rho_src[k] = "expected"
rho_model_exp = {k: rho_exp_steps(k) * c_step for k in meas} if c_step else {}
L10 = 1.73

# ---- per-key value tables
def tab(f, arm=A_): return {k: f(by[arm][k]) for k in keys if k in by[arm]}
V = {
    "total3": tab(lambda r: cost(r, 3)), "total9": tab(lambda r: cost(r, 9)),
    "pic": tab(pic), "rel": tab(lambda r: r["rel_mul"]), "la": tab(lambda r: r["la_mul"]),
    "la3": tab(lambda r: 3 * r["la_mul"]),
    "enum": tab(lambda r: r["rel_enum_mul"]), "decomp": tab(lambda r: r["rel_decomp_mul"]),
    "wall": tab(lambda r: r["wall_ns"]),
    "core_rows": tab(lambda r: r["core_rows"]),
    "weight": tab(lambda r: r["sge_nnz_out"] / r["sge_rows_out"]),
    "rho": rho_val, "rho_wall": rho_wall,
    "scan3": tab(lambda r: cost(r, 3), SCAN), "alg3": tab(lambda r: cost(r, 3), ALG), "full3": tab(lambda r: cost(r, 3), FULL),
    "scan9": tab(lambda r: cost(r, 9), SCAN), "full9": tab(lambda r: cost(r, 9), FULL),
    "full_wall": tab(lambda r: r["wall_ns"], FULL), "scan_wall": tab(lambda r: r["wall_ns"], SCAN),
}
V["ratio3"] = {k: V["total3"][k] / V["rho"][k] for k in keys}

rng = random.Random(20261122)
curves_of = defaultdict(lambda: defaultdict(list))
for k in keys: curves_of[k[0]][k[1]].append(k)

def draws(qs, mode):
    out = {}
    for q in qs:
        if mode == "point":
            out[q] = [k for k in keys if k[0] == q]
        elif mode == "run":
            ks = [k for k in keys if k[0] == q]
            out[q] = [ks[rng.randrange(len(ks))] for _ in ks]
        else:
            cs = list(curves_of[q]); sel = [cs[rng.randrange(len(cs))] for _ in cs]
            out[q] = [k for c in sel for k in curves_of[q][c]]
    return out

def slope(xs, ys):
    mx, my = mean(xs), mean(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)

def stat_exp(name, qs):
    return lambda d: slope([math.log(q) for q in qs], [math.log(mean([V[name][k] for k in d[q]])) for q in qs])
def stat_ratio_exp(num, den, qs):
    return lambda d: slope([math.log(q) for q in qs], [math.log(mean([V[num][k] for k in d[q]]) / mean([V[den][k] for k in d[q]])) for q in qs])
def stat_ratio(num, den, q):
    return lambda d: mean([V[num][k] for k in d[q]]) / mean([V[den][k] for k in d[q]])
def stat_mean(name, q):
    return lambda d: mean([V[name][k] for k in d[q]])

def boot(fn, qs):
    est = fn(draws(qs, "point"))
    res = {"est": est}
    for mode in ("run", "curve"):
        bs = sorted(fn(draws(qs, mode)) for _ in range(B))
        res[mode] = [bs[int(0.025 * B)], bs[int(0.975 * B) - 1]]
    return res

W_MAIN = [q for q in QS if q >= 8209]
W_ALL = QS
W_TOP = [q for q in QS if q >= 65537]
A = {"primes": QS, "n_runs_by_q": {q: len([k for k in keys if k[0] == q]) for q in QS},
     "n_curves_by_q": {q: len(curves_of[q]) for q in QS},
     "windows": {"main": W_MAIN, "all": W_ALL, "top3": W_TOP},
     "rho_model": {"c_step_fpm_per_step": c_step, "w_step_ns_per_step": w_step,
                   "rho_rows_measured_by_q": {q: len([k for k in meas if k[0] == q]) for q in QS},
                   "measured_over_model_cost_by_q": {q: mean([pic(meas[k]) for k in meas if k[0] == q]) / mean([rho_model_exp[k] for k in meas if k[0] == q]) for q in QS if any(k[0] == q for k in meas)} if c_step else None,
                   "measured_steps_over_0.886sqrt_r_by_q": {q: mean([meas[k]["steps"] / rho_exp_steps(k) for k in meas if k[0] == q]) for q in QS if any(k[0] == q for k in meas)},
                   "per_step_cost_by_q": {q: mean([pic(meas[k]) / meas[k]["steps"] for k in meas if k[0] == q]) for q in QS if any(k[0] == q for k in meas)},
                   "L10_overprice_factor": L10}}
# Q1: certification
bad = [{"arm": a, "key": list(k)} for a in ARMS + [RHO] for k, r in by[a].items() if not (r.get("certified") and r.get("ok"))]
A["Q1"] = {"runs_total": len(runs), "runs_by_arm": {a: len(by[a]) for a in ARMS + [RHO]}, "not_certified": bad,
           "fallbacks": sum(r.get("decomp_fallbacks", 0) for a in (ALG, A_) for r in by[a].values()),
           "exhausted": [list(key(r)) for r in runs if r.get("exhausted")]}
if C3:
    old = load([C3])
    oi = {(r["p"], r["curve_seed"]): r for r in old if r.get("kind") == "instance" and r.get("family") == "quartic"}
    orn = {(r["arm"],) + key(r): r for r in old if r.get("kind") == "run" and r.get("family") == "quartic"}
    cmpf = ["certified", "ok", "group_ops", "cantor_mul", "cantor_inv", "rel_mul", "rel_add", "la_mul", "la_add", "fb_cols", "trials",
            "relations", "rels_by_lp", "decomp_trials", "core_rows", "core_cols", "attempts", "rel_enum_mul", "rel_decomp_mul", "la_sge_mul"]
    common = [k for k in inst if k in oi]
    same_inst = all(all(oi[k][f] == inst[k][f] for f in ("f", "order", "r", "h", "n_points")) for k in common)
    n = same = 0; diffs = []
    for a in ARMS:
        for k, r in by[a].items():
            o = orn.get((a,) + k)
            if o is None: continue
            n += 1
            d = [f for f in cmpf if (f in r or f in o) and r.get(f) != o.get(f)]
            if d: diffs.append({"arm": a, "key": list(k), "fields": d})
            else: same += 1
    A["Q1"]["c3_crosscheck"] = {"instances_common": len(common), "instances_identical": same_inst,
                                "rows_compared": n, "rows_identical": same, "differences": diffs[:20],
                                "q_common": sorted({k[0] for k in common})}
# per-q table
def ci_pair(num, den, q): return boot(stat_ratio(num, den, q), [q])
A["cells"] = []
for q in QS:
    ks = [k for k in keys if k[0] == q]
    c = {"p": q, "runs": len(ks), "curves": len(curves_of[q]),
         "orders_h": sorted({inst[(q, k[1])]["h"] for k in ks}),
         "mean_pic": mean([V["pic"][k] for k in ks]), "mean_rel": mean([V["rel"][k] for k in ks]),
         "mean_rel_enum": mean([V["enum"][k] for k in ks]), "mean_rel_decomp": mean([V["decomp"][k] for k in ks]),
         "mean_la_mul": mean([V["la"][k] for k in ks]), "mean_total3": mean([V["total3"][k] for k in ks]),
         "mean_total9": mean([V["total9"][k] for k in ks]), "mean_wall_s": mean([V["wall"][k] for k in ks]) / 1e9,
         "mean_core_rows": mean([V["core_rows"][k] for k in ks]), "mean_weight": mean([V["weight"][k] for k in ks]),
         "mean_scan3": mean([V["scan3"][k] for k in ks]), "mean_full3": mean([V["full3"][k] for k in ks]),
         "mean_full_wall_s": mean([V["full_wall"][k] for k in ks]) / 1e9, "mean_scan_wall_s": mean([V["scan_wall"][k] for k in ks]) / 1e9,
         "rho_src": {s: len([k for k in ks if rho_src[k] == s]) for s in ("measured", "expected")},
         "mean_rho": mean([V["rho"][k] for k in ks]), "mean_rho_wall_s": mean([V["rho_wall"][k] for k in ks]) / 1e9,
         "ratio3": ci_pair("total3", "rho", q)}
    c["ratio3_L10"] = {m: ([v * L10 for v in c["ratio3"][m]] if m != "est" else c["ratio3"][m] * L10) for m in ("est", "run", "curve")}
    V_tmp = None
    c["ratio9"] = None
    A["cells"].append(c)
V["ratio9src"] = None
# ratio at kappa 9 (continuity with C3)
V["_r9"] = {k: V["total9"][k] / V["rho"][k] for k in keys}
for c in A["cells"]:
    q = c["p"]; ks = [k for k in keys if k[0] == q]
    c["ratio9"] = mean([V["total9"][k] for k in ks]) / mean([V["rho"][k] for k in ks])
    c["wall_ratio"] = mean([V["wall"][k] for k in ks]) / mean([V["rho_wall"][k] for k in ks])
# exponents
EX = {}
for name in ("total3", "total9", "pic", "rel", "enum", "decomp", "la", "la3", "wall", "rho", "rho_wall", "core_rows", "weight", "scan3", "full3", "full_wall"):
    for wn, w in (("main", W_MAIN), ("all", W_ALL), ("top3", W_TOP)):
        if len(w) >= 2:
            EX[f"{name}|{wn}"] = boot(stat_exp(name, w), w)
EX["ratio3_slope|main"] = boot(stat_ratio_exp("total3", "rho", W_MAIN), W_MAIN)
EX["ratio3_slope|all"] = boot(stat_ratio_exp("total3", "rho", W_ALL), W_ALL)
A["exponents"] = EX
# local (consecutive) exponents
loc = []
for a, b in zip(QS, QS[1:]):
    row = {"from": a, "to": b}
    for name in ("total3", "la", "rel", "pic", "enum", "rho", "wall"):
        row[name] = boot(stat_exp(name, [a, b]), [a, b])
    loc.append(row)
A["local"] = loc
# phase shares at the largest q
qt = QS[-1]; ks = [k for k in keys if k[0] == qt]
tot = mean([V["total3"][k] for k in ks])
A["shares_top"] = {"p": qt, "pic": mean([V["pic"][k] for k in ks]) / tot, "rel": mean([V["rel"][k] for k in ks]) / tot,
                   "la3": mean([V["la3"][k] for k in ks]) / tot, "enum_of_rel": mean([V["enum"][k] for k in ks]) / mean([V["rel"][k] for k in ks])}
A["shares_by_q"] = {q: {"pic": mean([V["pic"][k] for k in keys if k[0] == q]) / mean([V["total3"][k] for k in keys if k[0] == q]),
                        "rel": mean([V["rel"][k] for k in keys if k[0] == q]) / mean([V["total3"][k] for k in keys if k[0] == q]),
                        "la3": mean([V["la3"][k] for k in keys if k[0] == q]) / mean([V["total3"][k] for k in keys if k[0] == q])} for q in QS}
# clean wall rerun
if CLEAN:
    cr = load([CLEAN])
    cruns = [r for r in cr if r.get("kind") == "run" and r.get("family") == "quartic"]
    cby = defaultdict(dict)
    for r in cruns: cby[r["arm"]][key(r)] = r
    same = n = 0; diffs = []
    for k, r in cby[A_].items():
        if k in by[A_]:
            n += 1
            o = by[A_][k]
            d = [f for f in ("cantor_mul", "cantor_inv", "rel_mul", "la_mul", "relations", "core_rows", "attempts") if o[f] != r[f]]
            if d: diffs.append({"key": list(k), "fields": d})
            else: same += 1
    cq = sorted({k[0] for k in cby[A_]})
    cw = {k: cby[A_][k]["wall_ns"] for k in cby[A_]}
    ckeys = sorted(cw)
    ccur = defaultdict(lambda: defaultdict(list))
    for k in ckeys: ccur[k[0]][k[1]].append(k)
    def cexp(sel):
        return slope([math.log(q) for q in cq], [math.log(mean([cw[k] for k in sel[q]])) for q in cq])
    est = cexp({q: [k for k in ckeys if k[0] == q] for q in cq})
    out = {"est": est}
    for mode in ("run", "curve"):
        bs = []
        for _ in range(B):
            sel = {}
            for q in cq:
                ks_ = [k for k in ckeys if k[0] == q]
                if mode == "run": sel[q] = [ks_[rng.randrange(len(ks_))] for _ in ks_]
                else:
                    cs = list(ccur[q]); ch = [cs[rng.randrange(len(cs))] for _ in cs]
                    sel[q] = [k for c in ch for k in ccur[q][c]]
            bs.append(cexp(sel))
        bs.sort(); out[mode] = [bs[int(0.025 * B)], bs[int(0.975 * B) - 1]]
    A["clean_wall"] = {"primes": cq, "runs": {q: len([k for k in ckeys if k[0] == q]) for q in cq},
                       "mean_wall_s": {q: mean([cw[k] for k in ckeys if k[0] == q]) / 1e9 for q in cq},
                       "mean_wall_s_contended_same_keys": {q: mean([by[A_][k]["wall_ns"] for k in ckeys if k in by[A_] and k[0] == q]) / 1e9 for q in cq},
                       "wall_exponent": out, "counts_identical_to_main": same, "pairs": n, "diffs": diffs[:20]}
json.dump(A, open("analysis.json", "w"), indent=1, default=str)
print("ok", len(runs), QS)
