"""Exploratory end-to-end composition on the l1c1-cost run-1 targets (post hoc; not preregistered).
Per measured target: front = every pipeline phase except descent (diagnostic-priced bitop/v1, lower bound,
graph-container / RREF-bookkeeping / PRNG-internal counts are null); descent = counted cost to K=2 verified
successes (targets.tsv C_base / C_l1c1, learning RREF at its upper bound). Rho = negation batch 1 expected cost,
scaled from rho-fold's Run50 expectation by sqrt(l/l50) (same p, same per-step price).
Usage: python3 -I compose.py RUN1_SCRATCH TARGETS_TSV OUT_JSON"""
import gzip, json, math, os, statistics, sys
S, T, OUT = sys.argv[1:]
L50 = 263807419614139553; EIT50 = 4.579e8
RHO = {"neg_b1_registered": 338229, "neg_b1_karatsuba": 213699}
rows = [l.rstrip("\n").split("\t") for l in open(T)]; h = rows[0]; c = {k: i for i, k in enumerate(h)}
by_sha = {r[c["public_sha256"]]: r for r in rows[1:] if r[c["tag"]] == "primary"}
measured = [int(x) for x in open(os.path.join(S, "out/measured.txt"))]
per = []
for i in measured:
    d = os.path.join(S, f"out/t{i:04d}")
    ps = json.load(open(os.path.join(d, "pipeline.summary.json")))
    r = by_sha[ps["public_sha256"]]
    ph = {p["phase"]: int(p["diagnostic_priced_bitops"]) for p in ps["phases"]}
    front = sum(v for k, v in ph.items() if k != "descent")
    l = json.load(open(os.path.join(S, f"targets/p1009/public-{i:04d}/public.json")))["l"]
    eit = EIT50 * math.sqrt(l / L50)
    e = {"index": i, "l": l, "front": front, "relations": ph["relations"], "linear_algebra": ph["linear_algebra"],
         "descent_base": int(r[c["C_base"]]), "descent_l1c1": int(r[c["C_l1c1"]]), "rho_E_iter": eit}
    e["ic_base"] = e["front"] + e["descent_base"]; e["ic_l1c1"] = e["front"] + e["descent_l1c1"]
    for k, v in RHO.items():
        e[f"rho_{k}"] = eit * v
    per.append(e)
def summ(key_ic, key_rho):
    rat = [p[key_ic] / p[key_rho] for p in per]
    agg = sum(p[key_ic] for p in per) / sum(p[key_rho] for p in per)
    return {"ratio_of_sums": agg, "median": statistics.median(rat), "min": min(rat), "max": max(rat)}
out = {"schema": "e2e-l1c1.compose/v1", "pcc": "unverified", "status": "exploratory post-hoc composition of run-1 data",
       "targets": len(per),
       "mean_bitops": {k: statistics.fmean(p[k] for p in per) for k in ["relations", "linear_algebra", "front", "descent_base", "descent_l1c1", "ic_base", "ic_l1c1", "rho_neg_b1_registered", "rho_neg_b1_karatsuba"]},
       "descent_share": {"base": statistics.fmean(p["descent_base"] / p["ic_base"] for p in per), "l1c1": statistics.fmean(p["descent_l1c1"] / p["ic_l1c1"] for p in per)},
       "end_to_end_l1c1_over_base": sum(p["ic_l1c1"] for p in per) / sum(p["ic_base"] for p in per),
       "distance_to_rho_w0": {f"{a}/{b}": summ(a, f"rho_{b}") for a in ["ic_base", "ic_l1c1"] for b in RHO}}
json.dump(out, open(OUT, "w"), indent=1)
json.dump(per, open(OUT.replace(".json", ".per-target.json"), "w"))
print(json.dumps(out, indent=1))
