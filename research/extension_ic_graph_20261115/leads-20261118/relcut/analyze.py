"""relcut analysis (frozen; PROTOCOL.md section 5). Every output is [pcc:unverified].
Arm A = the qsplit baseline (CROSSMUL unset); arm B = CROSSMUL=1. Paired by (stratum, index).
Primary endpoint R_relations = Sum relations(B) / Sum relations(A); the lacscale verdict rule applies.
R_relations is reported per ladder prime (F1). The held-out p1009 cohort (F2) marks its dev targets (dev=1).
Usage: python3 -I analyze.py RESULTS_TSV COMPOSE_PER_TARGET_JSON OUT_JSON"""
import json, math, os, random, sys

TR, TC, OUT = sys.argv[1:]
NB = 20000; SEED = 20261204
SMOKE = os.environ.get("RELCUT_SMOKE") == "1"   # pre-freeze smoke only; the frozen run never sets it
STRATA = ["heldout-1009", "ladder-383", "ladder-661", "ladder-1009", "ladder-1511"]
PREDICTION = "R_relations ~ 0.985 at p1009 (dev t0000/t0001 0.986/0.984); expected to vary across the ladder as fp.inv scales with bits(p). The verdict comes from the rule, not from this prediction."

rows = [l.rstrip("\n").split("\t") for l in open(TR) if l.strip()]
H = {k: i for i, k in enumerate(rows[0])}
R = [{k: r[i] for k, i in H.items()} for r in rows[1:]]
for r in R:
    r["key"] = f"{r['stratum']}-{r['p']}"
    for k in ("index", "relations_A", "relations_B", "front_A", "front_B", "descent", "linear_algebra", "p", "dev", "exit_A", "exit_B"):
        r[k] = int(r[k])
    r["total_A"] = r["front_A"] + r["descent"]; r["total_B"] = r["front_B"] + r["descent"]
    assert r["exit_A"] == 0 and r["exit_B"] == 0, ("non-zero exit", r["stratum"], r["index"])
    assert r["relations_A"] > 0 and r["relations_B"] > 0, ("empty relations", r["index"])
by = {s: [r for r in R if r["key"] == s] for s in STRATA}
if not SMOKE:
    assert [len(by[s]) for s in STRATA] == [128, 24, 24, 24, 24], ("not the registered target list", {s: len(by[s]) for s in STRATA})
else:
    assert all(by[s] for s in STRATA), ("smoke: every stratum needs at least one target", {s: len(by[s]) for s in STRATA})

def ratio(sel, num, den): return sum(r[num] for r in sel) / sum(r[den] for r in sel)
METRICS = {"R_relations": ("relations_B", "relations_A"), "R_front": ("front_B", "front_A"), "R_total": ("total_B", "total_A")}

def stats(sel):
    allr = [r for s in STRATA for r in sel[s]]
    out = {k: ratio(allr, *v) for k, v in METRICS.items()}
    # R_relations excluding the marked held-out dev targets (F2)
    nd = [r for r in allr if not r["dev"]]
    out["R_relations_no_dev"] = ratio(nd, "relations_B", "relations_A")
    for s in STRATA:
        for k, v in METRICS.items():
            out[f"{k}@{s}"] = ratio(sel[s], *v)
    return out

point = stats(by)
rng = random.Random(SEED); boots = {k: [] for k in point}
for _ in range(NB):
    sel = {s: [by[s][rng.randrange(len(by[s]))] for _ in by[s]] for s in STRATA}
    for k, v in stats(sel).items(): boots[k].append(v)
def ci(v):
    v = sorted(v); return [v[int(0.025 * len(v))], v[int(0.975 * len(v)) - 1]]
def verdict(lo, hi): return "MATERIAL-REDUCTION" if hi < 0.8 else "REDUCES" if hi < 1.0 else "INCREASES" if lo > 1.0 else "INCONCLUSIVE"
est = {k: {"point": point[k], "ci95": ci(boots[k])} for k in point}
for k in list(est):
    if k.startswith("R_relations"): est[k]["verdict"] = verdict(*est[k]["ci95"])

# end-to-end composition (F; outside tables A-C): each held-out front composed with the frozen l1c1 descent
# (compose.per-target.json descent_l1c1, matched by index; not credited any saving).
comp = {int(c["index"]): c for c in json.load(open(TC))}
held = by["heldout-1009"]
tri = [(r["front_A"], r["front_B"], int(comp[r["index"]]["descent_l1c1"])) for r in held if r["index"] in comp]
e2e = {"n": len(tri),
       "R_e2e_compose_heldout": sum(b + d for _, b, d in tri) / sum(a + d for a, _, d in tri),
       "descent_share_compose_heldout_A": sum(d for _, _, d in tri) / sum(a + d for a, _, d in tri)}

# distance to rho (lower-bound model as in ladder amendment 1 / lacscale): the distance remaining, not a ranking (section 5a).
L50, EIT50 = 263807419614139553, 4.579e8
def fp_add(b): return 13 * b
def fp_mul(b): return 2 * (b * b + 5 * b * (b - 1)) + fp_add(b)
def fp_inv(b): return 2 * b * fp_add(b)
RHO = {"registered": lambda b: 245 * fp_mul(b) + 216 * fp_add(b) + fp_inv(b) + 6199,
       "karatsuba": lambda b: 139 * fp_mul(b) + 261 * fp_add(b) + fp_inv(b) + 6199}
assert RHO["registered"](10) == 338229 and RHO["karatsuba"](10) == 213699
def lof(r): return int(r["l"])
dist = {}
for s in STRATA:
    sel = by[s]; b = sel[0]["p"].bit_length()
    for name, step in RHO.items():
        rho = sum(EIT50 * math.sqrt(lof(r) / L50) * step(b) for r in sel)
        for arm in ("A", "B"):
            dist[f"{s}/total_{arm}/rho_{name}"] = sum(r[f"total_{arm}"] for r in sel) / rho

per = {}
for s in STRATA:
    sel = by[s]; b = sel[0]["p"].bit_length()
    per[s] = {"bits_p": b, "n": len(sel), "n_dev": sum(r["dev"] for r in sel),
              "mean_relations_A": sum(r["relations_A"] for r in sel) / len(sel),
              "mean_relations_B": sum(r["relations_B"] for r in sel) / len(sel),
              "mean_total_A": sum(r["total_A"] for r in sel) / len(sel),
              "mean_total_B": sum(r["total_B"] for r in sel) / len(sel),
              "saved_relations_total": sum(r["relations_A"] - r["relations_B"] for r in sel)}

json.dump({"schema": "relcut.analysis/v1", "pcc": "unverified", "primary": "R_relations",
           "bootstrap_seed": SEED, "resamples": NB, "strata": {s: len(by[s]) for s in STRATA},
           "prediction_before_data": PREDICTION, "verdict": est["R_relations"]["verdict"],
           "estimates": est, "e2e_compose_outside_tables_abc": e2e, "distance_to_rho": dist,
           "per_stratum": per}, open(OUT, "w"), indent=1)
print(est["R_relations"]["verdict"], round(est["R_relations"]["point"], 5))
