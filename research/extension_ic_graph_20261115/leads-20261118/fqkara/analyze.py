"""fqkara frozen analysis. Usage: python3 -I analyze.py results.tsv RUN1_TARGETS_TSV RELROOTS_RESULTS_TSV analysis.json
results.tsv columns: index, then per arm A,B: relations, front (all phases but descent), pipeline descent, pipeline wall ns, prepare CPU s;
then public SHA-256, then linear algebra for A and B.
Arm A is the quadtab configuration. The relroots run's arm A (the frozen pipeline) gives the original front.
Counted ratios are ratios of sums over targets, with a paired cluster bootstrap (targets resampled, B = 20000, seed 20261209)."""
import json, random, sys
res, t1, rrt, outp = sys.argv[1:]
rows = [l.rstrip("\n").split("\t") for l in open(res) if l.strip()]
R = [{"i": int(r[0]), "relA": int(r[1]), "frontA": int(r[2]), "descA": int(r[3]), "descB": int(r[8]), "cpuA": float(r[5]), "relB": int(r[6]), "frontB": int(r[7]), "cpuB": float(r[10]), "sha": r[11], "laA": int(r[12]), "laB": int(r[13])} for r in rows]
h, *t = [l.rstrip("\n").split("\t") for l in open(t1)]; c = {k: j for j, k in enumerate(h)}
desc = {x[c["public_sha256"]]: (int(x[c["C_base"]]), int(x[c["C_l1c1"]])) for x in t if x[c["tag"]] == "primary"}
orig = {x[11]: (int(x[1]), int(x[2])) for x in (l.rstrip("\n").split("\t") for l in open(rrt) if l.strip())}
assert len(desc) == len(orig) == len(R) == 128, (len(desc), len(orig), len(R))
for r in R:
    r["Cbase"], r["Cl1c1"] = desc[r["sha"]]
    r["relO"], r["frontO"] = orig[r["sha"]]
def ratio(rs, num, den): return sum(num(r) for r in rs) / sum(den(r) for r in rs)
M = {
 "R_linear_algebra": (lambda r: r["laB"], lambda r: r["laA"]),
 "R_relations": (lambda r: r["relB"], lambda r: r["relA"]),
 "R_front": (lambda r: r["frontB"], lambda r: r["frontA"]),
 "R_descent_prepare": (lambda r: r["descB"], lambda r: r["descA"]),
 "R_prepare_total": (lambda r: r["frontB"] + r["descB"], lambda r: r["frontA"] + r["descA"]),
 "E2E_with_l1c1_descent": (lambda r: r["frontB"] + r["Cl1c1"], lambda r: r["frontA"] + r["Cl1c1"]),
 "R_relations_vs_frozen_pipeline": (lambda r: r["relB"], lambda r: r["relO"]),
 "E2E_vs_original_baseline": (lambda r: r["frontB"] + r["Cl1c1"], lambda r: r["frontO"] + r["Cbase"]),
 "CPU_prepare_indicative": (lambda r: r["cpuB"], lambda r: r["cpuA"]),
}
rng = random.Random(20261209); n = len(R); boots = {k: [] for k in M}
for _ in range(20000):
    s = [R[rng.randrange(n)] for _ in range(n)]
    for k, (a, b) in M.items(): boots[k].append(ratio(s, a, b))
out = {"schema": "fqkara.analysis/v1", "pcc": "unverified", "targets": n, "ratios": {}}
for k, (a, b) in M.items():
    v = sorted(boots[k]); out["ratios"][k] = {"point": ratio(R, a, b), "ci95": [v[int(0.025 * len(v))], v[int(0.975 * len(v)) - 1]]}
U = out["ratios"]["R_relations"]["ci95"][1]; L = out["ratios"]["R_relations"]["ci95"][0]
out["verdict_relations"] = "MATERIAL-REDUCTION" if U < 0.8 else "REDUCES" if U < 1.0 else "INCREASES" if L > 1.0 else "INCONCLUSIVE"
out["mean_bitops"] = {k: sum(r[k] for r in R) / n for k in ["relO", "relA", "relB", "frontO", "frontA", "frontB", "Cbase", "Cl1c1", "laA", "laB"]}
json.dump(out, open(outp, "w"), indent=1)
