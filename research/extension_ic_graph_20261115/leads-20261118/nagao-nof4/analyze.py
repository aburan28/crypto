"""nagao-nof4 analysis (DRAFT, not frozen; PROTOCOL.md section 7). Every output is [pcc:unverified].
Arms A (unpruned), B (F4_PRUNE=3 + span check, k=6) and C (back-substitution skip only), paired by target.
Usage: python3 -I analyze.py RESULTS_TSV WALL_TSV COMPOSE_PER_TARGET_JSON OUT_JSON"""
import json, math, random, sys

TR, TW, TC, OUT = sys.argv[1:]
NB = 20000; SEED = 20261204; K = 6
STRATA = ["heldout-1009", "fresh-1009", "ladder-383", "ladder-661", "ladder-1009", "ladder-1511"]
SHARE_CITED = {"summary_md_316_round10": 0.31, "e2e_l1c1_readme": 0.159}
rows = [l.rstrip("\n").split("\t") for l in open(TR)]
H = {k: i for i, k in enumerate(rows[0])}
R = [{k: r[i] for k, i in H.items()} for r in rows[1:]]
for r in R:
    r["stratum_p"] = f"{r['stratum']}-{r['p']}"
    for k in ("nagao_A", "nagao_B", "nagao_C", "window_A", "window_B", "window_C", "front", "l", "p", "span_checks",
              "span_redos", "rank_redos", "replays", "pruned_replays", "recertify", "mask_ok", "cpu_A", "cpu_B", "cpu_C", "processed"):
        r[k] = int(r[k])
by = {s: [r for r in R if r["stratum_p"] == s] for s in STRATA}
assert [len(by[s]) for s in STRATA] == [116, 24, 24, 24, 24, 24], "not the registered target list"

def ratio(sel, num, den): return sum(r[num] for r in sel) / sum(r[den] for r in sel)
METRICS = {"R_nagao_B": ("nagao_B", "nagao_A"), "R_descent_window_B": ("window_B", "window_A"),
           "R_nagao_C": ("nagao_C", "nagao_A"), "R_descent_window_C": ("window_C", "window_A"),
           "R_cpu_counted_B_indicative": ("cpu_B", "cpu_A"), "R_cpu_counted_C_indicative": ("cpu_C", "cpu_A")}
for r in R:
    r["total_A"] = r["front"] + r["window_A"]; r["total_B"] = r["front"] + r["window_B"]; r["total_C"] = r["front"] + r["window_C"]
METRICS.update({"R_total_B": ("total_B", "total_A"), "R_total_C": ("total_C", "total_A")})

def stats(sel):
    allr = [r for s in STRATA for r in sel[s]]
    out = {k: ratio(allr, *v) for k, v in METRICS.items()}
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
for k in ("R_nagao_B", "R_descent_window_B", "R_nagao_C", "R_descent_window_C"):
    est[k]["verdict"] = verdict(*est[k]["ci95"])

# end to end (F8): (a) from compose.per-target.json on the held-out targets (its front; its descent_l1c1 must be
# arm A's window), (b) with each cited descent share s: R_e2e = 1 - s (1 - R_descent_window)
comp = {int(c["index"]): c for c in json.load(open(TC))}
held = by["heldout-1009"]
for r in held:
    c = comp[int(r["index"])]
    assert int(c["descent_l1c1"]) == r["window_A"], ("compose descent_l1c1 is not arm A's window", r["index"])
e2e = {}
for arm in ("B", "C"):
    f = lambda rr: [(comp[int(x["index"])]["front"], x[f"window_{arm}"], x["window_A"]) for x in rr]
    tri = f(held)
    e2e[f"R_e2e_compose_heldout_{arm}"] = sum(a + b for a, b, _ in tri) / sum(a + c for a, _, c in tri)
    e2e[f"descent_share_compose_heldout_A"] = sum(c for _, _, c in tri) / sum(a + c for a, _, c in tri)
    for name, s in SHARE_CITED.items():
        e2e[f"R_e2e_{arm}_share_{name}"] = 1 - s * (1 - point[f"R_descent_window_{arm}"])

# distance to rho (lower-bound model as in ladder amendment 1 / lacscale): the distance remaining, not a ranking (section 5a)
L50, EIT50 = 263807419614139553, 4.579e8
def fp_add(b): return 13 * b
def fp_mul(b): return 2 * (b * b + 5 * b * (b - 1)) + fp_add(b)
def fp_inv(b): return 2 * b * fp_add(b)
RHO = {"registered": lambda b: 245 * fp_mul(b) + 216 * fp_add(b) + fp_inv(b) + 6199,
       "karatsuba": lambda b: 139 * fp_mul(b) + 261 * fp_add(b) + fp_inv(b) + 6199}
assert RHO["registered"](10) == 338229 and RHO["karatsuba"](10) == 213699
dist = {}
for s in STRATA:
    sel = by[s]; b = sel[0]["p"].bit_length()
    for name, step in RHO.items():
        rho = sum(EIT50 * math.sqrt(r["l"] / L50) * step(b) for r in sel)
        for arm in ("A", "B", "C"):
            dist[f"{s}/total_{arm}/rho_{name}"] = sum(r[f"total_{arm}"] for r in sel) / rho

# span check: counts and the union bound actually used (section 5)
span = {"span_checks_counted": sum(r["span_checks"] for r in R), "span_redos": sum(r["span_redos"] for r in R),
        "rank_redos": sum(r["rank_redos"] for r in R), "pruned_replays": sum(r["pruned_replays"] for r in R),
        "replays": sum(r["replays"] for r in R), "recertify": sum(r["recertify"] for r in R),
        "targets_mask_not_registered": [f"{r['stratum_p']}-t{int(r['index']):04d}" for r in R if not r["mask_ok"]],
        "union_bound_counted": sum(r["span_checks"] * r["p"] ** -K for r in R)}

# wall (F3): HOOKS=0, thread CPU; A/A gate, then A/B and A/C, each a paired ratio of sums with a target bootstrap
W = [l.rstrip("\n").split("\t") for l in open(TW)][1:]
cpu = {}
for t, rnd, pos, a, ns, k1, wl in W:
    cpu.setdefault(t, {}).setdefault(a, []).append(int(ns))
T = sorted(cpu)
def wr(ts, a, b): return sum(sum(cpu[t][a]) for t in ts) / sum(sum(cpu[t][b]) for t in ts)
wall = {"targets": len(T), "rounds": len(cpu[T[0]]["A"]) if T else 0, "host": "local, not isolated: indicative"}
rngw = random.Random(SEED + 1)
for name, a, b in (("AA", "A2", "A"), ("B", "B", "A"), ("C", "C", "A")):
    bs = []
    for _ in range(NB // 4):
        ts = [T[rngw.randrange(len(T))] for _ in T]; bs.append(wr(ts, a, b))
    wall[f"R_wall_{name}"] = {"point": wr(T, a, b), "ci95": ci(bs)}
lo, hi = wall["R_wall_AA"]["ci95"]
wall["aa_gate"] = "PASS" if (lo > 0.98 and hi < 1.02) else "NOISE"
for name in ("B", "C"):
    lo, hi = wall[f"R_wall_{name}"]["ci95"]
    wall[f"verdict_{name}"] = (verdict(lo, hi) + " (indicative)") if wall["aa_gate"] == "PASS" else "NOT-RESOLVED (A/A noise)"

json.dump({"schema": "nagao-nof4.analysis/v1", "pcc": "unverified", "primary": "R_nagao_B", "bootstrap_seed": SEED,
           "resamples": NB, "k": K, "verdict": est["R_nagao_B"]["verdict"], "estimates": est, "e2e": e2e,
           "distance_to_rho": dist, "span_check": span, "wall": wall,
           "f5_block_wiedemann": "unresolved, not negative (REDTEAM F5); not measured here"}, open(OUT, "w"), indent=1)
print(est["R_nagao_B"]["verdict"], est["R_nagao_C"]["verdict"])
