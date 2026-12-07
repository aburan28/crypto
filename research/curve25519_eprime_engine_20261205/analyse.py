#!/usr/bin/env python3
"""Analysis for the E' engine check (frozen with PROTOCOL.md). stdlib only.
Reads cells/*.json written by run_cells.py and the L3 baselines copied into l3_baselines.json;
writes analysis.json and analysis.md. Estimators and thresholds are those of PROTOCOL.md section 6."""
import glob, json, math, os, random, sys

H = os.path.dirname(os.path.abspath(__file__))
CELLS = os.path.join(H, sys.argv[1] if len(sys.argv) > 1 else "cells")
L3 = json.load(open(os.path.join(H, "l3_baselines.json")))["cells"]
K_LIST, T_LIST = (16, 18, 20), (4, 5, 6)
B = 2000
RNG = random.Random(20261205)


def load(prefix):
    out = []
    for f in sorted(glob.glob(os.path.join(CELLS, prefix + "*.json"))):
        j = json.load(open(f))
        if "error" in j:
            continue
        out.append(j)
    return out


def mean(v):
    return sum(v) / len(v)


def boot_ratio(a, b):
    """Ratio of means with a 95 % percentile bootstrap over frames (independent resampling of each arm)."""
    pt = mean(a) / mean(b)
    rs = []
    for _ in range(B):
        ra = [RNG.choice(a) for _ in a]
        rb = [RNG.choice(b) for _ in b]
        rs.append(mean(ra) / mean(rb))
    rs.sort()
    return pt, rs[int(0.025 * B)], rs[int(0.975 * B) - 1]


def cov(cell):
    return cell["covered_points"]["m2"]


res = {"census": {}, "cost": {}, "yield": {}, "predictions": {}, "transport": {}}
census = load("census_")
cost = load("cost_")
yld = load("yield_")
two = {j["ext"]["k"]: j for j in load("twoisog_")}

# transport cost per target (derived): one phi evaluation; inversion charged as 1.5 ceil(log2 p) mults
for k, j in two.items():
    c = j["transport_cost_per_point"]
    p = j["E"]["p"]
    mults = c.get("multiplications", 0) + c.get("inversions", 0) * 1.5 * math.ceil(math.log2(p))
    res["transport"][k] = {"constants": c, "charged_mults_per_target": mults, "inversion_rule": "1.5*ceil(log2 p) multiplications (Fermat), derived"}

# census: mean coverage per (k, t, arm)
by = {}
for c in census:
    e = c["ext"]
    by.setdefault((e["k"], e["t"], e["arm"]), []).append(cov(c))
P1, P2, P6 = [], [], []
for k in K_LIST:
    for t in T_LIST:
        row = {}
        for arm in ("E", "Ep", "E_aa"):
            v = by.get((k, t, arm), [])
            if v:
                sd = (sum((x - mean(v)) ** 2 for x in v) / (len(v) - 1)) ** 0.5 if len(v) > 1 else 0.0
                row[arm] = {"n": len(v), "mean": mean(v), "sd": sd}
        if "E" in row and "Ep" in row:
            pt, lo, hi = boot_ratio(by[(k, t, "Ep")], by[(k, t, "E")])
            row["ratio_Ep_E"] = {"pt": pt, "lo": lo, "hi": hi}
            band = {4: (1.12, 1.33), 5: (1.04, 1.18), 6: (1.01, 1.11)}[t]
            P2.append({"k": k, "t": t, "pt": pt, "lo": lo, "hi": hi, "band": band,
                       "in_band": band[0] <= pt <= band[1], "ci_excludes_1": lo > 1.0})
        if "E" in row and "E_aa" in row:
            pt, lo, hi = boot_ratio(by[(k, t, "E_aa")], by[(k, t, "E")])
            row["ratio_Eaa_E"] = {"pt": pt, "lo": lo, "hi": hi}
            P6.append({"k": k, "t": t, "pt": pt, "lo": lo, "hi": hi, "ci_contains_1": lo <= 1.0 <= hi})
        # P1: agreement with the L3 Moebius-frame null means
        for arm, l3arm in (("E", "E.x"), ("Ep", "Ep.x")):
            key = f"{k}|{t}|{l3arm}"
            if arm in row and key in L3:
                m3, sd3, n3 = L3[key]["mean_D"], L3[key]["sd_D"], L3[key]["n"]
                se = (sd3 ** 2 / n3 + sd3 ** 2 / row[arm]["n"]) ** 0.5
                z = (row[arm]["mean"] - m3) / se
                P1.append({"k": k, "t": t, "arm": arm, "ours": row[arm]["mean"], "l3": m3, "z": z, "ok": abs(z) <= 3})
        res["census"][f"{k}|{t}"] = row

# cost: mean field_ops per target over frames x targets, per (k, t, arm); system descriptors
cby = {}
desc = {}
for c in cost:
    e = c["ext"]
    ops = [r["field_ops"] for r in c["per_target"] if r.get("complete")]
    if ops:
        cby.setdefault((e["k"], e["t"], e["arm"]), []).append(mean(ops))
    desc[(e["k"], e["t"], e["arm"])] = (c["n_vars"], c["sym_terms"], c["input_terms"], c["input_degree"])
P3, P4 = [], []
for k in K_LIST:
    for t in T_LIST:
        a, b = cby.get((k, t, "Ep")), cby.get((k, t, "E"))
        if not (a and b):
            continue
        pt, lo, hi = boot_ratio(a, b)
        same = desc.get((k, t, "E")) == desc.get((k, t, "Ep"))
        res["cost"][f"{k}|{t}"] = {"E": mean(b), "Ep": mean(a), "ratio": pt, "lo": lo, "hi": hi,
                                   "descriptors_E": desc.get((k, t, "E")), "descriptors_Ep": desc.get((k, t, "Ep"))}
        P3.append({"k": k, "t": t, "ratio": pt, "in_band": 0.90 <= pt <= 1.10, "descriptors_equal": same})
        # P4: derived cost per relation = cost per target / (coverage / (r-1)) + transport (E' only)
        r = two[k]["E"]["r"]
        cE, cEp = by.get((k, t, "E")), by.get((k, t, "Ep"))
        if cE and cEp:
            tr = res["transport"][k]["charged_mults_per_target"]
            def crel(costs, covs, extra):
                return [(c0 + extra) / (cv / (r - 1)) for c0 in costs for cv in covs if cv > 0]
            # bootstrap over frames of both quantities
            rels = []
            for _ in range(B // 4):
                ca = [RNG.choice(a) for _ in a]; cb = [RNG.choice(b) for _ in b]
                va = [RNG.choice(cEp) for _ in cEp]; vb = [RNG.choice(cE) for _ in cE]
                num = (mean(ca) + tr) / (mean(va) / (r - 1)); den = mean(cb) / (mean(vb) / (r - 1))
                rels.append(num / den)
            rels.sort()
            ptr = ((mean(a) + tr) / (mean(cEp) / (r - 1))) / (mean(b) / (mean(cE) / (r - 1)))
            lo4, hi4 = rels[int(0.025 * len(rels))], rels[int(0.975 * len(rels)) - 1]
            P4.append({"k": k, "t": t, "ratio": ptr, "lo": lo4, "hi": hi4, "upper_below_1": hi4 < 1.0,
                       "transport_share_of_Ep_cost": tr / mean(a)})
            res["cost"][f"{k}|{t}"]["cost_per_relation_ratio_Ep_E"] = {"pt": ptr, "lo": lo4, "hi": hi4}

# yield: engine hit rate against the exact census of the same frame
P5 = []
for c in yld:
    e = c["ext"]
    rows = c["per_target"]
    hits = sum(1 for rw in rows if rw.get("complete") and not rw.get("inconsistent"))
    n = len(rows)
    r = two[e["k"]]["E"]["r"]
    # exact coverage of frame j = 0 of the same arm from the census cells
    cen = [x for x in census if x["ext"]["k"] == e["k"] and x["ext"]["t"] == e["t"] and x["ext"]["arm"] == e["arm"] and x["ext"]["j"] == 0]
    if not cen:
        continue
    expect = n * cov(cen[0]) / (r - 1)
    z = (hits - expect) / expect ** 0.5 if expect > 0 else float("nan")
    P5.append({"k": e["k"], "t": e["t"], "arm": e["arm"], "n": n, "hits": hits, "expected": expect, "z": z, "ok": abs(z) <= 3})
    res["yield"][f"{e['k']}|{e['t']}|{e['arm']}"] = P5[-1]

# binary / instrument control is checked by control_check.py (P7); summarised here if present
ctrl = os.path.join(H, "control_check.json")
P7 = json.load(open(ctrl)) if os.path.exists(ctrl) else {"ok": None, "note": "control_check.json missing"}

pred = res["predictions"]
pred["P1_census_matches_L3"] = {"cells": P1, "n_ok": sum(p["ok"] for p in P1), "n": len(P1), "held": len(P1) >= 18 and sum(p["ok"] for p in P1) >= 17}
t45 = [p for p in P2 if p["t"] in (4, 5)]
pred["P2_Ep_over_E_coverage"] = {"cells": P2, "held": len(t45) == 6 and all(p["in_band"] and p["ci_excludes_1"] for p in t45)
                                 and all(p["in_band"] for p in P2 if p["t"] == 6) and sum(p["ci_excludes_1"] for p in P2 if p["t"] == 6) >= 2}
pred["P3_cost_per_target_ratio"] = {"cells": P3, "held": len(P3) == 9 and all(p["in_band"] and p["descriptors_equal"] for p in P3)}
p4_45 = [p for p in P4 if p["t"] in (4, 5)]
pred["P4_cost_per_relation_Ep_below_E"] = {"cells": P4, "held": len(p4_45) == 6 and all(p["upper_below_1"] for p in p4_45)}
pred["P5_engine_hits_match_census"] = {"cells": P5, "held": len(P5) == 4 and all(p["ok"] for p in P5)}
pred["P6_AA_E_vs_E"] = {"cells": P6, "held": len(P6) == 9 and sum(p["ci_contains_1"] for p in P6) >= 8}
pred["P7_binary_and_recorded_cells"] = P7
inst_ok = pred["P1_census_matches_L3"]["held"] and pred["P5_engine_hits_match_census"]["held"] and bool(P7.get("ok")) and pred["P6_AA_E_vs_E"]["held"]
pred["instrument_valid"] = inst_ok
pred["verdict"] = ("engine-level confirmation of the E' coverage gain at t = 4, 5 (component effect on the algebraic track; no change to any distance to rho)"
                   if inst_ok and pred["P2_Ep_over_E_coverage"]["held"] and pred["P3_cost_per_target_ratio"]["held"] and pred["P4_cost_per_relation_Ep_below_E"]["held"]
                   else ("instrument not validated: no verdict" if not inst_ok else "lead not confirmed at engine level: report which prediction failed"))
json.dump(res, open(os.path.join(H, "analysis.json"), "w"), indent=1)

L = ["# Analysis (mechanical; every number [pcc:unverified])\n"]
L.append("## Census: mean exact m = 2 coverage over translation frames\n")
L.append("| k | t | E mean (n) | E' mean (n) | E'/E [95 % CI] | A/A E2/E [95 % CI] | L3 E.x | L3 Ep.x |")
L.append("|--:|--:|--:|--:|:--|:--|--:|--:|")
for k in K_LIST:
    for t in T_LIST:
        row = res["census"].get(f"{k}|{t}", {})
        if "E" not in row:
            continue
        rr = row.get("ratio_Ep_E", {}); aa = row.get("ratio_Eaa_E", {})
        L.append(f"| {k} | {t} | {row['E']['mean']:.2f} ({row['E']['n']}) | {row.get('Ep', {}).get('mean', float('nan')):.2f} ({row.get('Ep', {}).get('n', 0)}) | "
                 f"{rr.get('pt', float('nan')):.3f} [{rr.get('lo', float('nan')):.3f}, {rr.get('hi', float('nan')):.3f}] | "
                 f"{aa.get('pt', float('nan')):.3f} [{aa.get('lo', float('nan')):.3f}, {aa.get('hi', float('nan')):.3f}] | "
                 f"{L3.get(f'{k}|{t}|E.x', {}).get('mean_D', float('nan')):.2f} | {L3.get(f'{k}|{t}|Ep.x', {}).get('mean_D', float('nan')):.2f} |")
L.append("\n## F4 cost per target (counted field_ops) and derived cost per relation\n")
L.append("| k | t | E ops/target | E' ops/target | E'/E [95 % CI] | descriptors equal | cost/relation E'/E [95 % CI] (transport charged) | transport share of E' cost |")
L.append("|--:|--:|--:|--:|:--|:--|:--|--:|")
for p3 in P3:
    c = res["cost"][f"{p3['k']}|{p3['t']}"]; p4 = next((x for x in P4 if x["k"] == p3["k"] and x["t"] == p3["t"]), None)
    L.append(f"| {p3['k']} | {p3['t']} | {c['E']:.4g} | {c['Ep']:.4g} | {c['ratio']:.3f} [{c['lo']:.3f}, {c['hi']:.3f}] | {p3['descriptors_equal']} | "
             + (f"{p4['ratio']:.3f} [{p4['lo']:.3f}, {p4['hi']:.3f}] | {p4['transport_share_of_Ep_cost']:.2e} |" if p4 else "n/a | n/a |"))
L.append("\n## Engine hit rate against the exact census (frame j = 0)\n")
L.append("| k | t | arm | targets | hits | expected | z |")
L.append("|--:|--:|:--|--:|--:|--:|--:|")
for p5 in P5:
    L.append(f"| {p5['k']} | {p5['t']} | {p5['arm']} | {p5['n']} | {p5['hits']} | {p5['expected']:.1f} | {p5['z']:.2f} |")
L.append("\n## Predictions\n")
for name, v in pred.items():
    if isinstance(v, dict) and "held" in v:
        L.append(f"- **{name}**: {'held' if v['held'] else 'FAILED'} [pcc:unverified]")
    elif name == "P7_binary_and_recorded_cells":
        L.append(f"- **{name}**: {'held' if v.get('ok') else 'FAILED or missing'} ({v.get('note', '')}) [pcc:unverified]")
L.append(f"- instrument_valid: {pred['instrument_valid']}")
L.append(f"- verdict: {pred['verdict']} [pcc:unverified]")
open(os.path.join(H, "analysis.md"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
