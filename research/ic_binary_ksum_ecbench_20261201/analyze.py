#!/usr/bin/env python3
"""Lane 3 analysis: ecbench records of the binary k-sum arms vs the 2026-11-19 example measurements (instrument check) and distance to rho.
Inputs: sessions/B<n>-r<rep>/records.jsonl, band_B<n>-r<rep>.json, verify_B<n>-r<rep>.json (this lane);
        ../ic_binary_generic_incumbent_20261119/{results.json,raw/B<n>-r<rep>.jsonl} (lane B).
Outputs: results.json, figure.svg. Every number [pcc:unverified]."""
import json, math, random, statistics as st, collections, os
W = (0.0, 0.1, 1.0)
CURVES = {21: "icv1-f2m21-t2591-de54d72e", 24: "icv1-f2m24-tm3047-2d0c0e8c", 27: "icv1-f2m27-t12543-569dca8b"}
PRICED = ("lookups", "row_ops", "target_guard_probes", "table_insert_attempts")
P_ARMS = [f"k{m}-p-{d}" for m in (4, 5) for d in ("m1", "p0", "p1", "p2")]
PF_ARMS = ["k4-pf-p0", "k5-pf-p0"]
OLD = "../ic_binary_generic_incumbent_20261119"
rng = random.Random(20261201)
NB = 4000

def U_of(phases):
    return sum((ph.get("native") or {}).get(k, 0) + (ph.get("work_native") or {}).get(k, 0) for ph in phases for k in PRICED)

def load_new(b):
    runs = collections.defaultdict(dict); bad = 0
    for rep in (1, 2, 3):
        for l in open(f"sessions/B{b}-r{rep}/records.jsonl"):
            r = json.loads(l)
            if r["outcome"]["status"] != "verified": bad += 1; continue
            sq = r["cost"]["total_gae"] / r["cost"]["s"]
            runs[r["arm"]][(rep, r["workload"]["target_index"], r["round"])] = (r["cost"]["s"], U_of(r["phases"]) / sq)
    return runs, bad

def load_old(b):
    runs = collections.defaultdict(dict)
    for rep in (1, 2, 3):
        for l in open(f"{OLD}/raw/B{b}-r{rep}.jsonl"):
            d = json.loads(l)
            if not d["ok"]: continue
            sq = math.sqrt(d["r"])
            U = sum((v["native"].get(k, 0) + v["work_native"].get(k, 0)) for v in d["phases"].values() for k in PRICED)
            runs[d["arm"]][(rep, d["target"], d["round"])] = (d["total_gae"] / sq, U / sq)
    return runs

sw = lambda v, w: v[0] + w * v[1]
def mean_w(arm, w): return st.mean(sw(v, w) for v in arm.values())
def se_w(arm, w):
    x = [sw(v, w) for v in arm.values()]; return st.stdev(x) / math.sqrt(len(x))

def clusters(arm, w):
    cl = collections.defaultdict(list)
    for k, v in arm.items(): cl[(k[0], k[1])].append(sw(v, w))
    return [(sum(g), len(g)) for g in cl.values()]

def boot_ratio_indep(a, c, w):
    """mean(a)/mean(c), arms independent (different instruments), cluster bootstrap over (rep, target)."""
    A, C = clusters(a, w), clusters(c, w); out = []
    for _ in range(NB):
        ia = [A[rng.randrange(len(A))] for _ in A]; ic = [C[rng.randrange(len(C))] for _ in C]
        out.append((sum(x for x, _ in ia) / sum(n for _, n in ia)) / (sum(x for x, _ in ic) / sum(n for _, n in ic)))
    out.sort(); return out[int(.025 * NB)], out[int(.975 * NB)]

def boot_ratio_paired(a, c, w):
    """cost(c)/cost(a), paired by (replicate, target, round), cluster bootstrap over (replicate, target)."""
    cl = collections.defaultdict(lambda: [0.0, 0.0])
    for k in a:
        if k in c: cl[(k[0], k[1])][0] += sw(a[k], w); cl[(k[0], k[1])][1] += sw(c[k], w)
    cls = list(cl.values()); pt = sum(y for _, y in cls) / sum(x for x, _ in cls); out = []
    for _ in range(NB):
        idx = [cls[rng.randrange(len(cls))] for _ in cls]
        out.append(sum(y for _, y in idx) / sum(x for x, _ in idx))
    out.sort(); return pt, out[int(.025 * NB)], out[int(.975 * NB)]

old_res = json.load(open(f"{OLD}/results.json"))["curves"]
res = {"schema": "ic_binary_ksum_ecbench_20261201/results/v1", "note": "[pcc:unverified]; counted cost (L0); unit GAE per sqrt(r), band-priced at w = 0, 0.1, 1", "curves": {}}
P2cells, P3cells, P4, P5, P6 = [], [], {}, {}, {}
P5B, P4B, P4S = {}, {}, {}
P2s = []
for b in CURVES:
    new, bad = load_new(b); old = load_old(b)
    band = [json.load(open(f"receipts/band_B{b}-r{rep}.json"))["rows"] for rep in (1, 2, 3)]
    bandS = lambda arm: [st.mean(next(r for r in rows if r["arm"] == arm)["mean_s"][i] for rows in band) for i in range(3)]
    ver = [json.load(open(f"receipts/verify_B{b}-r{rep}.json")) for rep in (1, 2, 3)]
    out = {"slug": CURVES[b], "unverified_runs": bad, "runs_per_arm": {a: len(v) for a, v in new.items()},
           "verify_ok": [v["ok"] for v in ver], "verify_replays": [len(v.get("replays", [])) for v in ver]}
    # U/band cross-check: the per-run S(w) of IC arms must reproduce `ecbench band` means
    mx = 0.0
    for a in P_ARMS + PF_ARMS + ["k5-p-p0-aa"]:
        bs = bandS(a)
        for i, w in enumerate(W): mx = max(mx, abs(mean_w(new[a], w) / bs[i] - 1))
    out["per_run_vs_band_max_rel_diff"] = mx
    # P2 / P3: ecbench S against the example S of lane B
    cells = {}
    for a in P_ARMS + PF_ARMS:
        old_S = old_res[str(b)]["arms"][a]["S"]; bs = bandS(a); row = []
        for i, w in enumerate(W):
            q = bs[i] / old_S[i]; lo, hi = boot_ratio_indep(new[a], old[a], w)
            z = (mean_w(new[a], w) - mean_w(old[a], w)) / math.hypot(se_w(new[a], w), se_w(old[a], w))
            qs = mean_w(new[a], w) / mean_w(old[a], w)   # same formula S0 + w U on both instruments' per-run data
            row.append({"w": w, "S_ecbench_band": bs[i], "S_example": old_S[i], "q": q, "q_same_formula": qs, "q_same_formula_ci95": [lo, hi], "z_same_formula": z})
            (P2cells if a in P_ARMS else P3cells).append((b, a, w, q)); P2s.append(qs)
        cells[a] = row
    out["cells"] = cells
    # rho (P5), distance (P4), strictest identity (P6)
    rho = bandS("rho-neg"); rho_old = old_res[str(b)]["rho_neg_S"]
    out["rho_neg_S"] = rho; out["rho_neg_S_example_study"] = rho_old; out["rho_q"] = [rho[i] / rho_old[i] for i in range(3)]
    P5[b] = out["rho_q"]
    dist, ident = [], []
    for i, w in enumerate(W):
        best = min(P_ARMS, key=lambda a: bandS(a)[i]); bf = min(PF_ARMS, key=lambda a: bandS(a)[i])
        old_best = old_res[str(b)]["T2"][f"w{w}"]["incumbent"]
        dist.append({"w": w, "strictest_incumbent": best, "S": bandS(best)[i], "S_rho": rho[i], "distance_to_rho": bandS(best)[i] / rho[i],
                     "strictest_free1_N0": bf, "S_free1": bandS(bf)[i], "free1_distance_to_rho": bandS(bf)[i] / rho[i],
                     "lane_B_strictest": old_best, "same_arm_as_lane_B": best == old_best,
                     "lane_B_distance": old_res[str(b)]["T2"][f"w{w}"]["dist_incumbent"]})
    out["distance"] = dist
    # rho pricing decomposition: the 2026-12-01 binary's rho records carry `counted:jump_selections`, which `ecbench band` now prices at w
    # (lane B's records lacked it). Re-derive three readings per run from the records themselves.
    rr = collections.defaultdict(list); wm = collections.defaultdict(list)
    for rep in (1, 2, 3):
        for l in open(f"sessions/B{b}-r{rep}/records.jsonl"):
            r = json.loads(l); sqr = r["cost"]["total_gae"] / r["cost"]["s"]
            if r["arm"] == "rho-neg":
                js = sum((ph.get("work_native") or {}).get("jump_selections", 0) for ph in r["phases"])
                rr["S0"].append(r["cost"]["s"]); rr["canon"].append(r["counters"]["canonicalisations_uncharged"] / sqr); rr["jump"].append(js / sqr)
            elif r["arm"] in P_ARMS:
                wm[r["arm"]].append(sum((ph.get("work_native") or {}).get("walk_mix_hashes", 0) for ph in r["phases"]) / sqr)
    m = {k: st.mean(v) for k, v in rr.items()}
    read_band = [m["S0"] + w * (m["canon"] + m["jump"]) for w in W]; read_B = [m["S0"] + w * m["canon"] for w in W]
    out["rho_readings"] = {"as_band_prints_now": read_band, "lane_B_reading_canonicalisations_only": read_B, "band_mean_check": rho,
                           "mean_jump_selections_per_sqrt_r": m["jump"], "mean_canonicalisations_per_sqrt_r": m["canon"],
                           "lane_B_rho_S": rho_old, "q_lane_B_reading_vs_lane_B": [read_B[i] / rho_old[i] for i in range(3)]}
    P5B[b] = out["rho_readings"]["q_lane_B_reading_vs_lane_B"]
    sens = []
    for i, w in enumerate(W):
        best = min(P_ARMS, key=lambda a: bandS(a)[i])
        sym = bandS(best)[i] + w * st.mean(wm[best])
        sens.append({"w": w, "strictest": best, "dist_band_now": bandS(best)[i] / rho[i], "dist_lane_B_rho_reading": bandS(best)[i] / read_B[i],
                     "dist_symmetric_walk_hash_charged": sym / read_band[i], "walk_mix_hashes_per_sqrt_r": st.mean(wm[best])})
    out["distance_sensitivity"] = sens
    P4B[b] = [d["dist_lane_B_rho_reading"] for d in sens]; P4S[b] = [d["dist_symmetric_walk_hash_charged"] for d in sens]
    P4[b] = [d["distance_to_rho"] for d in dist]; P6[b] = [(d["strictest_incumbent"], d["same_arm_as_lane_B"]) for d in dist]
    # P7: free=1 vs the incumbent at fixed configuration (paired) and strictest vs strictest
    t1 = {}
    for m in (4, 5):
        p, pf = new[f"k{m}-p-p0"], new[f"k{m}-pf-p0"]
        t1[f"k{m}-pf-p0/k{m}-p-p0"] = {f"w{w}": list(boot_ratio_paired(p, pf, w)) for w in W}
    out["T1_free1_over_incumbent_N0"] = t1
    out["T1_lane_B"] = {k: old_res[str(b)]["T1"][k] for k in ("k4-p0", "k5-p0")}
    # P8: A/A
    out["AA"] = {"rho-neg-aa/rho-neg": [bandS("rho-neg-aa")[i] / rho[i] for i in range(3)],
                 "k5-p-p0-aa/k5-p-p0": [bandS("k5-p-p0-aa")[i] / bandS("k5-p-p0")[i] for i in range(3)],
                 "k5-p-p0-aa/k5-p-p0 paired": {f"w{w}": list(boot_ratio_paired(new["k5-p-p0"], new["k5-p-p0-aa"], w)) for w in W}}
    # free rows emitted (counter) for k4-pf-p0 / k5-pf-p0
    fe = collections.defaultdict(list)
    for rep in (1, 2, 3):
        for l in open(f"sessions/B{b}-r{rep}/records.jsonl"):
            r = json.loads(l)
            if r["arm"] in PF_ARMS: fe[r["arm"]].append(sum((ph.get("native") or {}).get("free_rows_emitted", 0) for ph in r["phases"]))
    out["free_rows_emitted_mean"] = {a: st.mean(v) for a, v in fe.items()}
    res["curves"][str(b)] = out
sq = lambda L: sum(1 for *_, q in L if abs(q - 1) <= 0.05)
res["P2_same_formula_max_abs_dev"] = max(abs(q - 1) for q in P2s)
res["P2"] = {"cells": len(P2cells), "within_5pct": sq(P2cells), "max_abs_dev": max(abs(q - 1) for *_, q in P2cells),
             "worst": sorted(P2cells, key=lambda c: -abs(c[3] - 1))[:5]}
res["P3"] = {"cells": len(P3cells), "within_5pct": sq(P3cells), "max_abs_dev": max(abs(q - 1) for *_, q in P3cells)}
res["P4_distance_range"] = [min(min(v) for v in P4.values()), max(max(v) for v in P4.values())]
res["P4_range_lane_B_rho_reading"] = [min(min(v) for v in P4B.values()), max(max(v) for v in P4B.values())]
res["P4_range_symmetric_walk_hash"] = [min(min(v) for v in P4S.values()), max(max(v) for v in P4S.values())]
res["P5_rho_q_lane_B_reading"] = P5B; res["P5_max_abs_dev_lane_B_reading"] = max(abs(q - 1) for v in P5B.values() for q in v)
res["P5_rho_q"] = P5; res["P5_max_abs_dev"] = max(abs(q - 1) for v in P5.values() for q in v)
res["P6"] = {str(b): v for b, v in P6.items()}
json.dump(res, open("results.json", "w"), indent=1)

# figure: q = S_ecbench / S_example per incumbent arm, three curves x three weights, +-5% band
col = {0.0: "#1b6ca8", 0.1: "#d98200", 1.0: "#2a9d5c"}
Wd, Hd = 760, 520; x0, y0, pw, ph = 70, 60, 650, 380; lo, hi = 0.90, 1.10
svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {Wd} {Hd}" font-family="sans-serif" font-size="11">',
       f'<rect width="{Wd}" height="{Hd}" fill="#fff"/>',
       f'<text x="{x0}" y="22" font-size="14" font-weight="bold">ecbench S / example S (lane B), incumbent arms, per-run same formula, 95% CI [pcc:unverified]</text>',
       f'<text x="{x0}" y="40" fill="#555">dashed: +-5% (P2); colours: w = 0 / 0.1 / 1 per unpriced native operation</text>']
Y = lambda q: y0 + ph * (hi - min(max(q, lo), hi)) / (hi - lo)
svg.append(f'<rect x="{x0}" y="{Y(1.05)}" width="{pw}" height="{Y(0.95) - Y(1.05)}" fill="#eef3f8"/>')
for q in (0.9, 0.95, 1.0, 1.05, 1.1):
    svg.append(f'<line x1="{x0}" x2="{x0 + pw}" y1="{Y(q)}" y2="{Y(q)}" stroke="{"#333" if q == 1 else "#999"}" stroke-width="{1 if q == 1 else .6}" {"" if q in (1.0,) else "stroke-dasharray=\"4 3\""}/>')
    svg.append(f'<text x="{x0 - 8}" y="{Y(q) + 4}" text-anchor="end">{q:.2f}</text>')
slot = pw / 24
for ci, b in enumerate(CURVES):
    for ai, a in enumerate(P_ARMS):
        gx = x0 + (ci * 8 + ai) * slot + slot / 2
        for wi, c in enumerate(res["curves"][str(b)]["cells"][a]):
            x = gx + (wi - 1) * 6
            svg.append(f'<line x1="{x}" x2="{x}" y1="{Y(c["q_same_formula_ci95"][0])}" y2="{Y(c["q_same_formula_ci95"][1])}" stroke="{col[c["w"]]}" stroke-width="1.5"/>')
            svg.append(f'<circle cx="{x}" cy="{Y(c["q_same_formula"])}" r="2.6" fill="{col[c["w"]]}"/>')
        svg.append(f'<text x="{gx}" y="{y0 + ph + 14}" text-anchor="end" transform="rotate(-60 {gx} {y0 + ph + 14})" font-size="9">{a}</text>')
    svg.append(f'<text x="{x0 + (ci * 8 + 4) * slot}" y="{y0 + ph + 80}" text-anchor="middle" font-weight="bold">B{b}</text>')
for i, w in enumerate(W):
    svg.append(f'<circle cx="{x0 + 400 + i * 90}" cy="{Hd - 12}" r="4" fill="{col[w]}"/><text x="{x0 + 410 + i * 90}" y="{Hd - 8}">w = {w:g}</text>')
svg.append('</svg>')
open("figure.svg", "w").write("\n".join(svg))
print(json.dumps({k: res[k] for k in ("P4_distance_range", "P5_max_abs_dev", "P4_range_lane_B_rho_reading", "P5_max_abs_dev_lane_B_reading", "P4_range_symmetric_walk_hash")}))
print(res["P2"]["within_5pct"], res["P2"]["cells"], res["P2"]["max_abs_dev"], res["P3"])
