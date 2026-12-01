#!/usr/bin/env python3
"""Selection lane analysis. Inputs: sessions/B<n>-r<rep>/records.jsonl, receipts/{band,verify}_B<n>-r<rep>.json, the parent's sessions and results.json,
`ecbench compare` (pooled over the 3 sessions of a curve, --weight w). Outputs: results.json, figure.svg. Every number [pcc:unverified]."""
import json, glob, subprocess, statistics as st, collections, sys
PAR = "../ic_binary_ksum_ecbench_20261201"; BIN = PAR + "/bin/ecbench"
W = (0.0, 0.1, 1.0); CURVES = {21: "icv1-f2m21-t2591-de54d72e", 24: "icv1-f2m24-tm3047-2d0c0e8c", 27: "icv1-f2m27-t12543-569dca8b"}
INC = [f"k{m}-p-{d}" for m in (4, 5) for d in ("m1", "p0", "p1", "p2")]
PSR = [f"k{m}-psr-{d}" for m in (4, 5) for d in ("m1", "p0", "p1", "p2")]
PRICED = ("lookups", "row_ops", "target_guard_probes", "table_insert_attempts")
IDENT_ARMS = INC + ["k5-p-p0-aa", "rho-neg", "rho-neg-aa"]
par = json.load(open(PAR + "/results.json"))
res = {"schema": "ic_binary_ksum_selection_20261201/results/v1", "note": "[pcc:unverified]; counted cost (L0), GAE per sqrt(r), band-priced at w = 0, 0.1, 1", "curves": {}}

def cmp(b, a, c, w):
    dirs = [f"sessions/B{b}-r{r}" for r in (1, 2, 3)]
    o = subprocess.run([BIN, "compare", "--dir", *dirs, "--a", a, "--b", c, "--weight", str(w), "--json"], capture_output=True, text=True)
    d = json.loads(o.stdout)
    return {"ratio": d["ratio_b_over_a"], "ci95_t": d["ci95"], "ci95_cluster_bootstrap": d["ci95_bootstrap"], "pairs": d["pairs"], "comparison_id": d["comparison_id"]}

ident_total = ident_bad = 0
for b in CURVES:
    band = [json.load(open(f"receipts/band_B{b}-r{r}.json"))["rows"] for r in (1, 2, 3)]
    S = lambda arm: [st.mean(next(x for x in rows if x["arm"] == arm)["mean_s"][i] for rows in band) for i in range(3)]
    ver = [json.load(open(f"receipts/verify_B{b}-r{r}.json")) for r in (1, 2, 3)]
    out = {"slug": CURVES[b], "verify_ok": [v["ok"] for v in ver], "replays": [len(v["replays"]) for v in ver], "replays_all_reproduced": all(x["reproduced"] for v in ver for x in v["replays"])}
    # records: verified count, identity gate against the parent, phase components
    comp = collections.defaultdict(lambda: collections.defaultdict(float)); n = collections.Counter(); nver = collections.Counter(); bad = 0
    for r in (1, 2, 3):
        new = {}; 
        for l in open(f"sessions/B{b}-r{r}/records.jsonl"):
            x = json.loads(l); a = x["arm"]; nver[x["outcome"]["status"]] += 1
            key = (a, x["workload"]["target_index"], x["round"])
            sig = (x["cost"]["total_gae"], x["algorithm_seed"], [(p["name"], p["adds"], p["doubles"], p["scalar_mults"], p["gae"]) for p in x["phases"]])
            if a in IDENT_ARMS: new[key] = sig
            if x["outcome"]["status"] != "verified": continue
            sq = x["cost"]["total_gae"] / x["cost"]["s"]; d = comp[a]; n[a] += 1; d["S0"] += x["cost"]["s"]
            for p in x["phases"]:
                d["gae:" + p["name"]] += p["gae"] / sq
                for k in ("adds", "doubles", "scalar_mults"): d[f"{k}:{p['name']}"] += p[k] / sq
                for src in ("native", "work_native"):
                    for k, v in (p.get(src) or {}).items():
                        if k in PRICED: d["U"] += v / sq; d["U:" + k] += v / sq
                if p["name"] == "relations": d["trials"] += (p["native"] or {}).get("trials", 0) / sq
        old = {}
        for l in open(f"{PAR}/sessions/B{b}-r{r}/records.jsonl"):
            x = json.loads(l); a = x["arm"]
            if a in IDENT_ARMS: old[(a, x["workload"]["target_index"], x["round"])] = (x["cost"]["total_gae"], x["algorithm_seed"], [(p["name"], p["adds"], p["doubles"], p["scalar_mults"], p["gae"]) for p in x["phases"]])
        assert set(old) == set(new), (b, r)
        ident_total += len(old); ident_bad += sum(1 for k in old if old[k] != new[k])
    out["status_counts"] = dict(nver)
    cc = {}
    for a, d in comp.items():
        d = collections.defaultdict(float, {k: v / n[a] for k, v in d.items()})
        cc[a] = {"runs": n[a], "S0": d["S0"], "U_priced": d["U"], "S_w": [d["S0"] + w * d["U"] for w in W],
                 "build_adds": d["gae:oracle_setup"], "trial_additions": d["trials"], "walk_overhead": d["gae:relations"] - d["trials"],
                 "factor_base+linalg+verify": d["gae:factor_base"] + d["gae:linear_algebra"] + d["gae:verify"],
                 "U_table_insert_attempts": d.get("U:table_insert_attempts", 0), "U_lookups": d.get("U:lookups", 0), "U_guard_probes": d.get("U:target_guard_probes", 0),
                 "relations_phase_doubles": d["doubles:relations"], "relations_phase_scalar_mults": d["scalar_mults:relations"]}
    out["components"] = cc
    bands = {a: S(a) for a in INC + PSR + ["rho-neg", "rho-neg-aa", "k5-p-p0-aa", "k5-psr-p0-aa", "k4-ps-p0", "k4-pr-p0", "k5-ps-p0", "k5-pr-p0"]}
    out["band_S"] = bands
    rho = bands["rho-neg"]; rhoB = par["curves"][str(b)]["rho_readings"]["lane_B_reading_canonicalisations_only"]
    out["rho_S_band"] = rho; out["rho_S_lane_B_reading"] = rhoB
    dist = []
    for i, w in enumerate(W):
        bi = min(INC, key=lambda a: bands[a][i]); bp = min(PSR, key=lambda a: bands[a][i])
        dist.append({"w": w, "best_incumbent": bi, "S_incumbent": bands[bi][i], "best_psr": bp, "S_psr": bands[bp][i], "psr_over_incumbent_pooled": bands[bp][i] / bands[bi][i],
                     "dist_incumbent_band": bands[bi][i] / rho[i], "dist_psr_band": bands[bp][i] / rho[i],
                     "dist_incumbent_laneB_rho": bands[bi][i] / rhoB[i], "dist_psr_laneB_rho": bands[bp][i] / rhoB[i]})
    out["distance"] = dist
    # paired comparisons by ecbench compare (pooled over the 3 sessions)
    pairs = {}
    for i, w in enumerate(W):
        pw = {}
        for m in (4, 5):
            pw[f"k{m}-psr-p0/k{m}-p-p0"] = cmp(b, f"k{m}-p-p0", f"k{m}-psr-p0", w)
            pw[f"k{m}-ps-p0/k{m}-p-p0"] = cmp(b, f"k{m}-p-p0", f"k{m}-ps-p0", w)
            pw[f"k{m}-pr-p0/k{m}-p-p0"] = cmp(b, f"k{m}-p-p0", f"k{m}-pr-p0", w)
        bi, bp = dist[i]["best_incumbent"], dist[i]["best_psr"]
        pw[f"best_psr({bp})/best_incumbent({bi})"] = cmp(b, bi, bp, w)
        # the arms strictest at w = 0 and at w = 1 across the whole band, to read the §5a ordering
        pairs[f"w{w:g}"] = pw
    out["paired"] = pairs
    # §5a order: psr best below incumbent best at all three weights (pooled band means)
    out["order_psr_below_incumbent_all_w"] = all(dist[i]["S_psr"] < dist[i]["S_incumbent"] for i in range(3))
    out["best_psr_same_arm_all_w"] = len({d["best_psr"] for d in dist}) == 1
    out["AA"] = {"rho-neg-aa/rho-neg": [bands["rho-neg-aa"][i] / rho[i] for i in range(3)], "k5-p-p0-aa/k5-p-p0": [bands["k5-p-p0-aa"][i] / bands["k5-p-p0"][i] for i in range(3)],
                 "k5-psr-p0-aa/k5-psr-p0": [bands["k5-psr-p0-aa"][i] / bands["k5-psr-p0"][i] for i in range(3)]}
    res["curves"][str(b)] = out
res["identity_gate"] = {"records_compared": ident_total, "differences": ident_bad, "fields": "total_gae, algorithm_seed, per-phase adds/doubles/scalar_mults/gae; arms k{4,5}-p-*, k5-p-p0-aa, rho-neg, rho-neg-aa; against the parent's sessions"}
json.dump(res, open("results.json", "w"), indent=1)

# figure: S0 components (stacked) of the N0 arms and S(w=1) marker, per curve; rho as the reference line
cols = {"build_adds": "#1b6ca8", "trial_additions": "#d98200", "walk_overhead": "#b23a48", "factor_base+linalg+verify": "#888"}
lab = {"build_adds": "table build", "trial_additions": "one addition per trial", "walk_overhead": "walk overhead (jumps, restarts, scalar mults)", "factor_base+linalg+verify": "FB + LA + verify"}
Wd, Hd = 820, 470; x0, y0, pw, ph = 60, 50, 730, 300; top = 7.0
arms = ["k5-p-p0", "k5-ps-p0", "k5-pr-p0", "k5-psr-p0"]
svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {Wd} {Hd}" font-family="sans-serif" font-size="11"><rect width="{Wd}" height="{Hd}" fill="#fff"/>',
       f'<text x="{x0}" y="20" font-size="14" font-weight="bold">Counted cost S0 (GAE / sqrt r, w = 0) by component, m = 5, N0 [pcc:unverified]</text>',
       f'<text x="{x0}" y="36" fill="#555">p = incumbent (jump-table walk), ps = split=1, pr = stride-renew, psr = both; dashed: matched rho-neg S0; label: S(w=1)</text>']
Y = lambda v: y0 + ph * (1 - v / top)
for t in range(0, 8):
    svg.append(f'<line x1="{x0}" x2="{x0 + pw}" y1="{Y(t)}" y2="{Y(t)}" stroke="#ddd"/><text x="{x0 - 6}" y="{Y(t) + 4}" text-anchor="end">{t}</text>')
slot = pw / 3
for ci, b in enumerate(CURVES):
    o = res["curves"][str(b)]; gx = x0 + ci * slot; bw = slot / 6
    for ai, a in enumerate(arms):
        c = o["components"][a]; x = gx + 20 + ai * (bw + 12); acc = 0
        for k in cols:
            v = c[k]; svg.append(f'<rect x="{x}" y="{Y(acc + v)}" width="{bw}" height="{Y(acc) - Y(acc + v)}" fill="{cols[k]}"/>'); acc += v
        svg.append(f'<text x="{x + bw / 2}" y="{Y(acc) - 14}" text-anchor="middle" font-size="10">{acc:.2f}</text><text x="{x + bw / 2}" y="{Y(acc) - 3}" text-anchor="middle" font-size="9" fill="#555">w1 {c["S_w"][2]:.1f}</text>')
        svg.append(f'<text x="{x + bw / 2}" y="{y0 + ph + 14}" text-anchor="middle" font-size="10">{a.replace("k5-", "").replace("-p0", "")}</text>')
    rv = o["components"]["rho-neg"]["S0"] if "rho-neg" in o["components"] else None
    if rv: svg.append(f'<line x1="{gx + 10}" x2="{gx + slot - 10}" y1="{Y(rv)}" y2="{Y(rv)}" stroke="#222" stroke-dasharray="5 3"/>')
    svg.append(f'<text x="{gx + slot / 2}" y="{y0 + ph + 34}" text-anchor="middle" font-weight="bold">B{b}</text>')
for i, k in enumerate(cols): svg.append(f'<rect x="{x0 + i * 190}" y="{Hd - 60}" width="10" height="10" fill="{cols[k]}"/><text x="{x0 + 14 + i * 190}" y="{Hd - 51}" font-size="10">{lab[k][:34]}</text>')
svg.append('</svg>'); open("figure.svg", "w").write("\n".join(svg))
print(json.dumps(res["identity_gate"]))
for b, o in res["curves"].items():
    print(b, o["verify_ok"], o["replays"], o["status_counts"], "order_all_w", o["order_psr_below_incumbent_all_w"], "same_arm", o["best_psr_same_arm_all_w"])
    for d in o["distance"]: print("  ", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in d.items()})
    for wk, pw_ in o["paired"].items():
        print("  ", wk, {k: (round(v["ratio"], 3), [round(x, 3) for x in v["ci95_cluster_bootstrap"]]) for k, v in pw_.items()})
    print("  AA", o["AA"])
