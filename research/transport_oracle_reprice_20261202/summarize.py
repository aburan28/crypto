#!/usr/bin/env python3
"""Tabulate raw/reprice_*.json into raw/summary.json and print Markdown tables."""
import glob, json
rows = []
for f in sorted(glob.glob("raw/reprice_*.json")):
    d = json.load(open(f))
    tag = f.split("reprice_")[1][:-5]
    c = {(r["arm"], r["m"]): r for r in d["census"]}
    for m in (2, 3):
        R = d["ratios"][f"m{m}"]
        rows.append({"cell": tag, "m": m, "replay_all_match": d["replay_all_match"],
                     "checks_all": all(d["checks"].values()),
                     "fu": c[("union", m)]["size"], "Uu": c[("union", m)]["unknowns"], **R})
json.dump(rows, open("raw/summary.json", "w"), indent=1)
keys = ["union_over_plain", "union_over_plain_matchF", "union_over_noorc_union_analogue", "union_over_filteredG_matchF",
        "union_over_aut_plain_sizeplain", "union_over_aut_plain_matchF", "union_over_aut_plain_matchU",
        "union_over_aut_filteredG_matchU", "union_over_best_no_oracle",
        "aut_union_over_aut_plain_match_autunion", "aut_union_over_aut_filteredG_match_autunion",
        "AA_plain_matchF_over_shift", "AA_filteredG_matchF_over_shift", "POS_filteredG_over_plain_matchF",
        "POS_aut_plain_sizeplain_over_plain"]
for m in (2, 3):
    print(f"\n### m = {m}\n")
    print("| cell | replay | " + " | ".join(k.replace("union_over_", "u/").replace("aut_union_over_", "au/") for k in keys) + " |")
    print("|" + "---|" * (len(keys) + 2))
    for r in rows:
        if r["m"] != m: continue
        vals = [f"{r[k]:.3f}" if k in r else "n/a" for k in keys]
        print(f"| {r['cell']} | {'ok' if r['replay_all_match'] and r['checks_all'] else 'FAIL'} | " + " | ".join(vals) + " |")
