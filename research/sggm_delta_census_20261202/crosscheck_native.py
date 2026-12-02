#!/usr/bin/env python3
"""Instrument A/A #2: this census vs the native src/bin/sggm_census.rs snapshot
(research/sggm_census_20261201/check-20261202.json): measured fraction and verdicts."""
import json, os
here = os.path.dirname(os.path.abspath(__file__))
repo = os.path.abspath(os.path.join(here, "..", ".."))
c = json.load(open(os.path.join(here, "delta_census.json")))
nat = json.load(open(os.path.join(repo, "research/sggm_census_20261201/check-20261202.json")))
n = {r["arm"]: r for r in nat["rows"] if r["source"] == "leaderboard"}
out, mine_only = [], []
for r in c["rows"]:
    k = f"{r['slug']}/{r['variant']}"
    if k in n and r.get("delta_hat") is not None and n[k].get("fraction") is not None:
        out.append({"id": k, "census_fraction": r["delta_hat"], "native_fraction": n[k]["fraction"],
                    "rel_diff": abs(r["delta_hat"] - n[k]["fraction"]) / n[k]["fraction"],
                    "census_flag_point": r.get("flag_point"), "census_flag_exact": r.get("flag_exact"),
                    "native_verdict": n[k]["verdict"], "native_flags": n[k].get("flags"),
                    "native_delta_capacity": n[k].get("delta_capacity"),
                    "census_delta_exact_upper": r.get("delta_exact_upper")})
    else:
        mine_only.append(k)
summ = {"matched": len(out), "native_leaderboard_rows": len(n), "census_only": mine_only,
        "max_rel_diff_fraction": max(x["rel_diff"] for x in out),
        "native_kills_on_leaderboard": sum(1 for x in n.values() if x["verdict"] == "kill"),
        "native_kill_measured_only_flag": [x["arm"] for x in n.values() if "kill_measured_only" in (x.get("flags") or [])],
        "census_flags": [x["id"] for x in out if x["census_flag_point"]]}
json.dump({"summary": summ, "rows": out}, open(os.path.join(here, "crosscheck_native.json"), "w"), indent=1)
print(json.dumps(summ, indent=1))
