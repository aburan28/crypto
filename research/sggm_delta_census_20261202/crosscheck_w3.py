#!/usr/bin/env python3
"""Instrument A/A: compare this census's delta_hat with the W3 audit's delta_measured
(an independent Rust producer, examples/lit2026_w3_ggm_audit.rs, run 2026-10-11)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
repo = os.path.abspath(os.path.join(here, "..", ".."))
c = json.load(open(os.path.join(here, "delta_census.json")))
w3 = json.load(open(os.path.join(repo, "research/lit2026_w3_ggm_audit_20261011/reports/run-20261011T2012Z/table.json")))
w = {r["id"]: r for r in w3["rows"]}
out = []
for r in c["rows"]:
    key = f"{r['slug']}/{r['variant']}"
    if key in w and w[key].get("delta_measured") is not None and r.get("delta_hat") is not None:
        a, b = r["delta_hat"], w[key]["delta_measured"]
        out.append({"id": key, "census": a, "w3": b, "rel_diff": abs(a - b) / max(b, 1e-300),
                    "w3_delta_counting_upper": w[key].get("delta_counting_upper"),
                    "census_delta_counting": r.get("delta_counting")})
mx = max(out, key=lambda x: x["rel_diff"]) if out else None
summ = {"matched_ids": len(out), "census_rows": len(c["rows"]), "w3_rows": len(w3["rows"]),
        "max_rel_diff": mx["rel_diff"] if mx else None, "worst": mx,
        "n_exact_1e9": sum(1 for x in out if x["rel_diff"] < 1e-9)}
json.dump({"summary": summ, "rows": out}, open(os.path.join(here, "crosscheck_w3.json"), "w"), indent=1)
print(json.dumps(summ, indent=1))
