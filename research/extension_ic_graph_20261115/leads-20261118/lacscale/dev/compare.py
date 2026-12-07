#!/usr/bin/env python3
"""LACSCALE dev comparison (dev, not frozen): X (no LACSCALE) vs Y (LACSCALE=1).
Usage: compare.py X_DIR Y_DIR [REF_DIR]  -> one JSON line."""
import gzip, hashlib, json, os, sys
x, y = sys.argv[1:3]; ref = sys.argv[3] if len(sys.argv) > 3 else None
def strip(o, drop=()):
    if isinstance(o, dict): return {q: strip(v) for q, v in o.items() if not q.endswith("wall_ns") and q not in drop}
    if isinstance(o, list): return [strip(v) for v in o]
    return o
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
out = {"files": {}}
fx, fy = sorted(os.listdir(x)), sorted(os.listdir(y))
out["same_file_list"] = fx == fy
for f in fx:
    if f == "pipeline.summary.json": continue
    out["files"][f] = {"sha256_X": sha(f"{x}/{f}"), "identical": sha(f"{x}/{f}") == sha(f"{y}/{f}")}
A, B = json.load(open(f"{x}/pipeline.summary.json")), json.load(open(f"{y}/pipeline.summary.json"))
W = ("pipeline_wall_ns_practicality_only",)
out["summary_equal_outside_phases_rank_checks_wall"] = strip(A, W + ("phases", "rank_checks")) == strip(B, W + ("phases", "rank_checks"))
ra, rb = A["rank_checks"], B["rank_checks"]
out["n_checks"] = len(ra)
out["schedule_equal"] = [(c["b_count"], c["rows"]) for c in ra] == [(c["b_count"], c["rows"]) for c in rb]
out["rank_results_equal_outside_counts"] = all(strip(a["result"], ("counts",)) == strip(b["result"], ("counts",)) for a, b in zip(ra, rb))
out["attempts_hash"] = hashlib.sha256(json.dumps([c["result"]["attempts"] for c in ra], sort_keys=True).encode()).hexdigest()
out["kernels_hash_X"] = hashlib.sha256(json.dumps([c["result"]["kernel"] for c in ra]).encode()).hexdigest()
out["kernels_hash_Y"] = hashlib.sha256(json.dumps([c["result"]["kernel"] for c in rb]).encode()).hexdigest()
out["n_attempts"] = sum(len(c["result"]["attempts"]) for c in ra)
out["n_certified"] = sum(c["result"]["rank_certificate"] is not None for c in ra)
out["counts_X"] = [c["result"]["counts"] for c in ra]; out["counts_Y"] = [c["result"]["counts"] for c in rb]
px = {p["phase"]: int(p["diagnostic_priced_bitops"]) for p in A["phases"]}
py = {p["phase"]: int(p["diagnostic_priced_bitops"]) for p in B["phases"]}
out["non_la_phases_equal"] = {k: v for k, v in px.items() if k != "linear_algebra"} == {k: v for k, v in py.items() if k != "linear_algebra"}
out["la_X"], out["la_Y"] = px["linear_algebra"], py["linear_algebra"]
out["R_linear_algebra"] = py["linear_algebra"] / px["linear_algebra"]
out["R_front"] = sum(v for k, v in py.items() if k != "descent") / sum(v for k, v in px.items() if k != "descent")
out["R_total"] = sum(py.values()) / sum(px.values())
out["products_ratio"] = sum(c["products"] for c in out["counts_Y"]) / sum(c["products"] for c in out["counts_X"])
if ref:
    r = {}
    for f in ("dexact.jsonl", "quotient.json"):
        rp = f"{ref}/{f}"; rb_ = gzip.open(rp + ".gz").read() if os.path.exists(rp + ".gz") else open(rp, "rb").read()
        r[f] = rb_ == open(f"{x}/{f}", "rb").read()
    R = json.load(open(f"{ref}/pipeline.summary.json"))
    r["summary_equal_outside_phases_rank_checks_wall"] = strip(R, W + ("phases", "rank_checks")) == strip(A, W + ("phases", "rank_checks"))
    r["rank_results_equal_outside_counts"] = [strip(c["result"]) for c in R["rank_checks"]] == [strip(c["result"]) for c in ra]
    pr = {p["phase"]: int(p["diagnostic_priced_bitops"]) for p in R["phases"]}
    r["phases_equal"] = pr == px
    r["la_ref"] = pr.get("linear_algebra")
    out["X_vs_committed"] = r
del out["counts_X"], out["counts_Y"]
print(json.dumps(out, sort_keys=True))
