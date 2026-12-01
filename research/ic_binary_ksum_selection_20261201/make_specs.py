#!/usr/bin/env python3
"""Specs for the selection lane: the parent's workloads, seeds and incumbent arms, plus the psr arms and controls.
  make_specs.py -> specs/B<n>-r<rep>.json (24 arms) and specs/gate-B21-r1.json (identity gate: k5-p-p0 only)"""
import json, os
PAR = "../ic_binary_ksum_ecbench_20261201/specs/B{b}-r{rep}.json"
SIZES = {21: (10, 9), 24: (12, 9), 27: (16, 12)}   # (m=4 N0, m=5 N0), as the parent
MAXT = "13528399621"
DELTAS = (-1, 0, 1, 2)
def ic(name, role, m, n, split, renew):
    p = {"factor_base": f"binary-multiplier:size={n},mult=1", "oracle": f"ksum:m={m},prune=1" + (",split=1" if split else ""), "max_trials": MAXT}
    if renew: p["targets"] = "stride-renew"
    return {"name": name, "role": role, "method": {"id": "ic.pipeline", "params": p}}
def arms(b):
    n4, n5 = SIZES[b]
    out = [{"name": "rho-neg", "role": "reference", "method": {"id": "rho.negation"}}, {"name": "rho-neg-aa", "role": "control", "method": {"id": "rho.negation"}}]
    for m, n0 in ((4, n4), (5, n5)):
        for d in DELTAS:
            t = f"{'m' if d < 0 else 'p'}{abs(d)}"
            out.append(ic(f"k{m}-p-{t}", "baseline" if d == 0 else "candidate", m, n0 + d, 0, 0))
    out.append(ic("k5-p-p0-aa", "control", 5, n5, 0, 0))
    for m, n0 in ((4, n4), (5, n5)):
        for d in DELTAS:
            t = f"{'m' if d < 0 else 'p'}{abs(d)}"
            out.append(ic(f"k{m}-psr-{t}", "candidate", m, n0 + d, 1, 1))
    out.append(ic("k5-psr-p0-aa", "control", 5, n5, 1, 1))
    for m, n0 in ((4, n4), (5, n5)):
        out.append(ic(f"k{m}-ps-p0", "control", m, n0, 1, 0)); out.append(ic(f"k{m}-pr-p0", "control", m, n0, 0, 1))
    return out
os.makedirs("specs", exist_ok=True)
for b in SIZES:
    for rep in (1, 2, 3):
        old = json.load(open(PAR.format(b=b, rep=rep)))
        spec = {k: old[k] for k in ("schema", "curve_policy", "workloads", "measurement")}
        spec["label"] = f"ic_binary_ksum_selection_20261201 B{b} replicate {rep}"
        spec["description"] = "Binary pruned k-sum incumbent vs split=1 + stride-renew (psr) and single-lever controls, matched rho-neg. Public synthetic curve; no security claim."
        spec["arms"] = arms(b)
        assert old["measurement"]["seed"] == 20261201000 + b * 10 + rep
        json.dump(spec, open(f"specs/B{b}-r{rep}.json", "w"), indent=1)
        if (b, rep) == (21, 1):
            g = dict(spec); g["label"] = "gate B21 replicate 1: incumbent k5-p-p0 only"
            g["arms"] = [a for a in spec["arms"] if a["name"] == "k5-p-p0"]
            json.dump(g, open("specs/gate-B21-r1.json", "w"), indent=1)
