#!/usr/bin/env python3
"""ecbench.spec/v2 specs for lane 3 (binary k-sum arms as ecbench records). Curves, N0, target seeds and arm names are those of
research/ic_binary_generic_incumbent_20261119 (read from its specs/ and make_specs.py conventions); only the schema (v2,
diagnostic curve_policy), the measurement seed and the arm container (ic.pipeline records instead of the example) change.
  make_specs.py   -> specs/B<n>-r<rep>.json  (3 curves x 3 replicates)"""
import json, os
OLD = "../ic_binary_generic_incumbent_20261119/specs/B{b}-r{rep}.json"
SIZES = {21: (10, 9), 24: (12, 9), 27: (16, 12)}   # (m=4 N0, m=5 N0)
MAXT = "13528399621"
DELTAS = (-1, 0, 1, 2)

def ic(name, role, m, n, free):
    return {"name": name, "role": role, "method": {"id": "ic.pipeline", "params": {
        "factor_base": f"binary-multiplier:size={n},mult=1",
        "oracle": f"ksum:m={m},prune=1" + (",free=1" if free else ""), "max_trials": MAXT}}}

def arms(b):
    n4, n5 = SIZES[b]
    out = [{"name": "rho-neg", "role": "reference", "method": {"id": "rho.negation"}},
           {"name": "rho-neg-aa", "role": "control", "method": {"id": "rho.negation"}}]
    for free in (0, 1):
        for m, n0 in ((4, n4), (5, n5)):
            for d in (DELTAS if not free else (0,)):   # free=1 only at N0 (wall-time budget)
                role = "baseline" if (not free and d == 0) else "candidate"
                out.append(ic(f"k{m}-{'pf' if free else 'p'}-{'m' if d < 0 else 'p'}{abs(d)}", role, m, n0 + d, free))
    out.append(ic("k5-p-p0-aa", "control", 5, n5, 0))
    return out

for b in SIZES:
    for rep in (1, 2, 3):
        old = json.load(open(OLD.format(b=b, rep=rep)))
        spec = {"schema": "ecbench.spec/v2",
                "curve_policy": {"mode": "diagnostic", "off_panel_reason": "Independent-instrument re-measurement of the 2026-11-19 generic binary k-sum study on its three registered random-binary curves (n = 21, 24, 27), which are off the canonical ladder."},
                "label": f"ic_binary_ksum_ecbench_20261201 B{b} replicate {rep}",
                "description": "Binary pruned negation-folded k-sum arms (and free=1) as ecbench records with matched rho-neg. Public synthetic curve; no security claim.",
                "workloads": old["workloads"], "arms": arms(b),
                "measurement": {"rounds": 3, "warmup": 0, "order": "alternate_measured", "seed": 20261201000 + b * 10 + rep,
                                "isolation_required": "L0", "timeout_seconds": 1800}}
        assert old["workloads"]["target_seed"] == 20261119000 + b * 10 + rep and old["workloads"]["targets_per_curve"] == 48
        os.makedirs("specs", exist_ok=True)
        json.dump(spec, open(f"specs/B{b}-r{rep}.json", "w"), indent=1)
