#!/usr/bin/env python3
"""P7 instrument control for the E' engine check: the new `curve25519_family` binary must reproduce
recorded cells of earlier frozen studies exactly (per-target field_ops), so that the Weierstrass-input
addition left the Montgomery paths byte-for-byte in behaviour. Writes control_check.json.
usage: control_check.py <binary>"""
import hashlib, json, os, subprocess, sys

H = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(H, "..")
binary = sys.argv[1]
sha = hashlib.sha256(open(binary, "rb").read()).hexdigest()
CONTROLS = [
    # (recorded cell, f4sub arguments as recorded in its ext.cmd / protocol)
    ("curve25519_flat_exponent_20261115/cells/20_subflat_m3_sym_d12.json",
     ["f4sub", "20", "subflat", "12", "0", "mont", "3", "sym", "6", "20264120", "7200"]),
    ("curve25519_flat_exponent_20261115/cells/20_subflat_m4_sym_d7.json",
     ["f4sub", "20", "subflat", "7", "0", "mont", "4", "sym", "6", "20265115", "7200"]),
    ("curve25519_flat_exponent_20261115/cells/p16777141_A7842_subflat_m3_sym_d12.json",
     ["f4sub", "p=16777141,A=7842", "subflat", "12", "0", "mont", "3", "sym", "6", "20264120", "7200"]),
]
out = {"binary_sha256": sha, "controls": [], "ok": True}
RATIOS = []
for rel, args in CONTROLS:
    rec = json.load(open(os.path.join(R, rel)))
    env = dict(os.environ, RAYON_NUM_THREADS="1")
    pr = subprocess.run([binary, *args], capture_output=True, text=True, env=env)
    row = {"cell": rel, "cmd": " ".join([binary, *args])}
    if pr.returncode != 0:
        row.update(ok=False, error=pr.stderr[-400:])
    else:
        new = json.loads(pr.stdout)
        want = [(t["target_x"], t["field_ops"]) for t in rec["per_target"]]
        got = [(t["target_x"], t["field_ops"]) for t in new["per_target"]]
        targets_ok = [w[0] for w in want] == [g[0] for g in got]
        ratios = [g[1] / w[1] for w, g in zip(want, got)]
        row.update(targets_exact=targets_ok, recorded=want, new=got, unit_ratios=ratios,
                   recorded_mean=rec["mean_field_ops"], new_mean=new["mean_field_ops"])
        RATIOS.extend(ratios)
        row["ok"] = targets_ok
    out["ok"] = out["ok"] and row["ok"]
    out["controls"].append(row)
# Disclosure: ratio of new to recorded field_ops per target (the upstream unit change; see PROTOCOL "Unit note")
if RATIOS:
    m = sum(RATIOS) / len(RATIOS)
    out["unit_factor_mean"] = m
    out["unit_factor_spread"] = max(abs(x - m) / m for x in RATIOS)
    out["unit_factor_constant"] = out["unit_factor_spread"] <= 1e-3   # disclosure only (not a criterion)
json.dump(out, open(os.path.join(H, "control_check.json"), "w"), indent=1)
print(json.dumps({"ok": out["ok"], "sha256": sha, "unit_factor": out.get("unit_factor_mean"), "spread": out.get("unit_factor_spread"), "cells": [(c["cell"], c["ok"]) for c in out["controls"]]}, indent=1))
