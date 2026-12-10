#!/usr/bin/env python3
"""Iteration 15, track B: gates-minimising-D sweep (closes the iteration-14
caveat: the reference's best_for minimises the cluster size P, not the gate
count). For each (L, g) of the iteration-14 sweep, evaluate every admissible
digit count D in (2, 4, 8, 16, 32, 64, 128, 256) (D <= L+2, as in the
reference) and record (gates, P) for BOTH the P-minimising D (reference
choice) and the gates-minimising D (if unique). Raw: gates_min_sweep.json.

Toy/development tier: [pcc:unverified]; no claim beyond the table.
"""
import json
import sys
from pathlib import Path

NET = Path("/home/adamburan/work/crypto/research/prime_cube_threshold_20261207/"
           "upstream_fast_ecdlp/scripts/network")
sys.path.insert(0, str(NET))
import check_network as cn  # noqa: E402

LS = [64, 256, 1024, 4096, 16384]
GS = [16, 768]

rows = []
for g in GS:
    for L in LS:
        cands = []
        for D in (2, 4, 8, 16, 32, 64, 128, 256):
            if D > L + 2:
                break
            try:
                sp, nodes, edges = cn.build(L, 2, D)
                cs = cn.nl.cluster_sizes(nodes, edges, g)
                cands.append({"D": D, "gates": cs["gates"], "P": cs["P"]})
            except Exception as exc:
                cands.append({"D": D, "error": repr(exc)})
        ok = [c for c in cands if "gates" in c]
        if not ok:
            rows.append({"g": g, "L": L, "error": "no admissible D"})
            continue
        pmin = min(ok, key=lambda c: c["P"])
        gmin = min(ok, key=lambda c: c["gates"])
        rows.append({
            "g": g, "L": L,
            "pmin_D": pmin["D"], "pmin_gates": pmin["gates"], "pmin_P": pmin["P"],
            "gmin_D": gmin["D"], "gmin_gates": gmin["gates"], "gmin_P": gmin["P"],
            "all": [{k: c[k] for k in ("D", "gates", "P")} for c in ok],
        })

for r in rows:
    print({k: v for k, v in r.items() if k != "all"})
Path("gates_min_sweep.json").write_text(json.dumps(rows, indent=1))
