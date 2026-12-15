#!/usr/bin/env python3
"""Second, deliberately short application of PROTOCOL.md 'Verdict rule' (this validator's own code, B = 20000 bootstrap,
different seed from validate.py). Reads only raw cells, l3_baselines.json and the P7 control outputs in p7/.
usage: verdict_own.py <study_dir> <p7_dir> <out.json>"""
import glob, json, math, os, sys
import numpy as np
D, P7D, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
FREEZE_SHA = "a7d8ee6a3c83983f5d25a225447c756a6c538c792f87683aca174a11f66aead4"
rng = np.random.default_rng(777)
B = 20000
cells = {os.path.basename(f): json.load(open(f)) for f in glob.glob(os.path.join(D, "cells", "*.json"))}
L3 = json.load(open(os.path.join(D, "l3_baselines.json")))["cells"]
def bootratio(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    ia = rng.integers(0, len(a), (B, len(a))); ib = rng.integers(0, len(b), (B, len(b)))
    r = a[ia].mean(1) / b[ib].mean(1)
    return a.mean() / b.mean(), np.percentile(r, 2.5), np.percentile(r, 97.5)
cov = {}; ops = {}
for n, c in cells.items():
    e = c["ext"]
    if n.startswith("census_"): cov.setdefault((e["k"], e["t"], e["arm"]), []).append(c["covered_points"]["m2"])
    if n.startswith("cost_"): ops.setdefault((e["k"], e["t"], e["arm"]), []).append(np.mean([r["field_ops"] for r in c["per_target"]]))
R = {}
# P1
z1 = []
for k in (16, 18, 20):
    for t in (4, 5, 6):
        for arm, la in (("E", "E.x"), ("Ep", "Ep.x")):
            v = np.array(cov[(k, t, arm)], float); b = L3[f"{k}|{t}|{la}"]
            z1.append(((v.mean() - b["mean_D"]) / (b["sd_D"] * math.sqrt(1 / b["n"] + 1 / len(v))), k, t, arm))
R["P1"] = {"n_ok": sum(abs(z[0]) <= 3 for z in z1), "n": len(z1), "held": sum(abs(z[0]) <= 3 for z in z1) >= 17 and len(z1) == 18, "max_abs_z": max(z1, key=lambda z: abs(z[0]))}
# P2
bands = {4: (1.12, 1.33), 5: (1.04, 1.18), 6: (1.01, 1.11)}
p2 = []
for k in (16, 18, 20):
    for t in (4, 5, 6):
        pt, lo, hi = bootratio(cov[(k, t, "Ep")], cov[(k, t, "E")])
        p2.append(dict(k=k, t=t, pt=pt, lo=lo, hi=hi, in_band=bands[t][0] <= pt <= bands[t][1], excl1=lo > 1))
p2_ok = all(c["in_band"] and c["excl1"] for c in p2 if c["t"] in (4, 5)) and all(c["in_band"] for c in p2 if c["t"] == 6) and sum(c["excl1"] for c in p2 if c["t"] == 6) >= 2
R["P2"] = {"held": bool(p2_ok), "cells": p2, "violations": [(c["k"], c["t"], "out_of_band" if not c["in_band"] else "ci_includes_1") for c in p2 if (not c["in_band"]) or (c["t"] in (4, 5) and not c["excl1"])]}
# P3
p3 = []
for k in (16, 18, 20):
    for t in (4, 5, 6):
        e, ep = np.mean(ops[(k, t, "E")]), np.mean(ops[(k, t, "Ep")]); p3.append(dict(k=k, t=t, ratio=ep / e, dev=abs(ep / e - 1), in_band=0.90 <= ep / e <= 1.10))
R["P3"] = {"held_band": all(c["in_band"] for c in p3), "max_dev": max(c["dev"] for c in p3), "n_dev_gt_1e-5": [(c["k"], c["t"], c["dev"]) for c in p3 if c["dev"] > 1e-5], "cells": p3}
# P4 (joint bootstrap; r from twoisog cell; transport = 2 mult + 1 inv * 1.5 ceil(log2 p))
p4 = []
for k in (16, 18, 20):
    tw = cells[f"twoisog_k{k}.json"]; r = tw["E"]["r"]; c0 = tw["transport_cost_per_point"]; tr = c0["multiplications"] + c0["inversions"] * 1.5 * math.ceil(math.log2(tw["E"]["p"]))
    for t in (4, 5, 6):
        a, b = np.array(ops[(k, t, "Ep")]), np.array(ops[(k, t, "E")]); ce, cep = np.array(cov[(k, t, "E")], float), np.array(cov[(k, t, "Ep")], float)
        pt = ((a.mean() + tr) / (cep.mean() / (r - 1))) / (b.mean() / (ce.mean() / (r - 1)))
        ia = rng.integers(0, len(a), (B, len(a))); ib = rng.integers(0, len(b), (B, len(b))); iva = rng.integers(0, 200, (B, 200)); ivb = rng.integers(0, 200, (B, 200))
        rr = ((a[ia].mean(1) + tr) / (cep[iva].mean(1) / (r - 1))) / (b[ib].mean(1) / (ce[ivb].mean(1) / (r - 1)))
        p4.append(dict(k=k, t=t, pt=pt, lo=np.percentile(rr, 2.5), hi=np.percentile(rr, 97.5), upper_below_1=np.percentile(rr, 97.5) < 1, transport=tr, share=tr / a.mean()))
R["P4"] = {"held": all(c["upper_below_1"] for c in p4 if c["t"] in (4, 5)) and all(c["share"] < 1e-3 for c in p4), "cells": p4,
           "violations": [(c["k"], c["t"], c["hi"]) for c in p4 if c["t"] in (4, 5) and not c["upper_below_1"]]}
# P5
yl = []
for n, c in sorted(cells.items()):
    if not n.startswith("yield_"): continue
    e = c["ext"]; r = cells[f"twoisog_k{e['k']}.json"]["E"]["r"]
    hits = sum(1 for x in c["per_target"] if x["complete"] and not x["inconsistent"]); N = len(c["per_target"])
    c0 = cells[f"census_k{e['k']}_t{e['t']}_{e['arm']}_j0.json"]["covered_points"]["m2"]
    ex = N * c0 / (r - 1); yl.append(dict(cell=n, N=N, hits=hits, expected=ex, z=(hits - ex) / math.sqrt(ex)))
R["P5"] = {"held": len(yl) == 4 and all(abs(y["z"]) <= 3 for y in yl), "cells": yl}
# P6
p6 = []
for k in (16, 18, 20):
    for t in (4, 5, 6):
        pt, lo, hi = bootratio(cov[(k, t, "E_aa")], cov[(k, t, "E")]); p6.append(dict(k=k, t=t, pt=pt, lo=lo, hi=hi, contains1=lo <= 1 <= hi))
R["P6"] = {"held": sum(c["contains1"] for c in p6) >= 8, "n_contains1": sum(c["contains1"] for c in p6), "excluding": [c for c in p6 if not c["contains1"]], "cells": p6}
# P7: sha in every cell record + three controls: target_x sequences identical (validator's own runs in p7/ vs the recorded flat-study cells)
sha_ok = all(c["ext"]["bin_sha256"] == FREEZE_SHA for c in cells.values())
import subprocess
ctr = []
for rel, f in (("20_subflat_m3_sym_d12", "ctrl_d12_m3.json"), ("20_subflat_m4_sym_d7", "ctrl_d7_m4.json"), ("p16777141_A7842_subflat_m3_sym_d12", "ctrl_k24_d12_m3.json")):
    rec = json.loads(subprocess.run(["git", "-C", "/home/user/crypto", "show", f"febaf1d39d:research/curve25519_flat_exponent_20261115/cells/{rel}.json"], capture_output=True, text=True, check=True).stdout)
    new = json.load(open(os.path.join(P7D, f)))
    ctr.append({"cell": rel, "target_x_identical": [t["target_x"] for t in rec["per_target"]] == [t["target_x"] for t in new["per_target"]], "n": len(rec["per_target"])})
R["P7"] = {"held": sha_ok and all(c["target_x_identical"] for c in ctr), "sha_in_all_%d_cells" % len(cells): sha_ok, "controls": ctr}
inst = R["P1"]["held"] and R["P5"]["held"] and R["P6"]["held"] and R["P7"]["held"]
R["instrument_valid"] = bool(inst)
R["verdict"] = "no verdict (instrument invalid)" if not inst else ("confirmed at engine level" if R["P2"]["held"] and R["P3"]["held_band"] and R["P4"]["held"] else "not confirmed; failed: " + ", ".join(n for n, ok in (("P2", R["P2"]["held"]), ("P3", R["P3"]["held_band"]), ("P4", R["P4"]["held"])) if not ok))
json.dump(R, open(OUT, "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print(json.dumps({k: (v if k in ("instrument_valid", "verdict") else {kk: vv for kk, vv in v.items() if kk != "cells"}) for k, v in R.items()}, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
