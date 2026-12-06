"""Fill README.draft.md placeholders from analysis.json, compose.qsplit.json and build.out (dev, not frozen).
Mechanical fields only; fields in UPPER_CASE that need judgment ({{FREEZE_COMMIT}}, {{HOST_SHARING_NOTE}},
{{CPU_NOTE}}, {{DEVIATIONS}}) are left in place and listed at the end. Usage: fill_readme.py DRAFT ANALYSIS COMPOSE BUILD_OUT OUT"""
import glob, json, os, re, sys
draft, an, co, bo, outp = sys.argv[1:]
A = json.load(open(an)); C = json.load(open(co)); stage = os.path.dirname(an)
ctl = dict(l.strip().split("=") for l in open(os.path.join(stage, "controls.kv")) if "=" in l)
v = {k: ctl.get(k, "MISSING") for k in ("identity", "rank", "pc1", "pc0")}
def f4(x): return f"{x:.4f}"
for k, r in A["ratios"].items():
    v[k] = f4(r["point"]); v[k + ".ci"] = f"{f4(r['ci95'][0])}–{f4(r['ci95'][1])}"; v[k + ".3"] = f"{r['point']:.3f}"
v["verdict"] = A["verdict_relations"]
lo, hi = A["ratios"]["R_relations"]["ci95"]
v["VERDICT_SENTENCE"] = {"REDUCES": f"The upper bound, {f4(hi)}, is below 1 but not below 0.8.",
    "MATERIAL-REDUCTION": f"The upper bound, {f4(hi)}, is below 0.8.",
    "INCREASES": f"The lower bound, {f4(lo)}, is above 1.",
    "INCONCLUSIVE": f"The interval, {f4(lo)}–{f4(hi)}, contains 1."}[v["verdict"]]
mb = A["mean_bitops"]
for k in ("relA", "relB", "frontA", "frontB"): v[k] = f"{mb[k]:.4g}".replace("e+12", "e12")
a, b = C["arm_A"], C["arm_B"]
assert abs(a["mean_descent_l1c1"] - mb["Cl1c1"]) < 1, "compose descent != analysis Cl1c1"
assert abs(b["mean_front"] - mb["frontB"]) < 1 and abs(a["mean_front"] - mb["frontA"]) < 1
assert abs(C["E2E_B_over_A"] - A["ratios"]["E2E_with_l1c1_descent"]["point"]) < 1e-12
v.update(e2eA=f"{a['mean_e2e']:.4g}".replace("e+12", "e12"), e2eB=f"{b['mean_e2e']:.4g}".replace("e+12", "e12"),
         distRegA=f"{a['distance_rho_w0_registered']:.5f}", distRegB=f"{b['distance_rho_w0_registered']:.5f}",
         distKarA=f"{a['distance_rho_w0_karatsuba']:.5f}", distKarB=f"{b['distance_rho_w0_karatsuba']:.5f}",
         shareRel=f"{b['share_relations']:.0%}", shareDesc=f"{b['share_descent']:.0%}", shareLA=f"{b['share_linear_algebra']:.0%}")
m = [l for l in open(bo) if l.rstrip().endswith("/qsplit_prepare")]
v["QSPLIT_BIN_SHA_SHORT"] = m[-1][:10] if m else "MISSING"
parts = sorted(glob.glob(os.path.join(stage, "RAW.sha256.part*")))
v["PARTS"] = f"00..{len(parts)-1:02d}" if len(parts) > 1 else "00"
t = open(draft).read()
t = re.sub(r"\{\{([A-Za-z0-9_.]+)\}\}", lambda g: v.get(g.group(1), g.group(0)), t)
open(outp, "w").write(t)
left = sorted(set(re.findall(r"\{\{[A-Za-z0-9_.]+\}\}", t)))
print("README filled ->", outp, "| judgment placeholders left:", " ".join(left) or "none")
