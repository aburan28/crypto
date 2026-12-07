"""Post hoc end-to-end composition for an A/B runs/results.tsv (qsplit / fqkara layout), dev, not frozen.
Usage: python3 -I compose_e2e.py RESULTS_TSV COMPOSE_PER_TARGET_JSON OUT_JSON [--allow-partial]
Per target (matched by index): E2E_arm = front_arm + descent_l1c1 (run 1's counted L1+C1 descent, not credited
with any saving). front_A is results.tsv column 2, front_B column 7 (0-based). Distance to rho at w = 0 =
sum(E2E) / sum(rho) over the same targets, for the registered (338,229 bitops/step) and Karatsuba-model
(213,699) rho references in compose.per-target.json. All numbers [pcc:unverified]; both sides are lower bounds."""
import json, statistics, sys
args = [a for a in sys.argv[1:] if not a.startswith("--")]; partial = "--allow-partial" in sys.argv
res, per_json, outp = args
rows = [l.rstrip("\n").split("\t") for l in open(res) if l.strip()]
per = {p["index"]: p for p in json.load(open(per_json))}
if not partial: assert len(rows) == 128, len(rows)
assert len({r[0] for r in rows}) == len(rows), "duplicate index"
T = []
for r in rows:
    p = per[int(r[0])]
    T.append({"index": int(r[0]), "frontA": int(r[2]), "frontB": int(r[7]), "relA": int(r[1]), "relB": int(r[6]),
              "laA": int(r[12]), "laB": int(r[13]), "d": p["descent_l1c1"],
              "rho_reg": p["rho_neg_b1_registered"], "rho_kar": p["rho_neg_b1_karatsuba"]})
n = len(T); S = lambda k: sum(t[k] for t in T)
out = {"schema": "qsplit-dev.compose/v1", "pcc": "unverified", "status": "post hoc composition, not preregistered",
       "partial": partial, "targets": n, "inputs": {"results": res, "compose_per_target": per_json}}
for arm in "AB":
    e2e = S("front" + arm) + S("d")
    out["arm_" + arm] = {
        "mean_relations": S("rel" + arm) / n, "mean_front": S("front" + arm) / n, "mean_linear_algebra": S("la" + arm) / n,
        "mean_descent_l1c1": S("d") / n, "mean_e2e": e2e / n,
        "distance_rho_w0_registered": e2e / S("rho_reg"), "distance_rho_w0_karatsuba": e2e / S("rho_kar"),
        "share_relations": S("rel" + arm) / e2e, "share_descent": S("d") / e2e, "share_linear_algebra": S("la" + arm) / e2e,
        "distance_rho_w0_registered_median": statistics.median((t["front" + arm] + t["d"]) / t["rho_reg"] for t in T)}
out["E2E_B_over_A"] = (S("frontB") + S("d")) / (S("frontA") + S("d"))
json.dump(out, open(outp, "w"), indent=1)
a, b = out["arm_A"], out["arm_B"]
print(f"targets={n}{' PARTIAL' if partial else ''}  [pcc:unverified]")
print(f"E2E mean  A {a['mean_e2e']:.4e}  B {b['mean_e2e']:.4e}  B/A {out['E2E_B_over_A']:.4f}")
print(f"dist reg  A {a['distance_rho_w0_registered']:.5f}  B {b['distance_rho_w0_registered']:.5f}")
print(f"dist kar  A {a['distance_rho_w0_karatsuba']:.5f}  B {b['distance_rho_w0_karatsuba']:.5f}")
print(f"shares B  rel {b['share_relations']:.3f}  desc {b['share_descent']:.3f}  la {b['share_linear_algebra']:.3f}")
