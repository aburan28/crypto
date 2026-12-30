#!/usr/bin/env python3
"""Identity control IC1/IC2/IC3 (PROTOCOL.md §5).

The `--group-law fast` switch must change the price of the measurement and
nothing else: the same steps, the same relations, the same answers.
Writes identity_control.json; prints PASS/FAIL per field.
"""
import json, sys, os

D = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))

RHO_SAME = ["steps", "walk_ops", "group_ops", "native", "ok", "certified",
            "compares_uncharged", "hash_uncharged", "coef_adds_uncharged"]
IC_SAME = ["trials", "relations", "candidates", "group_ops", "walk_ops",
           "la_mul", "la_add", "rel_mul", "certified", "ok", "core_rows",
           "core_cols", "splits", "fb_cols", "setup_ops"]


def load(tag):
    p = os.path.join(D, tag + ".jsonl")
    if not os.path.exists(p):
        return {}
    out = {}
    for line in open(p):
        r = json.loads(line)
        if r.get("kind") != "run":
            continue
        out[(r["p"], r["curve_seed"], r["seed"], r["arm"].split("+")[0])] = r
    return out


def compare(tag_c, tag_f, fields, label):
    c, f = load(tag_c), load(tag_f)
    keys = sorted(set(c) & set(f))
    bad, rows = [], []
    for k in keys:
        a, b = c[k], f[k]
        for fl in fields:
            if a.get(fl) != b.get(fl):
                bad.append((k, fl, a.get(fl), b.get(fl)))
        rows.append({
            "key": list(k),
            "cantor_mul": [a.get("cantor_mul"), b.get("cantor_mul")],
            "cantor_inv": [a.get("cantor_inv"), b.get("cantor_inv")],
            "group_ops": a.get("group_ops"),
            "fast_ops": b.get("fast_ops"),
            "fallback_ops": b.get("fallback_ops"),
            "trivial_ops": b.get("trivial_ops", 0),
            "group_law": b.get("group_law"),
        })
    return {"label": label, "pairs": len(keys), "mismatches": bad,
            "only_in_cantor": len(set(c) - set(f)),
            "only_in_fast": len(set(f) - set(c)), "rows": rows}


res = {"rho": compare("phase0_R_cantor", "phase0_R_fast", RHO_SAME, "rho arm R"),
       "ic": compare("phase0_c_cantor", "phase0_c_fast", IC_SAME, "IC arm c")}

# IC3: tally closure and fallback rate, and P4: FPM_mid per group op.
tally, fb_tot, go_tot = [], 0, 0
cost = {}
for which, tag_c, tag_f in (("rho", "phase0_R_cantor", "phase0_R_fast"),
                            ("ic", "phase0_c_cantor", "phase0_c_fast")):
    c, f = load(tag_c), load(tag_f)
    for k in sorted(set(c) & set(f)):
        a, b = c[k], f[k]
        go = b["group_ops"]
        parts = b.get("fast_ops", 0) + b.get("fallback_ops", 0) + b.get("trivial_ops", 0)
        tally.append({"key": list(k), "group_ops": go, "tallied": parts,
                      "closed": parts == go})
        fb_tot += b.get("fallback_ops", 0)
        go_tot += go
        if which == "rho":
            cost.setdefault(k[0], []).append({
                "cantor": ((a["cantor_mul"] + 10 * a["cantor_inv"]) / go,
                           a["cantor_mul"] / go, a["cantor_inv"] / go),
                "fast": ((b["cantor_mul"] + 10 * b["cantor_inv"]) / go,
                         b["cantor_mul"] / go, b["cantor_inv"] / go)})

per_op = {}
for p, v in cost.items():
    mc = sum(x["cantor"][0] for x in v) / len(v)
    mf = sum(x["fast"][0] for x in v) / len(v)
    per_op[str(p)] = {
        "fpm_mid_per_group_op_cantor": mc,
        "fpm_mid_per_group_op_fast": mf,
        "speedup": mc / mf if mf else None,
        "mul_per_group_op_cantor": sum(x["cantor"][1] for x in v) / len(v),
        "mul_per_group_op_fast": sum(x["fast"][1] for x in v) / len(v),
        "inv_per_group_op_cantor": sum(x["cantor"][2] for x in v) / len(v),
        "inv_per_group_op_fast": sum(x["fast"][2] for x in v) / len(v),
    }

res["tally_closure"] = {"ops": len(tally), "all_closed": all(t["closed"] for t in tally),
                        "detail": tally}
res["fallback_rate"] = {"fallback_ops": fb_tot, "group_ops": go_tot,
                        "rate": (fb_tot / go_tot) if go_tot else None}
res["per_group_op_cost"] = per_op

json.dump(res, open(os.path.join(D, "identity_control.json"), "w"), indent=2)

print("== identity control (PROTOCOL.md §5) ==")
for k in ("rho", "ic"):
    r = res[k]
    print(f"P1 {r['label']}: pairs={r['pairs']} mismatches={len(r['mismatches'])} "
          f"{'PASS' if r['pairs'] and not r['mismatches'] else 'FAIL'}")
    for m in r["mismatches"][:10]:
        print("   MISMATCH", m)
print(f"P2 tally closure: {'PASS' if res['tally_closure']['all_closed'] else 'FAIL'} "
      f"({res['tally_closure']['ops']} ops)")
fr = res["fallback_rate"]["rate"]
print(f"P3 fallback rate: {fr} {'PASS' if fr is not None and fr < 0.01 else 'FAIL'}")
for p, v in sorted(per_op.items(), key=lambda x: int(x[0])):
    print(f"P4 p={p}: FPM_mid/group-op cantor={v['fpm_mid_per_group_op_cantor']:.2f} "
          f"fast={v['fpm_mid_per_group_op_fast']:.2f} "
          f"speedup={v['speedup']:.3f}")
