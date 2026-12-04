#!/usr/bin/env python3
"""Summarise ladder_out.json per the frozen PROTOCOL.md decision rule."""
import json, statistics as st, collections, math, sys
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
rows = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "ladder_out.json"))
valid = [r for r in rows if r["count_gate"]]
print(f"instances {len(rows)}, gate-passing {len(valid)}, gate-failed {len(rows) - len(valid)}")
def arm_time(r, arm):
    ts = [x for x in r["runs"] if x["arm"] == arm]
    if any(x["status"] == "timeout" for x in ts): return None
    return min(x["wall"] for x in ts)          # min over A/A repeats where present
def aa(r):
    first = r["runs"][0]["arm"]; ts = [x["wall"] for x in r["runs"] if x["arm"] == first and x["status"] == "ok"]
    return abs(ts[0] - ts[-1]) / max(ts) if len(ts) == 2 else None
g = collections.defaultdict(list)
for r in valid: g[(r["m"], r["b"])].append(r)
lines = ["| m | bits | k | inst | arm | median wall s | timeouts | median ratio arm/full | arm faster on | A/A max rel. spread | sols (per inst) |",
         "|--:|--:|--:|--:|:--|--:|--:|--:|--:|--:|:--|"]
summary = []
for (m, b), rs in sorted(g.items()):
    arms = ["full", "chain"] + (["tree"] if m == 4 else [])
    aas = [a for a in (aa(r) for r in rs) if a is not None]
    for a in arms:
        ts = [arm_time(r, a) for r in rs]; ok = [t for t in ts if t is not None]
        ratios = [arm_time(r, a) / arm_time(r, "full") for r in rs if arm_time(r, a) and arm_time(r, "full")]
        faster = sum(x < 1 for x in ratios)
        med = st.median(ok) if ok else None
        sols = [next((x["sols"] for x in r["runs"] if x["arm"] == a and x["status"] == "ok"), None) for r in rs]
        summary.append(dict(m=m, b=b, k=rs[0]["k"], arm=a, n=len(rs), median_wall=med, timeouts=len(ts) - len(ok),
                            median_ratio=st.median(ratios) if ratios else None, faster=faster, aa=max(aas) if aas else None, sols=sols))
        lines.append(f"| {m} | {b} | {rs[0]['k']} | {len(rs)} | {a} | {'—' if med is None else f'{med:.3f}'} | {len(ts) - len(ok)} | "
                     f"{'' if a == 'full' or not ratios else f'{st.median(ratios):.2f}'} | {'' if a == 'full' else f'{faster}/{len(ratios)}'} | "
                     f"{'' if not aas else f'{max(aas):.2f}'} | {sols} |")
open("results.md", "w").write("\n".join(lines) + "\n"); json.dump(summary, open("results_summary.json", "w"), indent=1)
print("\n".join(lines))
# decision rule: split faster iff on each of the top three finished rungs, ratio < 1 on >= 3/4 instances and beyond A/A spread
for m in (3, 4):
    for a in (["chain"] + (["tree"] if m == 4 else [])):
        rr = [s for s in summary if s["m"] == m and s["arm"] == a and s["median_ratio"] is not None and s["n"] >= 4]
        top = sorted(rr, key=lambda s: s["b"])[-3:]
        verdict = all(s["faster"] >= 3 and s["median_ratio"] < 1 - (s["aa"] or 0) for s in top) if len(top) == 3 else None
        print(f"DECISION m={m} {a}: top rungs {[s['b'] for s in top]} -> split faster: {verdict}")
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
sty = {"full": ("#333", "o"), "chain": ("#c63", "s"), "tree": ("#36c", "^")}
for j, m in enumerate((3, 4)):
    for a in ("full", "chain", "tree"):
        pts = [(r["b"], arm_time(r, a)) for r in valid if r["m"] == m and any(x["arm"] == a for x in r["runs"])]
        if not pts: continue
        ax[j].scatter([b for b, t in pts if t], [t for b, t in pts if t], c=sty[a][0], marker=sty[a][1], s=14, alpha=.55)
        meds = [s for s in summary if s["m"] == m and s["arm"] == a and s["median_wall"]]
        ax[j].plot([s["b"] for s in meds], [s["median_wall"] for s in meds], c=sty[a][0], label=a)
        to = [b for b, t in pts if t is None]
        if to: ax[j].scatter(to, [180] * len(to), c=sty[a][0], marker="x", s=30)
    ax[j].set_yscale("log"); ax[j].set_xlabel("bits of p"); ax[j].set_ylabel("msolve wall per decomposition attempt (s)")
    ax[j].set_title(f"m = {m}: factor base μ_k, k≈p^(1/{m})  (x = timeout 180 s)"); ax[j].legend()
plt.tight_layout(); plt.savefig("split_ab.svg"); plt.savefig("split_ab.png", dpi=130)
