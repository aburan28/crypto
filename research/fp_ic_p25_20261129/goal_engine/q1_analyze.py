#!/usr/bin/env python3
"""Per (curve kind, prime, arm): median over seeds of counted cost at each B0, then best B0; ratio and log-log slope."""
import json, sys, math, statistics as st
from collections import defaultdict
kind = sys.argv[1]
rows = [json.loads(l) for l in open(f"q1_toy_{kind}_raw.jsonl") if l.startswith("{")]
assert all(r["ok"] for r in rows) or print("FAILED SOLVES:", sum(not r["ok"] for r in rows))
cells = defaultdict(list)
for r in rows: cells[(r["bits"], r["mode"], r["B0"])].append(r)
best = {}
for (bits, mode, B0), v in cells.items():
    if len(v) < 5: continue
    med = {k: st.median(x[k] for x in v) for k in ("grp_total", "tot_w01", "tot_w1")}
    key = (bits, mode)
    if key not in best or med["tot_w1"] < best[key][1]["tot_w1"]:
        best[key] = (B0, med, v[0]["r"], v[0]["h"], v[0]["hfull"], len(v))
print(f"kind={kind}  [pcc:unverified]  median over seeds of counted group additions (+LA 4*cols^2), best B0 per arm")
print("bits    r        arm   h  B0*  grp_ops   tot(w=0.1)  tot(w=1)")
out = {}
for bits in sorted({b for b, _ in best}):
    for mode in ("pm", "full"):
        if (bits, mode) not in best: continue
        B0, med, r, h, hf, n = best[(bits, mode)]
        print(f"{bits:3d} {r:9d}  {mode:4s} {h:2d} {B0:4d} {med['grp_total']:9.0f} {med['tot_w01']:10.0f} {med['tot_w1']:10.0f}")
        out[(bits, mode)] = (r, med)
print()
print("ratio plain(+-)/orbit(full Aut) of total cost, and fitted slopes d log(cost)/d log(r):")
xs = sorted({b for b, m in out if (b, "pm") in out and (b, "full") in out})
for w in ("tot_w01", "tot_w1", "grp_total"):
    ratios = [out[(b, "pm")][1][w] / out[(b, "full")][1][w] for b in xs]
    print(f"  {w}: ratios by bits " + ", ".join(f"{b}:{x:.2f}" for b, x in zip(xs, ratios)))
    for mode in ("pm", "full"):
        lr = [math.log(out[(b, mode)][0]) for b in xs]; lc = [math.log(out[(b, mode)][1][w]) for b in xs]
        n = len(xs); mx, my = sum(lr) / n, sum(lc) / n
        sl = sum((a - mx) * (c - my) for a, c in zip(lr, lc)) / sum((a - mx) ** 2 for a in lr)
        # slope from the two largest primes too
        sl2 = (lc[-1] - lc[-2]) / (lr[-1] - lr[-2]) if n >= 2 else float("nan")
        print(f"     slope[{mode}] all={sl:.3f}  top-two={sl2:.3f}")
