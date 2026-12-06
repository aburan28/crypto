#!/usr/bin/env python3
"""POST-HOC diagnostics, written after seeing analysis.json (not frozen, not predictions). Run-level bootstrap B=2000 seed 20261122."""
import json, math, random
from collections import defaultdict
A_ = "Q_diem_2lp+alg+sge(8,3)"
runs = [json.loads(l) for l in open("p1.jsonl")]
runs = [r for r in runs if r.get("kind") == "run" and r.get("family") == "quartic" and r["arm"] == A_]
by = defaultdict(list)
for r in runs: by[r["p"]].append(r)
QS = sorted(by); mean = lambda v: sum(v) / len(v)
pic = lambda r: r["cantor_mul"] + 10 * r["cantor_inv"]
def slope(xs, ys):
    mx, my = mean(xs), mean(ys); return sum((x-mx)*(y-my) for x, y in zip(xs, ys)) / sum((x-mx)**2 for x in xs)
f = {"attempts": lambda r: r["attempts"], "la_mul": lambda r: r["la_mul"], "la_per_attempt": lambda r: r["la_mul"] / r["attempts"],
     "total3": lambda r: pic(r) + r["rel_mul"] + 3 * r["la_mul"],
     "total3_one_attempt": lambda r: pic(r) + r["rel_mul"] + 3 * r["la_mul"] / r["attempts"]}
rng = random.Random(20261122)
def expo(name, qs):
    def st(sel): return slope([math.log(q) for q in qs], [math.log(mean([f[name](r) for r in sel[q]])) for q in qs])
    est = st({q: by[q] for q in qs}); bs = []
    for _ in range(2000):
        bs.append(st({q: [by[q][rng.randrange(len(by[q]))] for _ in by[q]] for q in qs}))
    bs.sort(); return [est, bs[50], bs[1949]]
out = {"mean_by_q": {q: {k: mean([g(r) for r in by[q]]) for k, g in f.items()} for q in QS},
       "attempts_by_q": {q: sorted(r["attempts"] for r in by[q]) for q in QS}, "exponents": {}}
for name in f:
    for wn, w in (("all", QS), ("main", QS[1:]), ("to65537", QS[:-1])):
        out["exponents"][f"{name}|{wn}"] = expo(name, w)
json.dump(out, open("posthoc.json", "w"), indent=1)
L = ["# Post-hoc diagnostics (not frozen; arm `Q_diem_2lp+alg+sge(8,3)`)\n", "| q | attempts (sorted, 1 per run) | mean la_mul | mean la_mul per attempt |", "|--:|---|--:|--:|"]
for q in QS: L.append(f"| {q} | {out['attempts_by_q'][q]} | {out['mean_by_q'][q]['la_mul']:.3g} | {out['mean_by_q'][q]['la_per_attempt']:.3g} |")
L += ["", "| quantity | window | exponent [run 95%] |", "|---|---|---|"]
for k, v in out["exponents"].items(): L.append(f"| {k.split('|')[0]} | {k.split('|')[1]} | {v[0]:.3f} [{v[1]:.3f}, {v[2]:.3f}] |")
open("posthoc.md", "w").write("\n".join(L) + "\n")
