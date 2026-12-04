#!/usr/bin/env python3
"""Summarise the Rust-F4 split A/B (ladder and k-sweep) per PROTOCOL.md (Amendments 1, 2)."""
import json, statistics as st, collections, os, sys
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

def load(p): return json.load(open(p)) if os.path.exists(p) else []
def t(r, arm):
    ts = [x for x in r["runs"] if x["arm"] == arm]
    if not ts or any(x["status"] != "ok" for x in ts): return None
    return min(x["wall_s"] for x in ts)
def stat(r, arm, key):
    return next((x.get(key) for x in r["runs"] if x["arm"] == arm and x["status"] == "ok"), None)
def aa(r):
    a = r["runs"][0]["arm"]; w = [x["wall_s"] for x in r["runs"] if x["arm"] == a and x["status"] == "ok"]
    return abs(w[0] - w[-1]) / max(w) if len(w) == 2 else None

def table(rows, key):
    g = collections.defaultdict(list)
    for r in rows: g[(r["m"], r[key])].append(r)
    out, summ = [], []
    for (m, kv), rs in sorted(g.items()):
        arms = ["full", "chain"] + (["tree"] if m == 4 else [])
        aas = [a for a in map(aa, rs) if a is not None]
        gates = [r["gate"] for r in rs]
        for a in arms:
            ts = [t(r, a) for r in rs]; ok = [x for x in ts if x is not None]
            ratios = [t(r, a) / t(r, "full") for r in rs if t(r, a) and t(r, "full")]
            s = dict(m=m, key=kv, k=rs[0]["k"], p_bits=rs[0]["b"], arm=a, n=len(rs), finished=len(ok),
                     median_wall=st.median(ok) if ok else None, median_ratio=st.median(ratios) if ratios else None,
                     faster=sum(x < 1 for x in ratios), compared=len(ratios), aa=max(aas) if aas else None,
                     solving_degree=sorted({stat(r, a, "solving_degree") for r in rs} - {None}),
                     max_cols=st.median([c for c in (stat(r, a, "max_cols") for r in rs) if c]) if any(stat(r, a, "max_cols") for r in rs) else None,
                     gates=gates)
            summ.append(s)
            out.append(f"| {m} | {kv} | {s['k']} | {a} | {s['finished']}/{s['n']} | {'—' if s['median_wall'] is None else f'{s[chr(109)+'edian_wall']:.3f}'} | "
                       f"{'' if a == 'full' or s['median_ratio'] is None else f'{s[chr(109)+'edian_ratio']:.2f}'} | {'' if a == 'full' else f'{s[chr(102)+'aster']}/{s[chr(99)+'ompared']}'} | "
                       f"{'' if s['aa'] is None else f'{s[chr(97)+chr(97)]:.2f}'} | {s['solving_degree']} | {'' if s['max_cols'] is None else int(s['max_cols'])} | {sum(1 for x in gates if x)}/{len(gates)} |")
    return out, summ

hdr = "| m | {} | k | arm | finished | median wall s | median ratio arm/full | arm faster on | A/A max spread | solving degree | median max cols | gate pass |\n|--:|--:|--:|:--|--:|--:|--:|--:|--:|:--|--:|--:|"
lad = load("ladder_f4_m3_out.json") + load("ladder_f4_m4_final_out.json"); mech = load("mechanism_f4_out.json")
L, Ls = table(lad, "b"); M, Ms = table(mech, "k")
md = "## Ladder (k = round(2^{b/m}))\n\n" + hdr.format("bits") + "\n" + "\n".join(L) + "\n\n## Mechanism k-sweep (b = 16)\n\n" + hdr.format("k") + "\n" + "\n".join(M) + "\n"
dec = []
for m in (3, 4):
    for a in ["chain"] + (["tree"] if m == 4 else []):
        rr = sorted([s for s in Ls if s["m"] == m and s["arm"] == a and s["compared"] >= 4], key=lambda s: s["key"])[-3:]
        v = (all(s["faster"] >= 3 and s["median_ratio"] < 1 - (s["aa"] or 0) for s in rr) if len(rr) == 3 else None)
        slower = (all(s["faster"] <= 1 and s["median_ratio"] > 1 + (s["aa"] or 0) for s in rr) if len(rr) == 3 else None)
        dec.append(f"- m = {m}, {a}: top compared rungs {[s['key'] for s in rr]} -> split faster: {v}; split slower: {slower}")
md += "\n## Decision rule (frozen)\n\n" + "\n".join(dec) + "\n"
open("results_f4.md", "w").write(md); json.dump(dict(ladder=Ls, mechanism=Ms), open("results_f4_summary.json", "w"), indent=1)
print(md)
fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
sty = {"full": ("#333", "o"), "chain": ("#c63", "s"), "tree": ("#36c", "^")}
for j, m in enumerate((3, 4)):
    for a in ("full", "chain", "tree"):
        ss = [s for s in Ls if s["m"] == m and s["arm"] == a and s["median_wall"]]
        if ss: ax[j].plot([s["key"] for s in ss], [s["median_wall"] for s in ss], marker=sty[a][1], c=sty[a][0], label=a)
        for r in lad:
            if r["m"] == m and any(x["arm"] == a for x in r["runs"]) and t(r, a) is None:
                ax[j].scatter([r["b"]], [180], marker="x", c=sty[a][0])
    ax[j].set_yscale("log"); ax[j].set_xlabel("bits of p"); ax[j].set_ylabel("Rust f4_fp.solve wall, 1 thread (s)")
    ax[j].set_title(f"m = {m}, factor base μ_k, k = 2^(b/{m})  (x = not finished)"); ax[j].legend(fontsize=8)
for m, c in ((3, "#c63"), (4, "#36c")):
    for a, ls in (("chain", "-"), ("tree", "--")):
        ss = [s for s in Ms if s["m"] == m and s["arm"] == a and s["median_ratio"]]
        if ss: ax[2].plot([s["key"] for s in ss], [s["median_ratio"] for s in ss], ls, marker="o", c=c, label=f"m={m} {a}/full")
    ax[2].axvline(2 ** (m - 1), c=c, ls=":", lw=1)
ax[2].axhline(1, c="k", lw=.8); ax[2].set_yscale("log"); ax[2].set_xlabel("k = |μ_k| (factor-base equation degree), b = 16")
ax[2].set_ylabel("median wall ratio split / full"); ax[2].set_title("mechanism: dotted = Semaev degree 2^(m−1)"); ax[2].legend(fontsize=8)
plt.tight_layout(); plt.savefig("split_ab_f4.svg", dpi=110)
