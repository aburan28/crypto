#!/usr/bin/env python3
"""Summarise profile_out.json: like-for-like f4_fp vs msolve on FULL m = 3 Semaev systems."""
import json, statistics as st, collections, sys
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "profile_out.json"))
fl = d["floors"]; rows = d["rows"]
def best(r, a): return min(x["wall_s"] for x in r["runs"][a])
def net(r, a):  # subtract process start-up for external tools
    w = best(r, a)
    return w - fl["msolve"] if a.startswith("ms_") else (w - fl["singular"] if a == "sing_std" else w)
def aa(r, a):
    w = [x["wall_s"] for x in r["runs"][a]]; return abs(w[0] - w[1]) / max(w)
g = collections.defaultdict(list)
for r in rows: g[r["b"]].append(r)
L = [f"Start-up floors (trivial system, min of 3): msolve {fl['msolve']:.3f} s, Singular {fl['singular']:.3f} s; subtracted below.", "",
     "| bits | k | inst | f4_fp solve | f4_fp gb | msolve -g 2 | msolve -P 1 | Singular std | f4 gb / ms gb | f4 solve / ms -P | max A/A | LM gate |",
     "|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|"]
summ = []
for b, rs in sorted(g.items()):
    m = {a: st.median(net(r, a) for r in rs) for a in ("f4_solve", "f4_gb", "ms_gb", "ms_param", "sing_std")}
    rgb = st.median(net(r, "f4_gb") / net(r, "ms_gb") for r in rs)
    rsp = st.median(net(r, "f4_solve") / net(r, "ms_param") for r in rs)
    a_ = max(aa(r, a) for r in rs for a in r["runs"])
    gate = sum(r["lm_gate"] for r in rs)
    summ.append(dict(b=b, k=rs[0]["k"], n=len(rs), medians=m, ratio_gb=rgb, ratio_solve_param=rsp, aa=a_, lm_gate=gate))
    L.append(f"| {b} | {rs[0]['k']} | {len(rs)} | {m['f4_solve']:.3f} | {m['f4_gb']:.3f} | {m['ms_gb']:.3f} | {m['ms_param']:.3f} | {m['sing_std']:.3f} | {rgb:.2f} | {rsp:.2f} | {a_:.2f} | {gate}/{len(rs)} |")
L += ["", "### f4_fp::solve phase breakdown (median fraction of solve wall)", "",
      "| bits | F4 | root selection | specialisation | traversal | final filter | f4 runs |", "|--:|--:|--:|--:|--:|--:|--:|"]
for b, rs in sorted(g.items()):
    fr = collections.defaultdict(list)
    for r in rs:
        s = min(r["runs"]["f4_solve"], key=lambda x: x["wall_s"])
        for kk in ("f4_s", "root_selection_s", "specialization_s", "traversal_s", "final_filter_s"):
            fr[kk].append(s[kk] / s["wall_s"])
        fr["runs"].append(s["f4_runs"])
    L.append(f"| {b} | {st.median(fr['f4_s']):.1%} | {st.median(fr['root_selection_s']):.1%} | {st.median(fr['specialization_s']):.1%} | "
             f"{st.median(fr['traversal_s']):.1%} | {st.median(fr['final_filter_s']):.1%} | {st.median(fr['runs']):.0f} |")
L += ["", "### Largest F4 matrix (rows x cols), basis-only runs, instance 0", "", "| bits | f4_fp | msolve |", "|--:|--:|--:|"]
for b, rs in sorted(g.items()):
    r = rs[0]; f = r["runs"]["f4_gb"][0]; ms = r["runs"]["ms_gb"][0]
    L.append(f"| {b} | {f['max_rows']} x {f['max_cols']} | {ms['max_rows']} x {ms['max_cols']} |")
L += ["", "### f4_fp per-step log, b = max, instance 0 (degree, pairs, all rows, field ops, new polys)", ""]
r = sorted(rows, key=lambda r: (-r["b"], r["i"]))[0]
for s in r["runs"]["f4_gb"][0]["run_log"]:
    L.append(f"- d={s['degree']} pairs={s['pairs']} rows={s['all_rows']} ops={s['ops']:,} new={s['new_polys']}")
open("profile_results.md", "w").write("\n".join(L) + "\n"); json.dump(summ, open("profile_summary.json", "w"), indent=1)
print("\n".join(L))
fig, ax = plt.subplots(figsize=(6.5, 4.2))
for a, c, mk in (("f4_gb", "#c63", "s"), ("ms_gb", "#36c", "o"), ("f4_solve", "#c63", "x"), ("ms_param", "#36c", "+"), ("sing_std", "#555", "^")):
    ax.plot([s["b"] for s in summ], [s["medians"][a] for s in summ], marker=mk, c=c, ls="-" if a.endswith("gb") else ":", label=a)
ax.set_yscale("log"); ax.set_xlabel("bits of p (FULL S_4 + X_i^k = 1, k = 2^(b/3))"); ax.set_ylabel("median wall, 1 thread, start-up subtracted (s)")
ax.legend(fontsize=8); ax.set_title("in-house f4_fp vs msolve vs Singular"); plt.tight_layout(); plt.savefig("profile.svg", dpi=110)
