#!/usr/bin/env python3
"""Decompose mean counted GAE / sqrt(r) of rho-neg, wwalk-c1, wwalk-c2 (and c2-x06) from ecbench records.

usage: python3 -I decompose.py OUT_DIR records.jsonl [records.jsonl ...]
Writes OUT_DIR/decomposition.md, OUT_DIR/decomposition.json, OUT_DIR/figure.svg.
Reads only recorded fields; the "model" columns are closed-form/Monte-Carlo birthday models
(fixed seed), not measurements. Warm-up rounds are excluded. Every figure [pcc:unverified].
"""
import sys, json, math, random, hashlib, pathlib, statistics as st, collections

ARMS = ["rho-neg", "wwalk-c1", "wwalk-c2", "wwalk-c2-x06"]
XS = {"wwalk-c1": 0.7, "wwalk-c2": 0.9, "wwalk-c2-x06": 0.6}   # spec x=; frozen in spec.json
KFREE = {"wwalk-c1": 1, "wwalk-c2": 2, "wwalk-c2-x06": 2}      # free rows the build waits for

def phase(r, name):
    for p in r["phases"]:
        if p["name"] == name:
            return p
    return {"gae": 0.0, "native": {}, "work_native": {}}

def model(x, k, n=200000, seed=7):
    """Birthday model with negation folding: collisions among n steps ~ Poisson(n^2/r), so the
    k-th free row arrives at n = sqrt(r*Gamma(k,1)). Build stops at max(x, that); probe waits 1/(2n)."""
    rnd = random.Random(seed); tb = pw = 0.0
    for _ in range(n):
        g = sum(-math.log(1.0 - rnd.random()) for _ in range(k))
        m = max(x, math.sqrt(g)); tb += m; pw += 1.0 / (2.0 * m)
    return tb / n, pw / n

def main(out, files):
    out = pathlib.Path(out); out.mkdir(parents=True, exist_ok=True)
    rows = []; hashes = {}
    for f in files:
        hashes[f] = hashlib.sha256(open(f, "rb").read()).hexdigest()
        acc = collections.defaultdict(lambda: collections.defaultdict(list))
        bits = None
        for line in open(f):
            r = json.loads(line)
            if r["warmup"] or r["arm"] not in ARMS:
                continue
            bits = r["workload"]["curve"]["field_bits"]
            sr = math.sqrt(r["workload"]["curve"]["r"]); a = acc[r["arm"]]
            tot = r["cost"]["total_gae"] / sr
            a["total"].append(tot); a["verified"].append(r["outcome"]["status"] == "verified")
            if r["arm"] == "rho-neg":
                c = r["counters"]
                a["rho_steps"].append(c["steps"] / sr)
                a["rho_lookahead"].append(c["look_ahead_additions"] / sr)
                a["rho_floor"].append(r["detail"]["expected_steps"] / sr)
                a["other"].append(tot - c["steps"] / sr - c["look_ahead_additions"] / sr)
            else:
                x = XS[r["arm"]]
                build = phase(r, "oracle_setup")["gae"] / sr
                rel = phase(r, "relations"); nat = rel["native"]
                a["build_T"].append(min(build, x)); a["build_grow"].append(max(build - x, 0.0))
                a["build"].append(build); a["probe"].append(rel["gae"] / sr)
                a["other"].append(tot - build - rel["gae"] / sr)
                a["free_rows"].append(nat.get("free_rows_emitted", 0)); a["probe_hits"].append(nat.get("probe_hits", 0))
                a["inserts"].append(phase(r, "oracle_setup").get("work_native", {}).get("table_insert_attempts", 0) / sr)
        for arm in ARMS:
            a = acc.get(arm)
            if not a:
                continue
            m = {k: st.mean(v) for k, v in a.items()}
            n = len(a["total"]); m.update(bits=bits, arm=arm, runs=n, all_verified=all(a["verified"]),
                                          sd_total=st.stdev(a["total"]), se_total=st.stdev(a["total"]) / math.sqrt(n))
            if arm != "rho-neg":
                mb, mp = model(XS[arm], KFREE[arm]); m.update(model_build=mb, model_probe=mp, model_total=mb + mp)
            rows.append(m)
    rows.sort(key=lambda m: (m["bits"], ARMS.index(m["arm"])))
    rho = {m["bits"]: m for m in rows if m["arm"] == "rho-neg"}
    md = ["| bits | arm | runs | S total (+-se) | steps / table build | of which growth beyond T | probe / look-ahead | other | model build | model probe | ratio to rho-neg |",
          "|--:|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|"]
    for m in rows:
        rr = m["total"] / rho[m["bits"]]["total"] if m["bits"] in rho else float("nan")
        if m["arm"] == "rho-neg":
            md.append(f"| {m['bits']} | {m['arm']} | {m['runs']} | {m['total']:.3f} (+-{m['se_total']:.3f}) | {m['rho_steps']:.3f} (floor {m['rho_floor']:.3f}) | - | {m['rho_lookahead']:.3f} | {m['other']:.3f} | - | - | 1.00 |")
        else:
            md.append(f"| {m['bits']} | {m['arm']} | {m['runs']} | {m['total']:.3f} (+-{m['se_total']:.3f}) | {m['build']:.3f} | {m['build_grow']:.3f} | {m['probe']:.3f} | {m['other']:.4f} | {m['model_build']:.3f} | {m['model_probe']:.3f} | {rr:.2f} |")
    (out / "decomposition.md").write_text("\n".join(md) + "\n")
    (out / "decomposition.json").write_text(json.dumps({"inputs_sha256": hashes, "rows": rows}, indent=1))
    print("\n".join(md))
    import matplotlib; matplotlib.use("svg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 4.2))
    cols = {"steps": "#2a6fdb", "look": "#8fb8f0", "T": "#d9822b", "grow": "#f2c14e", "probe": "#3a9d5d", "other": "#999999"}
    labels = [f"{m['bits']}b\n{m['arm'].replace('wwalk-','w-')}" for m in rows]
    for i, m in enumerate(rows):
        if m["arm"] == "rho-neg":
            parts = [("steps", m["rho_steps"]), ("look", m["rho_lookahead"]), ("other", m["other"])]
        else:
            parts = [("T", m["build_T"]), ("grow", m["build_grow"]), ("probe", m["probe"]), ("other", m["other"])]
        b = 0
        for k, v in parts:
            ax.bar(i, v, bottom=b, color=cols[k], width=0.7); b += v
        ax.text(i, b + 0.02, f"{b:.2f}", ha="center", fontsize=7)
    ax.axhline(math.sqrt(math.pi) / 2, color="k", ls="--", lw=0.8)
    ax.text(len(rows) - 0.5, math.sqrt(math.pi) / 2 + 0.02, "rho-neg floor 0.886", ha="right", fontsize=7)
    ax.axhline(1.329, color="#c0392b", ls=":", lw=0.8)
    ax.text(len(rows) - 0.5, 1.329 + 0.02, "second-collision floor 1.329", ha="right", fontsize=7, color="#c0392b")
    ax.set_xticks(range(len(rows))); ax.set_xticklabels(labels, fontsize=6.5)
    ax.set_ylabel("mean counted GAE / sqrt(r), w = 0")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=cols[k], label=l) for k, l in [("steps", "rho walk steps"), ("look", "rho look-ahead adds"), ("T", "w-walk table, first x*sqrt(r) steps"), ("grow", "w-walk table growth beyond T"), ("probe", "w-walk probing walk"), ("other", "other (setup, verify)")]], fontsize=7, ncol=3, loc="upper left")
    ax.set_ylim(0, 2.5); ax.set_title("Where the w-walk constant comes from [pcc:unverified]", fontsize=9)
    fig.tight_layout(); fig.savefig(out / "figure.svg")

if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
