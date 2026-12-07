#!/usr/bin/env python3
"""Frozen analysis for results/deg513_rho_dp_parallel.json (amendment v4).

Per rung (all paired by replicate; geometric means with 95% percentile-bootstrap CIs, B = 10000,
resampling replicates, bootstrap seed from the manifest):
  * wall medians per arm (wall_solve);
  * speedup S_m = wall(proc1a) / wall(proc_m), m in {2, 4}; and vs the in-process serial walk;
  * parallel efficiency S_m / m;
  * A/A: wall(proc1b) / wall(proc1a) (timing noise floor; identical inputs);
  * rounds-proxy prediction: steps of the single worker / max steps of any of the m workers, per
    replicate; the ratio measured S_m / predicted shows the cost the proxy ignores;
  * process overhead: wall(proc1a) / wall(inproc);
  * machine ceiling: scaling-probe wall(p = 1) / wall(p), and spawn/join medians.
Usage: analyze_dp_parallel.py RESULTS.json [OUT.json]
"""
import json, sys, math, random, hashlib, statistics as st, collections

D = json.load(open(sys.argv[1]))
OUT = sys.argv[2] if len(sys.argv) > 2 else None
seed = int(hashlib.sha256((D["manifest"]["master_seed_hex"] + "|bootstrap").encode()).hexdigest()[:16], 16)
rng = random.Random(seed)
B = 10000


def gm(xs):
    return math.exp(sum(math.log(x) for x in xs) / len(xs))


def boot(xs):
    if len(xs) < 2:
        return [gm(xs), None, None]
    bs = sorted(gm([xs[rng.randrange(len(xs))] for _ in xs]) for _ in range(B))
    return [gm(xs), bs[int(0.025 * B)], bs[int(0.975 * B) - 1]]


rows = collections.defaultdict(dict)
for r in D["rows"]:
    rows[(r["rung"], r["negation"])][(r["rep"], r["arm"].replace("_neg", ""))] = r
out = {"rungs": []}
for (rung, neg), cell in sorted(rows.items()):
    reps = sorted({k[0] for k in cell})
    w = lambda rep, arm: cell[(rep, arm)]["wall_solve"]
    steps1 = lambda rep: cell[(rep, "proc1a")]["workers"][0]["steps"]
    res = {"rung": rung, "negation": neg, "replicates": len(reps),
           "bits": next(iter(cell.values()))["bits"],
           "all_verified": all(r["verified"] for r in cell.values()),
           "wall_median_ms": {a: 1e3 * st.median(w(r, a) for r in reps)
                              for a in ("inproc", "proc1a", "proc1b", "proc2", "proc4")},
           "AA_proc1b_over_proc1a": boot([w(r, "proc1b") / w(r, "proc1a") for r in reps]),
           "overhead_proc1a_over_inproc": boot([w(r, "proc1a") / w(r, "inproc") for r in reps])}
    for m in (2, 4):
        a = f"proc{m}"
        S = [w(r, "proc1a") / w(r, a) for r in reps]
        S_in = [w(r, "inproc") / w(r, a) for r in reps]
        pred = [steps1(r) / max(x["steps"] for x in cell[(r, a)]["workers"]) for r in reps]
        res[f"m{m}"] = {"speedup_vs_proc1": boot(S), "speedup_vs_inproc": boot(S_in),
                        "efficiency_vs_proc1": [x / m if x is not None else None for x in boot(S)],
                        "rounds_proxy_predicted_speedup": boot(pred),
                        "measured_over_predicted": boot([s / p for s, p in zip(S, pred)]),
                        "ops_total_over_proc1": boot([cell[(r, a)]["ops_total"] / cell[(r, "proc1a")]["ops_total"] for r in reps])}
    out["rungs"].append(res)
probe = collections.defaultdict(list)
for p in D["scaling_probe"]:
    probe[p["p"]].append(p["wall"])
out["machine_ceiling_speedup"] = {p: st.median(probe[1]) / st.median(v) for p, v in probe.items()}
sp = collections.defaultdict(list)
for s in D["spawn_probe"]:
    sp[s["m"]].append(s["wall"])
out["spawn_join_median_ms"] = {m: 1e3 * st.median(v) for m, v in sp.items()}
out["host"] = D["host"]
if OUT:
    json.dump(out, open(OUT, "w"), indent=1)
f = lambda t: "n/a" if t[1] is None else f"{t[0]:.2f} [{t[1]:.2f}, {t[2]:.2f}]"
for r in out["rungs"]:
    print(f"{r['rung']:14} neg={r['negation']!s:5} reps={r['replicates']} verified={r['all_verified']} "
          f"walls(ms)=" + ",".join(f"{k}:{v:.1f}" for k, v in r["wall_median_ms"].items()))
    print(f"    A/A {f(r['AA_proc1b_over_proc1a'])}  overhead proc1/inproc {f(r['overhead_proc1a_over_inproc'])}")
    for m in (2, 4):
        x = r[f"m{m}"]
        print(f"    m={m}: S {f(x['speedup_vs_proc1'])}  S_vs_inproc {f(x['speedup_vs_inproc'])}  "
              f"rounds-proxy {f(x['rounds_proxy_predicted_speedup'])}  measured/proxy {f(x['measured_over_predicted'])}")
print("machine ceiling", {k: round(v, 2) for k, v in out["machine_ceiling_speedup"].items()},
      "| spawn/join ms", {k: round(v, 2) for k, v in out["spawn_join_median_ms"].items()})
