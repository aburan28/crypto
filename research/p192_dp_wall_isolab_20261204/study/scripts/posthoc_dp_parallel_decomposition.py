#!/usr/bin/env python3
"""POST-HOC (exploratory, not in the frozen v4 analysis plan). Written after the frozen
analysis showed S_4 = 4.63 at 40 bits, above m = 4 and above the scaling-probe ceiling, which
falsified frozen prediction 2 as worded.

Exact per-replicate decomposition of the measured speedup:
    S = wall_1 / wall_m = m * W * B * P
    W = steps_1 / total_steps_m            (work ratio: how many walk steps each run needed)
    B = (total_steps_m / m) / max_steps_m  (load balance across the m workers)
    P = (wall_1 / steps_1) / (wall_m / max_steps_m)   (per-step speed, parallel vs serial)
m * B * P is the work-normalised speedup (what the hardware delivered); W is the luck of the
collision draw. The single-worker arms (inproc, proc1a, proc1b) share one deterministic path per
replicate, so single-walker work is ONE draw per replicate. Different m end at different random
collisions, so W compares independent samples: tested here with an unpaired bootstrap of the
ratio of mean total steps, and each arm's mean against sqrt(pi n / 2) (expected total walk
steps to a collision for an r-adding walk; DP detection adds about m*D, negligible here).
Usage: posthoc_dp_parallel_decomposition.py RESULTS.json [OUT.json]
"""
import json, sys, math, random, hashlib, statistics as st, collections

D = json.load(open(sys.argv[1]))
OUT = sys.argv[2] if len(sys.argv) > 2 else None
rng = random.Random(int(hashlib.sha256((D["manifest"]["master_seed_hex"] + "|posthoc").encode()).hexdigest()[:16], 16))
B = 10000
gm = lambda xs: math.exp(sum(map(math.log, xs)) / len(xs))


def boot(f, *samples):
    vals = sorted(f(*[[s[rng.randrange(len(s))] for _ in s] for s in samples]) for _ in range(B))
    return [f(*samples), vals[int(0.025 * B)], vals[int(0.975 * B) - 1]]


cell = collections.defaultdict(dict)
for r in D["rows"]:
    if not r["negation"] and r["rung"].startswith("ladder"):
        cell[r["rung"]][(r["rep"], r["arm"])] = r
out = []
for rung in sorted(cell):
    c = cell[rung]
    reps = sorted({k[0] for k in c})
    n = c[(0, "proc1a")]["n"]
    theory = math.sqrt(math.pi * n / 2)
    tot1 = [c[(r, "proc1a")]["workers"][0]["steps"] for r in reps]
    row = {"rung": rung, "theory_sqrt_pi_n_over_2": theory,
           "mean_total_steps_over_theory": {"m1": boot(lambda a: st.mean(a) / theory, tot1)}}
    for m in (2, 4):
        a = f"proc{m}"
        totm = [sum(w["steps"] for w in c[(r, a)]["workers"]) for r in reps]
        mx = [max(w["steps"] for w in c[(r, a)]["workers"]) for r in reps]
        W = [t1 / tm for t1, tm in zip(tot1, totm)]
        Bal = [(tm / m) / x for tm, x in zip(totm, mx)]
        P = [(c[(r, "proc1a")]["wall_solve"] / t1) / (c[(r, a)]["wall_solve"] / x) for r, t1, x in zip(reps, tot1, mx)]
        S = [c[(r, "proc1a")]["wall_solve"] / c[(r, a)]["wall_solve"] for r in reps]
        row[f"m{m}"] = {
            "S_gm": gm(S), "W_gm": gm(W), "B_gm": gm(Bal), "P_gm": gm(P),
            "product_check": m * gm(W) * gm(Bal) * gm(P),
            "work_normalised_speedup_m_B_P": boot(lambda b, p: m * gm(b) * gm(p), Bal, P),
            "unpaired_ratio_of_mean_total_steps_1_over_m": boot(lambda a, b: st.mean(a) / st.mean(b), tot1, totm)}
        row["mean_total_steps_over_theory"][f"m{m}"] = boot(lambda a: st.mean(a) / theory, totm)
    out.append(row)
probe = collections.defaultdict(list)
for p in D["scaling_probe"]:
    probe[p["p"]].append(p["wall"])
ceiling = {p: st.median(probe[1]) / st.median(v) for p, v in probe.items()}
if OUT:
    json.dump({"posthoc": True, "rungs": out, "machine_ceiling": ceiling}, open(OUT, "w"), indent=1)
f = lambda t: f"{t[0]:.2f} [{t[1]:.2f}, {t[2]:.2f}]"
for row in out:
    print(row["rung"], "mean total steps / sqrt(pi n/2):", {k: f(v) for k, v in row["mean_total_steps_over_theory"].items()})
    for m in (2, 4):
        x = row[f"m{m}"]
        print(f"   m={m}: S {x['S_gm']:.2f} = {m} x W {x['W_gm']:.3f} x B {x['B_gm']:.3f} x P {x['P_gm']:.3f} (check {x['product_check']:.2f}); "
              f"work-normalised {f(x['work_normalised_speedup_m_B_P'])}; unpaired work ratio {f(x['unpaired_ratio_of_mean_total_steps_1_over_m'])}")
print("machine ceiling", {k: round(v, 2) for k, v in ceiling.items()})
