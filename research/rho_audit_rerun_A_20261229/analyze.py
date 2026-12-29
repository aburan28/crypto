#!/usr/bin/env python3
"""Frozen analysis of Plan A (PROTOCOL.md section 7).  Written and hashed before any main-phase data.

usage: python3 analyze.py [results/main/runs.jsonl] -> summary.json on stdout and on disk.

Primary metric (AGENTS.md section 5a, as research/mt_fieldops_v5_20261112/analyze.py):
    cost/target in GAE = [ (cI*I + M + cS*S)/(cI + 2 + cS) + h*(H + L + N) ] / T,   cS = 1.
cI = 10 is primary; cI in {3, 10, 30} is the inversion-price sensitivity.  h in {0, 0.1, 1}.
Wall time (ms_arm) is secondary and unverified (shared 4-vCPU host, L0).
"""
import json, os, sys, random, statistics as st, collections

HERE = os.path.dirname(os.path.abspath(__file__))
CI = [3, 10, 30]; CI_PRIMARY = 10; HP = [0, 0.1, 1]; CS = 1.0
CELLS = [(pb, T) for pb in (24, 28) for T in (1024, 4096, 16384)]
IDXS = [0, 1, 2, 3]
# rematch published cell medians of IC-B / best rho (wall), research/mt_rho_rematch_20261115/RESULTS.md L26-31
REMATCH_WALL = {(24, 1024): 0.872, (24, 4096): 0.956, (24, 16384): 0.964,
                (28, 1024): 0.879, (28, 4096): 0.922, (28, 16384): 0.942}
WALL_TOL = 0.08


def cost(r, ci, h):
    return ((ci * r["I"] + r["M"] + CS * r["S"]) / (ci + 2 + CS)
            + h * (r["H"] + r["L"] + r["N"])) / r["targets"]


def boot(xs, B=4000, seed=1):
    rnd = random.Random(seed); n = len(xs)
    m = sorted(st.median(rnd.choices(xs, k=n)) for _ in range(B))
    return m[int(.025 * B)], m[int(.975 * B) - 1]


def main(src):
    rows = [json.loads(l) for l in open(src)]
    bad = [r for r in rows if "error" in r or r.get("ok") != r.get("targets")]
    by = collections.defaultdict(list)
    for r in rows:
        if r not in bad:
            by[(r["pb"], r["T"], r["idx"], r["key"])].append(r)

    # --- determinism of the counted fields across repeats -------------------------------------
    nondet = [str(k) for k, rs in by.items()
              if len({tuple(r[c] for c in "IMSHLN") for r in rs}) != 1]
    # --- A/A on wall time ---------------------------------------------------------------------
    aa = []
    for pb, T in CELLS:
        for i in IDXS:
            a = by.get((pb, T, i, "rho2xksp:0.1")); b = by.get((pb, T, i, "rho2xkspAA:0.1"))
            if a and b:
                aa.append(st.median(r["ms_arm"] for r in b) / st.median(r["ms_arm"] for r in a))
    aa_spread = max(abs(x - 1) for x in aa) if aa else None

    fams = collections.defaultdict(set)
    for (_, _, _, k), rs in by.items():
        fams[rs[0]["fam"]].add(k)
    IC = sorted(fams["ic"]); KS = sorted(fams["rho_ks"]); DP = sorted(fams["rho_dp"])
    DPB = sorted(fams["rho_dpb"])
    UNB = KS + DP; ALLRHO = KS + DP + DPB

    def c(pb, T, i, k, ci, h):
        return st.median(cost(r, ci, h) for r in by[(pb, T, i, k)])

    def best(pb, T, i, ks, ci, h):
        return min(c(pb, T, i, k, ci, h) for k in ks if (pb, T, i, k) in by)

    out = dict(source=os.path.relpath(src, HERE), executions=len(rows),
               failed_or_unverified=len(bad),
               counted_nondeterminism=nondet,
               aa_wall_ratios=aa, aa_wall_max_abs_dev=aa_spread,
               keys=dict(ic=IC, rho2xksp=KS, rhodpup=DP, rhodpb=DPB), cells={})

    for pb, T in CELLS:
        cell = dict(counted={}, wall={})
        for ci in CI:
            for h in HP:
                ric = [best(pb, T, i, IC, ci, h) for i in IDXS]
                rall = [best(pb, T, i, ALLRHO, ci, h) for i in IDXS]
                runb = [best(pb, T, i, UNB, ci, h) for i in IDXS]
                rdpb = [best(pb, T, i, DPB, ci, h) for i in IDXS]
                rks = [best(pb, T, i, KS, ci, h) for i in IDXS]
                R = [a / b for a, b in zip(ric, rall)]
                lo, hi = boot(R)
                cell["counted"][f"cI{ci}:h{h}"] = dict(
                    ic_gae=[round(x, 4) for x in ric], rho_gae=[round(x, 4) for x in rall],
                    ic_over_best_rho=[round(x, 4) for x in R], median=st.median(R), ci95=[lo, hi],
                    ic_over_best_unbatched=[round(a / b, 4) for a, b in zip(ric, runb)],
                    ic_over_rhodpb=[round(a / b, 4) for a, b in zip(ric, rdpb)],
                    rhodpb_over_rho2xksp=[round(a / b, 4) for a, b in zip(rdpb, rks)],
                    ic_dearer_4of4=all(x > 1 for x in R), ic_cheaper_4of4=all(x < 1 for x in R),
                    best_rho_family=[("rhodpb" if rdpb[i] <= min(rks[i], best(pb, T, i, DP, ci, h))
                                      else ("rho2xksp" if rks[i] <= best(pb, T, i, DP, ci, h) else "rhodpup"))
                                     for i in IDXS])
        # band verdict at the primary inversion price
        b = [cell["counted"][f"cI{CI_PRIMARY}:h{h}"] for h in HP]
        cell["band_cI10"] = ("dearer" if all(x["ic_dearer_4of4"] for x in b)
                             else "cheaper" if all(x["ic_cheaper_4of4"] for x in b) else "unranked")
        cell["band_by_cI"] = {ci: ("dearer" if all(cell["counted"][f"cI{ci}:h{h}"]["ic_dearer_4of4"] for h in HP)
                                   else "cheaper" if all(cell["counted"][f"cI{ci}:h{h}"]["ic_cheaper_4of4"] for h in HP)
                                   else "unranked") for ci in CI}
        # batching lever: does rhodpb beat rho2xksp anywhere in the band?
        cell["rhodpb_beats_rho2xksp"] = any(
            st.median(cell["counted"][f"cI{ci}:h{h}"]["rhodpb_over_rho2xksp"]) < 1
            for ci in CI for h in HP)
        # wall control (secondary): IC-B / best rho2xksp, and IC-B / best rho of the rematch families
        def w(i, k): return st.median(r["ms_arm"] for r in by[(pb, T, i, k)])
        icb = [w(i, "IC-B") for i in IDXS]
        wrem = [min(w(i, k) for k in UNB + sorted(fams["rho_ks_untuned"]) + sorted(fams["rho_dp_untuned"]))
                for i in IDXS]
        wall_all = [min(w(i, k) for k in ALLRHO) for i in IDXS]
        wic = [min(w(i, k) for k in IC) for i in IDXS]
        cell["wall"] = dict(
            icb_over_best_rematch_rho=[round(a / b, 4) for a, b in zip(icb, wrem)],
            icb_over_best_rematch_rho_median=st.median([a / b for a, b in zip(icb, wrem)]),
            best_ic_over_best_rho_all=[round(a / b, 4) for a, b in zip(wic, wall_all)],
            best_ic_over_best_rho_all_median=st.median([a / b for a, b in zip(wic, wall_all)]),
            rematch_published=REMATCH_WALL[(pb, T)])
        cell["wall"]["control_reproduced"] = abs(
            cell["wall"]["icb_over_best_rematch_rho_median"] - REMATCH_WALL[(pb, T)]) <= WALL_TOL
        out["cells"][f"{pb}:{T}"] = cell

    cs = [out["cells"][f"{pb}:{T}"] for pb, T in CELLS]
    all_dearer = all(c0["band_cI10"] == "dearer" for c0 in cs)
    all_cheaper = all(c0["band_cI10"] == "cheaper" for c0 in cs)
    control_ok = all(c0["wall"]["control_reproduced"] for c0 in cs)
    no_batch_lever = not any(c0["rhodpb_beats_rho2xksp"] for c0 in cs)
    verdict = ("REVERSED" if all_dearer else
               "SURVIVES" if (all_cheaper and control_ok) else
               "NOT DECIDED BY BATCHING" if no_batch_lever else "UNRESOLVED")
    out["verdict"] = dict(row32=verdict, all_cells_dearer=all_dearer, all_cells_cheaper=all_cheaper,
                          wall_control_reproduced=control_ok, rhodpb_never_beats_rho2xksp=no_batch_lever,
                          correctness="pass" if not bad and not nondet else "FAIL")
    # row 18 re-read: IC / best rho across the band at cI = 10
    out["row18_reread"] = {f"{pb}:{T}": {f"h{h}": out["cells"][f"{pb}:{T}"]["counted"][f"cI10:h{h}"]["median"]
                                         for h in HP} for pb, T in CELLS}
    json.dump(out, open(os.path.join(HERE, "summary.json"), "w"), indent=1)
    print(json.dumps(dict(verdict=out["verdict"],
                          bands={k: v["band_cI10"] for k, v in out["cells"].items()},
                          row18=out["row18_reread"]), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "results", "main", "runs.jsonl")))
