#!/usr/bin/env python3
"""Fit log-log slopes for the anchor64 fixed-base scaling sweep.

Primary points: runs/e*_p*_r*.json written by run_sweep.py, i.e. the *unmodified*
anchor64 binary with --anchors 48 --strides 32 --targets 1024. Only
status=ok && discarded=false points are used (discard rule: load1 > 25 either
side). The median over reps is used per p.

Extension points: runs/probe_e*.json, produced by anchor64_probe (a copy of
anchor64.rs with the relation-sampling cap raised from 50M to 500M trials and
the failure path instrumented). Same hot path; only the cap constant differs.
These are reported separately and marked 'probe' so the primary receipt stays
clean, but they are included in the asymptotic fit.

Usage: python3 analyze.py
"""
import glob
import json
import math
import os
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "runs")

PRIMARY_METRICS = ["setup_ms", "factor_base_ms", "pair_graph_ms", "relations_ms",
                   "la_ms", "descent_total_ms", "charged_total_ms"]
FIT_METRICS = ["setup_ms", "pair_graph_ms", "relations_ms",
               "descent_total_ms", "charged_total_ms",
               "descent_trials_per_target", "trials"]


def load_primary():
    out = []
    for f in sorted(glob.glob(os.path.join(RUNS, "e*_p*_r*.json"))):
        rec = json.load(open(f))
        if rec.get("status") != "ok" or rec.get("discarded"):
            continue
        j = json.loads(rec["stdout"])
        j["_load"] = max(rec["load_before"], rec["load_after"])
        j["_probe"] = False
        out.append(j)
    return out


def load_probe():
    out = []
    for f in sorted(glob.glob(os.path.join(RUNS, "probe_e*.json"))):
        try:
            j = json.load(open(f))
        except Exception:
            continue
        if "p" not in j or not j.get("all_targets_ok"):
            continue
        j["_load"] = max(j.get("load_before", float("nan")), j.get("load_after", float("nan")))
        j["_probe"] = True
        out.append(j)
    return out


def median_per_p(rows):
    by_p = {}
    for r in rows:
        by_p.setdefault(r["p"], []).append(r)
    out = []
    for p, g in sorted(by_p.items()):
        m = {"p": p, "reps": len(g), "probe": any(x["_probe"] for x in g),
             "load_max": max((x["_load"] for x in g if not math.isnan(x["_load"])),
                             default=float("nan"))}
        for k in PRIMARY_METRICS + ["descent_trials", "descent_trials_per_target",
                                    "rank", "unknowns", "entries", "collapsed",
                                    "trials", "hits", "descent_restarts",
                                    "targets_ok", "n"]:
            vals = [x[k] for x in g if k in x and isinstance(x[k], (int, float))]
            if vals:
                m[k] = statistics.median(vals)
        m["all_targets_ok"] = all(x["all_targets_ok"] for x in g)
        out.append(m)
    return out


def fit(pairs):
    xs = [math.log(x) for x, _ in pairs]
    ys = [math.log(y) for _, y in pairs]
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    a = sxy / sxx
    b = my - a * mx
    ssr = sum((y - (a * x + b)) ** 2 for x, y in zip(xs, ys))
    sst = sum((y - my) ** 2 for y in ys)
    return a, b, (1 - ssr / sst if sst else float("nan"))


def fit_table(rows, label):
    print(f"\n### fits {label}  (x = p, y = ms)")
    print("| metric | alpha | R^2 | range | points |")
    print("|:--|--:|--:|:--|--:|")
    for k in FIT_METRICS:
        pts = [(m["p"], m[k]) for m in rows if k in m and m[k] > 0]
        if len(pts) < 2:
            continue
        a, b, r2 = fit(pts)
        print(f"| {k} | {a:+.4f} | {r2:.4f} | {pts[0][0]:.3g} .. {pts[-1][0]:.3g} "
              f"| {len(pts)} |")


def local_slopes(rows):
    print("\n### local octave slopes (successive p ratios)")
    print("| p | p/prev | setup | pair | rel | descent | charged |")
    print("|--:|--:|--:|--:|--:|--:|--:|")
    prev = None
    for m in rows:
        if prev is None:
            print(f"| {m['p']:.3g} | - | - | - | - | - | - |")
        else:
            r = math.log(m["p"] / prev["p"])
            f = lambda k: math.log(m[k] / prev[k]) / r
            print(f"| {m['p']:.3g} | {m['p']/prev['p']:.2f} | {f('setup_ms'):+.2f} "
                  f"| {f('pair_graph_ms'):+.2f} | {f('relations_ms'):+.2f} "
                  f"| {f('descent_total_ms'):+.2f} | {f('charged_total_ms'):+.2f} |")
        prev = m


def main():
    prim = median_per_p(load_primary())
    probe = median_per_p(load_probe())
    allpts = prim + [m for m in probe if m["p"] not in {x["p"] for x in prim}]
    allpts.sort(key=lambda m: m["p"])

    print("## primary points (unmodified anchor64, 48x32, 1024 targets)")
    print("| log2 p | p | reps | setup | fb | pair | rel | LA | descent "
          "| charged | trials/tgt | pred | ratio | rank/unk | ok | load |")
    print("|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|--:|")
    for m in allpts:
        E = m.get("entries", 1180416)
        pred = m["p"] / (2 * E)
        tag = " (probe)" if m["probe"] else ""
        print(f"| {math.log2(m['p']):.1f}{tag} | {m['p']} | {m['reps']} "
              f"| {m['setup_ms']:.3f} | {m['factor_base_ms']:.3f} "
              f"| {m['pair_graph_ms']:.3f} | {m['relations_ms']:.3f} "
              f"| {m['la_ms']:.3f} | {m['descent_total_ms']:.3f} "
              f"| {m['charged_total_ms']:.3f} "
              f"| {m['descent_trials_per_target']:.0f} | {pred:.0f} "
              f"| {m['descent_trials_per_target']/pred:.3f} "
              f"| {m['rank']:.0f}/{m['unknowns']:.0f} | {m['all_targets_ok']} "
              f"| {m['load_max']:.1f} |")

    fit_table(prim, "primary only (p = 2^31 .. 2^39)")
    fit_table(allpts, "primary + probe extension (p = 2^31 .. 2^42)")
    local_slopes(allpts)

    print("\n### internal consistency")
    for m in allpts:
        print(f"p=2^{math.log2(m['p']):.0f}: entries={m['entries']:.0f} "
              f"collapsed={m['collapsed']:.0f} trials/target={m['descent_trials_per_target']:.0f} "
              f"restarts={m['descent_restarts']:.0f} rel_trials={m['trials']:.0f} "
              f"hits={m['hits']:.0f} rank={m['rank']:.0f}/{m['unknowns']:.0f}")


if __name__ == "__main__":
    main()
