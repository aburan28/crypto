"""Run the frozen cuberoot-engine-mitm-20261208 protocol.

Produces ``runs/mitm_ledger.json`` (per-instance, per-residual records) and
``runs/mitm_summary.json`` (fits, ratios and the envelope comparison).

Every random input is derived from the frozen stream identities in
``protocol.json`` (``engine_mitm.stream_seed``); nothing reads wall-clock
time, the process id or an unseeded global generator.

Usage:  python3 src/run_experiment.py [--replay]
"""

from __future__ import annotations

import json
import math
import os
import platform
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
STUDY_DIR = os.path.dirname(HERE)
sys.path.insert(0, HERE)

from engine_mitm import (  # noqa: E402
    Counter,
    STUDY,
    bg_build,
    bg_query,
    generate_instance,
    mitm_build,
    mitm_query,
    planted_residual,
    stream_seed,
    verify,
)

K_BITS = (16, 20, 24, 28, 32)
EXPLORATORY_K_BITS = (18, 22, 26, 30)
MITM_RESIDUALS = 8
BG_RESIDUALS = 4
EXPLORATORY_RESIDUALS = 4


def fit_exponent(points):
    """Least-squares slope of log10(cost) against log10(p)."""
    xs = [math.log10(p) for p, _ in points]
    ys = [math.log10(max(c, 1e-9)) for _, c in points]
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den if den else float("nan")


def git_state():
    try:
        commit = subprocess.check_output(
            ["git", "-C", STUDY_DIR, "rev-parse", "HEAD"], text=True
        ).strip()
        dirty = bool(
            subprocess.check_output(
                ["git", "-C", STUDY_DIR, "status", "--porcelain"], text=True
            ).strip()
        )
        return commit, dirty
    except Exception:
        return None, None


def run_instance(k, mitm_residuals=MITM_RESIDUALS, bg_residuals=BG_RESIDUALS):
    curve, B, V = generate_instance(k)
    p = curve.p
    env = {
        "k": k,
        "p": p,
        "a": curve.a,
        "b": curve.b,
        "B": B,
        "nV": len(V),
        "B2": 9.0 * p ** (1.0 / 3.0),
        "mitm": {},
        "baby_giant": {},
    }

    # ---- MITM: one shared table, eight paired residuals -------------------
    cnt = Counter()
    t0 = time.perf_counter()
    table, _pair, entries = mitm_build(curve, V, cnt)
    build_seconds = time.perf_counter() - t0
    build_adds, build_muls = cnt.add, cnt.mul
    env["mitm"] = {
        "entries": entries,
        "entries_formula": math.comb(len(V) + 2, 3),
        "build_adds": build_adds,
        "build_muls": build_muls,
        "build_seconds": round(build_seconds, 4),
        "residuals": [],
    }
    for r in range(mitm_residuals):
        R, planted, _ = planted_residual(curve, STUDY, k, r, V)
        if R is None:
            env["mitm"]["residuals"].append({"r": r, "skipped": "identity target"})
            continue
        qc = Counter()
        t0 = time.perf_counter()
        idx, probes = mitm_query(curve, V, table, R, qc)
        seconds = time.perf_counter() - t0
        env["mitm"]["residuals"].append(
            {
                "r": r,
                "found": idx is not None,
                "verified": bool(idx is not None and verify(curve, V, idx, R)),
                "probes": probes,
                "query_adds": qc.add,
                "query_muls": qc.mul,
                "query_seconds": round(seconds, 4),
                "planted_indices": planted,
            }
        )
    del table, _pair

    # ---- baby-giant: one shared table, four paired residuals -------------
    cnt = Counter()
    t0 = time.perf_counter()
    bg_table, bg_pair = bg_build(curve, V, cnt)
    bg_build_seconds = time.perf_counter() - t0
    env["baby_giant"] = {
        "entries": len(bg_table),
        "entries_formula": math.comb(len(V) + 1, 2),
        "build_adds": cnt.add,
        "build_muls": cnt.mul,
        "build_seconds": round(bg_build_seconds, 4),
        "residuals": [],
    }
    for r in range(bg_residuals):
        R, planted, _ = planted_residual(curve, STUDY, k, r, V)
        if R is None:
            env["baby_giant"]["residuals"].append({"r": r, "skipped": "identity target"})
            continue
        qc = Counter()
        t0 = time.perf_counter()
        idx, probes = bg_query(curve, V, bg_table, bg_pair, R, qc)
        seconds = time.perf_counter() - t0
        env["baby_giant"]["residuals"].append(
            {
                "r": r,
                "found": idx is not None,
                "verified": bool(idx is not None and verify(curve, V, idx, R)),
                "probes": probes,
                "query_adds": qc.add,
                "query_muls": qc.mul,
                "query_seconds": round(seconds, 4),
                "planted_indices": planted,
            }
        )
    del bg_table, bg_pair
    return env


def mean(values):
    values = list(values)
    return sum(values) / len(values) if values else float("nan")


def summarize(rows):
    for env in rows:
        for engine in ("mitm", "baby_giant"):
            rs = [r for r in env[engine]["residuals"] if "query_adds" in r]
            env[engine]["success"] = sum(1 for r in rs if r["verified"])
            env[engine]["query_trials"] = len(rs)
            env[engine]["mean_probes"] = mean(r["probes"] for r in rs)
            env[engine]["mean_query_adds"] = mean(r["query_adds"] for r in rs)
            env[engine]["mean_query_seconds"] = mean(r["query_seconds"] for r in rs)
            env[engine]["transient_adds"] = env[engine]["build_adds"] + env[engine]["mean_query_adds"]
            env[engine]["amortised_adds"] = (
                env[engine]["build_adds"] / max(len(rs), 1) + env[engine]["mean_query_adds"]
            )
            env[engine]["query_ratio"] = env[engine]["mean_query_adds"] / env["B2"]
            env[engine]["transient_ratio"] = env[engine]["transient_adds"] / env["B2"]
            env[engine]["amortised_ratio"] = env[engine]["amortised_adds"] / env["B2"]

    summary = {
        "study": STUDY,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "commit": git_state()[0],
        "worktree_dirty": git_state()[1],
        "k_bits": list(K_BITS),
        "envelope": "B^2 = 9 p^(1/3) curve additions per residual (OPEN_TARGET.md)",
        "cost_unit": "one affine add() call (one field inversion inside it)",
        "fits": {},
        "projections": {},
    }
    for engine in ("mitm", "baby_giant"):
        summary["fits"][engine] = {
            "build_adds_vs_p": fit_exponent([(e["p"], e[engine]["build_adds"]) for e in rows]),
            "query_adds_vs_p": fit_exponent(
                [(e["p"], e[engine]["mean_query_adds"]) for e in rows]
            ),
            "transient_adds_vs_p": fit_exponent(
                [(e["p"], e[engine]["transient_adds"]) for e in rows]
            ),
            "transient_ratio_vs_p": fit_exponent(
                [(e["p"], e[engine]["transient_ratio"]) for e in rows]
            ),
        }
        # Closed-form projection with the measured constant.  The per-residual
        # query cost is Theta(p / table_size) = Theta(p^(1/2)) and the table
        # build is Theta(n^3) = Theta(p^(1/2)); the baby-giant query is
        # Theta(p^(2/3)).  Fitted exponents are consistency checks, not the
        # extrapolation basis (five noisy points make them unstable).
        summary["projections"]["model"] = (
            "closed-form exponent anchored on the largest measured instance: "
            "MITM query/build Theta(p^(1/2)), baby-giant query Theta(p^(2/3)); "
            "labelled a projection, not a measurement"
        )
    last = rows[-1]
    ratio128 = 2.0**128 / last["p"]
    summary["projections"]["at_2^128"] = {
        "mitm_query_adds": last["mitm"]["mean_query_adds"] * ratio128 ** 0.5,
        "mitm_build_adds": last["mitm"]["build_adds"] * ratio128 ** 0.5,
        "mitm_transient_adds": last["mitm"]["transient_adds"] * ratio128 ** 0.5,
        "mitm_table_entries": last["mitm"]["entries"] * ratio128 ** 0.5,
        "baby_giant_query_adds": last["baby_giant"]["mean_query_adds"] * ratio128 ** (2.0 / 3.0),
        "envelope": 9.0 * (2.0**128) ** (1.0 / 3.0),
    }

    # ---- negative control: a factor base too small to contain six-sum ------
    curve, B, V = generate_instance(16)
    small = V[:5]
    R, _planted, _ = planted_residual(curve, STUDY, 16, 99, V)
    cnt = Counter()
    table, _pair, _entries = mitm_build(curve, small, cnt)
    qc = Counter()
    idx, probes = mitm_query(curve, small, table, R, qc)
    summary["negative_control"] = {
        "instance": "k=16, factor base truncated to 5 points",
        "target": "a six-sum of the full factor base (not of the truncation)",
        "mitm_found": idx is not None,
        "mitm_probes": probes,
        "full_scan_bound": math.comb(len(small) + 2, 3),
        "note": "the engine must exhaust the table and return None",
    }
    summary["positive_control"] = {
        "instance": "k=16, full factor base",
        "note": "every residual above is a planted six-sum and must verify",
        "mitm_verified": rows[0]["mitm"]["success"],
        "mitm_trials": rows[0]["mitm"]["query_trials"],
    }
    return summary


def main():

    t0 = time.perf_counter()
    rows = []
    for k in K_BITS:
        print(f"[instance] k={k} ...", flush=True)
        rows.append(run_instance(k))
        e = rows[-1]
        print(
            f"  n={e['nV']} B^2={e['B2']:.0f} "
            f"mitm build={e['mitm']['build_adds']} query={mean(r['query_adds'] for r in e['mitm']['residuals'] if 'query_adds' in r):.0f} | "
            f"bg build={e['baby_giant']['build_adds']} query={mean(r['query_adds'] for r in e['baby_giant']['residuals'] if 'query_adds' in r):.0f}",
            flush=True,
        )
    summary = summarize(rows)
    summary["wall_seconds"] = round(time.perf_counter() - t0, 2)

    os.makedirs(os.path.join(STUDY_DIR, "runs"), exist_ok=True)
    with open(os.path.join(STUDY_DIR, "runs", "mitm_ledger.json"), "w") as f:
        json.dump({"study": STUDY, "instances": rows}, f, indent=1, sort_keys=True)
        f.write("\n")
    # ---- exploratory extension (post-freeze, labelled as such) -----------
    # The frozen panel has one instance per size and the realised |V| jumps
    # (38 at k=24 against ~50 expected), so the five-point fit scatters.
    # These four additional sizes are *new* bit sizes with fresh streams and
    # are reported separately; they never replace or re-roll the panel.
    t1 = time.perf_counter()
    ex_rows = []
    for k in EXPLORATORY_K_BITS:
        ex_rows.append(run_instance(k, EXPLORATORY_RESIDUALS, 2))
        e = ex_rows[-1]
        print(
            f"[exploratory] k={k} n={e['nV']} B^2={e['B2']:.0f} "
            f"mitm build={e['mitm']['build_adds']} query={mean(r['query_adds'] for r in e['mitm']['residuals'] if 'query_adds' in r):.0f}",
            flush=True,
        )
    ex_summary = summarize(ex_rows)
    ex_summary["wall_seconds"] = round(time.perf_counter() - t1, 2)
    with open(os.path.join(STUDY_DIR, "runs", "exploratory_summary.json"), "w") as f:
        json.dump({"study": STUDY, "kind": "exploratory extension", "instances": ex_rows,
                   "summary": ex_summary}, f, indent=1, sort_keys=True)
        f.write("\n")

    # ---- A/A plumbing replay: k=24 twice, compared bitwise --------------
    ra = run_instance(24)
    rb = run_instance(24)

    def signature(e):
        return [
            (r["r"], r["found"], r["verified"], r["probes"], r["query_adds"])
            for r in e["mitm"]["residuals"]
        ]

    summary["replay_check"] = {
        "instance": "k=24",
        "mitm_bitwise_identical": signature(ra) == signature(rb),
        "build_adds_identical": ra["mitm"]["build_adds"] == rb["mitm"]["build_adds"],
        "note": "deterministic plumbing replay, not an independent replication",
    }

    with open(os.path.join(STUDY_DIR, "runs", "mitm_summary.json"), "w") as f:
        json.dump(summary, f, indent=1, sort_keys=True)
        f.write("\n")

    print(json.dumps({k: summary[k] for k in ("wall_seconds", "fits", "projections")}, indent=1))
    print("exploratory fits:", json.dumps(ex_summary["fits"], indent=1))
    print("replay check:", summary["replay_check"])
    print(
        "negative control:",
        summary["negative_control"]["mitm_found"],
        "over",
        summary["negative_control"]["mitm_probes"],
        "probes (bound",
        summary["negative_control"]["full_scan_bound"],
        ")",
    )


if __name__ == "__main__":
    main()
