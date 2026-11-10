"""Benchmark grids, a parallel runner with hard per-job timeouts, and a report.

Every job is one (instance, encoding options, solver) triple and runs in its
own subprocess, so a backend that cannot be interrupted (CaDiCaL, Kissat) is
still bounded, and a crash in one job loses one line. Results are appended
to results/<grid>.jsonl as they complete; the report reads those files.
"""

from __future__ import annotations

import json
import math
import os
import statistics
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

DEFAULT = {"modular": "witness", "reduce": "lazy", "symmetry": True, "table": False, "symmetric": True}
TARGETS = 6


def _jobs_scaling2():
    """m = 2, ell = bits / 2: conflicts and time against the size of the field."""
    for bits in (12, 14, 16, 18, 20):
        for t in range(TARGETS):
            yield {"bits": bits, "prime": "random", "target": t, "ell": bits // 2, "m": 2,
                   "options": DEFAULT, "solver": "cadical195", "timeout": 1800}


def _jobs_scaling3():
    """m = 3, ell = bits / 3, with the direct S_4 encoding (the witness chain
    is compared with it on the same instances in the `elimination` grid)."""
    for bits in (12, 15, 18):
        for t in range(TARGETS):
            yield {"bits": bits, "prime": "random", "target": t, "ell": bits // 3, "m": 3, "variant": "direct-S4",
                   "options": {**DEFAULT, "direct": True}, "solver": "cadical195", "timeout": 900}


def _jobs_length():
    """Fixed 16-bit field: m = 2 (ell = 8), m = 3 (ell = 6) with both encodings, m = 4 (ell = 4) with the
    chain, so 2^(m ell) is 2^16, 2^18 and 2^16."""
    for m, ell, variant, delta in ((2, 8, "chain", {}), (3, 6, "chain", {}), (3, 6, "direct-S4", {"direct": True}),
                                   (4, 4, "chain", {})):
        for t in range(TARGETS):
            yield {"bits": 16, "prime": "random", "target": t, "ell": ell, "m": m, "variant": variant,
                   "options": {**DEFAULT, **delta}, "solver": "cadical195", "timeout": 900}


def _jobs_ablation():
    """Encoding options, one at a time, on the 16-bit m = 2 instances."""
    variants = {
        "default": {},
        "restoring": {"modular": "restoring"},
        "eager": {"reduce": "eager"},
        "restoring+eager": {"modular": "restoring", "reduce": "eager"},
        "no-symmetry": {"symmetry": False},
        "table": {"table": True},
        "plain-S3": {"symmetric": False},
    }
    for name, delta in variants.items():
        for t in range(TARGETS):
            yield {"bits": 16, "prime": "random", "target": t, "ell": 8, "m": 2, "variant": name,
                   "options": {**DEFAULT, **delta}, "solver": "cadical195", "timeout": 900}


def _jobs_fold():
    """Pseudo-Mersenne prime 2^16 - 15: the fold reduction against the other two."""
    for name, delta in {"witness": {}, "restoring": {"modular": "restoring"}, "fold": {"modular": "fold"},
                        "fold+eager": {"modular": "fold", "reduce": "eager"}}.items():
        for t in range(TARGETS):
            yield {"bits": 16, "prime": "pm", "target": t, "ell": 8, "m": 2, "variant": name,
                   "options": {**DEFAULT, **delta}, "solver": "cadical195", "timeout": 900}


def _jobs_solvers():
    """Eight backends on the 16-bit m = 2 instances with the default encoding."""
    for solver in ("cadical195", "cadical153", "kissat4", "glucose4", "maplechrono", "lingeling",
                   "minisat22", "cryptominisat"):
        for t in range(TARGETS):
            yield {"bits": 16, "prime": "random", "target": t, "ell": 8, "m": 2, "variant": solver,
                   "options": DEFAULT, "solver": solver, "timeout": 900}


def _jobs_elimination():
    """m = 3: the witness chain against the eliminated S_4, same instances."""
    for bits in (12, 15):
        for name, delta in {"chain": {}, "direct-S4": {"direct": True}}.items():
            for t in range(TARGETS):
                yield {"bits": bits, "prime": "random", "target": t, "ell": bits // 3, "m": 3, "variant": name,
                       "options": {**DEFAULT, **delta}, "solver": "cadical195", "timeout": 1800}


def _jobs_best():
    """The best options from the ablation (symmetry and the factor-base table)
    across field sizes, m = 2: do they change the exponent or the constant?"""
    for bits in (12, 14, 16, 18, 20):
        for t in range(TARGETS):
            yield {"bits": bits, "prime": "random", "target": t, "ell": bits // 2, "m": 2, "variant": "table",
                   "options": {**DEFAULT, "table": True}, "solver": "cadical195", "timeout": 1800}


def _jobs_cpsat():
    """Idea: a word-level model. OR-Tools CP-SAT on the m = 2 scaling instances, with and
    without the factor base as the variables' domain. Limited to 18 bits by int64."""
    for bits in (12, 14, 16, 18):
        for solver in ("cpsat", "cpsat-table"):
            for t in range(TARGETS):
                yield {"bits": bits, "prime": "random", "target": t, "ell": bits // 2, "m": 2, "variant": solver,
                       "options": DEFAULT, "solver": solver, "timeout": 1800}


def _jobs_cubes():
    """Idea: cube-and-conquer, 16 cubes on the top 4 bits of x_1, four workers each with a
    persistent CaDiCaL. Run this grid with --workers 1."""
    for bits in (14, 16, 18, 20):
        for t in range(TARGETS):
            yield {"bits": bits, "prime": "random", "target": t, "ell": bits // 2, "m": 2, "variant": "cubes4",
                   "options": DEFAULT, "solver": "cubes4", "timeout": 1800}


def _jobs_smallb():
    """j = 0 curves y^2 = x^3 + b with the smallest admissible b (a = 0), p = 1 mod 3, m = 2."""
    for name, delta in {"smallb": {}, "smallb-table": {"table": True}}.items():
        for bits in (12, 14, 16, 18, 20):
            for t in range(TARGETS):
                yield {"bits": bits, "prime": "smallb", "target": t, "ell": bits // 2, "m": 2, "variant": name,
                       "options": {**DEFAULT, **delta}, "solver": "cadical195", "timeout": 1800}


def _jobs_square():
    """Square-root witness y^2 = x^3 + a x + b for every unknown x, 14 and 16 bits, m = 2."""
    variants = {
        "default": {},
        "table": {"table": True},
        "square-witness": {"square_witness": True},
        "square-witness+table": {"square_witness": True, "table": True},
        "square-restoring": {"square_witness": True, "modular": "restoring"},
    }
    for name, delta in variants.items():
        for bits in (14, 16):
            for t in range(TARGETS):
                yield {"bits": bits, "prime": "random", "target": t, "ell": bits // 2, "m": 2, "variant": name,
                       "options": {**DEFAULT, **delta}, "solver": "cadical195", "timeout": 900}


GRIDS = {
    "smallb": _jobs_smallb,
    "square": _jobs_square,
    "cpsat": _jobs_cpsat,
    "cubes": _jobs_cubes,
    "best": _jobs_best,
    "elimination": _jobs_elimination,
    "scaling2": _jobs_scaling2,
    "scaling3": _jobs_scaling3,
    "length": _jobs_length,
    "ablation": _jobs_ablation,
    "fold": _jobs_fold,
    "solvers": _jobs_solvers,
}


def run_job_in_subprocess(job: dict) -> dict:
    cmd = [sys.executable, "-m", "pdpsat.cli", "job", json.dumps(job)]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=job.get("timeout", 3600) + 60,
                              cwd=Path(__file__).resolve().parent.parent)
    except subprocess.TimeoutExpired:
        return {**job, "status": "timeout", "solve_time": job.get("timeout"), "killed": True}
    if proc.returncode != 0:
        return {**job, "status": "error", "stderr": proc.stderr[-2000:]}
    out = json.loads(proc.stdout)
    out["variant"] = job.get("variant", "default")
    out["grid_timeout"] = job.get("timeout")
    return out


def run_grid(grid: str, workers: int = 4, out_dir: str = "results") -> None:
    jobs = list(GRIDS[grid]())
    os.makedirs(out_dir, exist_ok=True)
    path = Path(out_dir) / f"{grid}.jsonl"
    done = set()
    if path.exists():
        for line in path.open():
            r = json.loads(line)
            done.add((r.get("instance") or f'{r["bits"]}b-{r.get("prime","random")}-t{r["target"]}',
                      r["ell"], r["m"], r.get("variant", "default").replace("chain", "default"), r.get("solver", "cadical195")))
    todo = [j for j in jobs if (f'{j["bits"]}b-{j.get("prime","random")}-t{j["target"]}', j["ell"], j["m"],
                                j.get("variant", "default").replace("chain", "default"), j.get("solver", "cadical195")) not in done]
    print(f"{grid}: {len(todo)} of {len(jobs)} jobs to run on {workers} workers", flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool, path.open("a") as f:
        futures = {pool.submit(run_job_in_subprocess, j): j for j in todo}
        for fut in as_completed(futures):
            r = fut.result()
            f.write(json.dumps(r) + "\n")
            f.flush()
            print(f'  {r.get("instance", "?"):>16} m={r["m"]} ell={r["ell"]} {r.get("variant", "default"):>16} '
                  f'{r.get("solver", ""):>11} {r["status"]:>7} {r.get("solve_time", 0):9.2f}s '
                  f'{r.get("conflicts", 0):>9} conflicts', flush=True)


# ---------------------------------------------------------------------------
# Report


def _load(files):
    rows = []
    for fn in files:
        for line in open(fn):
            rows.append(json.loads(line))
    return rows


def _fmt_t(x):
    return "-" if x is None else (f"{x:.3f}" if x < 1 else f"{x:.1f}")


def _geo(xs):
    xs = [x for x in xs if x and x > 0]
    return math.exp(statistics.fmean(math.log(x) for x in xs)) if xs else None


def _summary(rows, key_fn, label):
    groups: dict = {}
    for r in rows:
        groups.setdefault(key_fn(r), []).append(r)
    lines = [f"| {label} | n | sat / unsat / timeout | median time (s) | geo-mean conflicts | log2(confl) | brute force (s) | agree |",
             "|---|---|---|---|---|---|---|---|"]
    for key in sorted(groups):
        g = groups[key]
        done = [r for r in g if r["status"] in ("sat", "unsat")]
        sat = sum(r["status"] == "sat" for r in g)
        uns = sum(r["status"] == "unsat" for r in g)
        to = len(g) - sat - uns
        times = [r["solve_time"] for r in done]
        confl = _geo([r.get("conflicts") for r in done])
        bf = [r["brute_force_time"] for r in g if "brute_force_time" in r]
        agree = [r.get("agrees") for r in done if "agrees" in r]
        agree_s = "-" if not agree else ("yes" if all(agree) else "NO")
        t_med = _fmt_t(statistics.median(times)) if times else "-"
        bf_med = _fmt_t(statistics.median(bf)) if bf else "-"
        confl_s = f"{confl:,.0f}" if confl else "n/a"
        log_s = f"{math.log2(confl):.1f}" if confl else "n/a"
        lines.append(f"| {key} | {len(g)} | {sat} / {uns} / {to} | {t_med} | {confl_s} | {log_s} | {bf_med} | {agree_s} |")
    return "\n".join(lines)


def _sat_unsat_split(rows, key_fn, label):
    groups: dict = {}
    for r in rows:
        if r["status"] in ("sat", "unsat"):
            groups.setdefault((key_fn(r), r["status"]), []).append(r)
    lines = [f"| {label} | result | n | median time (s) | geo-mean conflicts | geo-mean decisions |", "|---|---|---|---|---|---|"]
    for key in sorted(groups):
        g = groups[key]
        c, d = _geo([r['conflicts'] for r in g]), _geo([r['decisions'] for r in g])
        lines.append(f"| {key[0]} | {key[1]} | {len(g)} | {_fmt_t(statistics.median(r['solve_time'] for r in g))} | "
                     f"{f'{c:,.0f}' if c else 'n/a'} | {f'{d:,.0f}' if d else 'n/a'} |")
    return "\n".join(lines)


def _fit(rows, label) -> str:
    """Least-squares slope of log2(conflicts) and log2(time) against m * ell,
    separately for SAT and UNSAT outcomes: the measured exponent."""
    lines = [f"| {label} | outcome | points | log2(conflicts) per bit of m*ell | log2(time) per bit | conflicts / 2^(m ell) at the largest size |",
             "|---|---|---|---|---|---|"]
    for outcome in ("unsat", "sat"):
        pts = [(r["m"] * r["ell"], math.log2(r["conflicts"]), math.log2(r["solve_time"]))
               for r in rows if r["status"] == outcome and r.get("conflicts")]
        if len(pts) < 3 or len({x for x, _, _ in pts}) < 2:
            continue
        n = len(pts)
        mx = sum(x for x, _, _ in pts) / n
        var = sum((x - mx) ** 2 for x, _, _ in pts)
        slope_c = sum((x - mx) * (c - sum(c2 for _, c2, _ in pts) / n) for x, c, _ in pts) / var
        slope_t = sum((x - mx) * (t - sum(t2 for _, _, t2 in pts) / n) for x, _, t in pts) / var
        top = max(x for x, _, _ in pts)
        ratio = _geo([2 ** c / 2 ** top for x, c, _ in pts if x == top])
        lines.append(f"| all sizes | {outcome} | {n} | {slope_c:.2f} | {slope_t:.2f} | {ratio:.2f} |")
    return "\n".join(lines)


def report(files) -> str:
    rows = _load(files)
    by_grid: dict[str, list] = {}
    for fn in files:
        name = Path(fn).stem
        by_grid[name] = [json.loads(l) for l in open(fn)]
    out = ["# Benchmark results", ""]
    for grid, rs in by_grid.items():
        out.append(f"## {grid}")
        out.append("")
        if grid in ("scaling2", "scaling3", "best", "cubes"):
            out.append(_summary(rs, lambda r: f"{r['bits']} bits, ell={r['ell']}, m={r['m']}", "instance class"))
            out.append("")
            out.append(_sat_unsat_split(rs, lambda r: f"{r['bits']} bits", "field"))
            out.append("")
            out.append(_fit(rs, "fit"))
        elif grid == "smallb":
            vk = lambda r: r.get("variant", "smallb")
            out.append(_summary(rs, lambda r: f"{vk(r)}, {r['bits']} bits, ell={r['ell']}, m={r['m']}", "instance class"))
            out.append("")
            out.append(_sat_unsat_split(rs, lambda r: f"{vk(r)}, {r['bits']} bits", "field"))
            for v in sorted({vk(r) for r in rs}):
                out.append("")
                out.append(_fit([r for r in rs if vk(r) == v], f"fit {v}"))
            out.append("")
            bs = {}
            for r in rs:
                bs[(r["bits"], r["p"], r["b"])] = bs.get((r["bits"], r["p"], r["b"]), 0) + 1
            out.append("| bits | p | b |")
            out.append("|---|---|---|")
            for (bits, p, b) in sorted(bs):
                out.append(f"| {bits} | {p} | {b} |")
        elif grid == "square":
            key = lambda r: f"{r.get('variant', 'default')}, {r['bits']} bits"
            out.append(_summary(rs, key, "variant"))
            out.append("")
            out.append(_sat_unsat_split(rs, key, "variant"))
        elif grid == "length":
            out.append(_summary(rs, lambda r: f"m={r['m']}, ell={r['ell']}, {r.get('variant', 'chain')} (2^(m ell) = 2^{r['m']*r['ell']})", "length"))
            out.append("")
            out.append(_sat_unsat_split(rs, lambda r: f"m={r['m']}, {r.get('variant', 'chain')}", "length"))
        elif grid == "cpsat":
            out.append(_summary(rs, lambda r: f"{r['bits']} bits, {r.get('variant')}", "model"))
            out.append("")
            out.append(_sat_unsat_split(rs, lambda r: f"{r['bits']} bits, {r.get('variant')}", "model"))
            out.append("")
            for variant in ("cpsat", "cpsat-table"):
                out.append(_fit([r for r in rs if r.get("variant") == variant], f"fit {variant}"))
                out.append("")
        elif grid == "elimination":
            out.append(_summary(rs, lambda r: f"{r['bits']} bits, {r.get('variant', 'chain')}", "encoding"))
            out.append("")
            out.append(_sat_unsat_split(rs, lambda r: f"{r['bits']} bits, {r.get('variant', 'chain')}", "encoding"))
        else:
            out.append(_summary(rs, lambda r: r.get("variant", "default"), "variant"))
            out.append("")
            out.append(_sat_unsat_split(rs, lambda r: r.get("variant", "default"), "variant"))
        sizes = {}
        for r in rs:
            if "nvars" in r:
                sizes.setdefault((r.get("variant", "default"), r["bits"], r["m"]), []).append((r["nvars"], r["nclauses"]))
        if sizes:
            out.append("")
            out.append("| variant | bits | m | variables | clauses |")
            out.append("|---|---|---|---|---|")
            for k in sorted(sizes):
                v = sizes[k]
                out.append(f"| {k[0]} | {k[1]} | {k[2]} | {statistics.median(x[0] for x in v):,.0f} | {statistics.median(x[1] for x in v):,.0f} |")
        out.append("")
    return "\n".join(out)
