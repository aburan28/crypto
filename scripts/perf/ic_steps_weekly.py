#!/usr/bin/env python3
"""Weekly speed history of the index-calculus steps on one shared panel.

    # one run: measure every step on docs/perf/ic-steps-panel.json and store it
    python3 scripts/perf/ic_steps_weekly.py record \
        --binary target/release/examples/ic_steps_weekly \
        --panel docs/perf/ic-steps-panel.json --history <dir>/runs

    # graph + table from every stored run
    python3 scripts/perf/ic_steps_weekly.py render --history <dir>/runs \
        --png <dir>/ic-steps.png --md <dir>/IC_STEPS.md

`record` adds the provenance a wall-time series needs (commit, UTC time,
CPU model, core count, rustc, panel hash) to the binary's JSON and writes
one file per run.  With `--fp-binary`, it also times the prime-field F4
(`examples/f4_fp_bench`) on the panel's `prime_field_f4` cases at several
threads, unpinned, and fails the run when a case's basis fingerprint differs
from the previous run's.  `render` draws one small panel per step (relation
finding, F4, F5, brute-force decomposer, SAT, prime-field F4), median seconds
per run on a log scale, one line per curve or case, and writes a Markdown table of
the latest run against the previous one and the first.  A change of CPU
model or panel breaks the line: timings across hosts are not comparable.
Wall time on shared CI hosts is noisy; a step under ~10 % on one run is
noise, a trend is the signal.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
import platform
import subprocess
import sys
from pathlib import Path

STEPS = [
    ("relation_finding", "Relation finding"),
    ("f4", "F4"),
    ("f5", "F5"),
    ("decomposer", "Brute-force decomposer"),
    ("sat", "SAT"),
    ("prime_field_f4", "Prime-field F4, 4 threads"),
]
# Reference categorical palette (dataviz skill), fixed order, light mode.
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_2 = "#52514e"
GRID = "#e4e3df"
SPEEDUP = 0.10  # a step that got >= 10 % faster than the previous run is called out


def sh(*cmd: str) -> str:
    try:
        return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return ""


def cpu_model() -> str:
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or platform.machine()


def prime_field_f4(binary: str, spec: dict) -> tuple[list[dict], list[dict], int]:
    """Time the prime-field F4 cases at spec["threads"] threads, unpinned."""
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("F4_FP_", "F4_AB_", "KIC_")) and k != "RAYON_NUM_THREADS"}
    env["RAYON_NUM_THREADS"] = str(spec["threads"])
    cmd = [binary, str(spec["repeats"]), spec["tier"]]
    print(f"+ RAYON_NUM_THREADS={spec['threads']} " + " ".join(cmd), file=sys.stderr)
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, text=True, env=env)
    lines = {}
    for line in proc.stdout.splitlines():
        if line.startswith("{"):
            d = json.loads(line)
            lines[d["case"]] = d
    cells, results, missing = [], [], 0
    for case in spec["cases"]:
        d = lines.get(case)
        if d is None:
            print(f"prime-field F4 case {case} missing from the benchmark output", file=sys.stderr)
            missing += 1
            continue
        cells.append({"name": case, "max_rows": d["max_rows"], "max_cols": d["max_cols"],
                      "basis_len": d["basis_len"]})
        results.append({"step": "prime_field_f4", "cell": case, "skipped": False,
                        "threads": spec["threads"], "median_s": d["f4_ms"] / 1e3,
                        "basis_fp": d["basis_fp"], "field_ops": d["field_ops"],
                        "f4_steps": d["steps"]})
    return cells, results, (proc.returncode or (1 if missing else 0))


def cmd_record(a: argparse.Namespace) -> int:
    panel_bytes = Path(a.panel).read_bytes()
    cmd = [a.binary, "run", "--panel", a.panel, "--threads", str(a.threads)]
    if a.taskset:
        cmd = ["taskset", "-c", a.taskset, *cmd]
    print("+", " ".join(cmd), file=sys.stderr)
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, text=True)
    if not proc.stdout.strip():
        print(f"benchmark produced no output (exit {proc.returncode})", file=sys.stderr)
        return proc.returncode or 1
    run = json.loads(proc.stdout)
    code = proc.returncode
    checks = [] if code == 0 else [f"decomposers failed (exit {code})"]
    spec = json.loads(panel_bytes).get("prime_field_f4")
    if spec and a.fp_binary:
        cells, results, fp_code = prime_field_f4(a.fp_binary, spec)
        run["fp_cells"] = cells
        run["results"] += results
        if fp_code:
            checks.append(f"prime-field F4 failed (exit {fp_code})")
            code = code or fp_code
        # the same fixed system must give the same basis every week
        previous = load_runs(a.history) if Path(a.history).is_dir() else []
        last = {x["cell"]: x for x in (previous[-1]["results"] if previous else [])
                if x["step"] == "prime_field_f4"}
        for x in results:
            old = last.get(x["cell"])
            if old and old.get("basis_fp") != x["basis_fp"]:
                print(f"prime-field F4 {x['cell']}: basis changed from the previous run", file=sys.stderr)
                checks.append(f"prime-field F4 basis changed on {x['cell']}")
                code = code or 3
    now = dt.datetime.now(dt.timezone.utc)
    commit = a.commit or sh("git", "rev-parse", "HEAD")
    run["meta"] = {
        "recorded_at": now.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "commit": commit,
        "commit_date": sh("git", "show", "-s", "--format=%cI", commit) if commit else "",
        "cpu": cpu_model(),
        "cores": os.cpu_count(),
        "rustc": sh("rustc", "--version"),
        "panel_sha256": hashlib.sha256(panel_bytes).hexdigest(),
        "runner": os.environ.get("RUNNER_NAME", platform.node()),
        "note": a.note or "",
        "verdict_check": "; ".join(checks) if checks else "ok",
    }
    out = Path(a.history)
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"{now.strftime('%Y%m%dT%H%MZ')}-{commit[:10] or 'local'}.json"
    path.write_text(json.dumps(run, indent=1) + "\n")
    print(path)
    return code


def when(r: dict) -> str:
    """UTC date-time of the measured revision (recording time if unknown)."""
    cd = r["meta"].get("commit_date") or ""
    if cd:
        return dt.datetime.fromisoformat(cd).astimezone(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    return r["meta"]["recorded_at"]


def load_runs(history: str) -> list[dict]:
    runs = []
    for p in sorted(Path(history).glob("*.json")):
        r = json.loads(p.read_text())
        r["_file"] = p.name
        runs.append(r)
    # order by the measured revision's commit time, so back-filled runs land
    # where their code belongs on the time axis
    runs.sort(key=lambda r: (when(r), r["meta"]["recorded_at"]))
    return runs


def series(runs: list[dict]) -> tuple[list[str], dict]:
    """cell names in panel order, and {(step, cell): [(run index, median, segment key)]}"""
    cells: list[str] = []
    data: dict = {}
    for i, r in enumerate(runs):
        for c in r["cells"] + r.get("fp_cells", []):
            if c["name"] not in cells:
                cells.append(c["name"])
        seg = (r["meta"]["cpu"], r["meta"]["panel_sha256"])
        for x in r["results"]:
            if x["skipped"]:
                continue
            data.setdefault((x["step"], x["cell"]), []).append((i, x["median_s"], seg))
    return cells, data


def fmt_s(s: float) -> str:
    if s >= 10:
        return f"{s:.0f} s"
    if s >= 1:
        return f"{s:.2f} s"
    if s >= 1e-2:
        return f"{s * 1e3:.0f} ms"
    if s >= 1e-3:
        return f"{s * 1e3:.1f} ms"
    return f"{s * 1e6:.0f} µs"


def pct(new: float, old: float) -> str:
    # positive = faster
    g = (old - new) / old * 100 if old else 0.0
    return f"{g:+.1f}%"


def cmd_render(a: argparse.Namespace) -> int:
    runs = load_runs(a.history)
    if not runs:
        print("no runs", file=sys.stderr)
        return 1
    cells, data = series(runs)
    colour = {c: SERIES[i % len(SERIES)] for i, c in enumerate(cells)}
    if len(cells) > len(SERIES):
        print("more cells than palette slots; extend the figure before adding cells", file=sys.stderr)
    labels = [when(r)[:10] for r in runs]
    fp_names = {c["name"] for r in runs for c in r.get("fp_cells", [])}

    def pairs():
        # each step with the cells it runs on: curves for the Koblitz steps, cases for prime-field F4
        for step, title in STEPS:
            for c in cells:
                if (step == "prime_field_f4") == (c in fp_names):
                    yield step, title, c

    if a.png:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import matplotlib.ticker

        plt.rcParams.update({
            "font.size": 9, "axes.edgecolor": GRID, "axes.labelcolor": INK_2,
            "xtick.color": INK_2, "ytick.color": INK_2, "text.color": INK,
        })
        fig, axes = plt.subplots(1, len(STEPS), figsize=(3.2 * len(STEPS), 3.6), sharex=True)
        fig.patch.set_facecolor(SURFACE)
        for ax, (step, title) in zip(axes, STEPS):
            ax.set_facecolor(SURFACE)
            ax.set_title(title, loc="left", fontsize=10, color=INK)
            ax.set_yscale("log")
            ax.yaxis.set_major_locator(matplotlib.ticker.LogLocator(subs=(1.0, 2.0, 5.0)))
            ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: fmt_s(v)))
            ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
            ax.grid(True, axis="y", color=GRID, linewidth=0.6)
            ax.spines[["top", "right"]].set_visible(False)
            for c in cells:
                pts = data.get((step, c), [])
                # break the line where the host or panel changes
                segs: list[list] = []
                for p in pts:
                    if not segs or segs[-1][-1][2] != p[2]:
                        segs.append([])
                    segs[-1].append(p)
                for k, seg in enumerate(segs):
                    xs = [p[0] for p in seg]
                    ys = [p[1] for p in seg]
                    ax.plot(xs, ys, color=colour[c], linewidth=2, marker="o", markersize=4.5,
                            markeredgecolor=SURFACE, markeredgewidth=1.2,
                            label=c if k == 0 else None, solid_capstyle="round")
            ax.set_xticks(range(len(runs)))
            step_every = max(1, len(runs) // 6)
            ax.set_xticklabels([l if i % step_every == 0 else "" for i, l in enumerate(labels)],
                               rotation=45, ha="right")
            if len(runs) == 1:
                ax.set_xlim(-0.5, 0.5)
        axes[0].set_ylabel("median time per pass (log scale)")
        seen: dict = {}
        for ax in axes:
            for h, n in zip(*ax.get_legend_handles_labels()):
                seen.setdefault(n, h)
        names = [c for c in cells if c in seen]
        handles = [seen[c] for c in names]
        fig.legend(handles, names, loc="upper center", ncol=len(cells), frameon=False,
                   bbox_to_anchor=(0.5, 1.0))
        last = runs[-1]["meta"]
        fig.text(0.01, 0.005,
                 f"Koblitz panel on one pinned thread, prime-field F4 on 4. Median of each run's repeats. "
                 f"Latest: {last['commit'][:10]} on {last['cpu']}. Lower is faster.",
                 fontsize=8, color=INK_2)
        fig.tight_layout(rect=(0, 0.04, 1, 0.92))
        fig.savefig(a.png, dpi=150, facecolor=SURFACE)
        print(a.png)

    if a.md:
        last, prev, first = runs[-1], (runs[-2] if len(runs) > 1 else None), runs[0]

        def lookup(r, step, cell):
            if r is None:
                return None
            for x in r["results"]:
                if x["step"] == step and x["cell"] == cell and not x["skipped"]:
                    return x
            return None

        same_host = prev is not None and prev["meta"]["cpu"] == last["meta"]["cpu"] \
            and prev["meta"]["panel_sha256"] == last["meta"]["panel_sha256"]
        lines = [
            "# Index-calculus step speeds: weekly history",
            "",
            "Generated by `scripts/perf/ic_steps_weekly.py render`; do not edit.",
            "",
            f"Runs: {len(runs)} (dated by commit), first {labels[0]}, latest {labels[-1]} "
            f"(commit `{last['meta']['commit'][:10]}`, {last['meta']['cpu']}, "
            f"verdict check {last['meta']['verdict_check']}).",
            "",
            "![speed over time](ic-steps.png)",
            "",
        ]
        if prev is not None and not same_host:
            lines += ["The latest run is on a different CPU or panel than the one before it, "
                      "so its change column is not a speed change.", ""]
        faster, slower = [], []
        for step, title, c in pairs():
            x, p = lookup(last, step, c), lookup(prev, step, c)
            if not (x and p and same_host and p["median_s"] > 0):
                continue
            g = (p["median_s"] - x["median_s"]) / p["median_s"]
            line = (f"- **{title}, {c}:** {fmt_s(p['median_s'])} to "
                    f"{fmt_s(x['median_s'])} ({pct(x['median_s'], p['median_s'])})")
            if g >= SPEEDUP:
                faster.append(line)
            elif g <= -SPEEDUP:
                slower.append(line)
        lines += ["## Faster than last run", ""] + (faster or ["- Nothing got 10 % faster."]) + [""]
        lines += ["## Slower than last run", ""] + (slower or ["- Nothing got 10 % slower."]) + [""]
        lines += ["## Latest run", "",
                  "| step | curve | median | vs previous | vs first | decided | found |",
                  "|:--|:--|--:|--:|--:|--:|--:|"]
        for step, title, c in pairs():
            x = lookup(last, step, c)
            if x is None:
                lines.append(f"| {title} | {c} | skipped | | | | |")
                continue
            p, f = lookup(prev, step, c), lookup(first, step, c)
            vp = pct(x["median_s"], p["median_s"]) if p and same_host else "–"
            vf = pct(x["median_s"], f["median_s"]) if f and f is not x else "–"
            if step == "prime_field_f4":
                lines.append(f"| {title} | {c} | {fmt_s(x['median_s'])} | {vp} | {vf} | – | – |")
            else:
                lines.append(f"| {title} | {c} | {fmt_s(x['median_s'])} | {vp} | {vf} | "
                             f"{x['decided']}/{x['targets']} | {x['found']} |")
        lines += ["", "Positive percentages are faster. For relation finding, decided/found are "
                  "probes drawn and relations found.", "", "## Panel", "",
                  "| curve | a | n | ell | m | factor base points | targets (planted + random) |",
                  "|:--|--:|--:|--:|--:|--:|--:|"]
        for c in last["cells"]:
            lines.append(f"| {c['name']} | {c['a']} | {c['n']} | {c['ell']} | {c['m']} | "
                         f"{c['factor_base_points']} | {c['planted']} + {c['random']} |")
        if last.get("fp_cells"):
            fps = {x["cell"]: x["basis_fp"] for x in last["results"] if x["step"] == "prime_field_f4"}
            lines += ["", "Prime-field F4 cases (`examples/f4_fp_bench`, fixed seeds, 4 threads, unpinned):",
                      "", "| case | largest matrix | basis size | basis fingerprint |", "|:--|--:|--:|:--|"]
            for c in last["fp_cells"]:
                lines.append(f"| {c['name']} | {c['max_rows']} x {c['max_cols']} | {c['basis_len']} | "
                             f"`{fps.get(c['name'], '')[:16]}` |")
        Path(a.md).write_text("\n".join(lines) + "\n")
        print(a.md)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("record")
    r.add_argument("--binary", required=True)
    r.add_argument("--panel", default="docs/perf/ic-steps-panel.json")
    r.add_argument("--history", required=True, help="directory of run files")
    r.add_argument("--threads", type=int, default=1)
    r.add_argument("--taskset", default="", help="pin to these CPUs, e.g. 1")
    r.add_argument("--commit", default="")
    r.add_argument("--note", default="")
    r.add_argument("--fp-binary", default="",
                   help="examples/f4_fp_bench binary; times the panel's prime_field_f4 cases")
    d = sub.add_parser("render")
    d.add_argument("--history", required=True)
    d.add_argument("--png")
    d.add_argument("--md")
    a = ap.parse_args()
    return cmd_record(a) if a.cmd == "record" else cmd_render(a)


if __name__ == "__main__":
    sys.exit(main())
