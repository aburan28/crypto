#!/usr/bin/env python3
"""The m=3 fp20 Kummer ladder extended to t=6 and t=7, sparse engine.

Panel A  terminating solving degree against tower height, over the merged
         t=2..5 cells and this study's t=6..7 cells, with the syzygy first
         fall degree drawn as the flat line it is measured to be and
         explicitly NOT as a bound (it is not one), the pre-registered fit
         D = 4 + ceil(t/2) as a dashed guide, and the Dec-14 symmetric arm's
         t=5 cell marked to keep the ladder's arm-specificity on the face of
         the figure.
Panel B  Macaulay width at the terminating degree, log scale: dense f4_fp
         against the sparse f4_fp_tower, with every censored cell drawn as a
         censoring annotation and never as a point.

Only measured values are plotted. A cell with no row is a censoring mark.
Writes SVG and PDF beside this file; `--png PATH` renders a PNG anywhere you
like, outside the repository (a .png over 64 KiB is a data file under
.artifacts/config.json and belongs in the object store, not Git).

    python3 research/pkm_tower_t6t7_fp20_20261216/figure.py
"""

import json
import math
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
PRIOR = HERE.parent / "pkm_f4_profile_fp20_20261215"

# dataviz reference palette, light mode, categorical slots 1 and 2, as in the
# predecessor figure so the two read as one system. Worst adjacent CVD dE 26.6
# (protan). The orange carries a contrast WARN against white, so both series
# are direct-labelled and TABLES.md is the table view.
BLUE, ORANGE = "#257de0", "#f47230"
INK, INK2 = "#191919", "#666666"
GRID = "#e4e4e4"

# (engine, t, colour, note) for each cell that was attempted and left no row.
# Populated from the runs themselves, not from expectation.
CENSORED = [
    ("f4_fp", 5, ORANGE, "cannot allocate\nin 13.5 GB"),
]


def rows(*dirs):
    """Every measured row in these directories, tagged with its source dir."""
    out = []
    for d in dirs:
        for f in sorted(pathlib.Path(d).glob("*.jsonl")):
            for line in f.read_text().splitlines():
                line = line.strip()
                if not line:
                    continue
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                if isinstance(r, dict) and r.get("m") is not None:
                    r["_dir"] = pathlib.Path(d).name
                    out.append(r)
    return out


def series(rs, engine, field):
    """field per t for one engine, max over draws."""
    d = {}
    for r in rs:
        if r.get("engine") != engine or r.get(field) is None:
            continue
        d[r["t"]] = max(d.get(r["t"], 0), r[field])
    return sorted(d.items())


def style(ax):
    ax.set_facecolor("#ffffff")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=9, length=0)
    ax.grid(True, color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)


def main():
    rs = rows(PRIOR, HERE)
    deg = series(rs, "f4_fp_tower", "solving_degree_max") or []
    deg_f4 = series(rs, "f4_fp", "solving_degree_max") or []
    # One ladder: the dense and sparse engines agree where both ran, so the
    # observed degree is keyed by t across engines.
    obs = {}
    for t, v in deg_f4 + deg:
        obs[t] = max(obs.get(t, 0), v)
    obs = sorted(obs.items())

    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 4.5))
    fig.patch.set_facecolor("#ffffff")

    # ---- Panel A: degree ladder ------------------------------------------
    style(a)
    ts = [t for t, _ in obs]
    tmax = max(ts + [7])
    grid_t = list(range(2, tmax + 1))
    a.plot([t for t, _ in obs], [v for _, v in obs], "o-", color=BLUE, lw=2,
           ms=7, zorder=4, clip_on=False)
    for t, v in obs:
        a.annotate(str(v), (t, v), textcoords="offset points",
                   xytext=(0, 10), ha="center", fontsize=9, color=BLUE,
                   fontweight="bold")
    a.plot(grid_t, [4 + math.ceil(t / 2) for t in grid_t], "--", color=INK2,
           lw=1.2, zorder=2)
    a.annotate("pre-registered fit  D = 4 + ceil(t/2)",
               (grid_t[-1], 4 + math.ceil(grid_t[-1] / 2)),
               textcoords="offset points", xytext=(-8, 11), ha="right",
               fontsize=8.5, color=INK2, style="italic")
    ffd = series(rs, "dreg_top_hilbert", "ffd_syz_koszul")
    if ffd:
        a.plot([t for t, _ in ffd], [v for _, v in ffd], "s-", color=ORANGE,
               lw=1.8, ms=6, zorder=3, clip_on=False)
        a.annotate("syzygy first fall degree\n(flat — and NOT a bound\non the"
                   " terminating degree)",
                   (ffd[0][0], ffd[0][1]), textcoords="offset points",
                   xytext=(6, -34), fontsize=8.5, color=ORANGE)
    # Arm-specificity: the Dec-14 symmetric arm at the same p, m, t=5, N=15.
    a.plot([5], [6], marker="D", color=INK2, ms=7, ls="none", zorder=5,
           clip_on=False)
    a.annotate("symmetric arm, same p/m/t: 6\n(different system — the ladder"
               " is arm-specific)",
               (5, 6), textcoords="offset points", xytext=(8, -30),
               fontsize=8.5, color=INK2)
    a.set_xlabel("tower height  t", fontsize=9.5, color=INK)
    a.set_ylabel("degree", fontsize=9.5, color=INK)
    a.set_title("A  terminating solving degree, Kummer arm",
                fontsize=10.5, color=INK, loc="left", fontweight="bold")
    a.set_xticks(grid_t)
    a.set_ylim(3, max([v for _, v in obs] + [8]) + 1.4)

    # ---- Panel B: Macaulay width -----------------------------------------
    style(b)
    for eng, col, lab in (("f4_fp", ORANGE, "dense f4_fp"),
                          ("f4_fp_tower", BLUE, "sparse f4_fp_tower")):
        s = series(rs, eng, "max_cols")
        if not s:
            continue
        b.plot([t for t, _ in s], [v for _, v in s], "o-", color=col, lw=2,
               ms=6, zorder=4, clip_on=False)
        off, ha = ((-8, -20), "right") if eng == "f4_fp" else ((8, 2), "left")
        b.annotate(lab, (s[-1][0], s[-1][1]), textcoords="offset points",
                   xytext=off, ha=ha, fontsize=9, color=col,
                   fontweight="bold")
    # Cells that were attempted and produced no row. Each is annotated at the
    # last measured point of its series and continues off-panel: a censored
    # cell is a bound, never a plotted value.
    for eng, ct, col, note in CENSORED:
        s = series(rs, eng, "max_cols")
        if not s or any(t == ct for t, _ in s):
            continue  # it is measured after all; nothing to censor
        lt, lv = s[-1]
        b.annotate("", xy=(ct, lv * 1.9), xytext=(lt, lv),
                   arrowprops=dict(arrowstyle="-|>", color=col, lw=1.6,
                                   ls=(0, (3, 2)), shrinkA=5, shrinkB=0))
        b.annotate(note, (ct, lv * 1.9), textcoords="offset points",
                   xytext=(2, -26), ha="left", fontsize=8.5, color=col,
                   style="italic")

    b.set_yscale("log")
    b.set_xlabel("tower height  t", fontsize=9.5, color=INK)
    b.set_ylabel("columns at the terminating degree", fontsize=9.5, color=INK)
    b.set_title("B  Macaulay width (measured cells only)",
                fontsize=10.5, color=INK, loc="left", fontweight="bold")
    b.set_xticks(grid_t)

    fig.text(0.008, 0.015,
             "p = 786433 = 3·2^18+1, m = 3, seed 1347112276, --verify "
             "passing on every invocation. Every value [pcc:unverified]. A "
             "cell with no row could not allocate and is annotated, never "
             "plotted. Stage diagnostic of the solver axis only: no pipeline "
             "cost and no comparison against matched Pollard rho.",
             fontsize=7.6, color=INK2, wrap=True)
    fig.tight_layout(rect=(0, 0.075, 1, 1))

    for ext in ("svg", "pdf"):
        fig.savefig(HERE / f"ladder.{ext}", facecolor="#ffffff")
    print("wrote ladder.svg / .pdf to", HERE,
          "| measured heights:", [t for t, _ in obs])
    if "--png" in sys.argv:
        dest = sys.argv[sys.argv.index("--png") + 1]
        fig.savefig(dest, facecolor="#ffffff")
        print("wrote", dest)


if __name__ == "__main__":
    main()
