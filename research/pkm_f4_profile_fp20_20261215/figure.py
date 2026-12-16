#!/usr/bin/env python3
"""Spec A figure: the m=3 fp20 ladder on both axes.

Panel A  terminating solving degree against tower height, with the syzygy
         first fall degree as the flat bound it is measured to be.
Panel B  Macaulay width at the terminating degree, log scale, dense F4
         against the sparse tower engine, with the dense t=5 cell marked as
         censored (it has no row: it could not allocate).

Only measured values are plotted. The dense t=5 cell is drawn as a censoring
annotation, never as a point. Writes SVG, PNG and PDF beside this file.

    python3 research/pkm_f4_profile_fp20_20261215/figure.py
"""

import json
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent

# dataviz reference palette, light mode, categorical slots 1 and 2.
# Validated: worst adjacent CVD dE 26.6 (protan), normal-vision 35.2; the
# orange carries a contrast WARN vs white, so both series are direct-labelled
# and TABLES.md is the table view.
BLUE, ORANGE = "#257de0", "#f47230"
INK, INK2 = "#191919", "#666666"
GRID = "#e4e4e4"


def rows():
    out = []
    for f in sorted(HERE.glob("*.jsonl")):
        for line in f.read_text().splitlines():
            line = line.strip()
            if not line:
                continue
            r = json.loads(line)
            if isinstance(r, dict) and r.get("m") is not None:
                out.append(r)
    return out


def by_engine(rs, engine, field):
    """field per t for one engine, max over draws (they agree)."""
    d = {}
    for r in rs:
        if r.get("engine") != engine or r.get(field) is None:
            continue
        t = r["t"]
        d[t] = max(d.get(t, 0), r[field])
    return sorted(d.items())


def style(ax):
    ax.set_facecolor("#ffffff")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=9, length=3, color=GRID)
    ax.grid(True, color=GRID, linewidth=0.8, axis="y")
    ax.set_axisbelow(True)


def main():
    rs = rows()
    dense = dict(by_engine(rs, "f4_fp", "solving_degree_max"))
    tower = dict(by_engine(rs, "f4_fp_tower", "solving_degree_max"))
    ffd = {
        r["t"]: r["ffd_syz_koszul"]
        for r in rs
        if str(r.get("engine", "")).startswith("dreg") and r.get("ffd_syz_koszul")
    }
    obs = dict(sorted({**dense, **tower}.items()))

    cols_d = by_engine(rs, "f4_fp", "max_cols")
    cols_t = by_engine(rs, "f4_fp_tower", "max_cols")

    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.3), dpi=200)
    fig.patch.set_facecolor("#ffffff")

    # ---- Panel A: degree against the bound ----
    ts = sorted(obs)
    a.plot(ts, [obs[t] for t in ts], color=BLUE, lw=2, marker="o", ms=8, zorder=3)
    fts = sorted(ffd)
    a.plot(fts, [ffd[t] for t in fts], color=ORANGE, lw=2, marker="s", ms=8, zorder=3)
    a.annotate(
        "observed terminating\nsolving degree  $D_{obs}$",
        xy=(ts[-1], obs[ts[-1]]),
        xytext=(-6, 14),
        textcoords="offset points",
        color=BLUE,
        fontsize=9.5,
        ha="right",
        fontweight="bold",
    )
    a.annotate(
        "syzygy first fall degree  $ffd^{K}$  (flat at 4) —\nshown for reference; NOT an upper bound on $D_{obs}$",
        xy=(fts[0], ffd[fts[0]]),
        xytext=(2, -20),
        textcoords="offset points",
        color=ORANGE,
        fontsize=9.5,
        fontweight="bold",
    )
    for t in ts:
        a.annotate(
            str(obs[t]),
            xy=(t, obs[t]),
            xytext=(0, 11) if t != ts[-1] else (11, -4),
            textcoords="offset points",
            ha="center" if t != ts[-1] else "left",
            color=INK,
            fontsize=9,
        )
    a.annotate(
        "gap widens: 1, 2, 2, 3\n(a gap here implies nothing on its own)",
        xy=(3.5, 5.0),
        color=INK2,
        fontsize=9,
        ha="center",
        style="italic",
    )
    a.set_ylim(3.2, 8.2)
    a.set_xticks(ts)
    a.set_xlabel("tower height  $t$   ($N = 3t$ unknowns)", color=INK, fontsize=10)
    a.set_ylabel("degree", color=INK, fontsize=10)
    a.set_title(
        "The solving degree grows with tower height (Kummer arm);\nthe first fall degree stays flat — it is not an upper bound",
        color=INK,
        fontsize=11,
        fontweight="bold",
        loc="left",
        pad=10,
    )
    style(a)

    # ---- Panel B: width at the terminating degree ----
    b.plot(
        [t for t, _ in cols_d],
        [c for _, c in cols_d],
        color=BLUE,
        lw=2,
        marker="o",
        ms=8,
        zorder=3,
    )
    b.plot(
        [t for t, _ in cols_t],
        [c for _, c in cols_t],
        color=ORANGE,
        lw=2,
        marker="s",
        ms=8,
        zorder=3,
    )
    b.annotate(
        "dense  f4_fp",
        xy=cols_d[1],
        xytext=(6, -22),
        textcoords="offset points",
        color=BLUE,
        fontsize=9.5,
        ha="left",
        fontweight="bold",
    )
    b.annotate(
        "sparse  f4_fp_tower",
        xy=cols_t[0],
        xytext=(8, -4),
        textcoords="offset points",
        color=ORANGE,
        fontsize=9.5,
        ha="left",
        va="top",
        fontweight="bold",
    )
    # The dense t=5 cell is CENSORED: it has no measured width. Draw it as the
    # series running off the top of the panel, never as a point at some y --
    # plotting a marker at a y value would assert a number we do not have.
    top = 1.05e5
    b.plot([4, 4.86], [12314, top * 0.93], color=BLUE, lw=2, ls=":", zorder=2)
    b.annotate(
        "",
        xy=(4.97, top),
        xytext=(4.86, top * 0.93),
        arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=2),
    )
    b.annotate(
        "dense F4 at $t=5$: no row —\ncould not allocate (>13.5 GB)",
        xy=(4.62, top * 0.85),
        color=BLUE,
        fontsize=9,
        ha="right",
        va="top",
    )
    b.set_ylim(200, 2.6e5)  # both bounds: on a log axis a lone `top=` resets the base
    b.set_yscale("log")
    b.set_xticks(sorted({t for t, _ in cols_d} | {t for t, _ in cols_t}))
    b.set_xlabel("tower height  $t$", color=INK, fontsize=10)
    b.set_ylabel("max columns at the terminating degree", color=INK, fontsize=10)
    b.set_title(
        "…and the width grows with it, so the two compound\n(≈ ×3.7 per level dense, ×7.1 sparse)",
        color=INK,
        fontsize=11,
        fontweight="bold",
        loc="left",
        pad=10,
    )
    style(b)
    b.grid(True, which="minor", color="#f2f2f2", linewidth=0.6, axis="y")

    fig.tight_layout(rect=(0, 0.075, 1, 1))
    fig.text(
        0.5,
        0.028,
        "PKM Kummer tower, $m = 3$, $p = 786433$ (fp20), seed 1347112276 — stage diagnostic of the solver axis; no pipeline cost, no claim against matched rho.\n"
        "Arm-specific: the symmetric arm records $D = 6$ at the same $(p, m, t)$ (PR #8313). $t = 5$ is two draws, both 7. [pcc:unverified]",
        color=INK2,
        fontsize=8.5,
        ha="center",
    )
    # SVG and PDF only. A .png over 64 KiB is a data file under
    # .artifacts/config.json and belongs in the object store, not Git
    # (tools/artifacts/artifacts.py), and this container has no `aws` to push
    # one. `--png PATH` renders it anywhere you like, outside the repository.
    for ext in ("svg", "pdf"):
        fig.savefig(HERE / f"spec-a-ladder.{ext}", facecolor="#ffffff")
    print("wrote spec-a-ladder.svg / .pdf to", HERE)
    if "--png" in sys.argv:
        dest = sys.argv[sys.argv.index("--png") + 1]
        fig.savefig(dest, facecolor="#ffffff")
        print("wrote", dest)
    print("panel A obs:", obs, "ffd:", ffd)
    print("panel B dense:", cols_d, "tower:", cols_t)


if __name__ == "__main__":
    main()
