#!/usr/bin/env python3
"""Planted draws at t = 2, 3, 4 put a checked solve under every rung.

Panel A  terminating solving degree against tower height, with each cell
         marked by the KIND of draw: a planted solution (consistent by
         construction, and planted_ok is a real check), a random target that
         turned out solvable, or a refutation (no solution, certified by
         basis {1}). The ladder is the same whichever kind of draw is taken,
         now at every height that terminates.
Panel B  how much the confirmation sweep widens the matrix:
         max_cols / max_cols_to_solution per height, per engine. On a
         solvable draw F4 keeps going after the basis is complete, reducing
         the remaining pairs to zero. The dense engine never widens the
         matrix doing so (ratio 1.00); the sparse tower engine does, by up to
         1.62x at t = 6. The extra degree seen at t = 5 and t = 6 is likewise
         a sparse-engine behaviour: the dense cells confirm without ever
         processing above D.

Only measured values are plotted. A stopped run is drawn hollow, with an
upward arrow and a ">=" label, and never as a measurement.
Writes SVG and PDF beside this file; `--png PATH` renders a PNG anywhere you
like, outside the repository (a .png over 64 KiB is a data file under
.artifacts/config.json and belongs in the object store, not Git).

    python3 research/pkm_tower_t234_planted_20261217/figure.py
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
PRIOR2 = HERE.parent / "pkm_tower_t6t7_fp20_20261216"
PRIOR3 = HERE.parent / "pkm_tower_t6_memory_20261216"
PRIOR4 = HERE.parent / "pkm_tower_t6_consistent_20261216"

# dataviz reference palette, light mode, categorical slots 1 and 2, as in the
# predecessor figures so the series read as one system. Worst adjacent CVD dE
# 26.6 (protan). The orange carries a contrast WARN against white, so every
# series is direct-labelled and TABLES.md is the table view.
BLUE, ORANGE = "#257de0", "#f47230"
INK, INK2 = "#191919", "#666666"
GRID = "#e4e4e4"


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
                if not isinstance(r, dict) or r.get("m") is None:
                    continue
                if r.get("control") == "ladder":
                    continue  # m=2 ladder controls, a different system
                r["_dir"] = pathlib.Path(d).name
                out.append(r)
    return out


def solver_rows(rs):
    """Only the F4 cells: the dreg arm reports no terminating degree."""
    return [r for r in rs if r.get("solving_degree_max") is not None]


def kind(r):
    """How this draw is classified, from how it was SET UP and how it ended.

    'unresolved'  the run was stopped, so it certified nothing either way and
                  its degree is only a lower bound. Never classified by
                  satisfiability: a stopped run reads inconsistent: false
                  simply because F4 had not refuted it yet.
    'refutation'  terminated with basis {1}: the draw has no solution and F4
                  certified that.
    'planted'     set up with a known solution (--planted), so the instance is
                  consistent by construction AND planted_ok is a real check.
    'consistent'  a random target that turned out to be decomposable, so the
                  system happens to have solutions. Nothing verifies the basis
                  on these: planted_ok is None.
    """
    if r.get("timed_out"):
        return "unresolved"
    if r.get("inconsistent"):
        return "refutation"
    return "planted" if r.get("target") == "planted" else "consistent"


def by_t(rs, field, want_kind=None, censored=None):
    """[(t, value, censored)] per height, max over draws of one kind.

    censored=True/False filters to stopped / terminated runs; None keeps both
    and reports a height as censored only when every draw of it was stopped.
    """
    d, cen = {}, {}
    for r in rs:
        if r.get(field) is None:
            continue
        if want_kind is not None and kind(r) != want_kind:
            continue
        c = bool(r.get("timed_out"))
        if censored is not None and c != censored:
            continue
        t = r["t"]
        d[t] = max(d.get(t, 0), r[field])
        cen[t] = cen.get(t, True) and c
    return [(t, d[t], cen[t]) for t in sorted(d)]


def style(ax):
    ax.set_facecolor("#ffffff")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=9, length=0)
    ax.grid(True, color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)


def scatter(ax, pts, colour, marker, ms=7, z=5):
    """Filled for a terminating cell, hollow for a stopped one."""
    live = [(t, v) for t, v, c in pts if not c]
    stop = [(t, v) for t, v, c in pts if c]
    if live:
        ax.plot([t for t, _ in live], [v for _, v in live], marker,
                color=colour, ms=ms, ls="none", zorder=z, clip_on=False)
    if stop:
        ax.plot([t for t, _ in stop], [v for _, v in stop], marker,
                mfc="#ffffff", mec=colour, mew=2, ms=ms, ls="none", zorder=z,
                clip_on=False)
    return live, stop


def main():
    rs = solver_rows(rows(PRIOR, PRIOR2, PRIOR3, PRIOR4, HERE))
    ref = by_t(rs, "solving_degree_max", "refutation")
    con = by_t(rs, "solving_degree_max", "consistent")
    pla = by_t(rs, "solving_degree_max", "planted")
    unr = by_t(rs, "solving_degree_max", "unresolved")
    # A height is settled if any draw of it terminated; an unresolved cell at
    # such a height adds nothing and is dropped, so only t = 7 keeps its bound.
    settled = {t for t, _, _ in ref + con + pla}
    unr = [(t, v, c) for t, v, c in unr if t not in settled]
    allpts = ref + con + pla + unr
    grid_t = list(range(2, max([t for t, _, _ in allpts] + [7]) + 1))

    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 4.6))
    fig.patch.set_facecolor("#ffffff")

    # ---- Panel A: the ladder, by kind of draw ----------------------------
    style(a)
    a.plot([t for t, _, _ in ref], [v for _, v, _ in ref], "-", color=ORANGE,
           lw=2, zorder=3, clip_on=False)
    # The planted star goes behind the refutation square: where the two kinds
    # agree they carry the SAME value, so the larger star shows around the
    # square rather than hiding it.
    scatter(a, pla, BLUE, "*", ms=20, z=4)
    scatter(a, con, BLUE, "o", ms=9, z=4)
    scatter(a, ref, ORANGE, "s", ms=7, z=5)
    scatter(a, unr, INK2, "o", ms=7, z=5)
    for t, v, c in ref:
        a.annotate(str(v), (t, v), textcoords="offset points",
                   xytext=(0, -17), ha="center", fontsize=9, color=ORANGE,
                   fontweight="bold")
    for t, v, c in unr:
        a.annotate("\u2265" + str(v), (t, v), textcoords="offset points",
                   xytext=(13, 2), ha="left", fontsize=9, color=INK2,
                   fontweight="bold")
        a.annotate("", xy=(t, v + 0.72), xytext=(t, v + 0.14),
                   arrowprops=dict(arrowstyle="-|>", color=INK2, lw=1.5))
    for t, v, c in con + pla:
        a.annotate(str(v), (t, v), textcoords="offset points",
                   xytext=(0, 14), ha="center", fontsize=9, color=BLUE,
                   fontweight="bold")
    # One legend block in the empty lower-right corner, rather than four
    # annotations that collide with the series and with each other.
    leg = [
        ("\u25a0", ORANGE, "refutation draw: terminates with basis {1},"),
        ("",        ORANGE, "    so that draw has no solution"),
        ("\u25cf", BLUE,   "random target that turned out solvable;"),
        ("",        BLUE,   "    nothing verifies the basis"),
        ("\u2605", BLUE,   "planted solution, planted_ok: true \u2014"),
        ("",        BLUE,   "    consistent by construction, verified"),
        ("\u25cb", INK2,   "stopped at --max-nnz: a bound, \u2265, not a"),
        ("",        INK2,   "    measurement"),
    ]
    for i, (glyph, col, txt) in enumerate(leg):
        y = 0.30 - i * 0.042
        a.text(0.455, y, glyph, transform=a.transAxes, fontsize=10,
               color=col, va="center", ha="center")
        a.text(0.495, y, txt, transform=a.transAxes, fontsize=8.1,
               color=col, va="center", ha="left")

    a.plot(grid_t, [4 + math.ceil(t / 2) for t in grid_t], "--", color=INK2,
           lw=1.2, zorder=2)
    a.annotate("pre-registered fit  D = 4 + ceil(t/2)",
               (grid_t[-1], 4 + math.ceil(grid_t[-1] / 2)),
               textcoords="offset points", xytext=(-6, 9), ha="right",
               fontsize=8.5, color=INK2, style="italic")
    a.set_xlabel("tower height  t", fontsize=9.5, color=INK)
    a.set_ylabel("terminating solving degree  D", fontsize=9.5, color=INK)
    a.set_title("A  the ladder does not depend on the kind of draw",
                fontsize=10.5, color=INK, loc="left", fontweight="bold")
    a.set_xticks(grid_t)
    a.set_ylim(3.4, max([v for _, v, _ in allpts] + [8]) + 1.3)
    a.set_xlim(grid_t[0] - 0.45, grid_t[-1] + 0.45)

    # ---- Panel B: how much the confirmation sweep widens the matrix ----
    style(b)
    solvable = [r for r in rs if kind(r) in ("consistent", "planted")
                and not r.get("timed_out")]
    b.axhline(1.0, color=GRID, lw=1.4, zorder=1)
    b.annotate("1.00 \u2014 confirmation never widens the matrix",
               (grid_t[0], 1.0), textcoords="offset points", xytext=(4, 6),
               ha="left", fontsize=8.2, color=INK2, style="italic")
    for eng, col, mk, lab in (("f4_fp", ORANGE, "s", "dense  f4_fp"),
                              ("f4_fp_tower", BLUE, "o",
                               "sparse  f4_fp_tower")):
        pts = sorted(((r["t"], r["max_cols"] / r["max_cols_to_solution"], r)
                      for r in solvable if r.get("engine") == eng
                      and r.get("max_cols_to_solution")),
                     key=lambda x: x[0])
        if not pts:
            continue
        b.plot([t for t, _, _ in pts], [v for _, v, _ in pts], "-",
               color=col, lw=2, zorder=3, clip_on=False)
        # A star where the draw is planted and checked, a circle where it is
        # a random target that merely turned out solvable.
        for t, v, r in pts:
            m = "*" if kind(r) == "planted" else mk
            b.plot([t], [v], m, color=col,
                   ms=17 if m == "*" else 7, ls="none", zorder=5,
                   clip_on=False)
            b.annotate(f"{v:.2f}", (t, v), textcoords="offset points",
                       xytext=(0, 13 if col == BLUE else -18), ha="center",
                       fontsize=8.4, color=col, fontweight="bold")
        anchor = max(pts, key=lambda x: x[1]) if col == BLUE else pts[-1]
        b.annotate(lab, (anchor[0], anchor[1]), textcoords="offset points",
                   xytext=(14, 2) if col == BLUE else (14, -4), ha="left",
                   fontsize=8.8, color=col, fontweight="bold")
    b.set_xlabel("tower height  t", fontsize=9.5, color=INK)
    b.set_ylabel("max_cols / max_cols_to_solution", fontsize=9.5, color=INK)
    b.set_title("B  how much the confirmation sweep widens the matrix",
                fontsize=10.5, color=INK, loc="left", fontweight="bold")
    b.set_xticks(grid_t)
    b.set_xlim(grid_t[0] - 0.45, grid_t[-1] + 0.45)
    b.set_ylim(0.88, 2.0)
    b.text(0.035, 0.975,
           "\u2605 planted and checked   \u25cf/\u25a0 random target that "
           "turned out solvable\nThe dense cells confirm too \u2014 4 to 5 "
           "steps \u2014 but never process above D,\nso the extra degree at "
           "t = 5 and 6 is the sparse engine's, not the draw's.",
           transform=b.transAxes, fontsize=8.2, color=INK2, va="top",
           ha="left")

    fig.text(0.008, 0.013,
             "p = 786433 = 3\u00b72^18+1, m = 3, seed 1347112276, sparse "
             "f4_fp_tower unless marked. Every value [pcc:unverified].  "
             "FILLED marker: the run terminated (timed_out: false), so the "
             "value is measured. HOLLOW marker, upward arrow, \u2265 label: "
             "the run was STOPPED at the --max-nnz guard, so the value is a "
             "LOWER BOUND, not a measurement.  D is the highest degree at "
             "which a step produced a new basis element "
             "(f4_fp_tower_radix.rs:1878).  The planted cells at t = 2, 3, 4 and "
             "t = 6 carry planted_ok: true, so their bases were checked against a "
             "known solution; the solvable t = 5 cell is a random target that "
             "turned out decomposable and was never checked.  Both kinds of draw "
             "give the same D at every height that terminates.  "
             "Stage diagnostic of the solver axis: no pipeline cost, "
             "no comparison against matched Pollard rho.",
             fontsize=7.6, color=INK2, wrap=True)
    fig.subplots_adjust(left=0.065, right=0.975, top=0.92,
                        bottom=0.22, wspace=0.28)

    for ext in ("svg", "pdf"):
        fig.savefig(HERE / f"ladder.{ext}", facecolor="#ffffff")
    widen = sorted(((r.get("engine"), r["t"],
                     round(r["max_cols"] / r["max_cols_to_solution"], 3))
                     for r in solvable if r.get("max_cols_to_solution")),
                    key=lambda x: (x[0], x[1]))
    out = ["wrote ladder.svg / .pdf to %s" % HERE,
           "refutation:  %s" % [(t, v) for t, v, _ in ref],
           "consistent:  %s" % [(t, v) for t, v, _ in con],
           "planted:     %s" % [(t, v) for t, v, _ in pla],
           "unresolved:  %s" % [(t, v) for t, v, _ in unr],
           "widening (engine, t, max_cols/c2sol): %s" % widen]
    print("\n".join(out))
    if "--png" in sys.argv:
        p = sys.argv[sys.argv.index("--png") + 1]
        fig.savefig(p, dpi=170, facecolor="#ffffff")
        print("wrote PNG to", p)


if __name__ == "__main__":
    main()
