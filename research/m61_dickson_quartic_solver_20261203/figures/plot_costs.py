#!/usr/bin/env python3
"""Render recorded quartic-panel values; this script does no curve arithmetic.

Input: ../evidence/analysis.tsv, frozen by analyze_receipts.py.
Output: three SVG/PNG figure pairs in this directory. PNGs use 150 dpi.
"""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "evidence" / "analysis.tsv"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--svg-only", action="store_true", help="regenerate SVGs without touching PNGs")
args = parser.parse_args()
with DATA.open(newline="", encoding="utf-8") as stream:
    rows = list(csv.DictReader(stream, delimiter="\t"))
assert len(rows) == 13
assert {r["id"] for r in rows} == {
    "p367_b4_pos", "p367_b4_miss", "p8191_b4_miss",
    "p8191_b8_pos", "p8191_b8_miss", "p8191_b8_legacy",
    "p8191_b16_pos", "p8191_b16_miss", "p131071_b4_miss",
    "p131071_b8_pos", "p131071_b8_miss", "p131071_b16_pos",
    "p131071_b16_miss",
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "svg.hashsalt": "m61-dickson-quartic-20261204",
})
COLORS = {367: "#7868a8", 8191: "#167e94", 131071: "#c56a29"}
MARKERS = {"pos": "o", "miss": "x", "legacy": "s"}


def save(fig, stem):
    svg = HERE / f"{stem}.svg"
    fig.savefig(svg, bbox_inches="tight", metadata={"Date": None})
    # Matplotlib emits cosmetic trailing spaces in SVG paths. Normalize the
    # vector source so Git's whitespace gate accepts this generated artifact.
    lines = svg.read_text(encoding="utf-8").splitlines()
    svg.write_text(
        "\n".join(line.rstrip(" \t") for line in lines) + "\n",
        encoding="utf-8",
    )
    if not args.svg_only:
        fig.savefig(HERE / f"{stem}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


fig, axes = plt.subplots(1, 2, figsize=(10.6, 3.65), layout="constrained")
for row in rows:
    p, b = int(row["p"]), int(row["B"])
    kind = row["id"].split("_")[-1]
    if row["native_verdict"] == "inconsistent" and not row["native_f4_partial_row_reduction_muls"]:
        continue  # two recorded geometric refusals have no symbolic/F4 phase
    style = dict(color=COLORS[p], marker=MARKERS[kind], s=48, linewidths=1.4)
    axes[0].scatter(b, int(row["native_symbolic_muls"]), **style)
    axes[1].scatter(b, int(row["native_f4_partial_row_reduction_muls"]), **style)
for ax, ylabel in zip(axes, ["Recorded symbolic Fp multiplications", "Charged F4 row multiplication equivalents"]):
    ax.set(xlabel="Dickson degree B", ylabel=ylabel, yscale="log")
    ax.set_xticks([4, 8, 16], labels=["4", "8", "16"])
    ax.grid(alpha=.25, which="both")
axes[0].set_title("Expanded quartic construction")
axes[1].set_title("F4 row-span counter (partial ledger)")
from matplotlib.lines import Line2D
legend = [Line2D([0], [0], color=c, marker="o", linestyle="", label=f"p={p}") for p, c in COLORS.items()]
legend += [Line2D([0], [0], color="black", marker=m, linestyle="", label=k) for k, m in MARKERS.items()]
fig.legend(handles=legend, loc="lower center", ncol=6, bbox_to_anchor=(.5, -.05), frameon=False)
fig.suptitle("Native coordinate panel: 11 solved/inconsistent cells; one query per marker")
fig.text(.5, -.10, "p8191 B8 legacy and planted controls overlap closely; 2 geometric B4 refusals have no F4 input. No intervals from single queries.", ha="center", fontsize=7)
save(fig, "native-costs")

fig, ax = plt.subplots(figsize=(8.6, 3.65), layout="constrained")
for p, color in COLORS.items():
    group = [r for r in rows if int(r["p"]) == p]
    ax.scatter([int(r["B"]) for r in group], [int(r["baseline_hash_probes"]) for r in group],
               label=f"p={p}", color=color, s=58)
ax.set(xlabel="Dickson degree B", ylabel="Recorded signed-pair table entries = query probes", xticks=[4, 8, 16])
ax.grid(alpha=.25)
ax.legend(frameon=False)
ax.set_title("Exact 2+2 comparator: 13 target queries across 7 bases")
fig.text(.5, -.06, "Repeated targets on a base overplot; 0 means <4 rational columns. Single deterministic runs, no uncertainty interval.", ha="center", fontsize=8)
save(fig, "baseline-probes")

selected = [r for r in rows if int(r["p"]) in (8191, 131071) and int(r["B"]) in (8, 16)]
fig, ax = plt.subplots(figsize=(11.1, 4.1), layout="constrained")
xs = list(range(len(selected)))
native = [int(r["native_symbolic_muls"]) for r in selected]
baseline = [int(r["baseline_phases_table_field_muls"]) + int(r["baseline_phases_query_field_muls"]) for r in selected]
ax.bar([x-.2 for x in xs], native, width=.38, color="#167e94", label="Native symbolic construction only")
ax.bar([x+.2 for x in xs], baseline, width=.38, color="#c56a29", label="2+2 table + query")
labels = [f"{r['p']} / {r['B']} / {r['id'].split('_')[-1]}" for r in selected]
ax.set(yscale="log", ylabel="Recorded Fp multiplications (log scale)", xticks=xs, xticklabels=labels)
ax.tick_params(axis="x", labelrotation=35)
ax.grid(alpha=.2, axis="y")
ax.legend(frameon=False)
ax.set_title("Same-target phase ledger, 9 B8/B16 controls")
fig.text(.5, -.08, "Native bar excludes F4 arithmetic and recovery. Baseline includes reusable table build once plus one query. No matched-rho or full-attack ratio.", ha="center", fontsize=8)
save(fig, "phase-multiplications")
