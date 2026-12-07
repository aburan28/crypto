#!/usr/bin/env python3
"""Layout only: draw the PDP-gate 2 ladders from the native checker's
summary.json (no value is computed here; sorting and axis choice only).

    plot_ladder.py <run dir>/summary.json <out prefix>
"""
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

summary = json.load(open(sys.argv[1]))
prefix = sys.argv[2]

STYLE = {
    (2, "G"): ("#1f77b4", "o"),
    (3, "G"): ("#2ca02c", "s"),
    (4, "G"): ("#d62728", "^"),
    (3, "C"): ("#9467bd", "v"),
    (4, "C"): ("#8c564b", "D"),
    (2, "C"): ("#7f7f7f", "x"),
    (3, "I"): ("#bcbd22", "+"),
    (4, "I"): ("#17becf", "*"),
}

fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
for lad in summary["ladders"]:
    m, ch, p = lad["m"], lad["chart"], lad["p"]
    col, mk = STYLE.get((m, ch), ("black", "."))
    ls = "-" if p == 12289 else "--"
    label = f"m={m} {ch} p={p}"
    ts = lad["completed_t"]
    axes[0].plot(ts, lad["D_by_completed_t"], ls, color=col, marker=mk, label=label)
    axes[1].plot(ts, lad["log2_max_muladds_by_completed_t"], ls, color=col, marker=mk, label=label)
    fnc = lad.get("first_not_complete")
    if fnc:
        # The first t that did not complete: a cross at the top of the axis
        # in the D panel, never a value.
        axes[0].plot([fnc["t"]], [max(lad["D_by_completed_t"] or [0]) + 0.5], "x", color=col, ms=9)
axes[0].set_xlabel("tower height t  (|V| = 2^t)")
axes[0].set_ylabel("solving degree D (max over targets, complete runs)")
axes[0].set_title("D(t) per ladder; x = first t not completed")
axes[1].set_xlabel("tower height t")
axes[1].set_ylabel("log2 F4 multiply-adds (max over targets)")
axes[1].set_title("counted work per complete chart solve")
from matplotlib.ticker import MaxNLocator  # noqa: E402

for ax in axes:
    ax.grid(alpha=0.3)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
axes[0].yaxis.set_major_locator(MaxNLocator(integer=True))
axes[1].legend(fontsize=7, ncol=2, loc="upper left")
fig.suptitle(f"PDP-gate 2 phase 1, {sys.argv[1].split('/')[-2]} (exact counts, deterministic)", fontsize=10)
fig.tight_layout()
fig.savefig(prefix + ".svg")
fig.savefig(prefix + ".png", dpi=150)

from PIL import Image  # noqa: E402

Image.open(prefix + ".png").convert("RGB").quantize(colors=64, method=Image.Quantize.MEDIANCUT).save(
    prefix + ".png", optimize=True
)
