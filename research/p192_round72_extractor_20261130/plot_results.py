#!/usr/bin/env python3
"""Presentation only: plot counters already summed by the native runner."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
arms = json.loads((ROOT / "runs/local-20261130-a/small.json").read_text())["summary"]["arms"]
fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.7))
for ax, metric, title in zip(axes,
        ["group_add_calls", "extension_mul_outside_group"],
        ["Group-addition calls", "Field multiplications outside group calls"]):
    plain = [arms[f"F211_{layout}"]["operation_totals"][metric] for layout in ("sqrt", "cubic")]
    cm = [arms[f"F211_{layout}_cm_complete"]["operation_totals"][metric] for layout in ("sqrt", "cubic")]
    ax.bar([-.18, .82], plain, .36, label="Original inputs", color="#27658c")
    ax.bar([.18, 1.18], cm, .36, label="CM complete transport", color="#e4a33f")
    ax.set_xticks([0, 1], ["sqrt layout (b=7)", "cubic layout (b=35)"])
    ax.set_title(title, fontsize=10)
    ax.set_ylabel("Exact calls summed over 199 targets")
    ax.ticklabel_format(axis="y", style="plain")
    for x, value in zip([0, 1], plain):
        ax.annotate(f"{value:,} each", (x, value), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=9)
    ax.margins(y=.19)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=.15)
axes[0].legend(loc="upper left", fontsize=8)
fig.suptitle("CM transport preserves this extractor's work on F211", fontsize=14)
fig.text(.5, .06, "All 199 scalars per layout; exact counts, no sampling uncertainty. Solver counts shown; transport charged separately.", ha="center", fontsize=8)
fig.text(.5, .025, "Run local-20261130-a · Native small.json summary · No timing comparison or P192 endomorphism claim", ha="center", fontsize=8)
fig.tight_layout(rect=[0, .10, 1, .93])
fig.savefig(ROOT / "cm-costs.svg")
fig.savefig(ROOT / "cm-costs.png", dpi=150)
