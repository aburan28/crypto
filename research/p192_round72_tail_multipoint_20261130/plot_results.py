#!/usr/bin/env python3
"""Presentation only: plot native-recorded ratios and counts; no research logic."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).resolve().parent
run = root / "runs/local-20261130-a"
timing = json.loads((run / "timing.json").read_text())
audit = json.loads((run / "AUDIT.json").read_text())
labels = ["Explicit / direct", "Paired / direct", "Explicit / FLINT", "Paired / FLINT"]
colors = ["#496273", "#c97a35", "#347f86", "#745297"]
fig, (ax, cm) = plt.subplots(2, 1, figsize=(8.2, 6.5), gridspec_kw={"height_ratios": [2, 1]})
positions = np.arange(len(timing["workloads"]))
for arm in range(4):
    rows = [w["arms"][arm] for w in timing["workloads"]]
    values = [r["median_cpu_ns_per_query"] / 1e6 for r in rows]
    lower = [r["min_cpu_ns_per_query"] / 1e6 for r in rows]
    upper = [r["max_cpu_ns_per_query"] / 1e6 for r in rows]
    bars = ax.bar(positions + (arm - 1.5) * .19, values, .18, label=labels[arm], color=colors[arm],
                  yerr=[[v-lo for v,lo in zip(values,lower)], [hi-v for v,hi in zip(values,upper)]],
                  capsize=2, error_kw={"elinewidth": .8})
    for bar, row in zip(bars, rows):
        if not row["comparison_aa_pass"]:
            bar.set_hatch("///")
            bar.set_edgecolor("#9d2c23")
ax.set_xticks(positions, ["F211 sqrt", "F211 cubic", "P192 prefix 28"])
ax.set_ylabel("CPU ms per query")
ax.set_title("Instrumented costs · medians and observed ranges", fontsize=11)
fig.legend(*ax.get_legend_handles_labels(), ncol=2, fontsize=10, loc="upper center", bbox_to_anchor=(.5,.96))
ax.margins(y=.12)
ax.spines[["top", "right"]].set_visible(False)
counts = [audit["summaries"][f"small-{a}"]["cm_complete_same_cost_ledgers"] for a in range(4)]
bars = cm.bar(labels, counts, color=colors)
for bar, count in zip(bars, counts):
    cm.text(bar.get_x() + bar.get_width() / 2, count + 4, str(count), ha="center", fontsize=9)
cm.set_ylim(0, 440)
cm.set_ylabel("Matching solver ledgers")
cm.set_title("F211 complete CM transport · 398 cases per arm", fontsize=11)
cm.spines[["top", "right"]].set_visible(False)
fig.text(.5, .015,
         "local-20261130-a · 9 rounds × 2 replicas. Whiskers are observed ranges, not confidence intervals.\n"
         "Hatched P192 comparisons fail A/A admission. Times are normalized two-target batch costs.\n"
         "CM bars show exact ledger matches; they do not measure a timing gain.",
         ha="center", fontsize=9)
fig.suptitle("Round72 query costs and CM controls", fontsize=14, y=.995)
fig.tight_layout(rect=(0, .105, 1, .86))
fig.savefig(root / "query-costs.svg")
fig.savefig(root / "query-costs.png", dpi=150)
