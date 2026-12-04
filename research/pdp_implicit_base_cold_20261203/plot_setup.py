#!/usr/bin/env python3
"""Plot recorded set-up counts from the native checker's summary.json.

Layout only: every plotted value is read from summary.json, which the native
checker (check.rs) wrote from the harness records. No value is computed here.
Usage: plot_setup.py SUMMARY_JSON OUT_PREFIX RUN_ID
"""
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

summary, prefix, run_id = sys.argv[1], sys.argv[2], sys.argv[3]
data = json.load(open(summary))
fig, ax = plt.subplots(figsize=(7.2, 4.4))
style = {"explicit": ("#b2182b", "o", "-"), "implicit": ("#2166ac", "s", "--")}
for row in data["setup_slopes"]:
    color, marker, line = style[row["arm"]]
    slope = row["slope_log2_per_t"]
    label = f'{row["arm"]}, p = {row["p"]} (recorded slope {slope:.3f})'
    shade = {769: 0.45, 12289: 0.7, 65537: 1.0}[row["p"]]
    ax.plot(row["t"], row["log2_setup_fp_mults"], marker=marker, linestyle=line,
            color=color, alpha=shade, label=label)
ax.set_xlabel("tower height t  (|V| = 2^t)")
ax.set_ylabel("log2 counted cold set-up field products")
ax.set_title("Cold pkm-semaev set-up per attempt: explicit list vs implicit Kummer base")
ax.grid(alpha=0.3)
ax.legend(fontsize=7, loc="upper left")
fig.text(0.01, 0.01, f"run {run_id}; one process per cell; m = 4 balanced projective; "
         "exact counts from summary.json", fontsize=7)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(prefix + ".svg")
fig.savefig(prefix + ".png", dpi=150)
print(prefix + ".svg", prefix + ".png")
