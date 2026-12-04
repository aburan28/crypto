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
fig, (ax, bx) = plt.subplots(1, 2, figsize=(12.0, 4.6),
                             gridspec_kw={"width_ratios": [1.15, 1.0]})
style = {"explicit": ("#b2182b", "o", "-"), "implicit": ("#2166ac", "s", "--")}
for row in data["setup_slopes"]:
    color, marker, line = style[row["arm"]]
    slope = row["slope_log2_per_t"]
    label = f'{row["arm"]}, p = {row["p"]} (recorded slope {slope:.3f})'
    shade = {769: 0.45, 12289: 0.7, 65537: 1.0}[row["p"]]
    pts = sorted(zip(row["t"], row["log2_setup_fp_mults"]))  # order only
    ax.plot([a for a, _ in pts], [b for _, b in pts], marker=marker, linestyle=line,
            color=color, alpha=shade, label=label)
ax.set_xlabel("tower height t  (|V| = 2^t)")
ax.set_ylabel("log2 counted cold set-up field products")
ax.set_title("Cold set-up per attempt (panel S)", fontsize=10)
ax.grid(alpha=0.3)
ax.legend(fontsize=7, loc="upper left")
groups = [(k, v) for k, v in sorted(data.get("implicit_decoder_per_group", {}).items())
          if "-setup" not in k and "-fixed" not in k]
names = [k.replace("-scalar", "") for k, _ in groups]
mx = [v["rank_fp_mults_max"] for _, v in groups]
mean = [v["rank_fp_mults_mean"] for _, v in groups]
ys = range(len(groups))
bx.barh([y + 0.2 for y in ys], [max(v, 1) for v in mx], height=0.4, color="#2166ac",
        label="max over targets")
bx.barh([y - 0.2 for y in ys], [max(v, 1) for v in mean], height=0.4, color="#92c5de",
        label="mean over targets")
bx.set_yticks(list(ys))
bx.set_yticklabels(names, fontsize=7)
bx.set_xscale("log")
bx.set_xlabel("implicit decoder field products per attempt (0 drawn as 1)")
bx.set_title("Implicit rank decoding inside the attempt (panels P1-P4)", fontsize=10)
bx.grid(alpha=0.3, axis="x")
bx.legend(fontsize=7, loc="lower right")
fig.suptitle("pkm-semaev cold path: explicit V list vs implicit Kummer base", fontsize=11)
fig.text(0.01, 0.01, f"run {run_id}; one process per cell; set-up: m = 4 balanced projective; "
         "exact counts and means from the native checker's summary",
         fontsize=7)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(prefix + ".svg")
fig.savefig(prefix + ".png", dpi=150)
# Keep the PNG under the repository's 64 KiB data-file limit (tools/artifacts):
# a 64-colour palette of the same 150 dpi render.
from PIL import Image  # noqa: E402

Image.open(prefix + ".png").convert("RGB").quantize(
    colors=64, method=Image.Quantize.MEDIANCUT).save(prefix + ".png", optimize=True)
print(prefix + ".svg", prefix + ".png")
