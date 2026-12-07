#!/usr/bin/env python3
"""Layout only: draw the PDP-gate 2 phase-2 figure from the native checker's
summary.json (D_quot and N_ref over the case ladders) and the grow table
(N_ref over the full t range). No value is computed into a claim here; the
group-law prediction line is drawn as a stated prediction, not a measurement.

    plot_union.py <run dir>/summary.json <grow dir> <out prefix>
"""
import glob
import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

summary = json.load(open(sys.argv[1]))
grow_dir = sys.argv[2]
prefix = sys.argv[3]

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


def log2s(xs):
    return [math.log2(x) if x and x > 0 else float("nan") for x in xs]


fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))

# Left: D_quot(t) (solid) and N_ref(t) (dashed, same colour) per case ladder.
for lad in summary["ladders"]:
    m, ch, p = lad["m"], lad["chart"], lad["p"]
    col, mk = STYLE.get((m, ch), ("black", "."))
    ts = lad["completed_t"]
    dq = lad.get("dquot_by_completed_t", [])
    nr = lad.get("nref_by_completed_t", [])
    tsq = [t for t, q in zip(ts, dq) if q is not None]
    dqq = [q for q in dq if q is not None]
    lab = f"m={m}{ch} p={p}"
    if dqq:
        axes[0].plot(tsq, log2s(dqq), "-", color=col, marker=mk, label=lab + " Dquot")
    if nr:
        axes[0].plot(ts, log2s(nr), ":", color=col, marker=mk, alpha=0.7)
axes[0].set_xlabel("tower height t  (|V| = 2^t)")
axes[0].set_ylabel("log2 count")
axes[0].set_title("case ladders: D_quot(t) solid, N_ref(t) dotted")
axes[0].legend(fontsize=6, ncol=2, loc="upper left")

# Right: N_ref union(t) from the grow table over the full t range, with the
# group-law prediction 2^((m-1)(t+1))/r drawn as a dashed grey line.
for path in sorted(glob.glob(os.path.join(grow_dir, "grow_p*_m*.json"))):
    doc = json.load(open(path))
    p, m, r = doc["p"], doc["m"], doc["r"]
    col, mk = STYLE.get((m, "G"), ("black", "."))
    ls = "-" if p == 12289 else "--"
    ts = [c["t"] for c in doc["cells"]]
    union = [c["sum"]["union"] for c in doc["cells"]]
    axes[1].plot(ts, log2s(union), ls, color=col, marker=mk, label=f"m={m} p={p} union")
    pred = [((m - 1) * (t + 1)) - math.log2(r) for t in ts]
    axes[1].plot(ts, pred, ":", color=col, alpha=0.35)
axes[1].set_xlabel("tower height t")
axes[1].set_ylabel("log2 N_ref (union of charts)")
axes[1].set_title("grow table: N_ref(t); dotted = group-law prediction")
axes[1].legend(fontsize=6, ncol=2, loc="upper left")

for ax in axes:
    ax.grid(alpha=0.3)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))

run = sys.argv[1].split("/")[-2]
fig.suptitle(
    f"PDP-gate 2 phase 2, {run} (exact counts, deterministic) [pcc:unverified]",
    fontsize=10,
)
fig.tight_layout()
fig.savefig(prefix + ".svg")
fig.savefig(prefix + ".png", dpi=150)

from PIL import Image  # noqa: E402

Image.open(prefix + ".png").convert("RGB").quantize(
    colors=64, method=Image.Quantize.MEDIANCUT
).save(prefix + ".png", optimize=True)
print(f"wrote {prefix}.svg {prefix}.png")
