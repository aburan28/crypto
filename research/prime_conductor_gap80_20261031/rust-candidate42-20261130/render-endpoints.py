#!/usr/bin/env python3
"""Layout only: plot statistics already computed by the native Rust analyzer."""
import json
import pathlib
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = pathlib.Path(sys.argv[1])
data = json.loads((root / "summary.json").read_text())
groups = {x["key"]: x for x in data["groups"]}
methods = ["rho.negation", "bsgs.prime_mont4_v1", "ic.generic_signed_2sum_v1"]
labels = ["rho", "cold BSGS", "bounded IC\n(exhaustions included)"]
fixture = json.loads((root / "fixture.json").read_text())
models = ["E: f=1", "C: f="+fixture["ell"], "E isomorphism control"]
colors = ["#185c9b", "#bc482b", "#36937c"]
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
for m in range(3):
    x = [i + (m-1)*.23 for i in range(3)]
    for axis, metric in zip(axes, ["native_group_additions_plus_doublings", "wall_ms_L0_unadmitted"]):
        stats = [groups[f"solve/{method}/model{m}"][metric] for method in methods]
        y = [s["median"] for s in stats]
        axis.bar(x, y, .22, label=models[m], color=colors[m])
        axis.errorbar(x, y, yerr=[[s["median"]-s["q1"] for s in stats], [s["q3"]-s["median"] for s in stats]], fmt="none", color="black", capsize=2, lw=.8)
        axis.set_xticks(range(3), labels)
        axis.grid(axis="y", alpha=.2)
        axis.set_axisbelow(True)
axes[0].set_ylabel("Native group additions + doublings / call")
axes[1].set_ylabel("Milliseconds / call (L0; wall comparison unadmitted)")
axes[0].legend(fontsize=8)
fig.suptitle("42-bit prime End-conductor ratio: matched endpoint diagnostics")
fig.text(.5, .01, "endpoint-bench-a · 32 targets × 6 rounds = 192 calls per bar · median and IQR · warmup/A-A excluded", ha="center", fontsize=8)
fig.tight_layout(rect=(0,.045,1,.94))
for suffix in ["svg", "png", "pdf"]:
    fig.savefig(root / f"solver-diagnostics.{suffix}", dpi=150)
plt.close(fig)

fig, axis = plt.subplots(figsize=(9,4))
scalars = fixture["scalar_values"]
for m in range(3):
    stats = [groups[f"scalar/{k}/model{m}"]["native_group_additions_plus_doublings"] for k in scalars]
    axis.plot(range(7), [s["median"] for s in stats], marker=["o","s","^"][m], color=colors[m], label=models[m], alpha=.8)
axis.set_xticks(range(7), [str(k) for k in scalars], rotation=18)
axis.set_ylabel("Native group additions + doublings / scalar multiply")
axis.set_xlabel("Public scalar")
axis.set_title("Matched scalar operation counts; overlapping model curves")
axis.legend(fontsize=8)
axis.grid(alpha=.2)
fig.text(.5,.01,"endpoint-bench-a · 192 batches/model/scalar × 64 repetitions · independently replayed batch outputs",ha="center",fontsize=8)
fig.tight_layout(rect=(0,.05,1,1))
for suffix in ["svg", "png", "pdf"]:
    fig.savefig(root / f"scalar-counts.{suffix}", dpi=150)
plt.close(fig)
