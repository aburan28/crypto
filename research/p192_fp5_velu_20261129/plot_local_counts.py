"""Render already-recorded native counters; performs no curve arithmetic."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
record = json.loads((root / "runs/local-20261129T1954Z/result.json").read_text())
row = next(r for r in record["evaluations"] if r["scalar_fixture"] == 1)
arms = ["original_velu", "paired", "frobenius_trace"]
labels = ["Original Vélu", "Paired rational", "Frobenius trace"]
fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.4), layout="constrained")
for ax, (key, title) in zip(axes, [("extension_mul", "Fp5 multiplication calls"), ("extension_inv", "Fp5 inversion calls")]):
    values = [row["counts"][arm][key] for arm in arms]
    bars = ax.barh(labels, values, color=["#426b8a", "#b77f35", "#47855a"])
    ax.invert_yaxis()
    ax.bar_label(bars, padding=4, fontsize=10)
    ax.set_xlim(0, max(values) * 1.22)
    ax.set_xlabel("Recorded calls per full-point evaluation at G")
    ax.set_title(title)
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("P-192 degree-311 local qualification: nested counters, not timings", fontsize=12)
fig.savefig(root / "local-operation-counts.svg")
fig.savefig(root / "local-operation-counts.png", dpi=150)
