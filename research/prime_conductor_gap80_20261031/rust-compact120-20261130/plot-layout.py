#!/usr/bin/env python3
"""Layout of literal independent-replay coverage counts, not performance."""
import json
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

p = Path(sys.argv[1])
e = json.loads((p / "evidence.json").read_text())
names = ["Actual Miller steps replayed", "Explicit images replayed", "Altered roots rejected"]
values = [e["independent_miller_steps"], e["native_images"], e["rejected_corrupted_roots"]]
fig, ax = plt.subplots(figsize=(7.8, 2.8))
bars = ax.barh(names, values, color=["#285e8e", "#28786a", "#ae7432"])
ax.invert_yaxis()
ax.bar_label(bars, padding=4)
ax.set(xlabel="Count within this frozen qualification (different test categories)", xlim=(0, 250), title="120-bit prime candidate: independent GP replay coverage")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
for ext in ["svg", "pdf", "png"]:
    fig.savefig(p / ("replay-coverage." + ext), dpi=150)
svg = p / "replay-coverage.svg"
svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
