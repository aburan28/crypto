# Layout only: plots values recorded in docs/ic/factor-base-encyclopedia/README.md A5b
# (P-256 Dickson-torus campaign): bits above matched rho, by round. Round 24 is 394.5x rho,
# converted to bits as log2(394.5). Nothing is computed beyond that conversion.
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
rounds = [18, 19, 20, 24]
bits = [144.4, 32.69, 19.419, math.log2(394.5)]
labels = ["charged outer scan", "multilevel selector", "batched collision", "selected base, 394.5x rho"]
fig, ax = plt.subplots(figsize=(7.2, 4.0))
ax.bar([str(r) for r in rounds], bits, color="#2c6fbb")
for i, (b, l) in enumerate(zip(bits, labels)):
    ax.text(i, b + 3, f"{b:.1f}\n{l}", ha="center", fontsize=7.5)
ax.axhline(0, color="#c0392b", lw=1.6)
ax.text(3.45, 4, "rho = 0", color="#c0392b", fontsize=8, ha="right")
ax.set_ylim(-5, 175)
ax.set_xlabel("round of the P-256 Dickson-torus campaign (p + 1 has v2 = 96)")
ax.set_ylabel("cost above matched rho (bits)")
ax.set_title("p + 1 side: the only real-prime campaign never reached rho", fontsize=10)
ax.grid(True, axis="y", alpha=0.25)
fig.text(0.01, 0.01, "Source: docs/ic/factor-base-encyclopedia/README.md A5b (recorded values, 2026-10-04..06).", fontsize=6.5, color="#444")
fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig(os.path.join(here, "a5b_bits_above_rho.svg"))
fig.savefig(os.path.join(here, "a5b_bits_above_rho.png"), dpi=150)
