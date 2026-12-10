# Layout only: bits of each prime power in p + 1 for NIST P-384, from p384_pplus1.json.
import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(here, "p384_pplus1.json")))
items = sorted(((int(q), e) for q, e in d["factors"].items()), key=lambda t: math.log2(t[0]) * t[1])
labels = [f"{q}" + (f"^{e}" if e > 1 else "") if q < 10**8 else f"P188" for q, e in items]
bits = [math.log2(q) * e for q, e in items]
fig, ax = plt.subplots(figsize=(8.4, 3.8))
ax.bar(range(len(items)), bits, color=["#c0392b" if q > 10**8 else "#2c6fbb" for q, _ in items])
ax.set_xticks(range(len(items)))
ax.set_xticklabels(labels, rotation=60, ha="right", fontsize=7)
ax.set_ylabel("log2 of the prime power")
ax.set_title("P-384: p + 1 = 2^32 * ... , largest prime has 188 bits (red), smooth part 197 bits", fontsize=9)
ax.grid(True, axis="y", alpha=0.25)
fig.text(0.01, 0.01, "Source: p384_pplus1.json (verify_p384_pplus1.py). The 188-bit factor is a probable prime, not proven.", fontsize=6.5, color="#444")
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(os.path.join(here, "p384_factors.svg"))
fig.savefig(os.path.join(here, "p384_factors.png"), dpi=150)
