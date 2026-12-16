#!/usr/bin/env python3
"""Metadata-only rendering of literal Rust probe result fields; no analysis."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

root = Path(__file__).resolve().parent
v2 = json.loads((root / "OUTCOME_V2.json").read_text())
v3 = json.loads((root / "OUTCOME_V3.json").read_text())
out = root / "report-v1"
out.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "text.antialiased": False, "patch.antialiased": False,
                     "lines.antialiased": False, "svg.fonttype": "none"})
fig, ax = plt.subplots(figsize=(9, 4.5))
ax.set_xlim(0, 10)
ax.set_ylim(0, 5)
ax.axis("off")
ax.text(0, 4.72, "Whole-library late-link mechanism", fontsize=17, weight="bold")
ax.text(0, 4.30, "Complete synthetic fixture; installed rustc / LLD use LLVM 23.1.5", fontsize=10)

def box(x, y, width, text, color):
    ax.add_patch(FancyBboxPatch((x, y), width, .95, boxstyle="round,pad=.06",
                               facecolor=color, edgecolor="#34434b"))
    ax.text(x + width / 2, y + .48, text, ha="center", va="center")

for y, row, title in [(2.65, v2, "V2: existing opt3 bitcode"),
                       (1.30, v3, "V3: fresh opt0 bitcode")]:
    box(.05, y, 3.05,
        f"{title}\n{row['codegen_bitcode_members']} CG members + metadata\nBoth functions and loop retained",
        "#e8eff5")
    box(3.75, y, 2.25, "Standard final link\nLLD O3, one thread", "#e6f1e9")
    box(6.65, y, 3.20,
        f"{row['caller_identity_checks']} edge-case checks pass\nIdentity: {row['identity_assembly_instructions']} instructions\nUnused function removed",
        "#e6f1e9")
    for start, end in [(3.12, 3.68), (6.03, 6.58)]:
        ax.annotate("", (end, y + .48), (start, y + .48),
                    arrowprops={"arrowstyle": "->", "color": "#34434b"})

ax.text(.05, 3.90, "V1 failed an incorrect opt0-marker assertion before linking; failure preserved.",
        color="#8c2929", fontsize=10)
ax.text(.05, .68, "No Root build or production qualification. No comparison clocks.", fontsize=11)
ax.text(.05, .22, "The original 15x application-call goal remains active and unachieved.", fontsize=11)
fig.tight_layout(pad=.6)
fig.savefig(out / "mechanism.svg")
fig.savefig(out / "mechanism.png", dpi=150)
fig.savefig(out / "mechanism.pdf")
