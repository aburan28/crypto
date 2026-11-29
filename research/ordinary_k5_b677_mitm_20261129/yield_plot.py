#!/usr/bin/env python3
"""Render cumulative rows and rank from the retained B677 successor transcript."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

matplotlib.rcParams["svg.hashsalt"] = "ordinary-k5-b677-20261129"


root = Path(__file__).parent
rows = [json.loads(line) for line in (root / "transcript_successor.jsonl").read_text().splitlines()]
primary = json.loads((root / "result.json").read_text())
successor = json.loads((root / "result_successor.json").read_text())
assert primary["queries"] == 5000 and primary["successful_rows"] == 32
assert successor["queries"] == 5909 and successor["successful_rows"] == len(rows) == 36
assert [r["query"] for r in rows[:32]] == [
    json.loads(line)["query"] for line in (root / "transcript.jsonl").read_text().splitlines()
]
queries = [0] + [row["query"] for row in rows]
accepted = list(range(len(queries)))
rank = [0]
for row in rows:
    rank.append(rank[-1] + int(row["independent"]))

fig, ax = plt.subplots(figsize=(7.6, 3.6), constrained_layout=True)
ax.step(queries, accepted, where="post", lw=2.1, label="Successful five-term rows")
ax.step(queries, rank, where="post", lw=2.1, label="Signed x-column rank")
ax.axvline(5000, color="#bd5b28", ls="--", lw=1.4, label="Frozen primary cap (null)")
ax.axvline(5909, color="#568b4a", ls=":", lw=1.6, label="Successor recovery")
ax.axhline(35, color="#7e7e7e", ls="--", lw=0.9)
ax.set(xlabel="Public target-tagged queries", ylabel="Cumulative rows / rank",
       xlim=(0, 6100), ylim=(0, 39), title="B677 ordinary prime-field five-term MITM: observed yield")
ax.grid(alpha=0.2)
ax.legend(loc="upper left", fontsize=8)
fig.savefig(root / "YIELD.png", dpi=170)
svg_path = root / "YIELD.svg"
fig.savefig(svg_path, metadata={"Date": "2026-11-29"})
svg_path.write_text("\n".join(line.rstrip() for line in svg_path.read_text().splitlines()) + "\n")
