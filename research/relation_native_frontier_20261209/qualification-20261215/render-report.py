"""Render recorded Rust/auditor values only; no research computations."""
from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

q = Path(__file__).resolve().parent
out = q / "reports/run-20261215"
out.mkdir(parents=True, exist_ok=True)
lanes = ["original", "pairgraph", "heap", "lazy"]
values = [json.loads((q / (name + "-AUDIT.json")).read_text())["case_count"] for name in lanes]
data = {
    "scope": "complete deterministic native correctness roster; case groups, not timings",
    "sources": [name + "-AUDIT.json:case_count" for name in lanes],
    "labels": ["Original", "Pairgraph", "Tree / Heap", "Tree / Heap / Lazy"],
    "recorded_case_groups": values,
    "uncertainty": "not applicable: complete fixed roster, no statistical sampling",
}
(out / "native-counts.json").write_text(json.dumps(data, indent=2) + "\n")
fig, ax = plt.subplots(figsize=(9.4, 3.1), layout="constrained")
bars = ax.bar(data["labels"], values, color=["#377eb8", "#458b74", "#8466a0", "#d79236"], width=.58)
ax.bar_label(bars, padding=3, fontsize=11)
ax.set_ylim(0, 250)
ax.set_ylabel("Verified case groups (count)")
ax.set_title("Four complete native correctness rosters — run 20261215", loc="left", fontsize=12)
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", alpha=.2)
ax.set_axisbelow(True)
fig.savefig(out / "native-counts.svg")
# Matplotlib's multiline path data contains trailing spaces; normalize only
# that presentation whitespace for the repository diff check.
svg = out / "native-counts.svg"
svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
fig.savefig(out / "native-counts.png", dpi=150)
plt.close(fig)
