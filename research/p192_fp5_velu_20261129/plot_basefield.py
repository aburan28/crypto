"""Plot retained native measurements; no curve arithmetic or experiment rerun."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
r = json.loads((root / "basefield/local-20261129-a/result.json").read_text())
names = ["trace_a", "trace_b", "polynomial_a", "polynomial_b", "rust_affine", "openssl_projective_a", "openssl_projective_b", "openssl_affine"]
labels = ["Trace A", "Trace B", "Polynomial A", "Polynomial B", "Rust Fp affine add", "OpenSSL projective A", "OpenSSL projective B", "OpenSSL add + affine encode"]
s = r["summary"]["thread_cpu_ns_per_call"]
fig, ax = plt.subplots(figsize=(9.1, 4.4), layout="constrained")
for i, (name, label) in enumerate(zip(names, labels)):
    v = s[name]
    lo, mid, hi = [v[k] / 1000 for k in ("min", "median", "max")]
    ax.errorbar(mid, i, xerr=[[mid-lo], [hi-mid]], fmt="o", capsize=4, color="#256288")
    ax.annotate(f"{mid:,.3f}", (mid, i), xytext=(7, 8), textcoords="offset points", fontsize=9)
ax.set_yticks(range(len(labels)), labels)
ax.invert_yaxis()
ax.set_xscale("log")
ax.set_xlim(0.25, 6500)
ax.set_xlabel("Thread CPU µs per call; median with observed min–max, 9 rounds")
ax.set_title("P-192 degree-311: local base-field polynomial evaluation")
ax.grid(axis="x", alpha=.2)
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(root / "basefield-cpu.svg")
fig.savefig(root / "basefield-cpu.png", dpi=150)

fig, axes = plt.subplots(1, 3, figsize=(10.3, 3.3), layout="constrained", sharey=True)
for ax, name, title in zip(axes, ["trace_a", "polynomial_a", "openssl_projective_a"], ["Trace A/A", "Polynomial A/A", "OpenSSL projective A/A"]):
    ax.axhspan(.75, 1.25, color="#e7f2e8", label="Frozen individual-ratio interval")
    ax.axhline(1, color="#888", linewidth=.8)
    for clock, label, color in [("wall_ns_per_call", "Wall", "#b54c40"), ("thread_cpu_ns_per_call", "Thread CPU", "#256288")]:
        item = next(x for x in r["aa_controls"] if x["a"] == name and x["clock"] == clock)
        ax.plot(range(1, 10), item["paired_ratios"], "o-", color=color, label=f"{label}: {'pass' if item['accepted'] else 'fail'}")
    ax.set_title(title)
    ax.set_xlabel("Round")
    ax.legend(fontsize=6.5, loc="lower left")
    ax.set_ylim(.70, 1.39)
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("Identical-arm elapsed-time ratio A/B")
fig.savefig(root / "basefield-aa.svg")
fig.savefig(root / "basefield-aa.png", dpi=150)

# Keep generated SVG markup clean without changing the plotted measurements.
for filename in ("basefield-cpu.svg", "basefield-aa.svg"):
    path = root / filename
    path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines()) + "\n")
