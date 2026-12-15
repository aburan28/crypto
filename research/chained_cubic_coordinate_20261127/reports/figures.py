"""Render the archived Rust summary from this directory. No estimates."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt

plt.rcParams.update({"svg.fonttype": "none", "font.size": 10})
ink, teal, blue = "#193750", "#00746c", "#346195"


def normalize_svg(path):
    lines = path.read_text().splitlines()
    path.write_text("".join(line.rstrip() + "\n" for line in lines))


def save(fig, name):
    for fmt in ("svg", "pdf", "png"):
        fig.savefig(f"{name}.{fmt}", dpi=150)
    normalize_svg(Path(f"{name}.svg"))
    plt.close(fig)


source = Path("../first-E-native/data/counter_summary.csv")
with source.open() as data:
    rows = {r["arm"]: r for r in csv.DictReader(data) if r["counter"] == "fp_mul"}
fig, ax = plt.subplots(figsize=(6.8, 2.95))
fig.subplots_adjust(left=.22, right=.97, top=.79, bottom=.23)
ax.set_xscale("log")
ax.set_xlim(900, 300000)
ax.set_ylim(-.5, 2.5)
ax.set_yticks([2, 1, 0], ["Direct E", "Cubic pullback", "Prior Gamma"])
ax.set_xticks([1000, 10000, 100000], ["1,000", "10,000", "100,000"])
ax.set_xlabel("F₇ multiplications per cold solve  ·  logarithmic scale")
ax.grid(axis="x", color="#dae3eb")
ax.spines[:].set_visible(False)
ax.tick_params(length=0, colors=ink)
for y, arm in [(2, "direct_E_rho"), (1, "cubic_pullback_J_rho"), (0, "prior_Gamma_J_rho")]:
    r = rows[arm]
    ax.hlines(y, int(r["min"]), int(r["max"]), lw=3, color=blue)
    for key, offset, marker in [("median_low", .10, "v"), ("median_high", -.10, "^")]:
        ax.scatter(int(r[key]), y + offset, marker=marker, color=teal, s=45, zorder=4)
fig.text(.03, .89, "C / E    •    40 fixed solves per arm    |    range and ranks 20, 21", color=ink, weight="bold")
save(fig, "products")

for name, labels in {
    "replay": ["C and E\nfrozen inputs", "7 + 7 phases\nportable build", "8 payloads\nbyte matches"],
    "identity": ["Two identities\ninteger lifts", "32 + 64 points\nmodulo 2⁶¹ − 1", "Reduce lifts\nmodulo 7"],
    "stops": ["B  /  Git input\ninitialization", "H  /  Option\ncompile 101", "I  /  SHA loops\nClippy 101"],
}.items():
    fig, ax = plt.subplots(figsize=(6.8, 1.25))
    ax.set_axis_off()
    for x, label in zip([.17, .50, .83], labels):
        fig.text(x, .5, label, ha="center", va="center", color=ink, linespacing=1.55,
                 bbox=dict(boxstyle="round,pad=.65", fc="#e9f5f4", ec=teal))
    for x in [.335, .665]:
        fig.text(x, .5, "→" if name == "replay" else "·", ha="center", va="center", color=blue, size=18)
    save(fig, name)
