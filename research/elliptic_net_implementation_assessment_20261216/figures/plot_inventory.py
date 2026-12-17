#!/usr/bin/env python3
"""Lay out the recorded inventory of elliptic-net modules (no computation of
research results: it plots the line/test counts recorded in ../modules.json and
the test outcomes recorded in ../ASSESSMENT.md section 3)."""
import json, os
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
mods = json.load(open(os.path.join(HERE, "..", "modules.json")))

# recorded this session: tests that ran and passed, per module (section 3)
PASSED = {
    ("cryptanalysis", "eds_residue.rs"): 20,
    ("cryptanalysis", "eds_tate.rs"): 5,
    ("cryptanalysis", "eds_net.rs"): 4,
    ("cryptanalysis", "eds_mov.rs"): 3,
    ("cryptanalysis", "zhang_sphere_sum.rs"): 9,
    ("cryptanalysis", "zhang_weight_tables.rs"): 3,
    ("crypto", "elliptic_net_lhalf.rs"): 4,
}
LINE = {
    "eds_residue.rs": "A structural", "eds_tate.rs": "A structural",
    "eds_net.rs": "A structural", "eds_mov.rs": "A structural",
    "zhang_sphere_sum.rs": "B Zhang search", "zhang_weight_tables.rs": "B Zhang search",
    "elliptic_net_lhalf.rs": "C Zhang toy port",
}
COLOR = {"A structural": "#4C72B0", "B Zhang search": "#DD8452", "C Zhang toy port": "#55A868"}

rows = []
for m in mods:
    base = os.path.basename(m["path"])
    rows.append(dict(label=f"{base}\n({m['repo']})", base=base, repo=m["repo"],
                     lines=m["lines"], tests=m["tests"],
                     passed=PASSED.get((m["repo"], base), 0),
                     line=LINE[base]))
rows.sort(key=lambda r: (r["line"], -r["lines"]))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 5.4), width_ratios=[1.35, 1])
y = range(len(rows))
ax1.barh(list(y), [r["lines"] for r in rows],
         color=[COLOR[r["line"]] for r in rows], edgecolor="black", linewidth=0.4)
for i, r in enumerate(rows):
    ax1.text(r["lines"] + 25, i, str(r["lines"]), va="center", fontsize=8)
ax1.set_yticks(list(y)); ax1.set_yticklabels([r["label"] for r in rows], fontsize=8)
ax1.invert_yaxis(); ax1.set_xlabel("source lines (count of newlines in the file)")
ax1.set_title("Elliptic-net modules on disk, by size", fontsize=10)
ax1.set_xlim(0, 2150)

w = 0.38
ax2.barh([i - w/2 for i in y], [r["tests"] for r in rows], height=w,
         color="#BBBBBB", edgecolor="black", linewidth=0.4, label="#[test] in the file")
ax2.barh([i + w/2 for i in y], [r["passed"] for r in rows], height=w,
         color=[COLOR[r["line"]] for r in rows], edgecolor="black", linewidth=0.4,
         label="passed in this session")
for i, r in enumerate(rows):
    if r["passed"] == 0:
        ax2.text(0.4, i + w/2, "not run here", va="center", fontsize=7, color="#AA3333")
ax2.set_yticks(list(y)); ax2.set_yticklabels([]); ax2.invert_yaxis()
ax2.set_xlabel("unit tests"); ax2.set_xlim(0, 23)
ax2.set_title("Declared tests vs tests verified on 2026-12-16", fontsize=10)
ax2.legend(fontsize=7.5, loc="lower right")

handles = [plt.Rectangle((0, 0), 1, 1, color=c, ec="black", lw=0.4) for c in COLOR.values()]
fig.legend(handles, list(COLOR), fontsize=8, loc="lower center", ncol=3, frameon=False)
fig.suptitle("Elliptic nets for ECDLP: what is implemented and what is verified\n"
             "crypto 3425de82ee, cryptanalysis 278ba848c; duplicate copies shown separately",
             fontsize=11)
fig.tight_layout(rect=(0, 0.045, 1, 0.94))
fig.savefig(os.path.join(HERE, "inventory.svg"))
fig.savefig(os.path.join(HERE, "inventory.png"), dpi=150)
print("wrote inventory.svg and inventory.png")
