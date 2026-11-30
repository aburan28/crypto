#!/usr/bin/env python3
"""Presentation only: copy native audited values; no research arithmetic."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
audit = json.loads((HERE / "AUDIT.json").read_text())
raw = json.loads((HERE / "runs/local-20261130-a/result.json").read_text())
workloads = ["single", "legacy6", "signed40"]
families = ["flint_resultant_fp5", "flint_horner_fp5", "flint_horner_fp", "gmp_rational", "pari", "gmp_affine", "pari_affine", "openssl_affine"]
labels = ["Resultant Fp5", "Horner Fp5", "Horner Fp", "GMP rational", "PARI", "GMP addition", "PARI addition", "OpenSSL addition"]
cpu = "thread_cpu_ns_per_call"

fig, axes = plt.subplots(1, 3, figsize=(12, 5), sharey=True)
for ax, work in zip(axes, workloads):
    for i, family in enumerate(families):
        row = next(r for r in audit["rows"] if r["workload"] == work and r["family"] == family and r["arm"].endswith("_a") and r["clock"] == cpu)
        s = row["summary"]
        color = "#176a91" if row["admitted"] else "#b33535"
        ax.plot([s["min"], s["max"]], [i, i], color=color, linewidth=2)
        ax.plot(s["median"], i, "o", color=color, markerfacecolor=color if row["admitted"] else "white")
    ax.set_xscale("log")
    ax.set_xlim(2000, 20000000)
    ax.set_xlabel("Thread CPU ns/call (log scale)")
    ax.set_title(work)
    ax.grid(axis="x", alpha=.2)
axes[0].set_yticks(range(8), labels)
axes[0].invert_yaxis()
fig.suptitle("Native degree-311 matrix: medians and observed ranges, nine rounds")
fig.text(.5, .015, "local-20261130-a · Hollow red = failed A/A; all observations retained", ha="center")
fig.tight_layout(rect=(0, .04, 1, .94))
fig.savefig(HERE / "resultant-cpu.svg")
fig.savefig(HERE / "resultant-cpu.png", dpi=150)
plt.close(fig)

fig, axes = plt.subplots(1, 3, figsize=(12, 5), sharey=True)
for ax, work in zip(axes, workloads):
    ax.axvspan(.75, 1.25, color="#d9ead3", alpha=.7)
    ax.axvspan(.90, 1.10, color="#a8cba0", alpha=.8)
    ax.axvline(1, color="black", linewidth=.8)
    for i, family in enumerate(families):
        row = next(r for r in raw["aa_controls"] if r["workload"] == work and r["family"] == family and r["clock"] == cpu)
        color = "#176a91" if row["accepted"] else "#b33535"
        ax.scatter(row["paired_ratios"], [i] * 9, color=color, s=14, alpha=.6)
        ax.plot(row["summary"]["median"], i, "D", color=color, markersize=5)
    ax.set_xscale("log")
    ax.set_xlim(.2, 5)
    ax.set_title(work)
    ax.set_xlabel("Native paired CPU A/B ratio")
    ax.grid(axis="x", alpha=.2)
axes[0].set_yticks(range(8), labels)
axes[0].invert_yaxis()
fig.suptitle("A/A controls: every CPU ratio, with recorded median diamonds")
fig.text(.5, .015, "local-20261130-a · Light band: all ratios required; dark band: median required", ha="center")
fig.tight_layout(rect=(0, .04, 1, .94))
fig.savefig(HERE / "resultant-aa.svg")
fig.savefig(HERE / "resultant-aa.png", dpi=150)
plt.close(fig)

for name in ("resultant-cpu.svg", "resultant-aa.svg"):
    path = HERE / name
    path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines()) + "\n")

summary = ["|Workload / family|CPU ns/call median [min,max]|Wall ns/call median [min,max]|CPU/wall admission|", "|---|---:|---:|---|"]
fmt = lambda s: f"{s['median']:.3f} [{s['min']:.3f}, {s['max']:.3f}]"
for work in workloads:
    for family in families:
        rows = [next(r for r in audit["rows"] if r["workload"] == work and r["family"] == family and r["arm"].endswith("_a") and r["clock"] == clock) for clock in (cpu, "wall_ns_per_call")]
        summary.append(f"|{work} / {family.replace('_', ' ')}|{fmt(rows[0]['summary'])}|{fmt(rows[1]['summary'])}|{'PASS' if rows[0]['admitted'] else 'FAIL'} / {'PASS' if rows[1]['admitted'] else 'FAIL'}|")
ratios = ["|Workload / reference / clock|Paired ratio median [min,max]|Admitted|", "|---|---:|---|"]
for row in audit["comparisons"]:
    if row["family"] != "flint_resultant_fp5":
        continue
    ratios.append(f"|{row['workload']} / {row['reference'].replace('_', ' ')} / {'CPU' if row['clock'] == cpu else 'wall'}|{fmt(row['summary'])}|{'PASS' if row['admitted'] else 'FAIL'}|")
failed = ["|Workload / family / clock|A/B median [min,max]|", "|---|---:|"]
for row in audit["failed_controls"]:
    failed.append(f"|{row['workload']} / {row['family'].replace('_', ' ')} / {'CPU' if row['clock'] == cpu else 'wall'}|{fmt(row['summary'])}|")
setup = ["|Scope / stage|Thread CPU ns|Wall ns|", "|---|---:|---:|"]
for scope, rows in (("parent", raw["setup"]), ("nested FLINT", raw["flint_setup"]), ("nested reference", raw["reference_setup"]["setup_stages"])):
    for row in rows:
        setup.append(f"|{scope} / {row['stage'].replace('_', ' ')}|{row['thread_cpu_ns']}|{row['wall_ns']}|")
report = (HERE / "RESULTS.template.md").read_text()
for name, lines in (("SUMMARY", summary), ("RATIO", ratios), ("FAILED", failed), ("SETUP", setup)):
    report = report.replace("{{" + name + "_TABLE}}", "\n".join(lines))
(HERE / "RESULTS.md").write_text(report)
