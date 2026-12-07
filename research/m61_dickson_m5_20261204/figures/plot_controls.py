#!/usr/bin/env python3
"""Render only recorded native m5 control counters; no solver computation."""

import csv
import hashlib
import json
import os
import tempfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "m5-control-mpl"))
os.environ.setdefault("XDG_CACHE_HOME", str(Path(tempfile.gettempdir()) / "m5-control-cache"))

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams["svg.hashsalt"] = "m5-controls-20261204T0309Z"
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image


HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
EVIDENCE = STUDY / "evidence" / "native_controls_local_20261204T0310Z"
PAIRS = ((8191, 8), (8191, 16), (131071, 16), (131071, 32))
RUN_ID = "20261204T0309Z-m61-dickson-m5-controls"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    summary_path = EVIDENCE / "panel_summary.json"
    summary = json.loads(summary_path.read_text())
    if summary["schema"] != "m5-section-control-panel/v1" or summary["status"] != "verified":
        raise ValueError("unverified control panel")
    cases = {case["id"]: case for case in summary["cases"] if "producer_call" in case}
    rows = []
    for p, b in PAIRS:
        pair = []
        for label in ("pos", "miss"):
            case_id = f"p{p}_b{b}_{label}"
            path = EVIDENCE / f"{case_id}.tsv"
            if digest(path) != cases[case_id]["tsv_sha256"] or not cases[case_id]["verifier_complete"]:
                raise ValueError(f"{case_id}: broken receipt custody")
            with path.open(newline="") as handle:
                items = list(csv.DictReader(handle, delimiter="\t"))
            if len(items) != 1 or items[0]["id"] != case_id:
                raise ValueError(f"{case_id}: wrong TSV row")
            pair.append(items[0])
        positive, absent = pair
        for field in ("L", "order", "tuples_checked", "root_mul", "truth_mul"):
            if positive[field] != absent[field]:
                raise ValueError(f"{p}/{b}: nonpaired {field}")
        if (positive["truth_count"], absent["truth_count"]) != ("1", "0"):
            raise ValueError(f"{p}/{b}: truth pair changed")
        if any(absent[field] != "0" for field in ("section_mul", "quotient_mul")):
            raise ValueError(f"{p}/{b}: miss has section work")
        rows.append({
            "p": p,
            "B": b,
            "L": int(positive["L"]),
            "tuples_checked": int(positive["tuples_checked"]),
            "root_setup_fmul": int(positive["root_mul"]),
            "exhaustive_truth_fmul": int(positive["truth_mul"]),
            "planted_section_fmul": int(positive["section_mul"]),
            "planted_quotient_fmul": int(positive["quotient_mul"]),
            "positive_tsv_sha256": cases[positive["id"]]["tsv_sha256"],
            "absent_tsv_sha256": cases[absent["id"]]["tsv_sha256"],
        })
    data = {
        "schema": "m5-control-plot-data/v1",
        "run_id": RUN_ID,
        "panel_summary_sha256": digest(summary_path),
        "unit": "counted Fp multiplication calls",
        "sample_size_per_cell": 1,
        "note": "Exhaustive truth is toy validation, not candidate coordinate-query work. Planted section and quotient use supplied leaves.",
        "rows": rows,
    }
    (HERE / "control-costs.data.json").write_text(json.dumps(data, sort_keys=True, indent=2) + "\n")

    labels = [f"p={row['p']}\nB={row['B']}" for row in rows]
    x = np.arange(len(rows))
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.9), layout="constrained")
    width = 0.35
    left.bar(x - width / 2, [r["root_setup_fmul"] for r in rows], width,
             label="Root/base setup", color="#4676a6")
    left.bar(x + width / 2, [r["exhaustive_truth_fmul"] for r in rows], width,
             label="Exact truth enumeration", color="#d7833f")
    left.set_yscale("log")
    left.set_title("Base setup and toy truth validation")
    left.set_ylabel("Counted Fp multiplication calls (log scale)")
    left.set_xticks(x, labels)
    left.grid(axis="y", alpha=0.25)
    left.legend(fontsize=8, loc="upper left")

    right.bar(x - width / 2, [r["planted_section_fmul"] for r in rows], width,
              label="Supplied section and replay", color="#268468")
    right.bar(x + width / 2, [r["planted_quotient_fmul"] for r in rows], width,
              label="Dickson quotient check", color="#8156a9")
    right.set_title("Planted supplied-section controls only")
    right.set_ylabel("Counted Fp multiplication calls")
    right.set_xticks(x, labels)
    right.grid(axis="y", alpha=0.25)
    right.legend(fontsize=8, loc="upper left")

    fig.suptitle(
        "Five-column E40 controls · one local process per cell\n"
        f"Run {RUN_ID} · supplied sections, no coordinate search",
        fontsize=11,
    )
    fig.savefig(HERE / "control-costs.svg", metadata={"Date": None})
    # Keep the same 150 dpi raster, then encode its presentation colors as an
    # indexed palette so the reproducible browser copy meets artifact limits.
    with tempfile.TemporaryDirectory(prefix="m5-control-plot-") as tmp:
        raw = Path(tmp) / "raw.png"
        fig.savefig(raw, dpi=150, metadata={"Software": "matplotlib"})
        with Image.open(raw) as rendered:
            indexed = rendered.convert("RGB").quantize(
                colors=256, method=Image.Quantize.FASTOCTREE
            )
            indexed.save(HERE / "control-costs.png", optimize=True,
                         dpi=(150, 150))
    plt.close(fig)
    svg = HERE / "control-costs.svg"
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    print("PLOT_OK", RUN_ID, "pairs", len(rows), "one process per cell")


if __name__ == "__main__":
    main()
