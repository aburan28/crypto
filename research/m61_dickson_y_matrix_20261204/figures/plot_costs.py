#!/usr/bin/env python3
"""Plot recorded y-chart panel counts without recomputing solver results.

Inputs: evidence/analysis.json from the frozen analyzer, panel_summary.json,
and the parent exact 2+2 baseline JSONs for matched hash-probe counts.
Outputs: search-costs.svg, search-costs.png (150 dpi), search-costs.data.json.
All output values are copied from those receipts. No timing or full-cost ratio
is inferred from the partial F4 row counter.
"""

import argparse
import hashlib
import json
import os
import tempfile
from pathlib import Path

# Cloud workspaces often mount HOME read-only. Keep renderer caches in /tmp.
os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) /
                                       "m61-dickson-y-mplconfig"))
os.environ.setdefault("XDG_CACHE_HOME", str(Path(tempfile.gettempdir()) /
                                         "m61-dickson-y-cache"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from PIL import Image


HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
PARENT_BASELINE = (STUDY.parent / "m61_dickson_quartic_solver_20261203"
                   / "evidence" / "baseline_panel")
EXPECTED = (
    "p367_b4_pos", "p367_b4_miss", "p8191_b4_miss",
    "p131071_b4_miss", "p8191_b8_pos", "p8191_b8_miss",
    "p8191_b8_legacy", "p131071_b8_pos", "p131071_b8_miss",
    "p8191_b16_pos", "p8191_b16_miss", "p131071_b16_pos",
    "p131071_b16_miss",
)
COLORS = {
    "relation": "#238b63",
    "absent": "#326fa8",
    "geometry": "#88949b",
    "censored": "#d97932",
}


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def display_path(path: Path) -> str:
    try:
        return str(path.relative_to(STUDY.parents[1]))
    except ValueError:
        return str(path)


def load(path: Path) -> dict:
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"{path}: JSON object required")
    return value


def count(value: object, label: str, *, nullable: bool = False) -> int | None:
    if value is None and nullable:
        return None
    if type(value) is not int or value < 0:
        raise ValueError(f"{label}: nonnegative integer required")
    return value


def status(row: dict) -> str:
    verdict = row.get("y_verdict")
    complete = row.get("y_complete")
    if complete is False and verdict in {"undetermined", "construction_only"}:
        return "censored"
    if complete is True and verdict == "solutions":
        return "relation"
    if complete is True and verdict == "miss":
        return "absent"
    if complete is True and verdict == "geometric_refusal":
        return "geometry"
    raise ValueError(f"{row.get('id')}: unknown verdict/completeness: {verdict}/{complete}")


def recorded_values(analysis_path: Path, summary_path: Path,
                    baseline_dir: Path) -> tuple[dict, list[dict]]:
    analysis = load(analysis_path)
    summary = load(summary_path)
    if analysis.get("schema") != "m61-dickson-y-receipt-analysis/v1":
        raise ValueError("wrong analysis schema")
    if summary.get("schema") != "m61-dickson-y-panel/v1":
        raise ValueError("wrong panel schema")
    rows = analysis.get("cases")
    if not isinstance(rows, list) or [r.get("id") for r in rows] != list(EXPECTED):
        raise ValueError("analysis must contain the 13 fixed cases in frozen order")
    if (summary.get("manifest_order") != list(EXPECTED)
            or summary.get("source_head") != analysis.get("source_head")
            or summary.get("status") != analysis.get("status")
            or summary.get("censored_cases") != analysis.get("censored_cases")):
        raise ValueError("panel summary and analysis disagree")

    selected = []
    for row in rows:
        fixture_id = row["id"]
        base_path = baseline_dir / f"{fixture_id}.json"
        baseline = load(base_path)
        if (baseline.get("schema") != "m61-dickson-quartic-2plus2/v1"
                or baseline.get("fixture_id") != fixture_id
                or baseline.get("p") != row.get("p")
                or baseline.get("b") != row.get("B")):
            raise ValueError(f"{fixture_id}: baseline identity disagrees")
        construction = row.get("y_construction")
        f4 = row.get("y_f4_partial")
        if construction is not None and not isinstance(construction, dict):
            raise ValueError(f"{fixture_id}: malformed construction receipt")
        if f4 is not None and not isinstance(f4, dict):
            raise ValueError(f"{fixture_id}: malformed F4 receipt")
        selected.append({
            "id": fixture_id,
            "p": count(row.get("p"), f"{fixture_id}.p"),
            "B": count(row.get("B"), f"{fixture_id}.B"),
            "verdict": row["y_verdict"],
            "status": status(row),
            "censor_reason": row.get("y_censor_reason"),
            "construction_input_terms": count(
                (construction or {}).get("input_terms"),
                f"{fixture_id}.input_terms", nullable=True),
            "f4_row_mul_equivalents_partial": count(
                (f4 or {}).get("row_reduction_muls"),
                f"{fixture_id}.row_reduction_muls", nullable=True),
            "baseline_2plus2_hash_probes": count(
                baseline.get("hash_probes"), f"{fixture_id}.hash_probes"),
            "baseline_sha256": digest(base_path),
        })
    provenance = {
        "schema": "m61-dickson-y-search-cost-figure/v1",
        "analysis_path": display_path(analysis_path),
        "analysis_sha256": digest(analysis_path),
        "panel_summary_path": display_path(summary_path),
        "panel_summary_sha256": digest(summary_path),
        "source_head": analysis["source_head"],
        "status": analysis["status"],
        "censored_cases": analysis["censored_cases"],
        "count_limit": "F4 row multiplication equivalents are partial; construction terms "
                       "and exact 2+2 probes have different units. No total "
                       "query-cost or rho ratio is plotted.",
    }
    return provenance, selected


def short_label(row: dict) -> str:
    suffix = row["id"].split("_")[-1]
    return f"{row['p']} / {row['B']} / {suffix}"


def plot(provenance: dict, rows: list[dict], output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "svg.hashsalt": "m61-dickson-y-matrix-search-costs-20261204",
    })
    figure, axes = plt.subplots(3, 1, figsize=(13.5, 9.5), sharex=True)
    figure.subplots_adjust(left=0.085, right=0.985, top=0.915,
                           bottom=0.255, hspace=0.22)
    columns = (
        ("construction_input_terms", "Lifted input terms (count)"),
        ("f4_row_mul_equivalents_partial",
         "F4 row mul equivalents (partial)"),
        ("baseline_2plus2_hash_probes", "2+2 hash probes (count)"),
    )
    positions = list(range(len(rows)))
    for ax, (key, ylabel) in zip(axes, columns):
        values = [row[key] for row in rows]
        positive = [value for value in values if value is not None and value > 0]
        if positive:
            for x, row, value in zip(positions, rows, values):
                if value is not None and value > 0:
                    ax.bar(x, value, width=0.73, color=COLORS[row["status"]],
                           alpha=0.88)
            ax.set_yscale("log")
            ax.set_ylim(0.7, max(positive) * 2.2)
        else:
            ax.text(0.5, 0.5, "No positive value recorded",
                    transform=ax.transAxes, ha="center", va="center",
                    color="#5b6469")
            ax.set_ylim(0, 1)
        for x, value in zip(positions, values):
            if value is None:
                ax.text(x, 0.035, "—", transform=ax.get_xaxis_transform(),
                        ha="center", va="bottom", color="#5b6469")
            elif value == 0:
                ax.text(x, 0.035, "0", transform=ax.get_xaxis_transform(),
                        ha="center", va="bottom", color="#5b6469", fontsize=8)
        ax.set_ylabel(ylabel)
        ax.grid(axis="y", which="both", alpha=0.18)
        ax.set_axisbelow(True)
    axes[-1].set_xticks(positions, [short_label(row) for row in rows],
                        rotation=49, ha="right")
    axes[-1].set_xlabel("Fixed coordinate target: p / B / control")
    for ax, title in zip(axes, ("Lifted circuit construction",
                                "Native F4 row-span counter",
                                "Exact 2+2 comparator")):
        ax.set_title(title, loc="left", fontsize=10)
    legend = [Patch(facecolor=COLORS[name], label=label) for name, label in (
        ("relation", "replayed relation"),
        ("absent", "certified absent"),
        ("geometry", "<4 columns"),
        ("censored", "censored / construction only"),
    )]
    figure.legend(handles=legend, ncol=4, loc="lower center",
                  bbox_to_anchor=(0.5, 0.080), frameon=False)
    head = str(provenance["source_head"])[:10]
    figure.suptitle(f"Dickson y-chart coordinate panel · 13 fixed queries · source {head}")
    figure.text(0.5, 0.025,
                "One deterministic query per mark; no uncertainty interval. "
                "Colors encode the y-chart verdict; 2+2 completed all cells. "
                "F4 counter excludes preprocessing/recovery. 2+2 probes "
                "have a different unit and their own axis. "
                f"Panel: {provenance['status']}; "
                f"{provenance['censored_cases']} censored.",
                ha="center", fontsize=8)
    svg = output_dir / "search-costs.svg"
    figure.savefig(svg, bbox_inches="tight", metadata={"Date": None})
    # Matplotlib may append cosmetic trailing spaces in SVG paths.
    svg.write_text("\n".join(line.rstrip(" \t") for line in
                              svg.read_text(encoding="utf-8").splitlines())
                   + "\n", encoding="utf-8")
    png = output_dir / "search-costs.png"
    figure.savefig(png, dpi=150, bbox_inches="tight")
    indexed = png.with_suffix(".indexed.png")
    with Image.open(png) as rendered:
        rendered.convert("RGB").quantize(
            colors=128, method=Image.Quantize.MEDIANCUT,
            dither=Image.Dither.NONE,
        ).save(indexed, optimize=True, dpi=(150, 150))
    if indexed.stat().st_size > 64 * 1024:
        raise RuntimeError("indexed PNG exceeds repository artifact limit")
    os.replace(indexed, png)
    plt.close(figure)
    data = dict(provenance, rows=rows)
    (output_dir / "search-costs.data.json").write_text(
        json.dumps(data, sort_keys=True, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analysis", type=Path,
                        default=STUDY / "evidence" / "analysis.json")
    parser.add_argument("--summary", type=Path,
                        default=STUDY / "evidence" / "native_panel"
                        / "panel_summary.json")
    parser.add_argument("--baseline-dir", type=Path, default=PARENT_BASELINE)
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    provenance, rows = recorded_values(args.analysis.resolve(),
                                       args.summary.resolve(),
                                       args.baseline_dir.resolve())
    plot(provenance, rows, args.out.resolve())


if __name__ == "__main__":
    main()
