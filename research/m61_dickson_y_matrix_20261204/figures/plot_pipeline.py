#!/usr/bin/env python3
"""Render the E40 Dickson y-chart pipeline and its exact scope boundaries.

This is an explanatory diagram of the frozen protocol, not a measurement.
Output: pipeline.svg and pipeline.png (150 dpi). The M61 supplied-section
control enters after parameter search; toy F4 is the only search experiment.
"""

import argparse
import os
import tempfile
from pathlib import Path

# Cloud workspaces may mount HOME read-only.
os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) /
                                       "m61-dickson-y-mplconfig"))
os.environ.setdefault("XDG_CACHE_HOME", str(Path(tempfile.gettempdir()) /
                                         "m61-dickson-y-cache"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch
from PIL import Image


HERE = Path(__file__).resolve().parent
BLUE = ("#e7f0f8", "#326fa8")
ORANGE = ("#fff1df", "#c46a25")
GRAY = ("#eceff1", "#68757d")
GREEN = ("#e7f3eb", "#278657")
INK = "#23333d"


def box(ax, x: float, y: float, width: float, height: float,
        title: str, detail: str, palette: tuple[str, str],
        *, dashed: bool = False) -> None:
    fill, edge = palette
    patch = FancyBboxPatch(
        (x, y), width, height,
        boxstyle="round,pad=0.06,rounding_size=0.14",
        facecolor=fill, edgecolor=edge, linewidth=1.9,
        linestyle="--" if dashed else "-",
    )
    ax.add_patch(patch)
    ax.text(x + 0.14, y + height - 0.23, title, ha="left", va="top",
            color=edge, fontsize=10.5, fontweight="bold")
    ax.text(x + 0.14, y + height - 0.65, detail, ha="left", va="top",
            color=INK, fontsize=8.6, linespacing=1.25)


def arrow(ax, start: tuple[float, float], end: tuple[float, float],
          color: str, *, dashed: bool = False) -> None:
    ax.add_patch(FancyArrowPatch(
        start, end, arrowstyle="-|>", mutation_scale=13,
        linewidth=1.75, color=color,
        linestyle="--" if dashed else "-",
        shrinkA=0, shrinkB=0,
    ))


def render(out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "svg.hashsalt": "m61-dickson-y-matrix-pipeline-20261204",
    })
    fig, ax = plt.subplots(figsize=(18.8, 6.5))
    ax.set_xlim(0, 19.35)
    ax.set_ylim(0, 6.55)
    ax.axis("off")
    fig.subplots_adjust(left=0.025, right=0.99, top=0.97, bottom=0.035)

    ax.text(0.20, 6.22, "E40 Dickson y-chart: supplied-section checks and the missing search",
            ha="left", va="center", color=INK, fontsize=17, fontweight="bold")
    ax.text(0.20, 5.89,
            "A fast check of one section does not find a section or certify an absent coordinate target.",
            ha="left", va="center", color="#485963", fontsize=10.4)

    x_positions = (0.20, 2.95, 5.70, 8.45, 11.20, 13.95, 16.70)
    y, width, height = 3.37, 2.37, 1.88
    stages = (
        ("Coordinate input", "R=(r,s) on E40\narbitrary residual\nx outside base", BLUE),
        ("Find a section", "unknown (a,b,v)\nwitness OR certified miss\nfull query cost open", ORANGE),
        ("Form F and H", "section through −R\nmonic y-resultant quartic\nconstant-degree setup", BLUE),
        ("Check U, V, T", "U=D_B(y²−40)=0\nV=yᵖ−y=0; T≠0\nsupplied-section test", BLUE),
        ("Recover and replay", "Dickson x map + subresultant\n4 distinct curve points\nsum of points = R", BLUE),
        ("Collect / rank", "~L relation rows\nsparse linear solve\nrank cost unmeasured", GRAY),
        ("Target descent", "arbitrary target Q\nall offsets and misses\ndescent unmeasured", GRAY),
    )
    for x, (title, detail, palette) in zip(x_positions, stages):
        box(ax, x, y, width, height, title, detail, palette,
            dashed=palette == ORANGE)
    for left in x_positions[:-1]:
        arrow(ax, (left + width + 0.07, y + height / 2),
              (left + 2.75 - 0.07, y + height / 2), INK)

    box(ax, 2.95, 0.90, 3.18, 1.38, "Toy F4 search panel",
        "13 fixed coordinate cells\np=367, 8191, 131071\n2 GiB / 120–180 s caps", GREEN)
    arrow(ax, (4.14, 2.35), (4.14, 3.26), GREEN[1], dashed=True)
    box(ax, 7.68, 0.90, 3.48, 1.38, "M61 supplied-section control",
        "p=2⁶¹−1, B=4096\n4 fixed leaves and section\nno M61 F4 search", GREEN)
    arrow(ax, (9.42, 2.35), (9.42, 3.26), GREEN[1], dashed=True)
    box(ax, 12.45, 0.90, 5.08, 1.38, "Full-attack gate remains open",
        "Charge setup, every failed query, witness recovery, rank,\n"
        "and descent; no complete ECDLP or matched-ρ result.", GRAY)

    legend = [Patch(facecolor=fill, edgecolor=edge, label=label) for
              (fill, edge), label in ((ORANGE, "unresolved search"),
                                     (BLUE, "exact supplied-section path"),
                                     (GREEN, "fixed controls"),
                                     (GRAY, "unmeasured full attack"))]
    fig.legend(handles=legend, ncol=4, loc="lower center",
               bbox_to_anchor=(0.5, 0.015), frameon=False, fontsize=9)
    ax.text(0.20, 0.26,
            "Protocol: research/m61_dickson_y_matrix_20261204/PROTOCOL.md · "
            "search is the missing B^o(1) zero/miss oracle",
            ha="left", va="center", color="#485963", fontsize=9)

    svg = out / "pipeline.svg"
    fig.savefig(svg, bbox_inches="tight", metadata={"Date": None})
    svg.write_text("\n".join(line.rstrip(" \t") for line in
                              svg.read_text(encoding="utf-8").splitlines())
                   + "\n", encoding="utf-8")
    png = out / "pipeline.png"
    fig.savefig(png, dpi=150, bbox_inches="tight")
    indexed = png.with_suffix(".indexed.png")
    with Image.open(png) as rendered:
        rendered.convert("RGB").quantize(
            colors=64, method=Image.Quantize.MEDIANCUT,
            dither=Image.Dither.NONE,
        ).save(indexed, optimize=True, dpi=(150, 150))
    if indexed.stat().st_size > 64 * 1024:
        raise RuntimeError("indexed PNG exceeds repository artifact limit")
    os.replace(indexed, png)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    render(args.out.resolve())


if __name__ == "__main__":
    main()
