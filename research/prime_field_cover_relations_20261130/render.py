"""Render recorded census counts and the accompanying summary PDF."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Image, Paragraph, SimpleDocTemplate, Spacer

root = Path(__file__).resolve().parent
with open(root / "evidence" / "summary.csv") as handle:
    rows = {row["arm"]: row for row in csv.DictReader(handle)}

arms = [
    ("single-zero", "One lift, exact zero"),
    ("all-zero", "All lifts, exact zero"),
    ("all-2", "All lifts, [2] kernel"),
    ("all-4", "All lifts, [4] kernel"),
    ("all-8", "All lifts, [8] kernel"),
    ("all-2-offsets", "All lifts, [2] with offsets"),
]
y = list(range(len(arms)))
fig, axes = plt.subplots(1, 2, figsize=(10.7, 3.85), layout="constrained",
                         gridspec_kw={"width_ratios": [1.65, 1]})
for ax in axes:
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.grid(axis="x", alpha=0.2)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
    ax.invert_yaxis()
for ax, keys, extent, title, xlabel in [
    (axes[0], ("rank", "median_direct_rank_sum"), 1230, "Projected relation rank",
     "Sum across 32 cells"),
    (axes[1], ("full", "median_direct_full"), 32, "Full-rank cells",
     "Cells out of 32"),
]:
    ax.barh([i - 0.17 for i in y], [float(rows[k][keys[0]]) for k, _ in arms],
            height=0.31, color="#205a80", label="Cover selector")
    ax.barh([i + 0.17 for i in y], [float(rows[k][keys[1]]) for k, _ in arms],
            height=0.31, color="#a75926", label="Matched direct median")
    ax.set(xlim=(0, extent), xlabel=xlabel, yticks=y)
    ax.set_title(title, loc="left", fontweight="bold")
axes[0].set_yticklabels([label for _, label in arms])
axes[1].set_yticklabels([])
axes[0].legend(loc="upper right", frameon=False, fontsize=8)
svg = root / "rank.svg"
matplotlib.rcParams["svg.hashsalt"] = "prime-field-cover-rank"
fig.savefig(svg, facecolor="white", metadata={"Date": None})
svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
fig.savefig(root / "rank.png", dpi=155, facecolor="white")

fonts = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
pdfmetrics.registerFont(TTFont("CoverSans", fonts / "DejaVuSans.ttf"))
pdfmetrics.registerFont(TTFont("CoverSansBold", fonts / "DejaVuSans-Bold.ttf"))
styles = getSampleStyleSheet()
styles.add(ParagraphStyle(name="StudyTitle", fontName="CoverSansBold", fontSize=23,
                          leading=27, textColor=colors.HexColor("#193345"), spaceAfter=12))
styles["BodyText"].fontName = "CoverSans"
styles["BodyText"].fontSize = 10
styles["BodyText"].leading = 14
styles["Heading2"].fontName = "CoverSansBold"
styles["Heading2"].textColor = colors.HexColor("#193345")
story = [
    Paragraph("Auxiliary filters on prime-field covers", styles["StudyTitle"]),
    Paragraph("32 toy split genus-two cells · 8 prime fields · native operation census", styles["BodyText"]),
    Paragraph("Nonzero offsets recover rank", styles["Heading2"]),
    Paragraph("The broadest selector reached full projected rank in 19 cells. "
              "The median of its eight direct controls reached full rank in 20 cells on the same source-pair budgets. "
              "The cover selector won 3 cells, tied 20, and lost 9 by projected rank.", styles["BodyText"]),
    Spacer(1, 12),
    Image(str(root / "rank.png"), width=502, height=181),
    Spacer(1, 12),
    Paragraph("Exact-zero structural control", styles["Heading2"]),
    Paragraph("Across all 32 cells, the all-lift zero-sum pair set equaled the union of source diagonals and "
              "source inverse pairs. For the selected split cover, negating the second image fixes the "
              "square of the cover coordinate. The two possible first images differ by sign. "
              "A source-only lookup reproduces the pair set.", styles["BodyText"]),
    Paragraph("Scope and replay", styles["Heading2"]),
    Paragraph("The two native executions match across 1,760 records. Curve-addition calls and lookup probes "
              "are recorded separately. This experiment measures projected rank and operation counts. "
              "Field-operation pricing, wall timing, and target descent are outside its measured scope.", styles["BodyText"]),
    Paragraph("Evidence: fixtures.tsv, evidence/summary.csv, evidence/primary.csv, evidence/zero.csv. "
              "Prior work: <link href='https://github.com/isogeny-labs/crypto/pull/5879'>source PR #5879</link> and "
              "<link href='https://github.com/isogeny-labs/crypto-autoresearcher/pull/3553'>same-field cover study</link>.",
              styles["BodyText"]),
]
SimpleDocTemplate(str(root / "REPORT.pdf"), pagesize=letter, leftMargin=51, rightMargin=51,
                  topMargin=49, bottomMargin=49).build(story)
