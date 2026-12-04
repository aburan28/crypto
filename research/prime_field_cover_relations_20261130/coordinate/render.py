"""Render the recorded counts without reimplementing the experiment."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Image, Paragraph, SimpleDocTemplate, Spacer

root = Path(__file__).resolve().parent
with (root / "evidence" / "summary.csv").open() as handle:
    rows = {row["method"]: row for row in csv.DictReader(handle) if row["arm"] == "offsets"}

methods = ["signed", "kummer", "kummer-batch"]
labels = ["Signed points", "Scalar x-coordinate", "Batched x-coordinate"]
palette = ["#4d5f71", "#20775d", "#b15f30"]
fig, axes = plt.subplots(1, 2, figsize=(10.4, 2.7), layout="constrained")
for ax, key, title, extent in [
    (axes[0], "online_inv", "Field inversions", 33_000),
    (axes[1], "online_mul", "Field multiplications", 111_000),
]:
    values = [int(rows[method][key]) for method in methods]
    ax.barh(labels, values, color=palette, height=0.49)
    for i, value in enumerate(values):
        ax.text(value + extent * .02, i, f"{value:,}", va="center", fontsize=9)
    ax.invert_yaxis()
    ax.set_xlim(0, extent)
    ax.set_title(title, loc="left", fontweight="bold")
    ax.set_xlabel("Online calls across 32 cells")
    ax.xaxis.set_major_formatter(FuncFormatter(lambda tick, _: f"{tick/1000:g}k" if tick else "0"))
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", alpha=.2)
    ax.set_axisbelow(True)
axes[1].set_yticklabels([])
matplotlib.rcParams["svg.hashsalt"] = "split-cover-coordinate-index"
svg = root / "coordinate-operations.svg"
png = root / "coordinate-operations.png"
fig.savefig(svg, metadata={"Date": None}, facecolor="white")
svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
fig.savefig(png, dpi=155, facecolor="white")

font_dir = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
pdfmetrics.registerFont(TTFont("Cover", font_dir / "DejaVuSans.ttf"))
pdfmetrics.registerFont(TTFont("CoverBold", font_dir / "DejaVuSans-Bold.ttf"))
styles = getSampleStyleSheet()
styles.add(ParagraphStyle(name="TitleStudy", fontName="CoverBold", fontSize=22,
                          leading=27, textColor=colors.HexColor("#193345"), spaceAfter=11))
styles["BodyText"].fontName = "Cover"
styles["BodyText"].fontSize = 10
styles["BodyText"].leading = 14
styles["Heading2"].fontName = "CoverBold"
styles["Heading2"].textColor = colors.HexColor("#193345")

def paragraph(text):
    return Paragraph(text, styles["BodyText"])

def heading(text):
    return Paragraph(text, styles["Heading2"])

story = [
    Paragraph("Coordinate indexing for split-cover relations", styles["TitleStudy"]),
    paragraph("32 paired toy fixtures · 8 prime fields · exact operation census"),
    heading("Fewer inversions for identical relation pairs"),
    paragraph("The batched index reduced online inversions from 26,006 to 134. "
              "The scalar index used 13,066 inversions and 52,318 multiplications. "
              "All three offset arms returned the same 7,143 source pairs and 3,580 verified rows."),
    Spacer(1, 10),
    Image(str(png), width=503, height=131),
    Spacer(1, 10),
    heading("Transfer and setup"),
    paragraph("An all-lift factor base supplies both signs of each auxiliary image. "
              "Both x-coordinate neighbors of an allowed offset share a denominator. "
              "Their x-keys recover the same partner labels as a full-point lookup."),
    paragraph("Setup adds 5,967 inversions to each offset arm. In the torsion-only arm, "
              "the raw source-coordinate Möbius index uses 64 inversions including conversion, "
              "and 210,231 multiplications including its one-time root census across the 16 models."),
    heading("Verification and scope"),
    paragraph("All 224 data records matched a same-host replay. Independent signed group arithmetic "
              "checked 22,864 x-neighbor cases and 452 torsion translations on the two p=101 models. "
              "Rank and coverage are unchanged. These are field-operation counts with no wall-clock conversion."),
    paragraph("Evidence is in the study’s evidence directory. The baseline and fixture identities are pinned to "
              "<link href='https://github.com/isogeny-labs/crypto/pull/6043'>PR #6043</link>."),
]
SimpleDocTemplate(str(root / "REPORT.pdf"), pagesize=letter, leftMargin=52,
                  rightMargin=52, topMargin=49, bottomMargin=48).build(story)
