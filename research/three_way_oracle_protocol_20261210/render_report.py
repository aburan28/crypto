#!/usr/bin/env python3
"""Render the three-way oracle comparison study (RESULTS.md + PROTOCOL.md
excerpts + the comparison-design SVG) to REPORT.pdf.

Document-generation glue only: this performs no curve arithmetic, research
measurement, or claim validation. Pattern:
research/prime_field_lead_assessment_20261208/render_report.py.
Requires reportlab and svglib.
"""
from __future__ import annotations

import html
import re
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    PageBreak,
    PageTemplate,
    Paragraph,
    Preformatted,
    Spacer,
    Table,
    TableStyle,
)
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "REPORT.pdf"
PAGE_W, PAGE_H = A4
MARGIN = 14 * mm
CONTENT_W = PAGE_W - 2 * MARGIN

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
pdfmetrics.registerFont(TTFont("DejaVu-Bold", "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"))
pdfmetrics.registerFont(TTFont("DejaVuMono", "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf"))

styles = getSampleStyleSheet()
BASE = ParagraphStyle(
    "Base",
    parent=styles["BodyText"],
    fontName="DejaVu",
    fontSize=8.6,
    leading=12,
    spaceAfter=5,
    textColor=colors.HexColor("#172033"),
)
H1 = ParagraphStyle("H1", parent=BASE, fontName="DejaVu-Bold", fontSize=17, leading=21, spaceBefore=5, spaceAfter=10, keepWithNext=True)
H2 = ParagraphStyle("H2", parent=BASE, fontName="DejaVu-Bold", fontSize=12.5, leading=15.5, spaceBefore=10, spaceAfter=6, keepWithNext=True, textColor=colors.HexColor("#123d68"))
H3 = ParagraphStyle("H3", parent=BASE, fontName="DejaVu-Bold", fontSize=10.5, leading=14, spaceBefore=8, spaceAfter=5, keepWithNext=True, textColor=colors.HexColor("#155e75"))
SMALL = ParagraphStyle("Small", parent=BASE, fontSize=7.2, leading=9.2, spaceAfter=2)
CAPTION = ParagraphStyle("Caption", parent=SMALL, alignment=TA_CENTER, textColor=colors.HexColor("#475569"), spaceBefore=5, spaceAfter=5)
CODE = ParagraphStyle("Code", parent=BASE, fontName="DejaVuMono", fontSize=7.2, leading=9, backColor=colors.HexColor("#f1f5f9"), leftIndent=5, rightIndent=5, borderPadding=5)
QUOTE = ParagraphStyle("Quote", parent=BASE, leftIndent=12, borderColor=colors.HexColor("#94a3b8"), borderWidth=1, borderPadding=6, backColor=colors.HexColor("#f8fafc"))


def inline(text: str) -> str:
    """Small, deterministic Markdown-to-ReportLab inline converter."""
    text = text.strip()
    replacements = {
        r"\widetilde O": "Õ",
        r"\approx": "≈",
        r"\ll": "≪",
        r"\geq": "≥",
        r"\leq": "≤",
        r"\ge": "≥",
        r"\le": "≤",
        r"\ne": "≠",
        r"\in": "∈",
        r"\times": "×",
        r"\Omega": "Ω",
        r"\Theta": "Θ",
        r"\Phi": "Φ",
        r"\ell": "ℓ",
        r"\sqrt": "√",
        r"\langle": "⟨",
        r"\rangle": "⟩",
        r"\mathbb F": "F",
        r"\mathbb{Z}": "Z",
        r"\log": "log",
        r"\qquad": "; ",
        r"\quad": " ",
        r"\(": "",
        r"\)": "",
        r"\[": "",
        r"\]": "",
        r"\{": "{",
        r"\}": "}",
        r"\,": " ",
    }
    for source, target in replacements.items():
        text = text.replace(source, target)
    # Protect code spans first: their contents are literal (they may
    # contain `*`, which would otherwise be read as emphasis markers).
    codes = []

    def stash(match: re.Match) -> str:
        codes.append(match.group(1))
        return f"\x00{len(codes) - 1}\x00"

    text = re.sub(r"`([^`]+)`", stash, text)
    escaped = html.escape(text, quote=False)
    escaped = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", escaped)
    escaped = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<i>\1</i>", escaped)
    escaped = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r'<link href="\2" color="#1d4ed8">\1</link>', escaped)

    def restore(match: re.Match) -> str:
        inner = html.escape(codes[int(match.group(1))], quote=False)
        return f'<font name="DejaVuMono" color="#7c2d12">{inner}</font>'

    escaped = re.sub(r"\x00(\d+)\x00", restore, escaped)
    return escaped


def table_flow(rows: list[list[str]]) -> Table:
    ncols = len(rows[0])
    data = []
    for ridx, row in enumerate(rows):
        style = ParagraphStyle(
            f"Cell{ridx}",
            parent=SMALL,
            fontName="DejaVu-Bold" if ridx == 0 else "DejaVu",
            textColor=colors.white if ridx == 0 else colors.HexColor("#172033"),
        )
        data.append([Paragraph(inline(cell), style) for cell in row])
    result = Table(data, colWidths=[CONTENT_W / ncols] * ncols, repeatRows=1, hAlign="LEFT", splitByRow=1)
    result.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e496f")),
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#94a3b8")),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), 3),
        ("RIGHTPADDING", (0, 0), (-1, -1), 3),
        ("TOPPADDING", (0, 0), (-1, -1), 3),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f1f5f9")]),
    ]))
    return result


def markdown_flow(path: Path) -> list:
    lines = path.read_text(encoding="utf-8").splitlines()
    flow: list = []
    i = 0
    while i < len(lines):
        line = lines[i]
        if not line.strip():
            i += 1
            continue
        if line.startswith("```"):
            code = []
            i += 1
            while i < len(lines) and not lines[i].startswith("```"):
                code.append(lines[i])
                i += 1
            flow.append(Preformatted("\n".join(code), CODE))
            flow.append(Spacer(1, 4))
            continue
        if line.startswith("|"):
            raw = []
            while i < len(lines) and lines[i].startswith("|"):
                raw.append(lines[i])
                i += 1
            rows = []
            for ridx, item in enumerate(raw):
                cells = [cell.strip() for cell in item.strip().strip("|").split("|")]
                if ridx == 1 and all(re.fullmatch(r":?-{3,}:?", cell or "---") for cell in cells):
                    continue
                rows.append(cells)
            if rows and all(len(row) == len(rows[0]) for row in rows):
                flow.append(table_flow(rows))
                flow.append(Spacer(1, 6))
            else:
                flow.append(Preformatted("\n".join(raw), CODE))
            continue
        heading = re.match(r"^(#{1,3})\s+(.*)", line)
        if heading:
            level = len(heading.group(1))
            flow.append(Paragraph(inline(heading.group(2)), {1: H1, 2: H2, 3: H3}[level]))
            i += 1
            continue
        if line.startswith(">"):
            quote = []
            while i < len(lines) and lines[i].startswith(">"):
                quote.append(lines[i][2:])
                i += 1
            flow.append(Paragraph(inline(" ".join(quote)), QUOTE))
            continue
        item = re.match(r"^\s*(?:[-*]|\d+\.)\s+(.*)", line)
        if item:
            bullet = "•" if item.group(0).strip()[0] in "-*" else item.group(0).strip().split(".")[0] + "."
            flow.append(Paragraph(inline(item.group(1)), BASE, bulletText=bullet))
            i += 1
            continue
        para = [line.strip()]
        i += 1
        while i < len(lines):
            nxt = lines[i]
            if not nxt.strip() or re.match(r"^\s*(?:[-*]|\d+\.)\s+", nxt) or nxt.startswith(("#", "|", "```", ">")):
                break
            para.append(nxt.strip())
            i += 1
        joined = " ".join(para)
        flow.append(Paragraph(inline(joined), BASE))
    return flow


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("DejaVu", 7)
    canvas.setFillColor(colors.HexColor("#64748b"))
    canvas.drawString(MARGIN, 7 * mm, "Three-way oracle comparison · protocol v1 + first measurements · 2026-12-10 · [pcc:unverified]")
    canvas.drawRightString(PAGE_W - MARGIN, 7 * mm, f"page {doc.page}")
    canvas.restoreState()


def build() -> None:
    doc = BaseDocTemplate(
        str(OUT),
        pagesize=A4,
        leftMargin=MARGIN,
        rightMargin=MARGIN,
        topMargin=12 * mm,
        bottomMargin=13 * mm,
        title="Three-way oracle comparison: protocol and first discriminating measurements",
        author="Isogeny Labs crypto (ECDLP index-calculus research)",
        subject="Shared toy-instance freeze and the first charged head-to-head of the three structural routes",
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="report", frames=[frame], onPage=footer)])
    story = markdown_flow(ROOT / "README.md")
    story.append(PageBreak())
    story.append(Paragraph("Comparison design", H1))
    drawing = svg2rlg(str(ROOT / "COMPARISON_DESIGN.svg"))
    scale = min(doc.width / drawing.width, 165 * mm / drawing.height)
    drawing.width *= scale
    drawing.height *= scale
    drawing.scale(scale, scale)
    story.append(drawing)
    story.append(Paragraph("Three arms → shared cost ledger → matched rho reference, on the frozen fixture set. "
                           "Dashed borders are designed-not-run; the group boundary is the standing caveat on every cross-arm number.", CAPTION))
    story.append(PageBreak())
    story.extend(markdown_flow(ROOT / "RESULTS.md"))
    doc.build(story)


if __name__ == "__main__":
    build()
    print(OUT)
