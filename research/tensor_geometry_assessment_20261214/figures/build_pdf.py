#!/usr/bin/env python3
"""Render README.md plus the claim/evidence diagram to REPORT.pdf.

Layout only; computes no result. Needs reportlab (no LaTeX engine or SVG
rasteriser is available in this container, so the diagram is redrawn with
reportlab vector primitives from the same data table the SVG uses).
"""

import re
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    PageBreak,
    PageTemplate,
    Paragraph,
    Preformatted,
    Spacer,
)

from claim_evidence_map import CLAIMS, EDGES, TIERS, BOX_W, BOX_H, COL_X, ROW_Y

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

PAGE_W, PAGE_H = A4
MARGIN = 18 * mm


def styles():
    ss = getSampleStyleSheet()
    base = ParagraphStyle(
        "body",
        parent=ss["BodyText"],
        fontName="Helvetica",
        fontSize=9.3,
        leading=13.2,
        alignment=TA_LEFT,
        spaceAfter=5,
        textColor=colors.HexColor("#1a1a1a"),
    )
    return {
        "body": base,
        "h1": ParagraphStyle(
            "h1", parent=base, fontName="Helvetica-Bold", fontSize=16,
            leading=20, spaceBefore=12, spaceAfter=8,
            textColor=colors.HexColor("#0d2b45"),
        ),
        "h2": ParagraphStyle(
            "h2", parent=base, fontName="Helvetica-Bold", fontSize=12.5,
            leading=16, spaceBefore=12, spaceAfter=5,
            textColor=colors.HexColor("#0d2b45"),
        ),
        "h3": ParagraphStyle(
            "h3", parent=base, fontName="Helvetica-Bold", fontSize=10.6,
            leading=14, spaceBefore=9, spaceAfter=4,
            textColor=colors.HexColor("#234a6d"),
        ),
        "bullet": ParagraphStyle(
            "bullet", parent=base, leftIndent=11, bulletIndent=2, spaceAfter=3
        ),
        "quote": ParagraphStyle(
            "quote", parent=base, leftIndent=12, fontName="Helvetica-Oblique",
            textColor=colors.HexColor("#444"),
        ),
        "mono": ParagraphStyle(
            "mono", parent=base, fontName="Courier", fontSize=6.9, leading=8.6,
            leftIndent=4, textColor=colors.HexColor("#222"),
        ),
    }


def inline(text):
    """Markdown inline -> reportlab markup, escaping XML first.

    Code spans are pulled out before emphasis is applied, so a literal
    ``*`` inside backticks (``ic_framework/*``) cannot open an italic run.
    """
    text = text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r"\1", text)

    spans = []

    def stash(m):
        spans.append(m.group(1))
        return f"\x00{len(spans) - 1}\x00"

    text = re.sub(r"`([^`]+)`", stash, text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"(?<!\w)\*([^*]+)\*(?!\w)", r"<i>\1</i>", text)
    # Any stray emphasis marker left over would unbalance the parser.
    text = text.replace("*", "")

    def restore(m):
        return f'<font face="Courier" size="8.4">{spans[int(m.group(1))]}</font>'

    return re.sub(r"\x00(\d+)\x00", restore, text)


def markdown_flowables(md, st):
    flow, table, i = [], [], 0
    lines = md.split("\n")

    def flush_table():
        nonlocal table
        if not table:
            return
        widths = []
        rows = [[c.strip() for c in r.strip().strip("|").split("|")] for r in table]
        rows = [r for r in rows if not all(set(c) <= set("-: ") for c in r)]
        for r in rows:
            for j, c in enumerate(r):
                if j >= len(widths):
                    widths.append(0)
                widths[j] = max(widths[j], len(c))
        total = sum(widths) + 3 * len(widths)
        scale = min(1.0, 118 / max(total, 1))
        out = []
        for r in rows:
            cells = []
            for j, c in enumerate(r):
                w = max(6, int(widths[j] * scale))
                c = re.sub(r"[`*]", "", c)
                cells.append(c[:w].ljust(w))
            out.append("  ".join(cells))
        flow.append(Preformatted("\n".join(out), st["mono"]))
        flow.append(Spacer(1, 5))
        table = []

    while i < len(lines):
        ln = lines[i]
        s = ln.strip()
        if s.startswith("|"):
            table.append(ln)
            i += 1
            continue
        flush_table()
        if not s:
            pass
        elif s.startswith("# "):
            flow.append(Paragraph(inline(s[2:]), st["h1"]))
        elif s.startswith("## "):
            flow.append(Paragraph(inline(s[3:]), st["h2"]))
        elif s.startswith("### "):
            flow.append(Paragraph(inline(s[4:]), st["h3"]))
        elif s.startswith("---"):
            flow.append(Spacer(1, 6))
        elif s.startswith("> "):
            flow.append(Paragraph(inline(s[2:]), st["quote"]))
        elif re.match(r"^[-*] ", s):
            body = [s[2:]]
            while i + 1 < len(lines) and lines[i + 1].startswith("  ") and lines[i + 1].strip():
                i += 1
                body.append(lines[i].strip())
            flow.append(Paragraph(inline(" ".join(body)), st["bullet"], bulletText="•"))
        elif re.match(r"^\d+\. ", s):
            body = [re.sub(r"^\d+\. ", "", s)]
            num = s.split(".")[0]
            while i + 1 < len(lines) and lines[i + 1].startswith("   ") and lines[i + 1].strip():
                i += 1
                body.append(lines[i].strip())
            flow.append(Paragraph(inline(" ".join(body)), st["bullet"], bulletText=f"{num}."))
        else:
            body = [s]
            while i + 1 < len(lines) and lines[i + 1].strip() and not re.match(
                r"^(\||#|>|[-*] |\d+\. |---)", lines[i + 1].strip()
            ):
                i += 1
                body.append(lines[i].strip())
            flow.append(Paragraph(inline(" ".join(body)), st["body"]))
        i += 1
    flush_table()
    return flow


def draw_diagram(c, _doc):
    """The claim/evidence map, drawn from the same table as the SVG."""
    c.saveState()
    sx = (PAGE_W - 2 * MARGIN) / 840.0
    scale = min(sx, 0.78)
    ox = MARGIN
    oy = PAGE_H - MARGIN - 20

    def X(x):
        return ox + x * scale

    def Y(y):
        return oy - y * scale

    c.setFont("Helvetica-Bold", 13)
    c.setFillColor(colors.HexColor("#0d2b45"))
    c.drawString(X(0), Y(16), "Figure 1 — Tensor-geometry corpus: claims by evidence tier")
    c.setFont("Helvetica", 7.8)
    c.setFillColor(colors.HexColor("#444444"))
    c.drawString(X(0), Y(32), "Assessed 2026-12-14 for isogeny-labs/crypto PR #8142. "
                              "Tier = evidence available to this session, not mathematical truth.")
    c.setFillColor(colors.HexColor("#b71c1c"))
    c.drawString(X(0), Y(46), "No preprint PDF could be read (FlateDecode binary); "
                              "paper content is from CONTENTS.md abstracts and landing pages only.")

    def centre(cid):
        for cc in CLAIMS:
            if cc[0] == cid:
                return COL_X[cc[4]] + BOX_W / 2, ROW_Y[cc[5]] + BOX_H / 2
        raise KeyError(cid)

    for src, dst, asserted in EDGES:
        x1, y1 = centre(src)
        x2, y2 = centre(dst)
        c.setStrokeColor(colors.HexColor("#546e7a" if asserted else "#b0bec5"))
        c.setLineWidth(1.5 if asserted else 0.9)
        c.setDash([] if asserted else [3, 3])
        c.line(X(x1), Y(y1), X(x2), Y(y2))
    c.setDash([])

    for cid, label, sub, tier, col, row in CLAIMS:
        stroke, fill, _ = TIERS[tier]
        x, y = COL_X[col], ROW_Y[row]
        c.setFillColor(colors.HexColor(fill))
        c.setStrokeColor(colors.HexColor(stroke))
        c.setLineWidth(1.3)
        c.roundRect(X(x), Y(y + BOX_H), BOX_W * scale, BOX_H * scale, 4,
                    stroke=1, fill=1)
        c.setFillColor(colors.HexColor(stroke))
        c.setFont("Helvetica-Bold", 8.4)
        for k, line in enumerate(label.split("\n")):
            c.drawString(X(x + 9), Y(y + 20 + k * 12), line)
        c.setFont("Helvetica-Bold", 7.2)
        c.drawRightString(X(x + BOX_W - 9), Y(y + 18), tier)
        c.setFillColor(colors.HexColor("#555555"))
        c.setFont("Helvetica", 6.4)
        base = y + 20 + len(label.split("\n")) * 12
        for k, line in enumerate(sub.split("\n")):
            c.drawString(X(x + 9), Y(base + k * 8), line)

    ly = 582
    c.setFillColor(colors.HexColor("#111111"))
    c.setFont("Helvetica-Bold", 8.4)
    c.drawString(X(0), Y(ly - 12), "Evidence tier")
    for k, (tier, (stroke, fill, desc)) in enumerate(TIERS.items()):
        yy = ly + k * 16
        c.setFillColor(colors.HexColor(fill))
        c.setStrokeColor(colors.HexColor(stroke))
        c.setLineWidth(1.2)
        c.rect(X(0), Y(yy), 9 * scale, 9 * scale, stroke=1, fill=1)
        c.setFillColor(colors.HexColor("#333333"))
        c.setFont("Helvetica-Bold", 7.2)
        c.drawString(X(16), Y(yy), tier)
        c.setFont("Helvetica", 7.2)
        c.drawString(X(44), Y(yy), desc)

    c.setFillColor(colors.HexColor("#111111"))
    c.setFont("Helvetica-Bold", 8.4)
    c.drawString(X(430), Y(ly - 12), "Dependency arrows")
    c.setStrokeColor(colors.HexColor("#546e7a"))
    c.setLineWidth(1.5)
    c.line(X(430), Y(ly - 2), X(466), Y(ly - 2))
    c.setFillColor(colors.HexColor("#333333"))
    c.setFont("Helvetica", 7.2)
    c.drawString(X(472), Y(ly), "stated in an abstract that was read")
    c.setStrokeColor(colors.HexColor("#b0bec5"))
    c.setLineWidth(0.9)
    c.setDash([3, 3])
    c.line(X(430), Y(ly + 14), X(466), Y(ly + 14))
    c.setDash([])
    c.drawString(X(472), Y(ly + 16), "reconstruction - NOT asserted in any source read")
    c.setFillColor(colors.HexColor("#b71c1c"))
    c.setFont("Helvetica-Oblique", 7.2)
    c.drawString(X(430), Y(ly + 40),
                 "Only one arrow in the circulating graph is asserted by its source: Vojta -> abc.")
    c.restoreState()


def footer(c, doc):
    c.saveState()
    c.setFont("Helvetica", 7)
    c.setFillColor(colors.HexColor("#777777"))
    c.drawString(MARGIN, 11 * mm,
                 "isogeny-labs/crypto - research/tensor_geometry_assessment_20261214 - PR #8142")
    c.drawRightString(PAGE_W - MARGIN, 11 * mm, f"page {doc.page}")
    c.restoreState()


def main():
    st = styles()
    md = (ROOT / "README.md").read_text(encoding="utf-8")
    out = ROOT / "REPORT.pdf"

    doc = BaseDocTemplate(
        str(out), pagesize=A4,
        leftMargin=MARGIN, rightMargin=MARGIN,
        topMargin=MARGIN, bottomMargin=MARGIN,
        title="Tensor-geometry corpus assessment, 2026-12-14",
        author="isogeny-labs/crypto",
    )
    frame = Frame(MARGIN, MARGIN + 5 * mm,
                  PAGE_W - 2 * MARGIN, PAGE_H - 2 * MARGIN - 5 * mm, id="f")
    doc.addPageTemplates([
        PageTemplate(id="fig", frames=[frame],
                     onPage=lambda c, d: (draw_diagram(c, d), footer(c, d))),
        PageTemplate(id="body", frames=[frame], onPage=footer),
    ])

    story = [PageBreak()]
    story += markdown_flowables(md, st)
    doc.build(story)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
