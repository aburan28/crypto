#!/usr/bin/env python3
"""Render the Protocol 019 censored-run diagram and source-linked PDF."""

from __future__ import annotations

from pathlib import Path
from xml.sax.saxutils import escape

from reportlab import rl_config

rl_config.invariant = 1

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import (
    KeepTogether,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

ROOT = Path(__file__).resolve().parent
SOURCE = "f9ddff87a4983d4f0718d29d9a7921b095a34ae7"
RUN = "48691431464"

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
pdfmetrics.registerFont(TTFont("DejaVu-Bold", "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"))
pdfmetrics.registerFont(TTFont("DejaVuMono", "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf"))
pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu-Bold")

STAGES = [
    ("Exact merged source", "PASS", "main @ f9ddff87a498..."),
    ("Build + zero-source controls", "PASS", "3/3 + 10/10 + 71/71"),
    ("Bundle restored + byte matched", "PASS", "55 bundle / 95 Git objects"),
    ("OIDC subject assertion", "FAIL", "actual != frozen expected"),
    ("Credentials / checkpoint / budget", "SKIP", "pre-spend gate not crossed"),
    ("Image / EKS Job / pod", "SKIP", "nothing launched"),
    ("Candidate / random / toy arms", "ZERO", "0 / 0 / 0 invocations"),
    ("Scientific verdict", "CENSORED", "no observation"),
]


def render_svg() -> None:
    width, height = 1180, 720
    x, y0, box_w, box_h, gap = 75, 130, 1030, 58, 18
    fills = {"PASS": "#dcefe8", "FAIL": "#f7d7d7", "SKIP": "#eeeeee", "ZERO": "#fff0cf", "CENSORED": "#eadff4"}
    strokes = {"PASS": "#237a57", "FAIL": "#b33a3a", "SKIP": "#777777", "ZERO": "#a86b00", "CENSORED": "#68448a"}
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<style>text{font-family:Helvetica,Arial,sans-serif}.title{font-size:28px;font-weight:700}.sub{font-size:15px;fill:#555}.label{font-size:18px;font-weight:700}.detail{font-size:15px;fill:#333}.badge{font-size:14px;font-weight:700}</style>',
        '<text x="590" y="46" text-anchor="middle" class="title">Protocol 019 gate waterfall</text>',
        '<text x="590" y="76" text-anchor="middle" class="sub">One frozen main-only dispatch · run 48691431464 · no rerun</text>',
    ]
    for i, (label, state, detail) in enumerate(STAGES):
        y = y0 + i * (box_h + gap)
        if i:
            out.append(f'<line x1="590" y1="{y-gap}" x2="590" y2="{y}" stroke="#9aa0a6" stroke-width="3"/>')
            out.append(f'<polygon points="583,{y-8} 597,{y-8} 590,{y}" fill="#9aa0a6"/>')
        out.append(f'<rect x="{x}" y="{y}" width="{box_w}" height="{box_h}" rx="10" fill="{fills[state]}" stroke="{strokes[state]}" stroke-width="2"/>')
        out.append(f'<text x="105" y="{y+35}" class="label">{escape(label)}</text>')
        out.append(f'<text x="640" y="{y+35}" text-anchor="middle" class="detail">{escape(detail)}</text>')
        out.append(f'<rect x="965" y="{y+13}" width="110" height="32" rx="16" fill="{strokes[state]}"/>')
        out.append(f'<text x="1020" y="{y+35}" text-anchor="middle" fill="#fff" class="badge">{state}</text>')
    out.append('</svg>')
    (ROOT / "gate-waterfall.svg").write_text("\n".join(out) + "\n")


def stage_table() -> Table:
    data = [["Gate", "State", "Evidence"]] + [[a, b, c] for a, b, c in STAGES]
    table = Table(data, colWidths=[2.45 * inch, 0.9 * inch, 3.45 * inch], repeatRows=1)
    table.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#243447")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "DejaVu-Bold"),
        ("FONTNAME", (0, 1), (-1, -1), "DejaVu"),
        ("FONTNAME", (1, 1), (1, -1), "DejaVu-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 8.5),
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#b7c0c8")),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f5f7f8")]),
        ("ALIGN", (1, 1), (1, -1), "CENTER"),
        ("TOPPADDING", (0, 0), (-1, -1), 5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
    ]))
    return table


def render_pdf() -> None:
    styles = getSampleStyleSheet()
    for style in styles.byName.values():
        style.fontName = "DejaVu"
    styles["Title"].fontName = "DejaVu-Bold"
    styles["Heading1"].fontName = "DejaVu-Bold"
    styles["Heading2"].fontName = "DejaVu-Bold"
    styles.add(ParagraphStyle(name="CenterSmall", parent=styles["BodyText"], alignment=TA_CENTER, fontSize=9, textColor=colors.HexColor("#555555")))
    styles["Title"].fontSize = 22
    styles["Title"].leading = 28
    styles["Title"].spaceAfter = 10
    styles["Heading1"].fontSize = 15
    styles["Heading2"].fontSize = 12
    styles["BodyText"].fontSize = 9.5
    styles["BodyText"].leading = 13
    styles.add(ParagraphStyle(name="Subtitle", parent=styles["Heading1"], alignment=TA_CENTER, fontSize=14, leading=18, spaceAfter=8))
    doc = SimpleDocTemplate(
        str(ROOT / "REPORT.pdf"),
        pagesize=letter,
        rightMargin=0.55 * inch,
        leftMargin=0.55 * inch,
        topMargin=0.55 * inch,
        bottomMargin=0.55 * inch,
        title="Protocol 019 qualified dispatch: censored before scientific launch",
        author="isogeny-labs/crypto research record",
        subject=f"GitHub Actions run {RUN}",
    )
    story = [
        Paragraph("Protocol 019 qualified dispatch", styles["Title"]),
        Paragraph("Censored before scientific launch", styles["Subtitle"]),
        Paragraph(f"Run {RUN} · source {SOURCE} · one frozen dispatch · no rerun", styles["CenterSmall"]),
        Spacer(1, 12),
        Paragraph("Result", styles["Heading1"]),
        Paragraph(
            "The exact-source build passed, but the experiment stopped at its pre-spend OIDC-subject assertion. "
            "The observed GitHub subject was <font name='DejaVuMono'>repo:isogeny-labs/crypto:ref:refs/heads/main</font>; "
            "the frozen workflow expected a nonstandard repository-ID-decorated string. The classification is "
            "<b>CENSORED_PRESPEND_OIDC_SUBJECT_MISMATCH</b>. This is no scientific observation, not a positive or "
            "negative kernel-incidence result.", styles["BodyText"]),
        Spacer(1, 10),
        stage_table(),
        Spacer(1, 10),
        Paragraph("The failed gate preceded AWS credentials, checkpointing, live budget and pool admission, image publication, EKS submission, pod creation, and all scientific arms.", styles["BodyText"]),
        PageBreak(),
        Paragraph("Candidate and controls", styles["Heading1"]),
        Paragraph("Every frozen scientific arm is retained as NOT_INVOKED. Build-only tests are custody controls and do not replace an arm.", styles["BodyText"]),
        Spacer(1, 8),
        Table([
            ["Arm family", "Role", "msolve calls", "Status"],
            ["candidate-A / candidate-B", "curve-derived candidate + A/A", "0", "NOT_INVOKED"],
            ["random-A / random-B", "support-matched random + A/A", "0", "NOT_INVOKED"],
            ["toy-A / toy-B", "exhaustive planted toy + A/A", "0", "NOT_INVOKED"],
        ], colWidths=[1.75*inch, 2.35*inch, 1.0*inch, 1.65*inch], style=TableStyle([
            ("BACKGROUND", (0,0), (-1,0), colors.HexColor("#243447")),
            ("TEXTCOLOR", (0,0), (-1,0), colors.white),
            ("FONTNAME", (0,0), (-1,0), "DejaVu-Bold"),
            ("FONTNAME", (0,1), (-1,-1), "DejaVu"),
            ("GRID", (0,0), (-1,-1), 0.35, colors.HexColor("#b7c0c8")),
            ("FONTSIZE", (0,0), (-1,-1), 8.5),
            ("VALIGN", (0,0), (-1,-1), "MIDDLE"),
            ("ALIGN", (2,1), (2,-1), "CENTER"),
            ("TOPPADDING", (0,0), (-1,-1), 6),
            ("BOTTOMPADDING", (0,0), (-1,-1), 6),
        ])),
        Spacer(1, 14),
        Paragraph("Independent build custody", styles["Heading1"]),
        Paragraph(
            "The retained build ZIP matched GitHub's SHA-256. Its transport checksum passed; 55/55 bundle entries and "
            "95/95 exact Git objects matched; before/after source snapshots were identical; all 17 refreeze links passed; "
            "producer tests were 3/3, verifier tests 10/10, msolve tests 71/71, both Clippy checks passed, and the custody "
            "decision was AUDIT_PASS. Build metadata records scientific_run_executed:false.", styles["BodyText"]),
        Spacer(1, 10),
        Paragraph("Artifact custody", styles["Heading1"]),
        Paragraph(
            "Build artifact 16475894257: 34,614,719 bytes, SHA-256 f0f636997ad4c2693643c9b8ec19b171a103b07caa8aed03022177f6f2e8c98c. "
            "Evidence artifact 16476268831: 865 bytes, SHA-256 248521d341d7c6ecce187d8c60ebfdedf9bc5ad2033c74c99313ad3357c8503a. "
            "The evidence ZIP contains only the 677-byte OIDC claim document.", styles["BodyText"]),
        PageBreak(),
        Paragraph("Requirement-to-evidence status", styles["Heading1"]),
        Table([
            ["Requirement", "Status", "Evidence"],
            ["One exact main-only dispatch", "VERIFIED", "run 48691431464"],
            ["Exact frozen source closure", "VERIFIED", "BUILD_AUDIT.json"],
            ["Inspect every retained artifact", "VERIFIED", "ARTIFACTS.json"],
            ["Pass OIDC subject gate", "FAILED CLOSED", "oidc-claims.json"],
            ["Candidate A/A", "NOT OBSERVED", "0 invocations"],
            ["Random-control A/A", "NOT OBSERVED", "0 invocations"],
            ["Toy-control A/A", "NOT OBSERVED", "0 invocations"],
            ["Independent science replay", "NOT OBSERVED", "no payload"],
            ["No rerun / fitted replacement", "VERIFIED", "dispatch count 1"],
        ], colWidths=[2.85*inch, 1.25*inch, 2.65*inch], repeatRows=1, style=TableStyle([
            ("BACKGROUND", (0,0), (-1,0), colors.HexColor("#243447")),
            ("TEXTCOLOR", (0,0), (-1,0), colors.white),
            ("FONTNAME", (0,0), (-1,0), "DejaVu-Bold"),
            ("FONTNAME", (0,1), (-1,-1), "DejaVu"),
            ("FONTNAME", (1,1), (1,-1), "DejaVu-Bold"),
            ("GRID", (0,0), (-1,-1), 0.35, colors.HexColor("#b7c0c8")),
            ("FONTSIZE", (0,0), (-1,-1), 8.5),
            ("VALIGN", (0,0), (-1,-1), "MIDDLE"),
            ("ROWBACKGROUNDS", (0,1), (-1,-1), [colors.white, colors.HexColor("#f5f7f8")]),
            ("TOPPADDING", (0,0), (-1,-1), 5),
            ("BOTTOMPADDING", (0,0), (-1,-1), 5),
        ])),
        Spacer(1, 14),
        Paragraph("Decision boundary", styles["Heading1"]),
        Paragraph(
            "Protocol 019 permits no rerun and no fitted replacement. None was issued. A corrected identity contract "
            "would require a separately frozen successor rather than a replacement result. No metric, timing, speed, "
            "subexponential, scalar-recovery, complete-ECDLP, or candidate-versus-control claim is admitted. With no "
            "graphable scientific observation, canonical performance charts and leaderboards remain unchanged.", styles["BodyText"]),
        Spacer(1, 14),
        KeepTogether([
            Paragraph("Machine-readable sources", styles["Heading2"]),
            Paragraph("ARTIFACTS.json · BUILD_AUDIT.json · RESULT.json · VALIDATION.json · receipts/oidc-claims.json", styles["BodyText"]),
            Paragraph("Repository: isogeny-labs/crypto · result PR #7769", styles["BodyText"]),
        ]),
    ]
    doc.build(story)


if __name__ == "__main__":
    render_svg()
    render_pdf()
