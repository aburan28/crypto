#!/usr/bin/env python3
"""Generate the run summary SVG/PNG and RUN_REPORT.pdf (document glue only)."""
from __future__ import annotations
import html
import subprocess
import sys
from pathlib import Path

from PIL import Image
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.platypus import (BaseDocTemplate, Frame, Image as RLImage, PageBreak,
                                PageTemplate)
from reportlab.lib.utils import ImageReader

ROOT = Path(__file__).resolve().parent
STUDY = ROOT.parent.parent
sys.path.insert(0, str(STUDY))
import render_report as rr  # noqa: E402

W, H = 1400, 700
BOXES = [
    (40, 170, 630, 150, "#dbeafe", "#1d4ed8", "L2 — Riemann–Roch L(4O) parity",
     ["T101/T211/T1009, 3 seeds, 16-point bases", "Exact parity 9/9 cells; 0 omitted / 0 extra", "All 6 controls pass", "Caveat: enumeration membership check, not F4/cost; vertical duplicate-x boundary"]),
    (40, 340, 630, 150, "#dbeafe", "#1d4ed8", "L4 — split-S3 pair-root join",
     ["Toy parity 36/36 cases; 1152/1152 pair roots", "Ladder T16/T20/P24a: all 9/9 recoveries per arm", "Field mul+sq ratio >1x vs matched rho in every cell", "Caveat: one T16 group-op ratio 0.72x; single rho variant"]),
    (730, 170, 630, 150, "#dbeafe", "#1d4ed8", "L1 — anchored m=3 APS",
     ["Toy T101/T211/T1009, 3 seeds, anchored + standard arms", "Exact parity 0 failures (9 + 9 cases)", "All 5 controls pass incl. planted B+1=0", "Caveat: ladder/rho/stage-2 not run; standalone standard solver"]),
    (730, 340, 630, 150, "#ffedd5", "#c2410c", "L3 — additive closure / alias quotient",
     ["Full T101/T211/T1009 census, 30 null bases/rep", "T211 ratio 0.185 CI[0,0.346]; T1009 0.081 CI[0.079,0.139]", "T101 1.100 CI[0,1.125] inconclusive; all controls pass", "Caveat: charging changed after first run; both ledgers retained"]),
    (40, 520, 1320, 120, "#ede9fe", "#6d28d9", "Cube-root chase — ambiguity + bounded execution",
     ["“frized” has no established meaning; ranked referents: frozen m=6 campaign, Bernstein–Lange 2012/458, Kaarelson fast-ecdlp.",
      "Ran PR #7867 native crate @9b2a0ab6: 10/10 tests, 129/129 panel, HARD CHECKS PASS, fresh outputs byte-identical; minor README/CLI drift.",
      "All numbers [pcc:unverified]; local exactness and deterministic counters only; no timing, speed, exponent or sub-rho claim."]),
]


def esc(s: str) -> str:
    return html.escape(s, quote=True)


def build_svg() -> str:
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        f'<rect width="{W}" height="{H}" fill="#f8fafc"/>',
        f'<text x="{W/2}" y="44" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="26" font-weight="bold" fill="#0f172a">Prime-field Amadori experiment run — 2026-12-14</text>',
        f'<text x="{W/2}" y="80" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="16" fill="#475569">Local Rust exactness and deterministic operation counts; all results [pcc:unverified]; no timing or speed claim.</text>',
    ]
    for x, y, w, h, fill, stroke, title, lines in BOXES:
        parts.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="10" fill="{fill}" stroke="{stroke}" stroke-width="2"/>')
        parts.append(f'<text x="{x+w/2}" y="{y+28}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="16" font-weight="bold" fill="#111827">{esc(title)}</text>')
        for i, line in enumerate(lines):
            parts.append(f'<text x="{x+16}" y="{y+56+i*21}" font-family="Helvetica,Arial,sans-serif" font-size="12.5" fill="#1f2937">{esc(line)}</text>')
    parts.append(f'<text x="40" y="670" font-family="Helvetica,Arial,sans-serif" font-size="12" fill="#64748b">Raw sources and records: experiments/run_20261214/{{L1,L2,L3,L4,CUBEROOT}}/ — no canonical graph/leaderboard/validation change.</text>')
    parts.append('</svg>')
    return '\n'.join(parts)


def make_pdf():
    from reportlab.platypus import Spacer
    flow = rr.markdown_flow(ROOT / "RUN_REPORT.md")
    flow.append(PageBreak())
    img = RLImage(str(ROOT / "RUN_VISUAL.png"))
    ratio = img.imageHeight / float(img.imageWidth)
    img.drawWidth = rr.CONTENT_W
    img.drawHeight = rr.CONTENT_W * ratio
    flow.append(img)
    out = ROOT / "RUN_REPORT.pdf"
    doc = BaseDocTemplate(str(out), pagesize=A4, leftMargin=rr.MARGIN, rightMargin=rr.MARGIN,
                          topMargin=12 * mm, bottomMargin=12 * mm,
                          title="Prime-field Amadori experiment run and cube-root chase (2026-12-14)")
    frame_p = Frame(rr.MARGIN, 12 * mm, rr.CONTENT_W, rr.PAGE_H - 24 * mm, id="portrait")
    def footer(c, doc):
        c.saveState(); c.setFont("Helvetica", 7); c.setFillColor(colors.HexColor("#64748b"))
        c.drawString(10 * mm, 5 * mm, "Amadori experiment run 2026-12-14 — all results [pcc:unverified]; no timing or speed claims")
        c.drawRightString(rr.PAGE_W - 10 * mm, 5 * mm, f"{doc.page}")
        c.restoreState()
    doc.addPageTemplates([PageTemplate(id="portrait", frames=[frame_p], pagesize=(rr.PAGE_W, rr.PAGE_H), onPage=footer)])
    doc.build(flow)


def main():
    ROOT.joinpath("RUN_VISUAL.svg").write_text(build_svg())
    png = ROOT / "RUN_VISUAL.png"
    subprocess.run(["rsvg-convert", "-w", "1200", "-o", str(png), str(ROOT / "RUN_VISUAL.svg")], check=True)
    Image.open(png).convert("RGB").quantize(colors=16, method=Image.MEDIANCUT, dither=Image.NONE).save(png, optimize=True)
    make_pdf()


if __name__ == "__main__":
    main()
