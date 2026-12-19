#!/usr/bin/env python3
"""Generate the scale-study run visual (SVG + 150 dpi PNG) and RUN_REPORT.pdf.

Document-generation glue only: hand-authored SVG from the same numbers as
RUN_REPORT.md, rendered with rsvg-convert at 150 dpi, assembled into the PDF
with the study's render_report.py glue (precedent: ../run_20261214/).
All numbers [pcc:unverified]; no timing or speed claim.
"""
from __future__ import annotations
import html
import subprocess
import sys
from pathlib import Path

from PIL import Image
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.platypus import (BaseDocTemplate, Frame, Image as RLImage, PageBreak,
                                PageTemplate)

ROOT = Path(__file__).resolve().parent
STUDY = ROOT.parent.parent
sys.path.insert(0, str(STUDY))
import render_report as rr  # noqa: E402

W, H = 1500, 780
FONT = "Helvetica,Arial,sans-serif"

# ---------------------------------------------------------------- graph A
# Peak RSS vs base size s. Fit (amendment 2): RSS(s) = 9.1 MiB + 277.5 B * s^2/4.
FIT_F_BYTES = 9.1 * 2**20
FIT_B_BYTES = 277.5
GATE_GB = 37.4          # frozen 60-bit gate
CAP_GB = 42.95          # experiments.slice memory.max (effective cap)
BAND = (26.0, 40.0)     # amendment-2 sanity band


def fit_gb(s: float) -> float:
    return (FIT_F_BYTES + FIT_B_BYTES * s * s / 4.0) / 1e9


AX = (80, 100, 640, 540)   # x0, y0, width, height of plot area (graph A)
XMAX, YMAX = 46000.0, 145.0


def ax_x(s: float) -> float:
    return AX[0] + s / XMAX * AX[2]


def ax_y(gb: float) -> float:
    return AX[1] + AX[3] - gb / YMAX * AX[3]


MEASURED_A = [
    (5392, 2.026, "48-bit calib: 1,978,812 KiB"),
    (10784, 8.077, "52-bit probe: 7,887,328 KiB"),
    (21564, 32.255, "56-bit rep0: 31,499,216 KiB"),
    (21564, 32.193, "56-bit rep1: 31,438,664 KiB"),
    (21564, 32.259, "56-bit rep2: 31,502,592 KiB"),
]
PROJECTED_60 = (43116, 128.9)

# ---------------------------------------------------------------- graph B
# cold_total vs attempts_used (56-bit panel, hybrid arm). Per-attempt 7.847 s.
BX = (860, 100, 560, 540)
BXMAX, BYMAX = 24.0, 185.0
PER_ATTEMPT_S = 7.846978


def bx_x(n: float) -> float:
    return BX[0] + n / BXMAX * BX[2]


def bx_y(s: float) -> float:
    return BX[1] + BX[3] - s / BYMAX * BX[3]


MEASURED_B = [
    (8, 62.7758, "rep1: 8 attempts, 62.776 s"),
    (14, 109.8577, "rep0: 14 attempts, 109.858 s"),
    (22, 172.6335, "rep2: 22 attempts, 172.634 s"),
]


def esc(s: str) -> str:
    return html.escape(s, quote=True)


def build_svg() -> str:
    p = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        f'<rect width="{W}" height="{H}" fill="#f8fafc"/>',
        f'<text x="{W/2}" y="42" text-anchor="middle" font-family="{FONT}" font-size="25" font-weight="bold" fill="#0f172a">Amadori (APS) scale study — memory frontier and per-attempt cost, 2026-12-17</text>',
        f'<text x="{W/2}" y="74" text-anchor="middle" font-family="{FONT}" font-size="14.5" fill="#475569">Fixture A3-56 family (deterministic a3 generator); all numbers [pcc:unverified]; host observations and deterministic counters, no speed claim.</text>',
    ]

    # ---- graph A frame
    p.append(f'<rect x="40" y="90" width="720" height="600" rx="10" fill="#ffffff" stroke="#cbd5e1"/>')
    p.append(f'<text x="{AX[0]+AX[2]/2}" y="{AX[1]-38}" text-anchor="middle" font-family="{FONT}" font-size="16.5" font-weight="bold" fill="#111827">Peak RSS vs base size s — two-point fit confirmed at a third point</text>')
    p.append(f'<text x="{AX[0]+AX[2]/2}" y="{AX[1]-18}" text-anchor="middle" font-family="{FONT}" font-size="12" fill="#475569">RSS(s) ≈ 9.1 MiB + 277.5 B × s²/4 (amendment 2, frozen before the panel)</text>')

    # sanity band [26, 40] GB
    p.append(f'<rect x="{AX[0]}" y="{ax_y(BAND[1])}" width="{AX[2]}" height="{ax_y(BAND[0])-ax_y(BAND[1])}" fill="#dcfce7" opacity="0.75"/>')
    p.append(f'<text x="{AX[0]+AX[2]-8}" y="{ax_y(BAND[1])+16}" text-anchor="end" font-family="{FONT}" font-size="11" fill="#166534">sanity band [26, 40] GB</text>')

    # grid + axes
    for gx in range(0, 46001, 10000):
        x = ax_x(gx)
        p.append(f'<line x1="{x}" y1="{AX[1]}" x2="{x}" y2="{AX[1]+AX[3]}" stroke="#e2e8f0"/>')
        p.append(f'<text x="{x}" y="{AX[1]+AX[3]+20}" text-anchor="middle" font-family="{FONT}" font-size="12" fill="#475569">{gx//1000}k</text>')
    for gy in range(0, 141, 20):
        y = ax_y(gy)
        p.append(f'<line x1="{AX[0]}" y1="{y}" x2="{AX[0]+AX[2]}" y2="{y}" stroke="#e2e8f0"/>')
        p.append(f'<text x="{AX[0]-8}" y="{y+4}" text-anchor="end" font-family="{FONT}" font-size="12" fill="#475569">{gy}</text>')
    p.append(f'<line x1="{AX[0]}" y1="{AX[1]+AX[3]}" x2="{AX[0]+AX[2]}" y2="{AX[1]+AX[3]}" stroke="#334155" stroke-width="1.5"/>')
    p.append(f'<line x1="{AX[0]}" y1="{AX[1]}" x2="{AX[0]}" y2="{AX[1]+AX[3]}" stroke="#334155" stroke-width="1.5"/>')
    p.append(f'<text x="{AX[0]+AX[2]/2}" y="{AX[1]+AX[3]+44}" text-anchor="middle" font-family="{FONT}" font-size="13.5" fill="#1f2937">base size s (table half-width)</text>')
    p.append(f'<text x="{AX[0]-46}" y="{AX[1]+AX[3]/2}" text-anchor="middle" font-family="{FONT}" font-size="13.5" fill="#1f2937" transform="rotate(-90 {AX[0]-46} {AX[1]+AX[3]/2})">peak RSS (GB, decimal)</text>')

    # gate + cap lines
    p.append(f'<line x1="{AX[0]}" y1="{ax_y(GATE_GB)}" x2="{AX[0]+AX[2]}" y2="{ax_y(GATE_GB)}" stroke="#dc2626" stroke-width="1.6" stroke-dasharray="7,5"/>')
    p.append(f'<text x="{AX[0]+8}" y="{ax_y(GATE_GB)-6}" font-family="{FONT}" font-size="11.5" fill="#dc2626">frozen gate 37.4 GB</text>')
    p.append(f'<line x1="{AX[0]}" y1="{ax_y(CAP_GB)}" x2="{AX[0]+AX[2]}" y2="{ax_y(CAP_GB)}" stroke="#ea580c" stroke-width="1.6" stroke-dasharray="3,4"/>')
    p.append(f'<text x="{AX[0]+8}" y="{ax_y(CAP_GB)-6}" font-family="{FONT}" font-size="11.5" fill="#ea580c">effective cap 42.95 GB (cgroup)</text>')

    # fit curve (sampled)
    pts = []
    s = 0.0
    while fit_gb(s) <= YMAX - 2:
        pts.append(f"{ax_x(s):.1f},{ax_y(fit_gb(s)):.1f}")
        s += 200.0
    p.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="#2563eb" stroke-width="2.4"/>')
    p.append(f'<text x="{ax_x(30000):.0f}" y="{ax_y(fit_gb(30000))-12:.0f}" font-family="{FONT}" font-size="12.5" fill="#2563eb">fit: 9.1 MiB + 277.5 B·s²/4</text>')

    # measured points
    for s_, gb, label in MEASURED_A:
        x, y = ax_x(s_), ax_y(gb)
        p.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5.5" fill="#b91c1c" stroke="#7f1d1d" stroke-width="1.2"/>')
    p.append(f'<text x="{ax_x(5392)-6:.0f}" y="{ax_y(2.026)+22:.0f}" text-anchor="end" font-family="{FONT}" font-size="11.5" fill="#7f1d1d">48-bit: 2.03 GB (fit +0.01%)</text>')
    p.append(f'<text x="{ax_x(10784)-8:.0f}" y="{ax_y(8.077)+4:.0f}" text-anchor="end" font-family="{FONT}" font-size="11.5" fill="#7f1d1d">52-bit: 8.08 GB (+0.01%)</text>')
    p.append(f'<text x="{ax_x(21564)+12:.0f}" y="{ax_y(32.3)-14:.0f}" font-family="{FONT}" font-size="11.5" fill="#7f1d1d">56-bit panel ×3: 32.19–32.26 GB</text>')
    p.append(f'<text x="{ax_x(21564)+12:.0f}" y="{ax_y(32.3)+2:.0f}" font-family="{FONT}" font-size="11.5" fill="#7f1d1d">(+0.03% … +0.24% of fit)</text>')

    # 60-bit projection (blocked)
    x60, y60 = ax_x(PROJECTED_60[0]), ax_y(PROJECTED_60[1])
    p.append(f'<circle cx="{x60:.1f}" cy="{y60:.1f}" r="6.5" fill="#ffffff" stroke="#7c3aed" stroke-width="2.2"/>')
    p.append(f'<text x="{x60-10:.0f}" y="{y60+5:.0f}" text-anchor="end" font-family="{FONT}" font-size="11.5" fill="#7c3aed">60-bit projected 128.9 GB —</text>')
    p.append(f'<text x="{x60-10:.0f}" y="{y60+21:.0f}" text-anchor="end" font-family="{FONT}" font-size="11.5" fill="#7c3aed">K-B: gate closed, blocked</text>')

    # ---- graph B frame
    p.append(f'<rect x="800" y="90" width="660" height="600" rx="10" fill="#ffffff" stroke="#cbd5e1"/>')
    p.append(f'<text x="{BX[0]+BX[2]/2}" y="{BX[1]-38}" text-anchor="middle" font-family="{FONT}" font-size="16.5" font-weight="bold" fill="#111827">Hybrid cold_total vs attempts — 56-bit panel (P2)</text>')
    p.append(f'<text x="{BX[0]+BX[2]/2}" y="{BX[1]-18}" text-anchor="middle" font-family="{FONT}" font-size="12" fill="#475569">deterministic counted cold cost; per-attempt 7.847 s in all replicates</text>')

    for gx in range(0, 25, 4):
        x = bx_x(gx)
        p.append(f'<line x1="{x}" y1="{BX[1]}" x2="{x}" y2="{BX[1]+BX[3]}" stroke="#e2e8f0"/>')
        p.append(f'<text x="{x}" y="{BX[1]+BX[3]+20}" text-anchor="middle" font-family="{FONT}" font-size="12" fill="#475569">{gx}</text>')
    for gy in range(0, 181, 30):
        y = bx_y(gy)
        p.append(f'<line x1="{BX[0]}" y1="{y}" x2="{BX[0]+BX[2]}" y2="{y}" stroke="#e2e8f0"/>')
        p.append(f'<text x="{BX[0]-8}" y="{y+4}" text-anchor="end" font-family="{FONT}" font-size="12" fill="#475569">{gy}</text>')
    p.append(f'<line x1="{BX[0]}" y1="{BX[1]+BX[3]}" x2="{BX[0]+BX[2]}" y2="{BX[1]+BX[3]}" stroke="#334155" stroke-width="1.5"/>')
    p.append(f'<line x1="{BX[0]}" y1="{BX[1]}" x2="{BX[0]}" y2="{BX[1]+BX[3]}" stroke="#334155" stroke-width="1.5"/>')
    p.append(f'<text x="{BX[0]+BX[2]/2}" y="{BX[1]+BX[3]+44}" text-anchor="middle" font-family="{FONT}" font-size="13.5" fill="#1f2937">attempts_used</text>')
    p.append(f'<text x="{BX[0]-46}" y="{BX[1]+BX[3]/2}" text-anchor="middle" font-family="{FONT}" font-size="13.5" fill="#1f2937" transform="rotate(-90 {BX[0]-46} {BX[1]+BX[3]/2})">cold_total (s)</text>')

    # fit line through origin
    p.append(f'<line x1="{bx_x(0):.1f}" y1="{bx_y(0):.1f}" x2="{bx_x(23):.1f}" y2="{bx_y(23*PER_ATTEMPT_S):.1f}" stroke="#2563eb" stroke-width="2.4"/>')
    p.append(f'<text x="{bx_x(15.5):.0f}" y="{bx_y(15.5*PER_ATTEMPT_S)-14:.0f}" font-family="{FONT}" font-size="12.5" fill="#2563eb">slope 7.847 s/attempt ∈ P2 band [5, 200] s</text>')

    for n, s_, label in MEASURED_B:
        x, y = bx_x(n), bx_y(s_)
        p.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5.5" fill="#b91c1c" stroke="#7f1d1d" stroke-width="1.2"/>')
    p.append(f'<text x="{bx_x(8)+12:.0f}" y="{bx_y(62.78)+16:.0f}" font-family="{FONT}" font-size="11.5" fill="#7f1d1d">rep1: 8 × 7.847 s</text>')
    p.append(f'<text x="{bx_x(14)+12:.0f}" y="{bx_y(109.86)+2:.0f}" font-family="{FONT}" font-size="11.5" fill="#7f1d1d">rep0: 14 × 7.847 s</text>')
    p.append(f'<text x="{bx_x(22)-10:.0f}" y="{bx_y(172.63)+18:.0f}" text-anchor="end" font-family="{FONT}" font-size="11.5" fill="#7f1d1d">rep2: 22 × 7.847 s</text>')

    p.append(f'<text x="{BX[0]+8}" y="{BX[1]+BX[3]-14}" font-family="{FONT}" font-size="11.5" fill="#475569">join-arm parity |hybrid−join| ≤ 1.6 µs (~1e-8 rel) — descriptive;</text>')
    p.append(f'<text x="{BX[0]+8}" y="{BX[1]+BX[3]-32}" font-family="{FONT}" font-size="11.5" fill="#475569">wall is pair-table build, outside cold_total; median wall 2:01:06 &gt; 2 h clause (+0.9%, recorded)</text>')

    p.append(f'<text x="40" y="712" font-family="{FONT}" font-size="12" fill="#64748b">Sources: runs/scale-20261217/{{probe48,probe,panel/rep0..2}}/ sealed records + time -v logs; EXP-AMO-SCALE-PROTOCOL.md amendments 1–2; run report RUN_REPORT.md (PDF alongside).</text>')
    p.append(f'<text x="40" y="732" font-family="{FONT}" font-size="12" fill="#64748b">Frontier verdict: F1 holds, K-A no, K-B fires → 56-bit frontier declared; 60/64-bit blocked pending space-reduced tables. All numbers [pcc:unverified]; no speed claim.</text>')
    p.append('</svg>')
    return '\n'.join(p)


def make_png() -> Path:
    svg = ROOT / "RUN_VISUAL.svg"
    svg.write_text(build_svg())
    png = ROOT / "RUN_VISUAL.png"
    # 150 dpi render of the same source: SVG px are 1/96 in, so width
    # 1500 px -> 1500/96*150 = 2344 px (explicit size beats --dpi flags).
    subprocess.run(["rsvg-convert", "-w", "2344", "-h", "1219",
                    "-o", str(png), str(svg)], check=True)
    return png


def make_pdf() -> None:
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
                          title="Amadori (APS) scale study run report (2026-12-17)")
    frame_p = Frame(rr.MARGIN, 12 * mm, rr.CONTENT_W, rr.PAGE_H - 24 * mm, id="portrait")

    def footer(c, doc):
        c.saveState(); c.setFont("Helvetica", 7); c.setFillColor(colors.HexColor("#64748b"))
        c.drawString(10 * mm, 5 * mm, "Amadori (APS) scale study 2026-12-17 — all results [pcc:unverified]; no timing or speed claims")
        c.drawRightString(rr.PAGE_W - 10 * mm, 5 * mm, f"{doc.page}")
        c.restoreState()

    doc.addPageTemplates([PageTemplate(id="portrait", frames=[frame_p],
                                       pagesize=(rr.PAGE_W, rr.PAGE_H), onPage=footer)])
    doc.build(flow)


def main():
    png = make_png()
    im = Image.open(png)
    print(f"RUN_VISUAL.svg + RUN_VISUAL.png ({im.width}x{im.height} px, 150 dpi)")
    make_pdf()
    print("RUN_REPORT.pdf written")


if __name__ == "__main__":
    main()