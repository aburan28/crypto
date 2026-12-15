#!/usr/bin/env python3
"""Deterministic explanatory diagram generator: LEAD_MAP.svg + LEAD_MAP.png.

Document-generation glue only. No curve arithmetic, research measurement, or
claim validation. PNG conversion uses rsvg-convert.
"""
from __future__ import annotations
import html
import subprocess
import textwrap
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parent
W = 1400

HUB = {
    "x": 250, "y": 92, "w": 900, "h": 92, "fill": "#e0e7ff", "stroke": "#3730a3",
    "title": "Baseline: Amadori–Pintore–Sala (APS) one-relation random labeled factor base",
    "lines": [
        "R_i = [u_i]P + [v_i]Q with known labels; solve S_m(x_1,...,x_m)=0 over membership sets V_i;",
        "a signed zero sum gives A P + B Q = O and d = -A/B mod r (APS 2017/609, FFA 2018).",
        "Existing repository studies cover m=3 line/cubic divisor, Split4/Expanded4, label laws, replay and complete-cost protocol.",
    ],
    "title_size": 15, "body_size": 12,
}

RAW_LEFT = [
    ("#dbeafe", "#1d4ed8", "L2  Riemann–Roch divisor APS (priority 1)",
     ["f = A(x)+B(x)y in L(mO): norm N_f(X)=A(X)^2-B(X)^2 f_E(X), degree m, m-1 parameters.",
      "Require N_f | F_V: m=4 parabola divisor H=(aX^2+sX+t)^2-(X^3+aX+b), 3 vars; m=5 degree-5.",
      "Delta: general L(mO) divisor membership beyond m=3 line; recover APS m^m/m! partition loss.",
      "Prediction: exact m=4 root parity with Split4/Expanded4 on 3 toy cells; charged cost <=1.05x everywhere and <0.90x somewhere.",
      "First test: Rust m=4 divisor/remainder roots on p~101,211,1009, 3 seeds, charged ledger."]),
    ("#dbeafe", "#1d4ed8", "L4  APS m=4 split-S3 pair-root hash join (priority 2)",
     ["S4 = Res_Y(S3(x1,x2,Y), S3(x3,x4,Y)); hash quadratic Y-roots of S3 for V1xV2 and V3xV4.",
      "Pair tables ~ (s/4)^2 = Theta(p^{1/2}/16), expected exponent 0.5 (rho), no F4.",
      "Delta: executable non-F4 pair-root join with full charged ledger on 16/20/24-bit ladder.",
      "Prediction: exact Split4/oracle roots; cold cost slope >=0.50 and not below matched rho.",
      "First test: Rust join over Fp/Fp2, 16/20/24-bit ladder, Split4 + enumeration + rho controls."]),
    ("#dbeafe", "#1d4ed8", "L3  Additive-closure labeled factor base (priority 3)",
     ["Close known-labeled points A under addition: F = A union (A+A) union (A+A+A); labels remain exact sums.",
      "Build exact alias row space of construction identities; quotient and count non-alias B!=0 rows.",
      "Delta: no atlas/APS test of additive closure with alias-rank quotient (existing labels only walk).",
      "Prediction: raw zero sums rise, non-alias informative yield ratio <=1.05x random control (alias-only expected).",
      "First test: p~101,211,1009, m=3, exact triple census, alias rank over Zr, 30 random bases/size."]),
    ("#dbeafe", "#1d4ed8", "L1  Anchored-target APS (priority 4)",
     ["Fix one summand to Q (or [k]P): solve S_m(X1..X_{m-1}, x(Q))=0 in m-1 partitions.",
      "Relation gives A P + (B+1) Q = O; recover d = -A/(B+1) when B+1 != 0.",
      "Delta: variable reduction not tested in APS; factor-base size rises s^{m-1}~p; m=3 is 2-var quadratic.",
      "Prediction: complete cost Omega(p^{1/2}) >= matched rho and worse than APS m=3 on ladder cells.",
      "First test: extend native APS builder anchored m=3 on toy fixtures and 16/20/24-bit ladder."]),
]

RAW_RIGHT = [
    ("#ffedd5", "#c2410c", "L5  Deterministic affine-interval coverage audit",
     ["Isolate ingredient (i) of Liu–Zhang–Ren ePrint 2026/3020: small affine-interval factor base with 2m-fold sumset covering E(F_p); Saroha 2026/3145 parameter fix.",
      "Delta: no atlas lead names this construction; lane8/9b only cite papers; independent of OpenAI theorem.",
      "Prediction: toy coverage holds, but practical 8-24-bit interval size exceeds contraction/rho budget.",
      "First test: source-gated Rust exact coverage checker for r~2^12,2^16,2^20 and Saroha parameter check."]),
    ("#fef3c7", "#b45309", "L6  Explicit-index Boolean tensor network for APS",
     ["Replace hashed factor-base membership in Bochum BTN encoding with m binary index variables selecting explicit labeled V_i entries (mux/table lookup) + Boolean addition circuit.",
      "Delta: new explicit-index representation regime under hashed-BTN lead reopen condition.",
      "Prediction: Omega(m s log s) selector edges > matched hashed encoding; no D.1 admission below astronomical b.",
      "First test: desk graph edge/degree count m=3,4 b=16,24,32 vs hashed-audit pins; stop early if not compact."]),
    ("#ede9fe", "#6d28d9", "Cross-cutting prior-art boundary",
     ["Already covered in this repository's APS studies: E1-E5 label/encodings/covers, line divisor, trace reuse, unequal profiles, quartic Split4/Expanded4, replay/measurement, complete-cost protocol.",
      "Closed/exhausted atlas rows: low-degree algebraic membership, representation subset-sum, random coincidence harvest, isogeny transport, Xedni/surfaces, hashed BTN (except new representation L6).",
      "Frozen experiment designs only: no canonical graph/leaderboard change, no experiment run; all statements [pcc:unverified]."]),
]


def wrap_lines(raw_lines, width):
    out = []
    max_chars = max(24, int((width - 26) / 5.8))
    for raw in raw_lines:
        wrapped = textwrap.wrap(raw, width=max_chars, break_long_words=False, break_on_hyphens=False)
        out.extend(wrapped or [""])
    return out


def layout_boxes():
    boxes = []
    left_y = right_y = 250
    for side, raws in ((40, RAW_LEFT), (750, RAW_RIGHT)):
        width = 650 if side == 40 else 610
        y = left_y if side == 40 else right_y
        for fill, stroke, title, raw_lines in raws:
            lines = wrap_lines(raw_lines, width)
            height = max(100, 39 + 16 * len(lines))
            boxes.append((side, y, width, height, fill, stroke, title, lines))
            y += height + 16
        if side == 40:
            left_bottom = y
        else:
            right_bottom = y
    return boxes, max(left_bottom, right_bottom) + 28


LEADS_BOXES, H = layout_boxes()
HEADINGS = [
    (70, 232, "Amadori-esque deltas", "#1e3a8a"),
    (750, 232, "Adjacent prime-field mechanisms, prior-art boundary", "#7c2d12"),
]
ARROWS = []


def esc(s: str) -> str:
    return html.escape(s, quote=True)


def box(x, y, w, h, fill, stroke, title, lines, title_size=14, body_size=10.7):
    out = [
        f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="10" fill="{fill}" stroke="{stroke}" stroke-width="2"/>',
        f'<text x="{x+w/2}" y="{y+24}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="{title_size}" font-weight="bold" fill="#111827">{esc(title)}</text>',
    ]
    for i, line in enumerate(lines):
        out.append(f'<text x="{x+12}" y="{y+45+i*16}" font-family="Helvetica,Arial,sans-serif" font-size="{body_size}" fill="#1f2937">{esc(line)}</text>')
    return out


def arrow(x1, y1, x2, y2, color="#334155", dash=False):
    d = ' stroke-dasharray="6,5"' if dash else ''
    return f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="2"{d} marker-end="url(#arrow)"/>'


def build_svg():
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<defs><marker id="arrow" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto"><path d="M0,0 L8,4 L0,8 z" fill="#334155"/></marker></defs>',
        f'<rect width="{W}" height="{H}" fill="#f8fafc"/>',
        f'<text x="{W/2}" y="42" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="25" font-weight="bold" fill="#0f172a">New prime-field ECDLP leads: Amadori-esque and adjacent mechanisms (2026-12-14)</text>',
        f'<text x="{W/2}" y="68" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="14" fill="#475569">Lead assessment and frozen experiment designs — no measurements, speedups or PCC claims; every box is an unverified proposal [pcc:unverified]. Prior-art atlas snapshot 7c4f0fd480.</text>',
    ]
    parts += box(HUB["x"], HUB["y"], HUB["w"], HUB["h"], HUB["fill"], HUB["stroke"], HUB["title"], HUB["lines"], HUB["title_size"], HUB["body_size"])
    for x, y, text, color in HEADINGS:
        parts.append(f'<text x="{x}" y="{y}" font-family="Helvetica,Arial,sans-serif" font-size="17" font-weight="bold" fill="{color}">{esc(text)}</text>')
    for tb in LEADS_BOXES:
        parts += box(*tb)
    for a in ARROWS:
        parts.append(arrow(*a))
    parts.append('</svg>')
    return '\n'.join(parts)


def main():
    (ROOT / 'LEAD_MAP.svg').write_text(build_svg())
    png = ROOT / 'LEAD_MAP.png'
    subprocess.run(['rsvg-convert', '-w', '1200', '-o', str(png), str(ROOT / 'LEAD_MAP.svg')], check=True)
    # The repository artifact policy moves PNGs above 64 KiB to object storage.
    # Keep this small explanatory diagram tracked by deterministically quantizing
    # it below that threshold; the PDF embeds the vector drawing directly.
    Image.open(png).convert('RGB').quantize(
        colors=16, method=Image.MEDIANCUT, dither=Image.NONE
    ).save(png, optimize=True)


if __name__ == '__main__':
    main()
