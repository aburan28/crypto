#!/usr/bin/env python3
"""Document-generation glue for the December 2026 number-theory claims assessment.

Emits RELEVANCE.svg, RELEVANCE.png and REPORT.pdf. Performs no cryptographic
arithmetic, no measurement and no validation of any claim.

Palette: dataviz ordinal blue ramp, steps 250 and 550, validated light-mode
(one hue, monotone L, adjacent dL >= 0.06, light end 2.06:1 vs surface).
Neutral gray is the "absent" ink and sits outside the ramp by design.
"""
import hashlib
import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent

SURFACE = "#ffffff"
TEXT_1 = "#191919"
TEXT_2 = "#666666"
RULE = "#d4d4d4"
NEUTRAL = "#9c9c9c"
BEAR_LO = "#84b9f3"   # ordinal step 250 - thin channel
BEAR_HI = "#1b64be"   # ordinal step 550 - hypothesis discharge

W, H = 1040, 716

CLAIMS = [
    ("C1", "Transcendence of e+\u03c0 and relatives", "none"),
    ("C2", "Schanuel's conjecture", "none"),
    ("C3", "e^(i\u03c0) = \u22121 the only relation", "none"),
    ("C4", "abc, tower-of-twos threshold", "none"),
    ("C5", "Odd zeta values independent", "none"),
    ("C6", "ERH for Dedekind zeta functions", "hi"),
    ("C7", "Matrix multiplication n^(9/4)", "lo"),
]

ROW_Y = [116, 162, 208, 254, 300, 386, 496]
ROW_H = 34
COL_X, COL_W = 40, 300
TGT_X, TGT_W = 600, 400

TARGETS = {
    "none": (110, 230, NEUTRAL, "No bearing on this repository",
             ["Characteristic-0 transcendence, or a threshold with no",
              "computational content at 256-1024 bits. No lead, benchmark,",
              "leaderboard row, factor-base or solver choice is affected."]),
    "hi": (376, 100, BEAR_HI, "Hypothesis discharge only",
           ["JMV expander bound - overhead only in the bridge lemma;",
            "P-256 class number interval. Removes an asterisk.",
            "No exponent, measured cost or row changes."]),
    "lo": (486, 100, BEAR_LO, "Thin channel, non-dominant",
           ["Block Wiedemann Beckermann-Labahn coefficient step is",
            "dense polynomial-matrix work where omega enters, but",
            "SpMV passes dominate at the dimensions in use."]),
}


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def build_svg():
    p = []
    a = p.append
    a(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
      f'viewBox="0 0 {W} {H}" font-family="Inter, Helvetica, Arial, sans-serif">')
    a(f'<rect width="{W}" height="{H}" fill="{SURFACE}"/>')
    a(f'<text x="40" y="44" font-size="20" font-weight="600" fill="{TEXT_1}">'
      'Claimed December 2026 number-theory results against this lab\'s threads</text>')
    a(f'<text x="40" y="68" font-size="13" fill="{TEXT_2}">'
      'Every claim is an unverified external assertion [pcc:unverified]. '
      'Bearing is on hypotheses, not on measured cost.</text>')
    a(f'<line x1="40" y1="84" x2="{W-40}" y2="84" stroke="{RULE}" stroke-width="2"/>')

    for y0, h, col, head, lines in TARGETS.values():
        a(f'<rect x="{TGT_X}" y="{y0}" width="{TGT_W}" height="{h}" rx="4" '
          f'fill="{col}" fill-opacity="0.10" stroke="{col}" stroke-width="2"/>')
        a(f'<rect x="{TGT_X}" y="{y0}" width="5" height="{h}" rx="2" fill="{col}"/>')
        block = 24 + 17 * len(lines)
        ty = y0 + (h - block) / 2 + 16
        a(f'<text x="{TGT_X+18}" y="{ty}" font-size="13.5" font-weight="600" '
          f'fill="{TEXT_1}">{esc(head)}</text>')
        for i, ln in enumerate(lines):
            a(f'<text x="{TGT_X+18}" y="{ty+24+i*17}" font-size="11.5" '
              f'fill="{TEXT_2}">{esc(ln)}</text>')

    for (cid, label, bearing), y in zip(CLAIMS, ROW_Y):
        ty0, th, col, _, _ = TARGETS[bearing]
        a(f'<rect x="{COL_X}" y="{y}" width="{COL_W}" height="{ROW_H}" rx="4" '
          f'fill="{SURFACE}" stroke="{col}" stroke-width="2"/>')
        a(f'<rect x="{COL_X}" y="{y}" width="5" height="{ROW_H}" rx="2" fill="{col}"/>')
        a(f'<text x="{COL_X+18}" y="{y+22}" font-size="12.5" fill="{TEXT_1}">'
          f'<tspan font-weight="600">{cid}</tspan>  {esc(label)}</text>')
        sx, sy = COL_X + COL_W, y + ROW_H / 2
        tgt_y = ty0 + th / 2
        mid = (sx + TGT_X) / 2
        a(f'<path d="M {sx} {sy} C {mid} {sy}, {mid} {tgt_y}, {TGT_X-9} {tgt_y}" '
          f'fill="none" stroke="{col}" stroke-width="2" '
          f'stroke-opacity="{0.45 if bearing == "none" else 0.95}"/>')
        a(f'<circle cx="{TGT_X-9}" cy="{tgt_y}" r="3.5" fill="{col}"/>')

    ly = 630
    a(f'<line x1="40" y1="{ly-18}" x2="{W-40}" y2="{ly-18}" stroke="{RULE}" stroke-width="2"/>')
    for i, (col, name) in enumerate([(NEUTRAL, "No bearing"),
                                     (BEAR_LO, "Thin channel"),
                                     (BEAR_HI, "Hypothesis discharge")]):
        x = 40 + i * 215
        a(f'<rect x="{x}" y="{ly}" width="13" height="13" rx="3" fill="{col}"/>')
        a(f'<text x="{x+21}" y="{ly+11}" font-size="12" fill="{TEXT_1}">{esc(name)}</text>')
    a(f'<text x="40" y="{ly+40}" font-size="11.5" fill="{TEXT_2}">'
      'Not a measured performance chart. Every edge is a bearing-on-hypotheses judgement '
      'made in REPORT.md, not a measurement.</text>')
    a(f'<text x="40" y="{ly+59}" font-size="11.5" fill="{TEXT_2}">'
      'Source: J. Baez, "New Number Theory Results", Azimuth, 2026-12-13, reporting '
      'claims published 2026-12-11. Assessment 2026-12-16.</text>')
    a('</svg>')
    return "\n".join(p)


def main():
    svg = HERE / "RELEVANCE.svg"
    svg.write_text(build_svg(), encoding="utf-8")
    print(f"wrote {svg.name} ({svg.stat().st_size} bytes)")

    png = HERE / "RELEVANCE.png"
    subprocess.run(["rsvg-convert", "-w", str(W * 2), "-o", str(png), str(svg)], check=True)
    print(f"wrote {png.name} ({png.stat().st_size} bytes)")

    combined = HERE / "_combined.md"
    body = (HERE / "REPORT.md").read_text(encoding="utf-8")
    body += (
        "\n\n## 8. Figure\n\n"
        "![Claimed results against this lab's threads. Every claim is an unverified "
        "external assertion; bearing is on hypotheses, not on measured cost."
        "](RELEVANCE.png)\n"
    )
    combined.write_text(body, encoding="utf-8")
    pdf = HERE / "REPORT.pdf"
    subprocess.run(
        ["pandoc", str(combined), "-o", str(pdf), "--pdf-engine=wkhtmltopdf",
         "--mathml", "--metadata", "title=December 2026 AI-claimed number theory "
         "results - assessment", "--resource-path", str(HERE), "-c", "style.css", "--embed-resources",
         "--standalone",
         "-V", "margin-top=18mm", "-V", "margin-bottom=18mm",
         "-V", "margin-left=18mm", "-V", "margin-right=18mm"],
        check=True, capture_output=True, text=True)
    combined.unlink()
    print(f"wrote {pdf.name} ({pdf.stat().st_size} bytes)")

    names = ["README.md", "REPORT.md", "SOURCES.md", "RELEVANCE.svg",
             "RELEVANCE.png", "REPORT.pdf", "render_report.py", "style.css"]
    lines = []
    for n in names:
        f = HERE / n
        if f.exists():
            lines.append(f"{hashlib.sha256(f.read_bytes()).hexdigest()}  {n}")
    (HERE / "SHA256SUMS").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote SHA256SUMS ({len(lines)} entries)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
