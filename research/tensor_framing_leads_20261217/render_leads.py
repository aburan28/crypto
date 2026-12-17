#!/usr/bin/env python3
"""Document-generation glue for the tensor-framing ECDLP lead proposals.

Emits LEAD_MAP.svg, LEAD_MAP.png and LEADS.pdf. Performs no cryptographic
arithmetic, no measurement and no validation of any claim.

Palette: dataviz categorical slots 1-3 (#257de0, #f47230, #00b894), validated
light-mode all-pairs (lightness band, chroma floor, CVD separation, normal
vision floor all PASS; contrast WARN discharged by direct labels on every
node). Neutral gray marks a closed lead and sits outside the categorical set.
"""
import hashlib, pathlib, subprocess, sys

HERE = pathlib.Path(__file__).resolve().parent
SURFACE, TEXT_1, TEXT_2, RULE = "#ffffff", "#191919", "#666666", "#d4d4d4"
NEUTRAL, BLUE, ORANGE, AQUA = "#9c9c9c", "#257de0", "#f47230", "#00b894"
W, H = 1040, 652

LEADS = [
    ("L1", "LEAD-TEN-pairing-transfer-independent-point", NEUTRAL,
     "Closed in scope",
     "Weil/Tate pairing against an independent point - MOV / Frey-Ruck.",
     "Already priced: B-163 +253.4 bits vs matched rho; controls BN254 +3.2, "
     "BLS12-638 -7.1.",
     "Recorded so it is not re-proposed. No work scheduled."),
    ("L2", "LEAD-TEN-summation-macaulay-tensor-rank", ORANGE,
     "Live - relabelling risk",
     "Macaulay matrix of the Semaev system as a tensor flattening; border rank "
     "vs solving degree.",
     "Constrained by LEAD-ICP-digit-presentation-solving-degree and "
     "MEAS-GB-CG-SUMMATION-DREG-UNDEFINED.",
     "Earns its place only via the preregistered prediction - not via the "
     "reformulation."),
    ("L3", "LEAD-TEN-isogeny-class-contraction-structure", BLUE,
     "Live - the Tier 2 question",
     "CM action of Cl(O) as the tensor; asymmetry must be vertical, between "
     "orders, not horizontal.",
     "Horizontal excluded by JMV expander mixing. Must answer bridge-lemma "
     "Lemma D(b) under H7 first.",
     "The one whose answer is not already partly known."),
    ("L4", "LEAD-TEN-tate-module-frobenius-nonalternating", AQUA,
     "Reframed as a closure",
     "A non-alternating Galois-equivariant form on T_l(E), to escape "
     "e(P,P) = 1.",
     "T_l(E) is rank 2; the blindness is a theorem about rank-2 "
     "representation theory, not a gap.",
     "Prove non-existence on <G> - theorem-shaped, and a Lean target."),
]


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def build_svg():
    p, a = [], None
    out = []
    a = out.append
    a(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
      f'viewBox="0 0 {W} {H}" font-family="Inter, Helvetica, Arial, sans-serif">')
    a(f'<rect width="{W}" height="{H}" fill="{SURFACE}"/>')
    a(f'<text x="40" y="44" font-size="20" font-weight="600" fill="{TEXT_1}">'
      'Tensor-framing ECDLP leads \u2014 status board</text>')
    a(f'<text x="40" y="68" font-size="13" fill="{TEXT_2}">'
      'Proposals only. No experiment run, no PCC id minted, no claim here has '
      'standing. In-repo numbers are [pcc:unverified].</text>')
    a(f'<line x1="40" y1="84" x2="{W-40}" y2="84" stroke="{RULE}" stroke-width="2"/>')

    y, bh = 102, 116
    for tag, lid, col, status, mech, constraint, note in LEADS:
        a(f'<rect x="40" y="{y}" width="{W-80}" height="{bh}" rx="4" '
          f'fill="{col}" fill-opacity="0.07" stroke="{col}" stroke-width="2"/>')
        a(f'<rect x="40" y="{y}" width="5" height="{bh}" rx="2" fill="{col}"/>')
        a(f'<text x="60" y="{y+26}" font-size="13" fill="{TEXT_1}">'
          f'<tspan font-weight="700">{tag}</tspan>  '
          f'<tspan font-family="monospace" font-size="11.5">{esc(lid)}</tspan></text>')
        tw = 9.0 * len(status) + 22
        a(f'<rect x="{W-40-tw-16}" y="{y+12}" width="{tw}" height="22" rx="4" fill="{col}"/>')
        a(f'<text x="{W-40-tw-16+tw/2}" y="{y+27}" font-size="11.5" font-weight="600" '
          f'text-anchor="middle" fill="#ffffff">{esc(status)}</text>')
        for i, ln in enumerate([mech, constraint]):
            a(f'<text x="60" y="{y+50+i*18}" font-size="11.5" fill="{TEXT_2}">{esc(ln)}</text>')
        a(f'<text x="60" y="{y+96}" font-size="11.5" font-style="italic" '
          f'fill="{TEXT_1}">{esc(note)}</text>')
        y += bh + 10

    ly = y + 16
    a(f'<line x1="40" y1="{ly-14}" x2="{W-40}" y2="{ly-14}" stroke="{RULE}" stroke-width="2"/>')
    a(f'<text x="40" y="{ly+12}" font-size="11.5" fill="{TEXT_2}">'
      'Point addition is a rational map and contraction is multilinear, so the group law '
      'does not become a contraction. Each lead rests on a</text>')
    a(f'<text x="40" y="{ly+30}" font-size="11.5" fill="{TEXT_2}">'
      'multilinear object that already exists in the theory, not on "the curve is a tensor". '
      'Raised 2026-12-16/17; see LEADS.md.</text>')
    a('</svg>')
    return "\n".join(out)


def main():
    svg = HERE / "LEAD_MAP.svg"; svg.write_text(build_svg(), encoding="utf-8")
    print(f"wrote {svg.name} ({svg.stat().st_size} bytes)")
    png = HERE / "LEAD_MAP.png"
    subprocess.run(["rsvg-convert", "-w", str(W * 2), "-o", str(png), str(svg)], check=True)
    print(f"wrote {png.name} ({png.stat().st_size} bytes)")
    comb = HERE / "_c.md"
    comb.write_text((HERE / "LEADS.md").read_text(encoding="utf-8") +
                    "\n\n## Status board\n\n![Tensor-framing ECDLP leads, status "
                    "board. Proposals only.](LEAD_MAP.png)\n", encoding="utf-8")
    pdf = HERE / "LEADS.pdf"
    subprocess.run(["pandoc", str(comb), "-o", str(pdf), "--pdf-engine=wkhtmltopdf",
                    "--mathml", "--resource-path", str(HERE), "-c", "style.css",
                    "--embed-resources", "--standalone", "--metadata",
                    "title=Tensor-framing ECDLP leads - proposals",
                    "-V", "margin-top=18mm", "-V", "margin-bottom=18mm",
                    "-V", "margin-left=18mm", "-V", "margin-right=18mm"],
                   check=True, capture_output=True, text=True)
    comb.unlink(); print(f"wrote {pdf.name} ({pdf.stat().st_size} bytes)")
    names = ["README.md", "LEADS.md", "SOURCES.md", "LEAD_MAP.svg", "LEAD_MAP.png",
             "LEADS.pdf", "render_leads.py", "style.css"]
    lines = [f"{hashlib.sha256((HERE/n).read_bytes()).hexdigest()}  {n}"
             for n in names if (HERE / n).exists()]
    (HERE / "SHA256SUMS").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote SHA256SUMS ({len(lines)} entries)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
