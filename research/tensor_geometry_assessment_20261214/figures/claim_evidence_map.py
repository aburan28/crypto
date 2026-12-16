#!/usr/bin/env python3
"""Lay out the claim/evidence map for the 2026-12-14 tensor-geometry assessment.

Layout only: this script plots statuses that were recorded by hand in
``CLAIMS`` from the sources listed in the report. It computes no result.
(AGENTS.md "Implementation language: no Python"; research-visuals skill,
"Python here only lays out what was recorded".)

Emits figures/claim-evidence-map.svg.
"""

from pathlib import Path

# Evidence tiers, as defined in README.md section 2.
TIERS = {
    "T-A": ("#1b5e20", "#e8f5e9", "independently reproved (human-authored papers)"),
    "T-B": ("#33691e", "#f1f8e9", "Lean re-run by a named outside expert"),
    "T-C": ("#e65100", "#fff3e0", "Lean exists, unchecked against the paper"),
    "T-D": ("#b71c1c", "#ffebee", "preprint assertion only"),
    "T-E": ("#424242", "#f5f5f5", "social claim, untraced to a paper"),
}

# (id, label, sublabel, tier, column, row)
CLAIMS = [
    ("omega_ub", "ω ≤ 9/4", "upper bound, every field", "T-A", 0, 0),
    ("omega_eq", "ω = 9/4 exactly", "lower bound; restricted\ncircuit model", "T-C", 0, 1),
    ("etg", "Euclidean tensor\ngeometry", "family 379, Nov 24", "T-C", 0, 2),
    ("atg", "Arithmetic tensor\ngeometry", "family 382, Dec 11\nwire-capacity bound", "T-C", 1, 0),
    ("erh", "ERH for Dedekind ζ", "family 384, Dec 11", "T-B", 1, 1),
    ("abc", "abc conjecture", "family 383, Dec 11", "T-C", 1, 2),
    ("vojta", "Vojta +\nstrong Bombieri–Lang", "family 383, Dec 11", "T-C", 1, 3),
    ("schanuel", "Schanuel", "family 382, Dec 11", "T-C", 2, 0),
    ("mt", "Mumford–Tate", "family 382, Dec 11", "T-C", 2, 1),
    ("zeta", "odd zeta values", "family 382, Dec 11", "T-C", 2, 2),
    ("erdos", "Erdős 943 / 886", "social claim; site 403", "T-E", 2, 3),
]

# (src, dst, asserted?) - "asserted" means the dependency appears in an
# abstract that was actually read. Everything else is reconstruction.
EDGES = [
    ("vojta", "abc", True),
    ("etg", "omega_ub", False),
    ("etg", "omega_eq", False),
    ("atg", "schanuel", False),
    ("atg", "mt", False),
    ("atg", "zeta", False),
    ("atg", "erh", False),
    ("abc", "erdos", False),
]

BOX_W, BOX_H = 212, 74
COL_X = [40, 310, 580]
ROW_Y = [150, 262, 374, 486]
WIDTH, HEIGHT = 840, 680


def centre(cid):
    for c in CLAIMS:
        if c[0] == cid:
            return COL_X[c[4]] + BOX_W / 2, ROW_Y[c[5]] + BOX_H / 2
    raise KeyError(cid)


def on_border(cid, tx, ty, pad=0.0):
    """Where the ray from box ``cid`` toward ``(tx, ty)`` leaves the box.

    Edges are drawn between borders, not centres, so the arrowheads are
    not buried under the boxes they point at.
    """
    cx, cy = centre(cid)
    dx, dy = tx - cx, ty - cy
    if dx == 0 and dy == 0:
        return cx, cy
    hw, hh = BOX_W / 2 + pad, BOX_H / 2 + pad
    scales = []
    if dx:
        scales.append(hw / abs(dx))
    if dy:
        scales.append(hh / abs(dy))
    t = min(scales)
    return cx + dx * t, cy + dy * t


def clipped(src, dst):
    """The segment between two boxes, trimmed to both borders."""
    sx, sy = centre(src)
    dx, dy = centre(dst)
    x1, y1 = on_border(src, dx, dy)
    x2, y2 = on_border(dst, sx, sy, pad=3.0)
    return x1, y1, x2, y2


def esc(text):
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def main():
    out = Path(__file__).with_name("claim-evidence-map.svg")
    p = []
    p.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" '
        f'height="{HEIGHT}" viewBox="0 0 {WIDTH} {HEIGHT}" '
        'font-family="DejaVu Sans, Helvetica, Arial, sans-serif">'
    )
    p.append(f'<rect width="{WIDTH}" height="{HEIGHT}" fill="#ffffff"/>')
    p.append(
        '<defs>'
        '<marker id="a" markerWidth="9" markerHeight="7" refX="8" refY="3.5" '
        'orient="auto"><path d="M0,0 L9,3.5 L0,7 z" fill="#546e7a"/></marker>'
        '<marker id="ad" markerWidth="9" markerHeight="7" refX="8" refY="3.5" '
        'orient="auto"><path d="M0,0 L9,3.5 L0,7 z" fill="#b0bec5"/></marker>'
        '</defs>'
    )

    p.append(
        '<text x="40" y="42" font-size="21" font-weight="bold" fill="#111">'
        'Tensor-geometry corpus: claims by evidence tier</text>'
    )
    p.append(
        '<text x="40" y="66" font-size="13" fill="#444">'
        'isogeny-labs/crypto PR #8142, assessed 2026-12-14. '
        'Status is evidence available to this session, not mathematical truth.</text>'
    )
    p.append(
        '<text x="40" y="88" font-size="12" fill="#b71c1c">'
        'No preprint PDF could be read (FlateDecode binary); paper content is from '
        'CONTENTS.md abstracts and landing pages only.</text>'
    )

    # Edges first, so boxes sit on top.
    for src, dst, asserted in EDGES:
        x1, y1, x2, y2 = clipped(src, dst)
        colour = "#546e7a" if asserted else "#b0bec5"
        marker = "a" if asserted else "ad"
        dash = "" if asserted else ' stroke-dasharray="6,5"'
        p.append(
            f'<path d="M{x1:.0f},{y1:.0f} L{x2:.0f},{y2:.0f}" fill="none" '
            f'stroke="{colour}" stroke-width="{2 if asserted else 1.4}"{dash} '
            f'marker-end="url(#{marker})" opacity="0.85"/>'
        )

    for cid, label, sub, tier, col, row in CLAIMS:
        stroke, fill, _ = TIERS[tier]
        x, y = COL_X[col], ROW_Y[row]
        p.append(
            f'<rect x="{x}" y="{y}" width="{BOX_W}" height="{BOX_H}" rx="7" '
            f'fill="{fill}" stroke="{stroke}" stroke-width="2"/>'
        )
        for i, line in enumerate(label.split("\n")):
            p.append(
                f'<text x="{x + 12}" y="{y + 24 + i * 17}" font-size="14.5" '
                f'font-weight="bold" fill="{stroke}">{esc(line)}</text>'
            )
        base = y + 24 + len(label.split("\n")) * 17
        for i, line in enumerate(sub.split("\n")):
            p.append(
                f'<text x="{x + 12}" y="{base + i * 13}" font-size="11" '
                f'fill="#555">{esc(line)}</text>'
            )
        p.append(
            f'<text x="{x + BOX_W - 12}" y="{y + 22}" font-size="12" '
            f'font-weight="bold" text-anchor="end" fill="{stroke}">{tier}</text>'
        )

    # Legend.
    ly = 596
    p.append(
        f'<text x="40" y="{ly - 20}" font-size="13" font-weight="bold" '
        'fill="#111">Evidence tier</text>'
    )
    for i, (tier, (stroke, fill, desc)) in enumerate(TIERS.items()):
        yy = ly + i * 19
        p.append(
            f'<rect x="40" y="{yy - 10}" width="13" height="13" rx="2" '
            f'fill="{fill}" stroke="{stroke}" stroke-width="2"/>'
        )
        p.append(
            f'<text x="60" y="{yy}" font-size="11.5" fill="#333">'
            f'<tspan font-weight="bold">{tier}</tspan>  {esc(desc)}</text>'
        )

    p.append(
        f'<text x="470" y="{ly - 20}" font-size="13" font-weight="bold" '
        'fill="#111">Dependency arrows</text>'
    )
    p.append(
        f'<path d="M470,{ly - 4} L512,{ly - 4}" stroke="#546e7a" '
        'stroke-width="2" marker-end="url(#a)"/>'
    )
    p.append(
        f'<text x="520" y="{ly}" font-size="11.5" fill="#333">'
        'stated in an abstract that was read</text>'
    )
    p.append(
        f'<path d="M470,{ly + 15} L512,{ly + 15}" stroke="#b0bec5" '
        'stroke-width="1.4" stroke-dasharray="6,5" marker-end="url(#ad)"/>'
    )
    p.append(
        f'<text x="520" y="{ly + 19}" font-size="11.5" fill="#333">'
        'reconstruction — NOT asserted in any source read</text>'
    )
    p.append(
        f'<text x="470" y="{ly + 42}" font-size="11.5" fill="#b71c1c">'
        'Only one dependency arrow in the circulating graph is actually</text>'
    )
    p.append(
        f'<text x="470" y="{ly + 57}" font-size="11.5" fill="#b71c1c">'
        'asserted by its source: Vojta → abc.</text>'
    )

    p.append("</svg>")
    out.write_text("\n".join(p), encoding="utf-8")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
