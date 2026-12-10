#!/usr/bin/env python3
"""Render S3_RANK.svg from receipts/remeasurement.json.

Document-generation glue only: this performs no curve arithmetic, research
measurement, or claim validation. Deterministic: same receipt bytes -> same
SVG bytes (no timestamps, no randomness).
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RECEIPT = ROOT / "receipts" / "remeasurement.json"
OUT = ROOT / "S3_RANK.svg"

# Panel geometry
PANEL_W, PANEL_H = 460, 300
MARGIN_L, MARGIN_T = 56, 34
GAP_X, GAP_Y = 34, 58
WIDTH = 3 * PANEL_W + 2 * GAP_X + 2 * MARGIN_L + 90
HEIGHT = PANEL_H + MARGIN_T + GAP_Y + 120

INK = "#172033"
GRID = "#cbd5e1"
BLUE = "#1d4ed8"   # f_red correct
ORANGE = "#c2410c" # f_elim correct
RED = "#b91c1c"    # f_elim frozen buggy
GRAY = "#64748b"
GREEN = "#15803d"


def fmt(v):
    return str(int(v))


def polyline(points):
    return " ".join(f"{x:.1f},{y:.1f}" for x, y in points)


def main() -> None:
    data = json.loads(RECEIPT.read_text())
    results = data["results"]
    assert len(results) == 3

    parts = []
    parts.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{HEIGHT}" '
        f'viewBox="0 0 {WIDTH} {HEIGHT}" font-family="DejaVu Sans, sans-serif">'
    )
    parts.append(f'<rect width="{WIDTH}" height="{HEIGHT}" fill="white"/>')
    parts.append(
        f'<text x="{MARGIN_L}" y="24" font-size="15" font-weight="bold" fill="{INK}">'
        "Evaluation-rank saturation of the Kummer m=2 tower, p=17 — frozen (buggy) vs corrected rank"
        "</text>"
    )

    for idx, r in enumerate(results):
        t = r["t"]
        k = r["K"]
        dim = k * k
        fr = r["f_red"]
        fe = r["f_elim"]
        ox = MARGIN_L + idx * (PANEL_W + GAP_X)
        oy = MARGIN_T + GAP_Y
        # y scale: 0..dim+margin
        ymax = dim + max(4, dim // 8)
        # visible window: 30 degrees (covers all saturation points)
        dmax = 30

        def px(d):  # d is 1-based
            return ox + MARGIN_L * 0 + (d - 1) / (dmax - 1) * (PANEL_W - MARGIN_L)

        def py(v):
            return oy + PANEL_H - v / ymax * (PANEL_H - 20)

        # frame
        parts.append(
            f'<rect x="{ox}" y="{oy}" width="{PANEL_W}" height="{PANEL_H}" '
            f'fill="none" stroke="{GRID}"/>'
        )
        # threshold K^2 (label inside, right, just below the line)
        parts.append(
            f'<line x1="{ox}" y1="{py(dim):.1f}" x2="{ox+PANEL_W}" y2="{py(dim):.1f}" '
            f'stroke="{GRAY}" stroke-width="1.2" stroke-dasharray="7 4"/>'
        )
        parts.append(
            f'<text x="{ox+PANEL_W-4}" y="{py(dim)+11:.1f}" font-size="9" fill="{GRAY}" '
            f'text-anchor="end">rank = K² = {dim} (threshold)</text>'
        )
        # max rank of f_red (label left, above the line)
        parts.append(
            f'<line x1="{ox}" y1="{py(fr["max_rank"]):.1f}" x2="{ox+PANEL_W}" y2="{py(fr["max_rank"]):.1f}" '
            f'stroke="{GREEN}" stroke-width="1" stroke-dasharray="2 3"/>'
        )
        parts.append(
            f'<text x="{ox+4}" y="{py(fr["max_rank"])-4:.1f}" font-size="8.5" fill="{GREEN}">'
            f'max rank f_red = {fr["max_rank"]} (K² − {fr["zeros_on_grid"]} zeros)'
            "</text>"
        )
        # axes ticks
        for v in (0, dim // 2, dim):
            parts.append(
                f'<text x="{ox-6}" y="{py(v)+3:.1f}" font-size="9" fill="{GRAY}" '
                f'text-anchor="end">{fmt(v)}</text>'
            )
        for d in (1, 5, 10, 15, 20, 25, 30):
            if d <= dmax:
                parts.append(
                    f'<text x="{px(d):.1f}" y="{oy+PANEL_H+13:.1f}" font-size="9" fill="{GRAY}" '
                    f'text-anchor="middle">{d}</text>'
                )
        parts.append(
            f'<text x="{ox+PANEL_W/2:.0f}" y="{oy+PANEL_H+27:.0f}" font-size="10" '
            f'fill="{INK}" text-anchor="middle">degree D</text>'
        )

        # curves
        def curve_js(name, vals, color, dash, width=1.8):
            pts = [(px(i + 1), py(v)) for i, v in enumerate(vals)]
            dashattr = f' stroke-dasharray="{dash}"' if dash else ""
            parts.append(
                f'<polyline points="{polyline(pts)}" fill="none" stroke="{color}" '
                f'stroke-width="{width}"{dashattr}/>'
            )
            return pts

        fe_correct = fe["correct_curve_D1_to_cap"]
        fr_correct = fr["correct_curve_D1_to_cap"]
        fe_buggy = fe["buggy_curve_D1_to_12"]

        # truncate curves to the visible window
        show = min(30, len(fr_correct), dmax)
        curve_js("f_red", fr_correct[:show], BLUE, None)
        curve_js("f_elim_correct", fe_correct[:show], ORANGE, None)
        curve_js("f_elim_buggy", fe_buggy[:show], RED, "5 3", 1.4)

        # D_sol / D_maxrank markers
        def marker(d, v, color, label, dy=-8):
            if d is None:
                return
            parts.append(
                f'<circle cx="{px(d):.1f}" cy="{py(v):.1f}" r="3.4" fill="{color}"/>'
            )
            parts.append(
                f'<text x="{px(d)+6:.1f}" y="{py(v)+dy:.1f}" font-size="9" fill="{color}">'
                f"{label}</text>"
            )

        fr_dsol = fr["d_sol_rank_eq_K2"]
        fr_dmax = fr["d_maxrank"]
        if fr_dsol is not None and fr_dsol == fr_dmax:
            marker(fr_dsol, fr["max_rank"], BLUE, f"D_sol = D_maxrank = {fr_dsol}")
        elif fr_dsol is not None:
            marker(fr_dsol, fr["max_rank"], BLUE, f"D_sol={fr_dsol}")
            marker(fr_dmax, fr["max_rank"], GREEN, f"D_maxrank={fr_dmax}", dy=14)
        else:
            parts.append(
                f'<text x="{ox+PANEL_W-4:.0f}" y="{oy+PANEL_H-8:.0f}" font-size="9" '
                f'fill="{BLUE}" text-anchor="end">f_red: D_sol = none '
                f"({fr['zeros_on_grid']} grid zeros)</text>"
            )
            marker(fr_dmax, fr["max_rank"], GREEN, f"D_maxrank={fr_dmax}", dy=14)
        fe_buggy_dsol = {2: 5, 3: 10}.get(t)
        if fe_buggy_dsol is not None:
            parts.append(
                f'<circle cx="{px(fe_buggy_dsol):.1f}" cy="{py(fe_buggy[fe_buggy_dsol-1]):.1f}" '
                f'r="3.4" fill="{RED}"/>'
            )
            parts.append(
                f'<text x="{px(fe_buggy_dsol)+6:.1f}" y="{py(fe_buggy[fe_buggy_dsol-1])-8:.1f}" '
                f'font-size="9" fill="{RED}">frozen D_sol={fe_buggy_dsol} (artifact)</text>'
            )

        # panel title
        parts.append(
            f'<text x="{ox+PANEL_W/2:.0f}" y="{oy-10:.0f}" font-size="12" font-weight="bold" '
            f'fill="{INK}" text-anchor="middle">'
            f"t={t}, K={k} (a={r['a']}, b={r['b']}, xR={r['xR']})</text>"
        )

    # legend
    ly = MARGIN_T + GAP_Y + PANEL_H + 52
    lx = MARGIN_L
    legend = [
        (BLUE, None, "f_red, correct rank (reduced S₃)"),
        (ORANGE, None, "f_elim, correct rank"),
        (RED, "5 3", "f_elim, frozen buggy rank_upto (PR #7622)"),
    ]
    for color, dash, label in legend:
        dashattr = f' stroke-dasharray="{dash}"' if dash else ""
        parts.append(
            f'<line x1="{lx}" y1="{ly}" x2="{lx+26}" y2="{ly}" stroke="{color}" '
            f'stroke-width="2"{dashattr}/>'
        )
        parts.append(
            f'<text x="{lx+32}" y="{ly+4}" font-size="10" fill="{INK}">{label}</text>'
        )
        lx += 32 + 11 * len(label) + 26
    parts.append(
        f'<text x="{MARGIN_L}" y="{ly+22}" font-size="9.5" fill="{GRAY}">'
        "Rows = evaluations of {z₁^e₁z₂^e₂·f : e₁+e₂ ≤ D} on μ_K×μ_K over F₁₇; "
        "frozen instances (seed 20261210); corrected rank = full RREF. "
        "All numbers [pcc:unverified]; toy tier."
        "</text>"
    )
    parts.append("</svg>")
    OUT.write_text("\n".join(parts) + "\n", encoding="utf-8")
    print(OUT)


if __name__ == "__main__":
    main()
