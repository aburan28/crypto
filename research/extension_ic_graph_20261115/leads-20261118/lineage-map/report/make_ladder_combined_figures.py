#!/usr/bin/env python3
"""make_ladder_combined_figures.py — the visual record of the exponent-ladder
round on the combined recipe (cube-root goal 3, conductor T-65).

Reads the run's analysis.json (bitop primary) and analysis_a1.json (~norm
width-normalized sensitivity), and emits, from one geometry source and reusing
make_visuals' stdlib rasterizer/PDF machinery (this host has no matplotlib):

  fig1_exponent_fit.svg/.png   per-phase exponent point + 95% CI error bars,
                               both readings (bitop primary | ~norm
                               sensitivity), with the 1/3 (cube-root target)
                               and 1/2 (rho) reference lines
  fig2_phase_scaling.svg/.png  per-size mean phase costs vs l on log-log axes:
                               the LA growth, the flat descent, the relations
                               growth and the four-size fitted slopes
  fig3_la_share_rho.svg/.png   per-size LA share growth (bars) + the distance
                               to rho (both pricings, markers)
  REPORT.pdf                   run-record text pages + all figures as native
                               vector pages

Usage: python3 make_ladder_combined_figures.py <analysis.json> <analysis_a1.json> <out-dir>
All values are producer measurements, [pcc:unverified].
"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_visuals as mv  # Canvas, FONT, PDFDoc, text_page_content, primitives

INK, GREY = mv.INK, mv.GREY
BLUE, GREEN, RED, ORANGE, GOLD = mv.BLUE, mv.GREEN, mv.RED, mv.ORANGE, mv.GOLD
F_BAR1, F_BAR2, F_BAR3 = mv.F_BAR1, mv.F_BAR2, mv.F_BAR3

PHASES = ["relations", "linear_algebra", "factor_base", "descent", "front", "total"]
LABEL = {
    "relations": "RELATIONS",
    "linear_algebra": "LINEAR ALGEBRA",
    "factor_base": "FACTOR BASE",
    "descent": "DESCENT",
    "front": "FRONT (NON-DESCENT)",
    "total": "TOTAL",
}


def verdict_color(e):
    v = e["vs_cube_root_1_3"]
    if v == "ABOVE":
        return RED
    if v == "CONSISTENT":
        return GOLD
    return GREEN


# ---------------------------------------------------------------- fig1: exponent fit
def fig1(analysis, analysis_a1, W=1240, H=640):
    ops, texts = [], []

    def text(x, y, s, scale=2, color=INK):
        texts.append((x, y, s, scale, color))

    text(40, 14, "FITTED PHASE SLOPES BY SUBGROUP ORDER. FOUR EXTENSION-FIELD SIZES, 96 TARGETS", 2, INK)
    text(40, 38, "POINT ESTIMATES AND STRATIFIED BOOTSTRAP 95% INTERVALS. [PCC:UNVERIFIED]", 2, GREY)

    xmin, xmax = -0.06, 0.90
    x0, pw = 250, W - 320

    def X(a):
        return x0 + (a - xmin) / (xmax - xmin) * pw

    for a, lab, col in [(1 / 3, "1/3 CUBE-ROOT", RED), (1 / 2, "1/2 RHO", GREY)]:
        ops.append(("line", X(a), 66, X(a), H - 40, col, 2, (6, 4)))
        text(X(a) - 55, H - 34, lab, 2, col)

    def band(y_top, y_bot, ax, title):
        text(40, y_top - 18, title, 2, INK)
        n = len(PHASES)
        rowh = (y_bot - y_top) / n
        for i, ph in enumerate(PHASES):
            e = ax[ph]
            pt, ci = e["point"], e["ci95"]
            yy = y_top + i * rowh + rowh / 2
            ops.append(("line", X(ci[0]), yy, X(ci[1]), yy, BLUE, 3, None))
            ops.append(("line", X(ci[0]), yy - 6, X(ci[0]), yy + 6, BLUE, 2, None))
            ops.append(("line", X(ci[1]), yy - 6, X(ci[1]), yy + 6, BLUE, 2, None))
            col = verdict_color(e)
            ops.append(("rect", X(pt) - 5, yy - 5, 10, 10, col, col, 1))
            text(44, yy - 7, LABEL[ph], 2, INK)
            text(X(ci[1]) + 12, yy - 7, f"{pt:.3f} [{ci[0]:.3f},{ci[1]:.3f}] {e['vs_cube_root_1_3']}", 2, col)

    band(90, 330, analysis["exponents_in_l"],
         "BITOP/v1 (PRIMARY)  —  ALPHA_STAR = " + analysis["alpha_star_phase"].upper())
    band(380, H - 60, {ph: analysis_a1["exponents_in_l"][ph + "~norm"] for ph in PHASES},
         "WIDTH-NORMALIZED (SENSITIVITY, AMENDMENT 1)  —  ALPHA_STAR = " + analysis_a1["alpha_star_phase"].upper())
    text(40, H - 20, "THE COUNTED LA INTERVAL LIES ABOVE 1/3. THE WIDTH-NORMALIZED LA INTERVAL INCLUDES 1/3.", 2, GREY)
    return ops, texts


# ---------------------------------------------------------------- fig2: phase scaling
def fig2(analysis, W=1240, H=620):
    ops, texts = [], []

    def text(x, y, s, scale=2, color=INK):
        texts.append((x, y, s, scale, color))

    sizes = ["383", "661", "1009", "1511"]
    ps = [analysis["per_size"][s] for s in sizes]
    lx = [p["mean_l"] for p in ps]
    logx = [math.log10(v) for v in lx]
    xmin, xmax = min(logx) - 0.15, max(logx) + 0.15
    x0, pw = 110, W - 200
    y0, ph = 140, H - 240

    def X(v):
        return x0 + (math.log10(v) - xmin) / (xmax - xmin) * pw

    colors = {"relations": BLUE, "linear_algebra": RED, "descent": GREEN,
              "front": ORANGE, "total": GREY}
    allc = [p["mean_" + k] for p in ps for k in colors]
    logy = [math.log10(v) for v in allc]
    ymin, ymax = min(logy) - 0.3, max(logy) + 0.3

    def Y(v):
        return y0 + ph - (math.log10(v) - ymin) / (ymax - ymin) * ph

    text(40, 14, "MEAN COUNTED PHASE COST (BITOPS) VS MEAN SUBGROUP ORDER L", 2, INK)
    text(40, 38, "LOG-LOG AXES. LEGEND VALUES ARE FITTED SLOPES OVER FOUR SIZES WITH 24 TARGETS EACH. [PCC:UNVERIFIED]", 2, GREY)

    # Fixed legend prevents overlapping series labels at the rightmost points.
    legend = [("relations", 80, 72), ("linear_algebra", 450, 72),
              ("descent", 840, 72), ("front", 80, 96), ("total", 450, 96)]
    exps = analysis["exponents_in_l"]
    for key, x, y in legend:
        ops.append(("line", x, y + 6, x + 22, y + 6, colors[key], 3, None))
        text(x + 30, y, f"{LABEL[key]} A={exps[key]['point']:.3f}", 2, colors[key])

    ops.append(("line", x0, y0 + ph, x0 + pw, y0 + ph, INK, 2, None))
    ops.append(("line", x0, y0, x0, y0 + ph, INK, 2, None))
    for v in lx:
        ops.append(("line", X(v), y0 + ph, X(v), y0 + ph + 6, INK, 1, None))
        text(X(v) - 24, y0 + ph + 10, f"L={v:.1e}", 2, GREY)
    for e in range(int(math.ceil(ymin)), int(math.floor(ymax)) + 1):
        ops.append(("line", x0 - 6, Y(10 ** e), x0, Y(10 ** e), INK, 1, None))
        text(x0 - 58, Y(10 ** e) - 7, f"1e{e}", 2, GREY)

    for key, col in colors.items():
        pts = [(X(p["mean_l"]), Y(p["mean_" + key])) for p in ps]
        for i in range(len(pts) - 1):
            ops.append(("line", pts[i][0], pts[i][1], pts[i + 1][0], pts[i + 1][1], col, 3, None))
        for px, py in pts:
            ops.append(("rect", px - 4, py - 4, 8, 8, col, col, 1))

    text(40, H - 30, "SEGMENTS JOIN THE OBSERVED MEANS IN ANALYSIS.JSON.", 2, GREY)
    return ops, texts

# ---------------------------------------------------------------- fig3: LA share + rho distance
def fig3(analysis, analysis_a1, W=1240, H=560):
    ops, texts = [], []

    def text(x, y, s, scale=2, color=INK):
        texts.append((x, y, s, scale, color))

    sizes = ["383", "661", "1009", "1511"]
    ps = [analysis["per_size"][s] for s in sizes]
    ps1 = [analysis_a1["per_size"][s] for s in sizes]

    text(40, 14, "PHASE SHARES AND MODEL-BASED RHO RATIOS ACROSS FOUR SIZES", 2, INK)
    text(40, 38, "RHO RATIOS BOUND THE FULL COST RATIO FROM BELOW. THE COST RANKING IS UNRESOLVED. [PCC:UNVERIFIED]", 2, GREY)

    # Left panel: observed phase shares. The three bars do not include minor phases.
    x0, pw = 60, 520
    y0, ph = 112, 300
    smax = 0.9
    text(x0, y0 - 25, "PHASE SHARE OF TOTAL (PERCENT)", 2, INK)

    def Yshare(v):
        return y0 + ph - v / smax * ph

    bw = 25
    group_w = pw / len(sizes)
    for si, p in enumerate(ps):
        sh = p["shares"]
        gx = x0 + si * group_w + 20
        for k, (key, col) in enumerate([("relations", F_BAR1), ("linear_algebra", F_BAR3), ("descent", F_BAR2)]):
            v = sh[key]
            bx = gx + k * (bw + 5)
            ops.append(("rect", bx, Yshare(v), bw, Yshare(0) - Yshare(v), col, col, 1))
            label = f"{v*100:.2f}" if key == "linear_algebra" else f"{v*100:.1f}"
            text(bx - 4, Yshare(v) - 16, label, 1, INK)
        text(gx, Yshare(0) + 8, f"p{sizes[si]}", 2, GREY)
    ops.append(("line", x0, Yshare(0), x0 + pw, Yshare(0), INK, 2, None))
    for k, (lab, col) in enumerate([("RELATIONS", F_BAR1), ("LINEAR ALGEBRA", F_BAR3), ("DESCENT", F_BAR2)]):
        lx = x0 + (0, 160, 355)[k]
        ops.append(("rect", lx, 451, 12, 12, col, col, 1))
        text(lx + 18, 451, lab, 2, GREY)
    first_share = 100 * ps[0]["shares"]["linear_algebra"]
    last_share = 100 * ps[-1]["shares"]["linear_algebra"]
    text(x0, 495, f"LA SHARE   {first_share:.2f}% TO {last_share:.2f}%", 2, INK)

    # Right panel: each color identifies both the rho model and its pricing.
    x1 = 685
    text(x1, y0 - 25, "CANDIDATE / RHO MODEL (LOG SCALE)", 2, INK)
    dists = [(p["distance_total_over_rho_neg_b1_registered"], p["distance_total_over_rho_neg_b1_karatsuba"]) for p in ps]
    dists1 = [(p["distance_total_over_rho_neg_b1_registered"], p["distance_total_over_rho_neg_b1_karatsuba"]) for p in ps1]
    alld = [d for pair in dists + dists1 for d in pair]
    dmin = math.log10(min(alld)) - 0.2
    dmax = math.log10(max(alld)) + 0.2

    def Yd(v):
        return y0 + ph - (math.log10(v) - dmin) / (dmax - dmin) * ph

    pw1 = W - x1 - 75
    for v, label in [(0.01, "0.01"), (0.1, "0.1")]:
        yy = Yd(v)
        ops.append(("line", x1, yy, x1 + pw1, yy, GREY, 1, None))
        text(x1 - 38, yy - 4, label, 1, GREY)
    ops.append(("line", x1, y0 + ph, x1 + pw1, y0 + ph, INK, 2, None))
    for si in range(len(sizes)):
        vx = x1 + 30 + si * (pw1 / len(sizes))
        for di, col in [(dists[si][0], BLUE), (dists[si][1], ORANGE)]:
            ops.append(("rect", vx - 4, Yd(di) - 4, 8, 8, col, col, 1))
        for di, col in [(dists1[si][0], GREEN), (dists1[si][1], GOLD)]:
            ops.append(("rect", vx + 14, Yd(di) - 4, 8, 8, col, col, 1))
        text(vx - 10, y0 + ph + 8, f"p{sizes[si]}", 2, GREY)
    for lx, ly, label, color in [
        (x1, 449, "10-BIT REGISTERED", BLUE),
        (x1 + 245, 449, "10-BIT KARATSUBA", ORANGE),
        (x1, 472, "PER-SIZE REGISTERED", GREEN),
        (x1 + 245, 472, "PER-SIZE KARATSUBA", GOLD),
    ]:
        ops.append(("rect", lx, ly, 10, 10, color, color, 1))
        text(lx + 16, ly, label, 2, GREY)
    text(x1, 499, "PER-SIZE USES EACH FIELD WIDTH.", 2, GREY)

    text(40, H - 20, "FOUR SIZES IN A DEGREE-SIX EXTENSION FAMILY.", 2, GREY)
    return ops, texts


# ---------------------------------------------------------------- output helpers (per-figure W/H)
def svg_page(ops, texts, W, H):
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
           f'<rect width="{W}" height="{H}" fill="#ffffff"/>']
    for op in ops:
        if op[0] == "rect":
            _, x, y, w, h, fill, stroke, sw = op
            out.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(w,0):.1f}" height="{max(h,0):.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
        elif op[0] == "line":
            _, x1, y1, x2, y2, color, w, dash = op
            d = f' stroke-dasharray="{dash[0]},{dash[1]}"' if dash else ''
            out.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{color}" stroke-width="{w}"{d}/>')
    for x, y, s, scale, color in texts:
        s = mv.sanitize(s)
        size = 7 * scale
        esc = s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
        out.append(f'<text x="{x:.1f}" y="{y + size - 1:.1f}" font-family="DejaVu Sans Mono, monospace" font-size="{size}" fill="{color}" xml:space="preserve">{esc}</text>')
    out.append('</svg>')
    return "\n".join(out) + "\n"


def png_page(ops, texts, W, H, path):
    cv = mv.Canvas(W, H)
    for op in ops:
        if op[0] == "rect":
            _, x, y, w, h, fill, stroke, sw = op
            cv.fill_rect(int(x), int(y), int(max(w, 0)), int(max(h, 0)), mv.hex_to_rgb(fill))
            cv.stroke_rect(int(x), int(y), int(w), int(h), mv.hex_to_rgb(stroke), sw)
        elif op[0] == "line":
            _, x1, y1, x2, y2, color, w, dash = op
            rgb = mv.hex_to_rgb(color)
            if dash:
                cv.dashed(int(x1), int(y1), int(x2), int(y2), rgb, dash)
            else:
                cv.line(int(x1), int(y1), int(x2), int(y2), rgb, w)
    for x, y, s, scale, color in texts:
        cv.text(int(x), int(y), s, scale, mv.hex_to_rgb(color))
    cv.write_png(path, 150)


def vector_ops_for_pdf(ops, texts, W, H):
    old_W, old_H = mv.W, mv.H
    mv.W, mv.H = W, H
    try:
        return mv.diagram_page_content(ops, texts)
    finally:
        mv.W, mv.H = old_W, old_H


def main():
    analysis_path, a1_path, outdir = sys.argv[1:4]
    analysis = json.load(open(analysis_path))
    analysis_a1 = json.load(open(a1_path))
    os.makedirs(outdir, exist_ok=True)

    figures = {
        "fig1_exponent_fit": (fig1(analysis, analysis_a1), 1240, 640),
        "fig2_phase_scaling": (fig2(analysis), 1240, 620),
        "fig3_la_share_rho": (fig3(analysis, analysis_a1), 1240, 560),
    }
    pages = []
    for name, ((ops, texts), W, H) in figures.items():
        with open(os.path.join(outdir, name + ".svg"), "w") as fh:
            fh.write(svg_page(ops, texts, W, H))
        png_page(ops, texts, W, H, os.path.join(outdir, name + ".png"))
        pages.append((W, H, vector_ops_for_pdf(ops, texts, W, H)))

    # REPORT.pdf: text pages from the run-record markdown + figure pages
    record = os.path.join(outdir, "REPORT.md")
    doc = mv.PDFDoc()
    tlines = mv.readme_to_pdf_lines(record) if os.path.exists(record) else [("REPORT.md missing", True, 12)]
    tpages = mv.text_page_content(tlines)
    pdf = doc.build(tpages + pages)
    with open(os.path.join(outdir, "REPORT.pdf"), "wb") as fh:
        fh.write(pdf)
    for n in sorted(os.listdir(outdir)):
        print(n, os.path.getsize(os.path.join(outdir, n)))


if __name__ == "__main__":
    main()
