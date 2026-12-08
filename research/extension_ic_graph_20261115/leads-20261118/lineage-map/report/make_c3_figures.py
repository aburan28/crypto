#!/usr/bin/env python3
"""make_c3_figures.py — the visual record of the C3 (SharedBFast) run.

Reads the run's results.tsv (15 columns, documented in run_c3.sh /
exec_analyze_c3.rs) and the l1c1-cost run-1 targets.tsv (C_l1c1 per public
sha), and emits, from one geometry source and reusing make_visuals'
stdlib rasterizer/PDF machinery (this host has no matplotlib):

  fig1_per_target.svg / .png   per-target relations ratio rel_W/rel_K
                               (128 bars) with the ratio-of-sums line and
                               the frozen CI band (Y range dynamic: the
                               ratios cluster near the prediction's 1.0 edge)
  fig2_cohort_phases.svg/.png  cohort relations sums K vs W with the delta,
                               plus the E2E_with_l1c1 panel (the frozen C1
                               convention: front + C_l1c1)
  REPORT.pdf                   run-record text pages + both figures as
                               native vector pages

Usage: python3 make_c3_figures.py <results.tsv> <targets.tsv> <analysis.json> <out-dir>
All values are producer measurements, [pcc:unverified].
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_visuals as mv  # Canvas, FONT, PDFDoc, text_page_content, primitives

INK, GREY = mv.INK, mv.GREY
BLUE, GREEN, RED, ORANGE, GOLD = mv.BLUE, mv.GREEN, mv.RED, mv.ORANGE, mv.GOLD
F_BAR, F_BAR2, F_BAR3 = mv.F_BAR1, mv.F_BAR2, mv.F_BAR3


def load_results(path):
    rows = []
    for line in open(path):
        if not line.strip():
            continue
        c = line.rstrip("\n").split("\t")
        assert len(c) == 15, len(c)
        rows.append({
            "i": int(c[0]),
            "rel_k": int(c[1]),
            "front_k": int(c[2]),
            "rel_w": int(c[7]),
            "front_w": int(c[8]),
            "sha": c[13],
            "rel_delta": int(c[14]),
        })
    assert len(rows) == 128, len(rows)
    return rows


def load_d(path):
    m = {}
    for line in open(path):
        c = line.rstrip("\n").split("\t")
        if len(c) > 26 and c[0] == "primary":
            m[c[1]] = int(c[26])
    return m


def fmt_e(x):
    return f"{x/1e12:.3f}e12"


# ---------------------------------------------------------------- fig 1
def fig1(rows, analysis, W=1240, H=560):
    ops, texts = [], []

    def text(x, y, s, scale=2, color=INK):
        texts.append((x, y, s, scale, color))

    rel_k = sum(r["rel_k"] for r in rows)
    rel_w = sum(r["rel_w"] for r in rows)
    ros = rel_w / rel_k
    ci = analysis["R_relations"]["ci95"]
    ratios = [r["rel_w"] / r["rel_k"] for r in rows]

    text(40, 16, "PER-TARGET RELATIONS RATIO rel_W / rel_K (128 TARGETS, p1009)", 2, INK)
    text(40, 42, "C3 (SHAREDBFAST=1, BATCHED WITH C1) VS THE FROZEN C-RECIPE CONTROL; BELOW 1.0 IS A REDUCTION", 2, GREY)

    # plot area; dynamic range around the data, the 1.00 line always shown
    x0, y0, pw, ph = 70, 90, W - 120, H - 200
    lo = min(min(ratios), ci[0])
    hi = max(max(ratios), ci[1], 1.0)
    ymin = lo - 0.01
    ymax = hi + 0.01

    def Y(v):
        return y0 + ph - (v - ymin) / (ymax - ymin) * ph

    # gridlines + labels
    step = 0.01 if (ymax - ymin) <= 0.08 else 0.02
    import math
    g = math.ceil(ymin / step) * step
    while g <= ymax + 1e-9:
        yy = Y(g)
        ops.append(("line", x0, yy, x0 + pw, yy, "#d1d5db", 1, None))
        text(x0 - 46, yy - 7, f"{g:.2f}", 2, GREY)
        g += step
    # CI band
    ops.append(("rect", x0, Y(ci[1]), pw, Y(ci[0]) - Y(ci[1]), "#dbeafe", "#93c5fd", 1))
    text(x0 + pw - 250, Y(ci[1]) + 4, f"CI95 [{ci[0]:.4f}, {ci[1]:.4f}]", 2, BLUE)
    # ratio-of-sums line
    ops.append(("line", x0, Y(ros), x0 + pw, Y(ros), RED, 2, None))
    text(x0 + 8, Y(ros) - 20, f"RATIO-OF-SUMS {ros:.6f}", 2, RED)
    # bars (from the ratio down to the plot floor; below 1.0 = reduction)
    n = len(rows)
    bw = pw / n
    for k, r in enumerate(rows):
        rt = ratios[k]
        bx = x0 + k * bw
        by = Y(rt)
        col = GREEN if rt < 1.0 else RED
        ops.append(("rect", bx + 0.5, by, max(bw - 1.5, 1.0), Y(ymin) - by, col, col, 1))
    # axis
    ops.append(("line", x0, Y(ymin), x0 + pw, Y(ymin), INK, 2, None))
    text(x0, Y(ymin) + 8, "PLOT FLOOR (BELOW 1.0 = REDUCTION; THE 1.00 LINE IS THE NO-EFFECT EDGE)", 2, INK)
    lo_i = min(range(n), key=lambda k: ratios[k])
    hi_i = max(range(n), key=lambda k: ratios[k])
    text(40, H - 74, f"MIN t{rows[lo_i]['i']:04d}: {ratios[lo_i]:.4f}   MAX t{rows[hi_i]['i']:04d}: {ratios[hi_i]:.4f}   "
         f"MEAN: {sum(ratios)/n:.4f}", 2, INK)
    text(40, H - 50, f"COHORT RELATIONS SUMS: K {fmt_e(rel_k)}  W {fmt_e(rel_w)}  DELTA {fmt_e(rel_w - rel_k)}", 2, GREY)
    text(40, H - 26, "ALL VALUES [PCC:UNVERIFIED]. SOURCE: RESULTS.tsv OF THE C3 RUN.", 2, GREY)
    return ops, texts


# ---------------------------------------------------------------- fig 2
def fig2(rows, dmap, analysis, W=1240, H=620):
    ops, texts = [], []

    def text(x, y, s, scale=2, color=INK):
        texts.append((x, y, s, scale, color))

    rel_k = sum(r["rel_k"] for r in rows)
    rel_w = sum(r["rel_w"] for r in rows)
    front_k = analysis["sums"]["front_K"]
    front_w = analysis["sums"]["front_W"]
    # E2E: the frozen C1 convention (front + C_l1c1), per target
    e2e_k = sum(r["front_k"] + dmap[r["sha"]] for r in rows)
    e2e_w = sum(r["front_w"] + dmap[r["sha"]] for r in rows)
    ci = analysis["E2E_with_l1c1_descent"]["ci95"]

    text(40, 16, "COHORT RELATIONS SUMS AND THE END-TO-END EFFECT (128 TARGETS)", 2, INK)
    text(40, 42, "THE HOIST MOVES CHARGED WORK FROM THE PER-LINE LOOP TO THE PER-B BUILD", 2, GREY)

    # left panel: relations sums
    x0, y0, pw, ph = 70, 100, 480, H - 240
    ymax = max(rel_k, rel_w) * 1.15

    def Y(v):
        return y0 + ph - v / ymax * ph

    text(x0, y0 - 24, "RELATIONS COUNTED BITOPS (COHORT SUMS)", 2, INK)
    bw = 120
    for k, (lab, v, col) in enumerate([("K control", rel_k, F_BAR), ("W + SHAREDBFAST", rel_w, F_BAR2)]):
        bx = x0 + 60 + k * (bw + 90)
        ops.append(("rect", bx, Y(v), bw, Y(0) - Y(v), col, col, 1))
        text(bx, Y(v) - 22, fmt_e(v), 2, INK)
        text(bx + 10, Y(0) + 10, lab, 2, GREY)
    ops.append(("line", x0, Y(0), x0 + pw, Y(0), INK, 2, None))
    text(x0 + 30, y0 + ph + 60, f"DELTA {fmt_e(rel_w - rel_k)}  (RATIO {rel_w/rel_k:.6f})", 2, RED)
    verdict = analysis["R_relations_verdict"]
    text(x0 + 30, y0 + ph + 84, f"VERDICT {verdict} (FROZEN RULE); LA AND DESCENT IDENTICAL", 2, GREY)

    # right panel: E2E with l1c1 descent (the frozen C1 convention: front + C_l1c1)
    x1 = 640
    text(x1, y0 - 24, "E2E_WITH_L1C1_DESCENT (FRONT + C_L1C1, FROZEN C1 CONVENTION)", 2, INK)
    e2e_ymax = max(e2e_k, e2e_w) * 1.15

    def Ye(v):
        return y0 + ph - v / e2e_ymax * ph

    for k, (lab, v, col) in enumerate([("K control", e2e_k, F_BAR), ("W + SHAREDBFAST", e2e_w, F_BAR2)]):
        bx = x1 + 60 + k * (bw + 90)
        ops.append(("rect", bx, Ye(v), bw, Ye(0) - Ye(v), col, col, 1))
        text(bx, Ye(v) - 22, fmt_e(v), 2, INK)
        text(bx + 10, Ye(0) + 10, lab, 2, GREY)
    ops.append(("line", x1, Ye(0), x1 + pw, Ye(0), INK, 2, None))
    text(x1 + 30, y0 + ph + 60, f"E2E RATIO {analysis['E2E_with_l1c1_descent']['point']:.6f}  CI95 [{ci[0]:.6f}, {ci[1]:.6f}]", 2, BLUE)
    text(x1 + 30, y0 + ph + 84, "R_LINEAR_ALGEBRA 1.000000 EXACT (BUILT-IN CONTROL)", 2, GREY)

    text(40, H - 26, "ALL VALUES [PCC:UNVERIFIED]. SOURCE: ANALYSIS.json OF THE C3 RUN.", 2, GREY)
    return ops, texts


def svg_page(ops, texts, W, H):
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
           f'<rect width="{W}" height="{H}" fill="#ffffff"/>']
    import math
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
    # reuse make_visuals.diagram_page_content's conversion by faking its globals
    old_W, old_H = mv.W, mv.H
    mv.W, mv.H = W, H
    try:
        return mv.diagram_page_content(ops, texts)
    finally:
        mv.W, mv.H = old_W, old_H


def main():
    results, targets, analysis_path, outdir = sys.argv[1:5]
    rows = load_results(results)
    dmap = load_d(targets)
    analysis = json.load(open(analysis_path))
    os.makedirs(outdir, exist_ok=True)

    ops1, texts1 = fig1(rows, analysis)
    ops2, texts2 = fig2(rows, dmap, analysis)

    for name, (ops, texts, W, H) in {
        "fig1_per_target": (ops1, texts1, 1240, 560),
        "fig2_cohort_phases": (ops2, texts2, 1240, 620),
    }.items():
        with open(os.path.join(outdir, name + ".svg"), "w") as fh:
            fh.write(svg_page(ops, texts, W, H))
        png_page(ops, texts, W, H, os.path.join(outdir, name + ".png"))

    # REPORT.pdf: text pages from the run-record markdown + figure pages
    record = os.path.join(outdir, "REPORT.md")
    doc = mv.PDFDoc()
    tpages = mv.text_page_content(mv.readme_to_pdf_lines(record) if os.path.exists(record) else [("REPORT.md missing", True, 12)])
    d1 = (1240, 560, vector_ops_for_pdf(ops1, texts1, 1240, 560))
    d2 = (1240, 620, vector_ops_for_pdf(ops2, texts2, 1240, 620))
    pdf = doc.build(tpages + [d1, d2])
    with open(os.path.join(outdir, "REPORT.pdf"), "wb") as fh:
        fh.write(pdf)
    for n in sorted(os.listdir(outdir)):
        print(n, os.path.getsize(os.path.join(outdir, n)))


if __name__ == "__main__":
    main()