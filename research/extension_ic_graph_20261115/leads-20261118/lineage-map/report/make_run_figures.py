#!/usr/bin/env python3
"""make_run_figures.py — the visual record of the composition run.

Reads the run's results.tsv (22 columns, documented in run.sh /
exec_analyze.rs) and the l1c1-cost run-1 targets.tsv (C_l1c1 per public
sha), and emits, from one geometry source and reusing make_visuals'
stdlib rasterizer/PDF machinery (this host has no matplotlib):

  fig1_per_target.svg / .png   per-target relations ratio rel_C/rel_B
                               (128 bars) with the ratio-of-sums line and
                               the frozen CI band
  fig2_cohort_phases.svg/.png  cohort relations sums A/B/C with the F-acc
                               and C1 deltas, plus the E2E_with_l1c1 panel
  REPORT.pdf                   run-record text pages + both figures as
                               native vector pages

Usage: python3 make_run_figures.py <results.tsv> <targets.tsv> <analysis.json> <out-dir>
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
        assert len(c) == 22, len(c)
        rows.append({
            "i": int(c[0]),
            "rel_a": int(c[1]), "front_a": int(c[2]), "desc_a": int(c[3]),
            "la_a": int(c[4]),
            "rel_b": int(c[7]), "front_b": int(c[8]), "desc_b": int(c[9]),
            "la_b": int(c[10]),
            "rel_c": int(c[13]), "front_c": int(c[14]), "desc_c": int(c[15]),
            "la_c": int(c[16]),
            "sha": c[19], "inc": int(c[20]), "stick": int(c[21]),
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

    rel_a = sum(r["rel_a"] for r in rows)
    rel_b = sum(r["rel_b"] for r in rows)
    rel_c = sum(r["rel_c"] for r in rows)
    ros = rel_c / rel_b
    ci = analysis["R_relations"]["ci95"]

    text(40, 16, "PER-TARGET RELATIONS RATIO rel_C / rel_B (128 TARGETS, p1009)", 2, INK)
    text(40, 42, "C1 (STICK=1) VS F-ACC BASELINE B; EVERY BAR BELOW 1.0 IS A REDUCTION", 2, GREY)

    # plot area
    x0, y0, pw, ph = 70, 90, W - 120, H - 200
    ymax = 1.10
    ymin = 0.80

    def Y(v):
        return y0 + ph - (v - ymin) / (ymax - ymin) * ph

    # gridlines + labels
    for v in (0.85, 0.90, 0.95, 1.00, 1.05, 1.10):
        yy = Y(v)
        ops.append(("line", x0, yy, x0 + pw, yy, "#d1d5db", 1, None))
        text(x0 - 46, yy - 7, f"{v:.2f}", 2, GREY)
    # CI band
    ops.append(("rect", x0, Y(ci[1]), pw, Y(ci[0]) - Y(ci[1]), "#dbeafe", "#93c5fd", 1))
    text(x0 + pw - 250, Y(ci[1]) + 4, f"CI95 [{ci[0]:.4f}, {ci[1]:.4f}]", 2, BLUE)
    # ratio-of-sums line
    ops.append(("line", x0, Y(ros), x0 + pw, Y(ros), RED, 2, None))
    text(x0 + 8, Y(ros) - 20, f"RATIO-OF-SUMS {ros:.6f}", 2, RED)
    # bars
    n = len(rows)
    bw = pw / n
    ratios = [r["rel_c"] / r["rel_b"] for r in rows]
    for k, r in enumerate(rows):
        rt = ratios[k]
        bx = x0 + k * bw
        by = Y(rt)
        col = GREEN if rt < 1.0 else RED
        ops.append(("rect", bx + 0.5, by, max(bw - 1.5, 1.0), Y(1.0) - by, col, col, 1))
    # axis
    ops.append(("line", x0, Y(1.0), x0 + pw, Y(1.0), INK, 2, None))
    text(x0, Y(1.0) + 8, "1.00 = NO EFFECT", 2, INK)
    lo = min(range(n), key=lambda k: ratios[k])
    hi = max(range(n), key=lambda k: ratios[k])
    text(40, H - 74, f"MIN t{rows[lo]['i']:04d}: {ratios[lo]:.4f}   MAX t{rows[hi]['i']:04d}: {ratios[hi]:.4f}   "
         f"MEAN: {sum(ratios)/n:.4f}", 2, INK)
    text(40, H - 50, f"COHORT SUMS: A {fmt_e(rel_a)}  B {fmt_e(rel_b)}  C {fmt_e(rel_c)}", 2, GREY)
    text(40, H - 26, "ALL VALUES [PCC:UNVERIFIED]. SOURCE: RESULTS.tsv OF THE FROZEN RUN.", 2, GREY)
    return ops, texts


# ---------------------------------------------------------------- fig 2
def fig2(rows, dmap, analysis, W=1240, H=620):
    ops, texts = [], []

    def text(x, y, s, scale=2, color=INK):
        texts.append((x, y, s, scale, color))

    rel_a = sum(r["rel_a"] for r in rows)
    rel_b = sum(r["rel_b"] for r in rows)
    rel_c = sum(r["rel_c"] for r in rows)
    inc = sum(r["inc"] for r in rows)
    stick = sum(r["stick"] for r in rows)
    front_b = sum(r["front_b"] for r in rows)
    front_c = sum(r["front_c"] for r in rows)
    e2e_b = sum(r["front_b"] + dmap[r["sha"]] for r in rows)
    e2e_c = sum(r["front_c"] + dmap[r["sha"]] for r in rows)

    text(40, 16, "COHORT PHASE SUMS (128 TARGETS) AND THE E2E PANEL", 2, INK)
    text(40, 42, "RELATIONS PHASE, COUNTED bitop/v1, F-ACC CHARGED IN B AND C", 2, GREY)

    # left panel: relations bars A/B/C
    x0, y0, pw, ph = 70, 90, 520, 380
    vmax = max(rel_a, rel_b, rel_c) * 1.15

    def Yb(v):
        return y0 + ph - v / vmax * ph

    bars = [("A FROZEN", rel_a, "#9ca3af"), ("B F-ACC", rel_b, F_BAR), ("C STICK", rel_c, F_BAR2)]
    bw = 120
    for k, (name, v, col) in enumerate(bars):
        bx = x0 + 40 + k * 160
        ops.append(("rect", bx, Yb(v), bw, y0 + ph - Yb(v), col, INK, 1))
        text(bx + 6, Yb(v) - 22, fmt_e(v), 2, INK)
        text(bx + 20, y0 + ph + 10, name, 2, INK)
    # delta annotations
    ops.append(("arrow", x0 + 40 + bw + 8, Yb(rel_a) - 40, x0 + 40 + 160 + bw - 8, Yb(rel_b) - 40, ORANGE, 2))
    text(x0 + 60, Yb(rel_a) - 64, f"F-ACC +{fmt_e(inc)}", 2, ORANGE)
    ops.append(("arrow", x0 + 40 + 160 + bw + 8, Yb(rel_b) - 10, x0 + 40 + 320 + bw - 8, Yb(rel_c) - 10, BLUE, 2))
    text(x0 + 250, Yb(rel_b) - 34, f"C1 {fmt_e(stick)}", 2, BLUE)
    ops.append(("line", x0, y0 + ph, x0 + pw, y0 + ph, INK, 2, None))

    # right panel: E2E bars
    x1 = 660
    e2max = max(e2e_b, e2e_c) * 1.15

    def Ye(v):
        return y0 + ph - v / e2max * ph

    for k, (name, v, col) in enumerate([("B", e2e_b, F_BAR), ("C", e2e_c, F_BAR2)]):
        bx = x1 + 60 + k * 180
        ops.append(("rect", bx, Ye(v), 120, y0 + ph - Ye(v), col, INK, 1))
        text(bx + 4, Ye(v) - 22, fmt_e(v), 2, INK)
        text(bx + 46, y0 + ph + 10, name, 2, INK)
    e2 = analysis["E2E_with_l1c1_descent"]
    text(x1 + 20, y0 + ph + 40, f"E2E_WITH_L1C1 RATIO {e2['point']:.4f} [{e2['ci95'][0]:.4f}, {e2['ci95'][1]:.4f}]", 2, INK)
    text(x1 + 20, y0 + ph + 64, "FRONT + RUN-1 C_L1C1 (COMMITTED DESCENT COST)", 2, GREY)

    # verdict line
    text(40, H - 120, f"R_RELATIONS {analysis['R_relations']['point']:.6f} "
         f"[{analysis['R_relations']['ci95'][0]:.6f}, {analysis['R_relations']['ci95'][1]:.6f}] "
         f"-> {analysis['R_relations_verdict']}", 2, INK)
    text(40, H - 96, f"R_FRONT {analysis['R_front']['point']:.6f}   "
         f"R_PIPELINE {analysis['R_pipeline']['point']:.6f}   "
         f"R_LA {analysis['R_linear_algebra']['point']:.6f} (EXPECTED 1.0)", 2, GREY)
    text(40, H - 60, "ALL VALUES [PCC:UNVERIFIED]. SOURCE: RESULTS.tsv + ANALYSIS.json OF THE FROZEN RUN.", 2, GREY)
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
        elif op[0] == "arrow":
            _, x1, y1, x2, y2, color, w = op
            out.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{color}" stroke-width="{w}"/>')
            ang = math.atan2(y2 - y1, x2 - x1)
            L = 9
            p1 = (x2 - L * math.cos(ang - 0.4), y2 - L * math.sin(ang - 0.4))
            p2 = (x2 - L * math.cos(ang + 0.4), y2 - L * math.sin(ang + 0.4))
            out.append(f'<polygon points="{x2:.1f},{y2:.1f} {p1[0]:.1f},{p1[1]:.1f} {p2[0]:.1f},{p2[1]:.1f}" fill="{color}"/>')
    for x, y, s, scale, color in texts:
        s = mv.sanitize(s)
        size = 7 * scale
        esc = s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
        out.append(f'<text x="{x:.1f}" y="{y + size - 1:.1f}" font-family="DejaVu Sans Mono, monospace" font-size="{size}" fill="{color}" xml:space="preserve">{esc}</text>')
    out.append('</svg>')
    return "\n".join(out) + "\n"


def png_page(ops, texts, W, H, path):
    cv = mv.Canvas(W, H)
    import math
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
        elif op[0] == "arrow":
            _, x1, y1, x2, y2, color, w = op
            rgb = mv.hex_to_rgb(color)
            cv.line(int(x1), int(y1), int(x2), int(y2), rgb, w)
            ang = math.atan2(y2 - y1, x2 - x1)
            L = 9
            p = [(x2, y2),
                 (x2 - L * math.cos(ang - 0.4), y2 - L * math.sin(ang - 0.4)),
                 (x2 - L * math.cos(ang + 0.4), y2 - L * math.sin(ang + 0.4))]
            cv.polygon([(int(a), int(b)) for a, b in p], rgb)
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

    # REPORT.pdf: text pages from a run-record markdown + figure pages
    record = os.path.join(outdir, "REPORT.md")
    doc = mv.PDFDoc()
    tpages = mv.text_page_content(mv.readme_to_pdf_lines(record) if os.path.exists(record) else [("REPORT.md missing", True, 12)])
    d1 = (1240, 560, vector_ops_for_pdf(ops1, texts1, 1240, 560))
    d2 = (1240, 620, vector_ops_for_pdf(ops2, texts2, 1240, 620))
    pdf = doc.build(tpages + [d1, d2])
    with open(os.path.join(outdir, "REPORT.pdf"), "wb") as fh:
        fh.write(pdf)
    for n in os.listdir(outdir):
        print(n, os.path.getsize(os.path.join(outdir, n)))


if __name__ == "__main__":
    main()
