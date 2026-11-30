#!/usr/bin/env python3
"""Lay out recorded values from ../out/*.json into SVG figures.

This script computes nothing about curves: it reads the native binary's JSON records
(research/m61_p25_ic_20261129/native, `p25`) and draws them. Run via render.sh.
"""
import glob
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "out")

PALETTE = {"root": "#1b4f9c", "random": "#c2641b", "ap": "#6a6a6a", "planted": "#2e7d32"}


def load_yield_records():
    recs = []
    for path in sorted(glob.glob(os.path.join(OUT, "k*-n*-*-*.json")) + glob.glob(os.path.join(OUT, "e40-*.json"))):
        name = os.path.basename(path)
        if "planted" in name or "solve" in name:
            continue
        with open(path) as fh:
            try:
                rec = json.load(fh)
            except json.JSONDecodeError:
                continue
        if not isinstance(rec, dict) or "hits" not in rec or "lambda_model" not in rec:
            continue
        rec["_file"] = name
        if not rec.get("projected"):
            rec["lambda_model"] = rec.get("lambda_full_group", rec["lambda_model"])
        rec["targets"] = rec.get("T")
        kind = "root" if ("-root-" in name or name.startswith("e40-n")) else ("ap" if "-ap-" in name else "random")
        rec["base"] = kind
        recs.append(rec)
    return recs


def svg_header(w, h):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" font-family="DejaVu Sans, Arial, sans-serif" font-size="11">',
            f'<rect width="{w}" height="{h}" fill="white"/>']


def fmt(x):
    if x == 0:
        return "0"
    e = int(math.floor(math.log10(abs(x))))
    if -2 <= e <= 4:
        return f"{x:.3g}"
    return f"{x/10**e:.2f}e{e}"


def plot_yield(recs, path):
    """Observed mean decompositions per target against the uniform-model λ, one point per run.

    Both axes logarithmic; the diagonal is the model. Error bars: ±1.96·sqrt(hits)/T (Poisson)."""
    pts = []
    for r in recs:
        lam = r.get("lambda_model")
        T = r.get("targets")
        hits = r.get("hits")
        if not lam or not T:
            continue
        mean = hits / T
        se = 1.96 * math.sqrt(max(hits, 1)) / T
        pts.append((lam, mean, se, r.get("base", "?"), r.get("k"), r.get("B")))
    if not pts:
        return
    W, H = 640, 420
    L, R_, Tm, Bm = 70, 20, 20, 60
    lams = [p[0] for p in pts] + [p[1] + p[2] for p in pts if p[1] + p[2] > 0]
    lo = 10 ** math.floor(math.log10(min(x for x in lams if x > 0)) - 0.7)
    hi = 10 ** math.ceil(math.log10(max(lams)) + 0.2)

    def sx(v):
        return L + (math.log10(v) - math.log10(lo)) / (math.log10(hi) - math.log10(lo)) * (W - L - R_)

    def sy(v):
        return H - Bm - (math.log10(v) - math.log10(lo)) / (math.log10(hi) - math.log10(lo)) * (H - Tm - Bm)

    s = svg_header(W, H)
    # grid at decades
    d = int(math.log10(lo))
    while 10 ** d <= hi:
        v = 10 ** d
        s.append(f'<line x1="{sx(v):.1f}" y1="{Tm}" x2="{sx(v):.1f}" y2="{H-Bm}" stroke="#ddd"/>')
        s.append(f'<line x1="{L}" y1="{sy(v):.1f}" x2="{W-R_}" y2="{sy(v):.1f}" stroke="#ddd"/>')
        s.append(f'<text x="{sx(v):.1f}" y="{H-Bm+16}" text-anchor="middle">1e{d}</text>')
        s.append(f'<text x="{L-6}" y="{sy(v)+4:.1f}" text-anchor="end">1e{d}</text>')
        d += 1
    s.append(f'<line x1="{sx(lo):.1f}" y1="{sy(lo):.1f}" x2="{sx(hi):.1f}" y2="{sy(hi):.1f}" stroke="#999" stroke-dasharray="5,4"/>')
    s.append(f'<rect x="{L}" y="{Tm}" width="{W-L-R_}" height="{H-Tm-Bm}" fill="none" stroke="#444"/>')
    for lam, mean, se, base, k, B in pts:
        c = PALETTE.get(base, "#000")
        x = sx(lam)
        if mean > 0:
            y = sy(mean)
            ylo = sy(max(mean - se, lo))
            yhi = sy(min(mean + se, hi))
            s.append(f'<line x1="{x:.1f}" y1="{ylo:.1f}" x2="{x:.1f}" y2="{yhi:.1f}" stroke="{c}" stroke-width="1.2"/>')
            marker = f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{c}" fill-opacity="0.85"/>' if base == "root" else f'<rect x="{x-3.5:.1f}" y="{y-3.5:.1f}" width="7" height="7" fill="{c}" fill-opacity="0.75"/>'
            s.append(marker)
        else:
            # zero observed: draw an open marker at the lower edge with the upper bound
            yhi = sy(min(se, hi))
            s.append(f'<line x1="{x:.1f}" y1="{H-Bm}" x2="{x:.1f}" y2="{yhi:.1f}" stroke="{c}" stroke-width="1.2"/>')
            s.append(f'<circle cx="{x:.1f}" cy="{H-Bm-4:.1f}" r="4" fill="white" stroke="{c}"/>')
    s.append(f'<text x="{(L+W-R_)/2:.0f}" y="{H-14}" text-anchor="middle">uniform-model λ = 16·C(B,4)/N_eff (decompositions per target)</text>')
    s.append(f'<text transform="translate(16,{(Tm+H-Bm)/2:.0f}) rotate(-90)" text-anchor="middle">observed mean per target (95 % Poisson)</text>')
    # legend
    lx, ly = L + 12, Tm + 12
    s.append(f'<circle cx="{lx}" cy="{ly}" r="4" fill="{PALETTE["root"]}"/><text x="{lx+10}" y="{ly+4}">root base x ∈ μ_n</text>')
    s.append(f'<rect x="{lx-3.5}" y="{ly+14}" width="7" height="7" fill="{PALETTE["random"]}"/><text x="{lx+10}" y="{ly+22}">random x-base, equal B</text>')
    s.append(f'<rect x="{lx-3.5}" y="{ly+32}" width="7" height="7" fill="{PALETTE["ap"]}"/><text x="{lx+10}" y="{ly+40}">additive-progression control</text>')
    s.append(f'<line x1="{lx-6}" y1="{ly+54}" x2="{lx+6}" y2="{ly+54}" stroke="#999" stroke-dasharray="5,4"/><text x="{lx+10}" y="{ly+58}">observed = model</text>')
    s.append("</svg>")
    with open(path, "w") as fh:
        fh.write("\n".join(s))


def plot_gate(path_json, path_svg):
    if not os.path.exists(path_json):
        return
    with open(path_json) as fh:
        g = json.load(fh)
    rows = g.get("rows", [])
    if not rows:
        return
    W, H = 640, 400
    L, R_, Tm, Bm = 70, 20, 20, 60
    Bs = [r["B"] for r in rows]
    series = [
        ("budget_per_trial", "per-trial budget left by matched rho (GA)", "#1b4f9c", True),
        ("ga_2plus2_per_trial", "generic 2+2 cost per trial (GA)", "#c2641b", False),
        ("probes_1plus3_per_trial", "generic 1+3 probes per trial (table of 8·C(B,3) sums)", "#6a6a6a", False),
    ]
    rows = [r for r in rows if isinstance(r.get("B"), (int, float)) and r.get("B", 0) <= 20000]
    vals = [r[k] for k, *_ in series for r in rows if isinstance(r.get(k), (int, float)) and r.get(k, 0) > 0]
    lo = 10 ** math.floor(math.log10(min(vals)))
    hi = 10 ** math.ceil(math.log10(max(vals)))
    bl, bh = min(Bs), max(Bs)

    def sx(b):
        return L + (math.log10(b) - math.log10(bl)) / (math.log10(bh) - math.log10(bl)) * (W - L - R_)

    def sy(v):
        return H - Bm - (math.log10(v) - math.log10(lo)) / (math.log10(hi) - math.log10(lo)) * (H - Tm - Bm)

    s = svg_header(W, H)
    d = int(math.log10(lo))
    while 10 ** d <= hi:
        v = 10 ** d
        s.append(f'<line x1="{L}" y1="{sy(v):.1f}" x2="{W-R_}" y2="{sy(v):.1f}" stroke="#ddd"/>')
        s.append(f'<text x="{L-6}" y="{sy(v)+4:.1f}" text-anchor="end">1e{d}</text>')
        d += 1
    for b in Bs:
        s.append(f'<text x="{sx(b):.1f}" y="{H-Bm+16}" text-anchor="middle" font-size="9">{b}</text>')
    s.append(f'<rect x="{L}" y="{Tm}" width="{W-L-R_}" height="{H-Tm-Bm}" fill="none" stroke="#444"/>')
    for key, label, color, _ in series:
        pts = [(sx(r["B"]), sy(r[key])) for r in rows if r.get(key, 0) > 0]
        if len(pts) > 1:
            s.append('<polyline fill="none" stroke="%s" stroke-width="2" points="%s"/>' % (color, " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)))
        for x, y in pts:
            s.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="{color}"/>')
    s.append(f'<text x="{(L+W-R_)/2:.0f}" y="{H-14}" text-anchor="middle">factor-base size B (lift-valid x-coordinates), E40, cofactor-7 projection</text>')
    s.append(f'<text transform="translate(16,{(Tm+H-Bm)/2:.0f}) rotate(-90)" text-anchor="middle">group additions per trial</text>')
    lx, ly = L + 12, Tm + 14
    for i, (key, label, color, _) in enumerate(series):
        s.append(f'<line x1="{lx-6}" y1="{ly+18*i}" x2="{lx+8}" y2="{ly+18*i}" stroke="{color}" stroke-width="2"/><text x="{lx+14}" y="{ly+18*i+4}">{label}</text>')
    s.append("</svg>")
    with open(path_svg, "w") as fh:
        fh.write("\n".join(s))


def main():
    recs = load_yield_records()
    plot_yield(recs, os.path.join(HERE, "yield_vs_model.svg"))
    plot_gate(os.path.join(OUT, "gate.json"), os.path.join(HERE, "gate_budget.svg"))


if __name__ == "__main__":
    main()
