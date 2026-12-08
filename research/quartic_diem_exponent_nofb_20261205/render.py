#!/usr/bin/env python3
"""Draw fig_r14_exponent.svg from analysis.json, prediction.json and stage1.json (no new computation
beyond the prediction band formula). Plain SVG, no plotting library.
Usage: python3 render.py   (run in the study directory)"""
import json, math

A = json.load(open("analysis.json"))
S1 = json.load(open("stage1.json"))
NOFB = "Q_diem_2lp_sfb_sge_nofb"
qs = A["qs_present"]
W, H = 760, 470
L, R, T, Bm = 70, 20, 40, 60
xmin, xmax = math.log(3500), math.log(300000)
fit = S1["arms"][NOFB]["fits"]["total_1.0"]
T975 = 4.302652729911275


def band(x):
    yh = fit["intercept"] + fit["slope"] * x
    h = T975 * fit["resid_sd"] * math.sqrt(1 + 1 / fit["n"] + (x - fit["xbar"]) ** 2 / fit["sxx"])
    return yh, yh - h, yh + h


rho = {q: math.log(A["per_q"][NOFB][str(q)]["rho"]["mean"]) for q in qs}
tot = {q: math.log(A["per_q"][NOFB][str(q)]["total_1.0"]["mean"]) for q in qs}
xs = [xmin + i * (xmax - xmin) / 60 for i in range(61)]
ys = [band(x) for x in xs]
ymin = min(min(b[1] for b in ys), min(tot.values())) - 0.5
ymax = max(max(b[2] for b in ys), max(rho.values())) + 0.5
ymin, ymax = math.floor(ymin), math.ceil(ymax)


def X(x): return L + (x - xmin) / (xmax - xmin) * (W - L - R)
def Y(y): return T + (ymax - y) / (ymax - ymin) * (H - T - Bm)


o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="sans-serif" font-size="11">',
     f'<rect width="{W}" height="{H}" fill="white"/>',
     f'<text x="{W/2}" y="16" text-anchor="middle" font-size="12">R14: ln total (GAE w=1) vs ln q, nofb arm, with stage-1 fit and frozen 262147 prediction  [pcc:unverified]</text>']
for yy in range(ymin, ymax + 1, 2):
    o.append(f'<line x1="{L}" x2="{W-R}" y1="{Y(yy):.1f}" y2="{Y(yy):.1f}" stroke="#ddd"/>')
    o.append(f'<text x="{L-6}" y="{Y(yy)+4:.1f}" text-anchor="end">{yy}</text>')
for q in qs:
    o.append(f'<line x1="{X(math.log(q)):.1f}" x2="{X(math.log(q)):.1f}" y1="{T}" y2="{H-Bm}" stroke="#eee"/>')
    o.append(f'<text x="{X(math.log(q)):.1f}" y="{H-Bm+14}" text-anchor="middle">{q}</text>')
o.append(f'<text x="{(L+W-R)/2}" y="{H-12}" text-anchor="middle">q (log axis)</text>')
o.append(f'<text x="14" y="{(T+H-Bm)/2}" transform="rotate(-90 14 {(T+H-Bm)/2})" text-anchor="middle">ln(cost), group additions</text>')
poly = " ".join(f"{X(x):.1f},{Y(b[2]):.1f}" for x, b in zip(xs, ys)) + " " + " ".join(f"{X(x):.1f},{Y(b[1]):.1f}" for x, b in reversed(list(zip(xs, ys))))
o.append(f'<polygon points="{poly}" fill="#4c78a8" fill-opacity="0.18" stroke="none"/>')
o.append(f'<polyline points="{" ".join(f"{X(x):.1f},{Y(b[0]):.1f}" for x, b in zip(xs, ys))}" fill="none" stroke="#4c78a8" stroke-width="1.5"/>')
o.append(f'<polyline points="{" ".join(f"{X(math.log(q)):.1f},{Y(rho[q]):.1f}" for q in qs)}" fill="none" stroke="#e45756" stroke-width="1.5" stroke-dasharray="5,3"/>')
for q in qs:
    o.append(f'<circle cx="{X(math.log(q)):.1f}" cy="{Y(rho[q]):.1f}" r="3" fill="#e45756"/>')
RUNS = A.get("run_totals", {})
for q in qs:
    for v in RUNS.get(str(q), []):
        o.append(f'<circle cx="{X(math.log(q)):.1f}" cy="{Y(math.log(v)):.1f}" r="2" fill="none" stroke="#333" stroke-opacity="0.45"/>')
    big = q == 262147
    o.append(f'<rect x="{X(math.log(q))-4:.1f}" y="{Y(tot[q])-4:.1f}" width="8" height="8" fill="{"#f58518" if big else "#4c78a8"}"/>')
ly = T + 8
for col, txt, dash in (("#4c78a8", "stage-1 fit (4099..131101), 95% prediction band (shaded), mean per q (squares)", ""),
                       ("#f58518", "262147 mean (orange square)", ""),
                       ("#e45756", "ideal negation rho sqrt(pi r/4), analytic (dashed red)", ""),
                       ("#333", "individual runs (open circles)", "")):
    o.append(f'<text x="{L+10}" y="{ly+4}" fill="{col}">{txt}</text>')
    ly += 14
o.append("</svg>")
open("fig_r14_exponent.svg", "w").write("\n".join(o))
