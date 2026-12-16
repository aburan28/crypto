#!/usr/bin/env python3
"""Summarise rows.jsonl of pdp_split_fb_profile into results.tsv and an SVG.

Every number printed here is a development check: [pcc:unverified].
"""
import json, sys, pathlib

d = pathlib.Path(__file__).parent
rows = []
for f in sorted(d.glob("rows*.jsonl")):
    for l in open(f):
        if l.strip():
            r = json.loads(l); r["source"] = f.name; rows.append(r)
# A plateau is provisional (three equal values certify nothing); a profile
# without extinction stays censored whatever the producer wrote.
for r in rows:
    pr = r["profile"]
    pr["censored"] = pr["extinction"] is None
    pr.setdefault("homogenised", False)
    pr.setdefault("plateau", None); pr.setdefault("plateau_from", None)
    pr["predicted_zero_degree"] = next((x["degree"] for x in pr["rows"] if x["predicted"] == 0 and x["degree"] > 0), None)
    pr["first_dev_above"] = next((x["degree"] for x in pr["rows"] if x["hilbert"] > x["predicted"]), None)
hdr = ["source","mode","fb_size","instance","plan","arm","n_vars_profiled","equation_degrees","macaulay_bound",
       "predicted_dreg_affine_ring","predicted_zero_degree_profiled_ring","max_degree","last_degree",
       "rank_deviation_below_first","first_dev_above","extinction","plateau_provisional","plateau_from","censored",
       "max_hf_minus_pred","wall_s_total"]
out = ["\t".join(hdr)]
for r in rows:
    pr = r["profile"]; prow = pr["rows"]
    dev = max((x["hilbert"] - x["predicted"]) for x in prow)
    out.append("\t".join(str(v) for v in [
        r["source"], "homogenised" if pr["homogenised"] else "leading-forms",
        r["fb_size"], r["instance"], "+".join(map(str, r["plan"])), r["arm"], pr.get("n_vars_profiled", r["n_vars"]),
        ",".join(map(str, r["equation_degrees"])), r["macaulay_bound"], r["predicted_dreg"], pr["predicted_zero_degree"],
        r["max_degree"], prow[-1]["degree"], pr["first_fall"], pr["first_dev_above"], pr["extinction"],
        pr["plateau"], pr["plateau_from"], pr["censored"], dev, f'{pr["wall_s_total"]:.1f}']))
(d / "results.tsv").write_text("\n".join(out) + "\n")
print("\n".join(out))

# Figure: measured hf vs prediction per (fb, plan), system arm, instance 0.
W, H = 760, 420
rows = [r for r in rows if not r["profile"]["homogenised"]]  # one graded ring per figure
cells = sorted({(r["fb_size"], tuple(r["plan"])) for r in rows})
cols = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b", "#17becf", "#7f7f7f"]
svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" font-family="sans-serif" font-size="11">',
       f'<rect width="{W}" height="{H}" fill="white"/>',
       '<text x="20" y="20" font-size="13">Leading-form Macaulay rank profile, system arm, instance 0: solid hf(D), dashed semi-regular series; plateaus provisional [pcc:unverified]</text>']
import math
L, R, T, B = 50, W - 200, 40, H - 40
maxd = max(x["degree"] for r in rows for x in r["profile"]["rows"]) or 1
maxh = max(max(x["hilbert"], x["predicted"]) for r in rows for x in r["profile"]["rows"]) or 1
def X(dg): return L + (R - L) * dg / maxd
def Y(h): return B - (B - T) * math.log10(1 + h) / math.log10(1 + maxh)
svg.append(f'<line x1="{L}" y1="{B}" x2="{R}" y2="{B}" stroke="black"/><line x1="{L}" y1="{T}" x2="{L}" y2="{B}" stroke="black"/>')
svg.append(f'<text x="{(L+R)/2}" y="{B+30}" text-anchor="middle">degree D</text>')
svg.append(f'<text x="12" y="{(T+B)/2}" transform="rotate(-90 12 {(T+B)/2})" text-anchor="middle">hf(D), log10(1+hf)</text>')
for dg in range(0, maxd + 1, max(1, maxd // 10)):
    svg.append(f'<text x="{X(dg)}" y="{B+14}" text-anchor="middle">{dg}</text>')
for i, (fb, plan) in enumerate(cells):
    c = cols[i % len(cols)]
    for r in rows:
        if r["fb_size"] == fb and tuple(r["plan"]) == plan and r["arm"] == "system" and r["instance"] == 0:
            pts = r["profile"]["rows"]
            svg.append('<polyline fill="none" stroke="%s" stroke-width="2" points="%s"/>' % (c, " ".join(f'{X(x["degree"]):.1f},{Y(x["hilbert"]):.1f}' for x in pts)))
            svg.append('<polyline fill="none" stroke="%s" stroke-width="1.2" stroke-dasharray="5,4" points="%s"/>' % (c, " ".join(f'{X(x["degree"]):.1f},{Y(x["predicted"]):.1f}' for x in pts)))
            if r["predicted_dreg"] is not None:
                svg.append(f'<line x1="{X(r["predicted_dreg"]):.1f}" y1="{T}" x2="{X(r["predicted_dreg"]):.1f}" y2="{B}" stroke="{c}" stroke-dasharray="2,3" opacity="0.6"/>')
            if r["profile"]["extinction"] is not None:
                svg.append(f'<circle cx="{X(r["profile"]["extinction"]):.1f}" cy="{Y(0):.1f}" r="4" fill="{c}"/>')
    ex = [r["profile"]["extinction"] for r in rows if r["fb_size"] == fb and tuple(r["plan"]) == plan and r["arm"] == "system"]
    svg.append(f'<rect x="{R+12}" y="{T + 18*i}" width="12" height="3" fill="{c}"/><text x="{R+30}" y="{T+6+18*i}">|FB|={fb} [{",".join(map(str,plan))}] ext {ex} plateau {[r["profile"]["plateau"] for r in rows if r["fb_size"] == fb and tuple(r["plan"]) == plan and r["arm"] == "system"]}</text>')
svg.append('</svg>')
(d / "hilbert_profiles.svg").write_text("\n".join(svg))
