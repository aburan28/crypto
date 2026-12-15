#!/usr/bin/env python3
"""Summarise the affine Hilbert profiles into results.tsv and a figure.

Certification: a cell is certified only where the profile's value equals the
independently enumerated solution count (PROTOCOL.md section 3, amendment A1).
Every number is [pcc:unverified].
"""
import json, pathlib, math

d = pathlib.Path(__file__).parent
rows = []
for f in sorted(d.glob("rows*.jsonl")) + sorted(d.glob("probe*.jsonl")):
    for line in open(f):
        if line.strip():
            r = json.loads(line); r["source"] = f.name; rows.append(r)

hdr = ["source", "fb_size", "instance", "plan", "target_class", "arm", "n_vars",
       "equation_degrees", "macaulay_bound", "enumerated_solutions", "last_degree",
       "value_at_last", "max_generator_degree", "certified_from", "certified_value",
       "pre_entry_plateau", "censored", "wall_s_total"]
out = ["\t".join(hdr)]
for r in rows:
    pr = r["profile"]; prof = pr["rows"]
    vals = [x["affine_hilbert"] for x in prof]
    degs = r["equation_degrees"]; maxdeg = max(degs)
    sols = r.get("enumerated_solutions")
    # certified: the first degree from which every later value equals the count
    cert_from = None
    if sols is not None:
        for i, v in enumerate(vals):
            if v == sols and all(w == sols for w in vals[i:]):
                cert_from = prof[i]["degree"]; break
    # a plateau before the largest generator entered the span
    pre = None
    for i in range(2, len(vals)):
        if prof[i]["degree"] < maxdeg and vals[i] == vals[i-1] == vals[i-2]:
            pre = prof[i-2]["degree"]; break
    out.append("\t".join(str(x) for x in [
        r["source"], r["fb_size"], r["instance"], "+".join(map(str, r["plan"])),
        r.get("target_class", "random"), r["arm"], r["n_vars"],
        ",".join(map(str, degs)), r["macaulay_bound"], sols, prof[-1]["degree"],
        vals[-1], maxdeg, cert_from, (sols if cert_from is not None else None),
        pre, cert_from is None, f'{pr["wall_s_total"]:.1f}']))
(d / "results.tsv").write_text("\n".join(out) + "\n")
print("\n".join(out))

# Figure: the profiles, system arms, with the generator-entry degree marked.
W, H, L, R, T, B = 820, 460, 60, 600, 46, 410
sysrows = [r for r in rows if r["arm"] == "system"]
if sysrows:
    maxd = max(x["degree"] for r in sysrows for x in r["profile"]["rows"])
    maxv = max(x["affine_hilbert"] for r in sysrows for x in r["profile"]["rows"])
    def X(dg): return L + (R - L) * dg / max(maxd, 1)
    def Y(v): return B - (B - T) * v / max(maxv, 1)
    cols = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b", "#17becf", "#7f7f7f"]
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" font-family="sans-serif" font-size="11">',
           f'<rect width="{W}" height="{H}" fill="white"/>',
           '<text x="20" y="20" font-size="13">Affine Hilbert function of the membership systems (system arms); dotted line: largest generator degree, where that generator first enters the span</text>',
           '<text x="20" y="36" font-size="11" fill="#555">The limit is the enumerated solution count; a value above it means the degree-bounded span has not yet captured the ideal [pcc:unverified]</text>',
           f'<line x1="{L}" y1="{B}" x2="{R}" y2="{B}" stroke="black"/><line x1="{L}" y1="{T}" x2="{L}" y2="{B}" stroke="black"/>',
           f'<text x="{(L+R)/2}" y="{B+34}" text-anchor="middle">degree D</text>',
           f'<text x="16" y="{(T+B)/2}" transform="rotate(-90 16 {(T+B)/2})" text-anchor="middle">affine Hilbert function</text>']
    for dg in range(0, maxd + 1, max(1, maxd // 11)):
        svg.append(f'<text x="{X(dg)}" y="{B+16}" text-anchor="middle">{dg}</text>')
    for v in [0, maxv // 2, maxv]:
        svg.append(f'<text x="{L-6}" y="{Y(v)+4}" text-anchor="end">{v}</text>')
    seen = {}
    for i, r in enumerate(sysrows):
        key = (r["fb_size"], tuple(r["plan"]), r.get("target_class", "random"))
        if key in seen:
            continue
        seen[key] = i
        c = cols[len(seen) % len(cols)]
        pts = r["profile"]["rows"]
        dash = ' stroke-dasharray="6,3"' if key[2] == "random" else ''
        svg.append('<polyline fill="none" stroke="%s" stroke-width="2"%s points="%s"/>' % (
            c, dash, " ".join(f'{X(x["degree"]):.1f},{Y(x["affine_hilbert"]):.1f}' for x in pts)))
        md = max(r["equation_degrees"])
        svg.append(f'<line x1="{X(md):.1f}" y1="{T}" x2="{X(md):.1f}" y2="{B}" stroke="{c}" stroke-dasharray="2,4" opacity="0.55"/>')
        sols = r.get("enumerated_solutions")
        lab = f'|FB|={key[0]} [{",".join(map(str,key[1]))}] {key[2]}' + (f', {sols} sol' if sols is not None else '')
        y = T + 17 * (len(seen) - 1)
        svg.append(f'<rect x="{R+12}" y="{y}" width="12" height="3" fill="{c}"/><text x="{R+30}" y="{y+5}">{lab}</text>')
    svg.append('</svg>')
    (d / "affine_profiles.svg").write_text("\n".join(svg))
