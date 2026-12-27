"""Two SVG figures from analysis.json (stdlib only): ratios on a log axis with 95% intervals."""
import json, math, os
D = os.path.dirname(os.path.abspath(__file__))
rows = json.load(open(os.path.join(D, 'analysis.json')))
W, H, L, R, T, B = 760, 360, 70, 30, 40, 70
LO, HI = 0.2, 12.0
def X(v): return L + (math.log(v) - math.log(LO)) / (math.log(HI) - math.log(LO)) * (W - L - R)
def figure(title, series, path):
    n = len(rows); step = (H - T - B) / n
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" font-family="sans-serif" font-size="12">',
           f'<rect width="{W}" height="{H}" fill="white"/>',
           f'<text x="{W/2}" y="22" text-anchor="middle" font-size="14" font-weight="bold">{title}</text>']
    for t in (0.25, 0.5, 1, 2, 4, 8):
        out.append(f'<line x1="{X(t)}" y1="{T}" x2="{X(t)}" y2="{H-B}" stroke="{"#444" if t==1 else "#ddd"}" stroke-width="{1.6 if t==1 else 1}"/>')
        out.append(f'<text x="{X(t)}" y="{H-B+16}" text-anchor="middle">{t:g}</text>')
    for i, r in enumerate(rows):
        y0 = T + i * step
        out.append(f'<text x="{L-8}" y="{y0+step/2+4}" text-anchor="end">{r["curve"]} (c={r["columns"]})</text>')
        for j, (key, color, label) in enumerate(series):
            v = r[key]; y = y0 + step * (j + 1) / (len(series) + 1)
            lo, hi = v['ci95']; lo = max(lo, LO * 1.01); hi = min(hi, HI * 0.99)
            out.append(f'<line x1="{X(lo)}" y1="{y}" x2="{X(hi)}" y2="{y}" stroke="{color}" stroke-width="2"/>')
            out.append(f'<circle cx="{X(v["ratio"])}" cy="{y}" r="4.5" fill="{color}"/>')
    ly = H - 30
    for j, (key, color, label) in enumerate(series):
        out.append(f'<circle cx="{L + 10 + j*250}" cy="{ly}" r="4.5" fill="{color}"/><text x="{L + 20 + j*250}" y="{ly+4}">{label}</text>')
    out.append(f'<text x="{(L + W - R)/2}" y="{H-8}" text-anchor="middle" fill="#555">ratio of mean counted S (ecbench.gae per sqrt r), paired by target, 95% interval; log axis; 1 = parity</text>')
    out.append('</svg>')
    open(path, 'w').write('\n'.join(out))
os.makedirs(os.path.join(D, 'figures'), exist_ok=True)
figure('Unified m = 3 scan over the m = 2 baseline (above 1: m = 3 costs more)',
       [('m3_over_m2', '#c0392b', 'm = 3 / m = 2')], os.path.join(D, 'figures', 'fig1-m3-over-m2.svg'))
figure('Each orbit-IC arm over rho-frob (above 1: IC costs more)',
       [('m2_over_rho', '#2c7fb8', 'm = 2 / rho-frob'), ('m3_over_rho', '#c0392b', 'm = 3 / rho-frob')],
       os.path.join(D, 'figures', 'fig2-over-rho.svg'))
print('ok')
