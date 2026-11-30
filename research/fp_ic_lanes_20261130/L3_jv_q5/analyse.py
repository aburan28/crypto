#!/usr/bin/env python3
"""L3 analysis: per-cell tables, log-log fits of IC and rho total cost in Q = q^5,
crossover, distance remaining, SVG figure.  All numbers [pcc:unverified].
Run:  python3 -I analyse.py   (from this directory)"""
import json, glob, math, os, random, sys
import numpy as np

T95 = {1:12.706,2:4.303,3:3.182,4:2.776,5:2.571,6:2.447,7:2.365,8:2.306,9:2.262,10:2.228,11:2.201,12:2.179,13:2.160,14:2.145,15:2.131,16:2.120,17:2.110,18:2.101,19:2.093,20:2.086,22:2.074,24:2.064,26:2.056,28:2.048,30:2.042}
def t95(df):
    if df in T95: return T95[df]
    ks = sorted(T95); 
    for k in ks:
        if k >= df: return T95[k]
    return 1.96

def ols(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float); n = len(x)
    A = np.vstack([x, np.ones(n)]).T
    (b, a), *_ = np.linalg.lstsq(A, y, rcond=None)
    res = y - (a + b * x)
    s2 = float(res @ res) / (n - 2) if n > 2 else float('nan')
    sxx = float(((x - x.mean())**2).sum())
    se = math.sqrt(s2 / sxx) if n > 2 else float('nan')
    t = t95(n - 2)
    return dict(slope=b, icpt=a, se=se, lo=b - t * se, hi=b + t * se, n=n, resid_sd=math.sqrt(s2))

def lb(v): return math.log2(v)
def comb4(m): return m*(m-1)*(m-2)*(m-3)//24

cells = {}
for f in sorted(glob.glob('data/q*_s*.jsonl')):
    rows = [json.loads(l) for l in open(f) if l.strip()]
    kinds = {}
    for r in rows: kinds.setdefault(r['kind'], []).append(r)
    if 'cell_done' not in kinds: 
        print('incomplete', f, file=sys.stderr); continue
    c = kinds['cell'][0]
    d = dict(q=c['q'], seed=c['seed'], Q=float(c['q'])**5, order=int(c['order']), ell=int(c['ell']),
             h=int(c['cofactor']), m=c['base_m'], tries=c['curve_tries'],
             a=c['curve_a'], b=c['curve_b'], c=c['fp5_c'],
             setup_sym=c['setup_sym_precompute_muls'], rss=c['peak_rss_mb'] if 'peak_rss_mb' in c else 0)
    d['rss'] = kinds['cell_done'][0]['peak_rss_mb']; d['wall_s'] = kinds['cell_done'][0]['wall_s']
    fs = kinds['f4_summary'][0]
    d.update(C_trial=fs['C_trial_mean'], C_sd=fs['C_trial_sd'], ms_trial=fs['ms_trial_mean'], n_f4=fs['n'],
             agree=fs['mitm_agree_all'])
    rs = kinds['rho_summary'][0]
    rv = [r for r in kinds.get('rho', [])]
    d['rho_brent_ops_first_pass'] = rs['ops_mean']
    rf = f.replace('data/', 'data_rho/')
    if os.path.exists(rf):
        rr = [json.loads(l) for l in open(rf) if l.strip()]
        rk = {}
        for r in rr: rk.setdefault(r['kind'], []).append(r)
        if 'cell_done' in rk:
            assert int(rk['cell'][0]['order']) == d['order'] and rk['cell'][0]['curve_a'] == c['curve_a'], 'rho pass on a different curve'
            rs = rk['rho_summary'][0]; rv = rk.get('rho', [])
            d['rho_pass'] = 'dp'
    d.update(rho_ops=rs['ops_mean'], rho_muls=rs['muls_mean'], c_add=rs['c_add'], rho_n=rs['n'], rho_model_ops=rs['model_ops'])
    d['rho_ops_over_model'] = rs['ops_mean'] / rs['model_ops']
    d['rho_all_verified'] = all(r['verified'] for r in rv)
    d['rho_ops_list'] = [r['walk_ops'] for r in rv]
    d['census_attempts_per_success'] = d['order'] / (16.0 * comb4(d['m']))
    if 'ic' in kinds:
        ic = kinds['ic'][0]
        d['ic'] = ic
    cells[(d['q'], d['seed'])] = d

C = sorted(cells.values(), key=lambda d: (d['q'], d['seed']))
if not C: sys.exit('no data')
dl = [d for d in C if 'ic' in d and d['ic']['complete_dlp']]
# calibration kappa: attempts / ((m+1) * census)
kap = []
for d in dl:
    ic = d['ic']
    if ic['verified']:
        d['kappa'] = ic['attempts'] / ((d['m'] + 1) * d['census_attempts_per_success'])
        d['rows_per_m1'] = ic['rows'] / (d['m'] + 1)
        d['succ_kappa'] = ic['attempts'] / (ic['successful_attempts'] * d['census_attempts_per_success'])
        kap.append(d['kappa'])
kappa_gm = math.exp(np.mean(np.log(kap))) if kap else float('nan')
kappa_sd_log = float(np.std(np.log(kap), ddof=1)) if len(kap) > 1 else float('nan')
for d in C:
    d['ic_model_attempts'] = kappa_gm * (d['m'] + 1) * d['census_attempts_per_success']
    d['ic_model_muls'] = d['ic_model_attempts'] * d['C_trial']
    d['ic_meas_muls'] = d['ic']['online_muls_charged'] if d in dl and d['ic']['verified'] else None

qs = sorted(set(d['q'] for d in C))
per_q = []
for q in qs:
    cs = [d for d in C if d['q'] == q]
    r = dict(q=q, Q=float(q)**5, n_cells=len(cs), m=float(np.mean([d['m'] for d in cs])),
             C_trial=float(np.mean([d['C_trial'] for d in cs])),
             ms_trial=float(np.mean([d['ms_trial'] for d in cs])),
             rho_muls=float(np.mean([d['rho_muls'] for d in cs])),
             rho_ops=float(np.mean([d['rho_ops'] for d in cs])),
             rho_model_ops=float(np.mean([d['rho_model_ops'] for d in cs])),
             c_add=float(np.mean([d['c_add'] for d in cs])),
             ic_model=float(np.mean([d['ic_model_muls'] for d in cs])),
             ic_attempts_model=float(np.mean([d['ic_model_attempts'] for d in cs])),
             ell_bits=float(np.mean([math.log2(d['ell']) for d in cs])))
    meas = [d['ic_meas_muls'] for d in cs if d['ic_meas_muls']]
    r['ic_meas'] = float(np.exp(np.mean(np.log(meas)))) if meas else None
    r['ic_meas_n'] = len(meas)
    r['rss_max_mb'] = max(d['rss'] for d in cs)
    per_q.append(r)

X = lambda Q: math.log2(Q)
fits = {}
fits['rho'] = ols([X(r['Q']) for r in per_q], [lb(r['rho_muls']) for r in per_q])
fits['ic_model'] = ols([X(r['Q']) for r in per_q], [lb(r['ic_model']) for r in per_q])
mq = [r for r in per_q if r['ic_meas']]
fits['ic_meas_perq'] = ols([X(r['Q']) for r in mq], [lb(r['ic_meas']) for r in mq]) if len(mq) > 2 else None
mc = [d for d in C if d['ic_meas_muls']]
fits['ic_meas_cells'] = ols([X(d['Q']) for d in mc], [lb(d['ic_meas_muls']) for d in mc]) if len(mc) > 2 else None
rc = C
fits['ic_model_cells'] = ols([X(d['Q']) for d in C], [lb(d['ic_model_muls']) for d in C])
fits['rho_ideal_cells'] = ols([X(d['Q']) for d in C], [lb(d['rho_model_ops']*d['c_add']) for d in C])
fits['rho_cells'] = ols([X(d['Q']) for d in rc], [lb(d['rho_muls']) for d in rc])
# attempts alone (no C_trial): the number of decomposition attempts, model & measured
fits['attempts_model'] = ols([X(r['Q']) for r in per_q], [lb(r['ic_attempts_model']) for r in per_q])
fits['C_trial'] = ols([X(r['Q']) for r in per_q], [lb(r['C_trial']) for r in per_q])
for r in per_q:
    r['ratio_model'] = r['ic_model'] / r['rho_muls']
    r['ratio_meas'] = r['ic_meas'] / r['rho_muls'] if r['ic_meas'] else None
    r['ratio_band'] = [r['ratio_model'] / 2.0, r['ratio_model']]   # rho walk priced at 1 GAE per step => rho x2

# crossover from the fitted lines (log2 Q where lines meet), bootstrap over per-q points
def cross(fa, fb):
    return (fb['icpt'] - fa['icpt']) / (fa['slope'] - fb['slope']) if fa['slope'] != fb['slope'] else float('nan')
x_cross = cross(fits['ic_model_cells'], fits['rho_cells'])
random.seed(20261130)
bs = []
xs = [X(d['Q']) for d in C]; ya = [lb(d['ic_model_muls']) for d in C]; yb = [lb(d['rho_muls']) for d in C]
for _ in range(4000):
    idx = [random.randrange(len(xs)) for _ in xs]
    if len(set(xs[i] for i in idx)) < 3: continue
    fa = ols([xs[i] for i in idx], [ya[i] for i in idx]); fb = ols([xs[i] for i in idx], [yb[i] for i in idx])
    if fa['slope'] < fb['slope']:
        bs.append(cross(fa, fb))
bs.sort()
x_cross_ci = (bs[int(0.025 * len(bs))], bs[int(0.975 * len(bs))]) if len(bs) > 100 else None
frac_bs_cross = len(bs) / 4000.0
# slope-difference bootstrap too
ratio_fit = ols(xs, [a - b for a, b in zip(ya, yb)])
x_cross_ideal = cross(fits['ic_model_cells'], fits['rho_ideal_cells'])

out = dict(policy='isogeny-labs/experiment-seeds/v1 (explicit seeds in data/*.jsonl; seed ^ (q<<20) ^ 0x13051130)',
           label='[pcc:unverified]', kappa_gm=kappa_gm, kappa_n=len(kap), kappa_sd_log=kappa_sd_log,
           kappa_values=kap, fits=fits, crossover_log2Q=x_cross, crossover_log2Q_vs_ideal_rho=x_cross_ideal, crossover_log2Q_ci95=x_cross_ci,
           crossover_bootstrap_fraction_with_crossing=frac_bs_cross,
           ratio_model_fit=ratio_fit, per_q=per_q,
           cells=[{k: v for k, v in d.items() if k not in ('ic',)} | ({'ic_summary': {k: d['ic'][k] for k in ('attempts','successful_attempts','rows','unknowns','verified','matches_planted','online_muls_charged','oracle_wall_s','projected_f4_wall_s','linear_algebra_mulmods_final_solve')}} if 'ic' in d else {}) for d in C])
json.dump(out, open('results.json', 'w'), indent=1)

# ---- text tables
def f(v, p=3): return '—' if v is None else f'{v:.{p}g}'
print('q  cells  m   log2Q  C_trial   ms/trial  rho_muls   rho_ops(model)  IC_meas   IC_model   IC/rho(model) [band]  IC/rho(meas)')
for r in per_q:
    print(f"{r['q']:5d} {r['n_cells']:2d} {r['m']:6.1f} {X(r['Q']):6.2f} {r['C_trial']:.3g} {r['ms_trial']:.0f} {r['rho_muls']:.3g} {r['rho_ops']:.0f}({r['rho_model_ops']:.0f}) {f(r['ic_meas'])} {r['ic_model']:.3g} {r['ratio_model']:.3g} [{r['ratio_band'][0]:.3g},{r['ratio_band'][1]:.3g}] {f(r['ratio_meas'])}")
for k, v in fits.items():
    if v: print(f"fit {k}: slope {v['slope']:.4f} [{v['lo']:.4f},{v['hi']:.4f}] n={v['n']} resid_sd={v['resid_sd']:.3f} (log2)")
print('kappa gm', kappa_gm, 'n', len(kap), 'sd(log)', kappa_sd_log)
print('crossover log2Q', x_cross, 'vs ideal rho', x_cross_ideal, x_cross_ci, 'frac boot crossing', frac_bs_cross)

# ---- figure (hand-written SVG; no plotting library on this host)
def svg_fig(path):
    W, H = 1100, 520
    L = []
    def panel(x0, y0, w, h, xlo, xhi, ylo, yhi, xt, yt, xl, yl, title):
        sx = lambda v: x0 + (v - xlo) / (xhi - xlo) * w
        sy = lambda v: y0 + h - (v - ylo) / (yhi - ylo) * h
        L.append(f'<rect x="{x0}" y="{y0}" width="{w}" height="{h}" fill="none" stroke="#888"/>')
        for t in xt:
            L.append(f'<line x1="{sx(t):.1f}" y1="{y0}" x2="{sx(t):.1f}" y2="{y0+h}" stroke="#ddd"/><text x="{sx(t):.1f}" y="{y0+h+16}" font-size="11" text-anchor="middle">{t}</text>')
        for t in yt:
            L.append(f'<line x1="{x0}" y1="{sy(t):.1f}" x2="{x0+w}" y2="{sy(t):.1f}" stroke="#ddd"/><text x="{x0-6}" y="{sy(t)+4:.1f}" font-size="11" text-anchor="end">{t}</text>')
        L.append(f'<text x="{x0+w/2}" y="{y0+h+36}" font-size="12" text-anchor="middle">{xl}</text>')
        L.append(f'<text x="{x0-44}" y="{y0+h/2}" font-size="12" text-anchor="middle" transform="rotate(-90 {x0-44} {y0+h/2})">{yl}</text>')
        L.append(f'<text x="{x0}" y="{y0-10}" font-size="13" font-weight="bold">{title}</text>')
        return sx, sy
    L.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="sans-serif"><rect width="{W}" height="{H}" fill="white"/>')
    # panel A: cost vs log2 Q, data range + extension to the crossover
    xa = [X(r['Q']) for r in per_q]
    xhi = max(max(xa) + 2, min(x_cross + 8, 330)) if x_cross == x_cross and x_cross > 0 else max(xa) + 2
    ya_all = [lb(r['ic_model']) for r in per_q] + [lb(r['rho_muls']) for r in per_q]
    yhi_A = max(fits['ic_model_cells']['icpt'] + fits['ic_model_cells']['slope'] * xhi, fits['rho_cells']['icpt'] + fits['rho_cells']['slope'] * xhi) + 4
    sx, sy = panel(70, 40, 470, 380, 10, xhi, 20, yhi_A, list(range(20, int(xhi), 40)), list(range(20, int(yhi_A), 20)),
                   'log2 Q  (Q = q^5)', 'log2 total cost (F_p mults)', 'A  cost vs Q: fits extended to the crossover')
    def line(fit, col, dash=''):
        a = (10, fit['icpt'] + fit['slope'] * 10); b = (xhi, fit['icpt'] + fit['slope'] * xhi)
        L.append(f'<line x1="{sx(a[0]):.1f}" y1="{sy(a[1]):.1f}" x2="{sx(b[0]):.1f}" y2="{sy(b[1]):.1f}" stroke="{col}" stroke-width="1.5" {dash}/>')
    line(fits['ic_model_cells'], '#d95f02', 'stroke-dasharray="5,3"'); line(fits['rho_cells'], '#1b9e77', 'stroke-dasharray="5,3"')
    for r in per_q:
        L.append(f'<circle cx="{sx(X(r["Q"])):.1f}" cy="{sy(lb(r["ic_model"])):.1f}" r="3.5" fill="none" stroke="#d95f02"/>')
        L.append(f'<circle cx="{sx(X(r["Q"])):.1f}" cy="{sy(lb(r["rho_muls"])):.1f}" r="3.5" fill="#1b9e77"/>')
        if r['ic_meas']:
            L.append(f'<circle cx="{sx(X(r["Q"])):.1f}" cy="{sy(lb(r["ic_meas"])):.1f}" r="3.5" fill="#d95f02"/>')
    if x_cross == x_cross and 10 < x_cross < xhi:
        yc = 0
        L.append(f'<line x1="{sx(x_cross):.1f}" y1="40" x2="{sx(x_cross):.1f}" y2="420" stroke="#666" stroke-dasharray="2,3"/><text x="{sx(x_cross)-4:.1f}" y="56" font-size="11" text-anchor="end">crossover log2 Q = {x_cross:.0f}</text>')
    L.append(f'<text x="80" y="62" font-size="11" fill="#d95f02">IC (Joux-Vitse n-1): slope {fits["ic_model_cells"]["slope"]:.3f} [{fits["ic_model_cells"]["lo"]:.3f}, {fits["ic_model_cells"]["hi"]:.3f}]</text>')
    L.append(f'<text x="80" y="78" font-size="11" fill="#1b9e77">rho (negation map): slope {fits["rho_cells"]["slope"]:.3f} [{fits["rho_cells"]["lo"]:.3f}, {fits["rho_cells"]["hi"]:.3f}]</text>')
    L.append('<text x="80" y="94" font-size="10" fill="#444">filled orange = complete verified DLP; hollow = calibrated model; green = measured rho</text>')
    # panel B: ratio IC/rho vs log2 Q in the measured range
    rb = [lb(r['ratio_model']) for r in per_q]
    lo, hi = math.floor(min(rb)) - 1, math.ceil(max(rb)) + 1
    xlo2, xhi2 = min(xa) - 2, max(xa) + 2
    sx2, sy2 = panel(630, 40, 430, 380, xlo2, xhi2, lo, hi, list(range(int(xlo2) // 5 * 5 + 5, int(xhi2), 5)), list(range(lo, hi + 1, 2)),
                     'log2 Q  (Q = q^5)', 'log2 (IC cost / rho cost)', 'B  distance remaining: IC / matched rho')
    pts = ' '.join(f'{sx2(X(r["Q"])):.1f},{sy2(lb(r["ratio_model"])):.1f}' for r in per_q)
    L.append(f'<polyline points="{pts}" fill="none" stroke="#d95f02" stroke-dasharray="3,2"/>')
    for r in per_q:
        L.append(f'<circle cx="{sx2(X(r["Q"])):.1f}" cy="{sy2(lb(r["ratio_model"])):.1f}" r="3.5" fill="none" stroke="#d95f02"/>')
        if r['ratio_meas']:
            L.append(f'<circle cx="{sx2(X(r["Q"])):.1f}" cy="{sy2(lb(r["ratio_meas"])):.1f}" r="3.5" fill="#d95f02"/>')
    L.append(f'<text x="640" y="62" font-size="11">ratio slope in log2 Q: {ratio_fit["slope"]:.3f} [{ratio_fit["lo"]:.3f}, {ratio_fit["hi"]:.3f}]</text>')
    L.append(f'<text x="640" y="78" font-size="11">IC wins only if ratio &lt; 1 (log2 &lt; 0): distance remaining shown</text>')
    L.append('<text x="70" y="500" font-size="10" fill="#444">[pcc:unverified] counts in F_p multiplications, 1 thread, contended host; vendored f4_fp engine; relation oracle = MITM (set-equal to F4 on all checked cases), each attempt charged measured F4 cost.</text>')
    L.append('</svg>')
    open(path, 'w').write('\n'.join(L))
svg_fig('fig_cost_vs_Q.svg')
os.system('convert -density 150 fig_cost_vs_Q.svg fig_cost_vs_Q.png 2>/dev/null')
