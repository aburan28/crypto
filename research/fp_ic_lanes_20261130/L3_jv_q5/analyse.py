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
fits['ic_model_vs_order'] = ols([math.log2(d['order']) for d in C], [lb(d['ic_model_muls']) for d in C])
fits['rho_vs_ell'] = ols([math.log2(d['ell']) for d in C], [lb(d['rho_muls']) for d in C])
fits['ic_model_vs_order_slope_note'] = None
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

# asymptotic closed form with measured constants: IC = 12 kappa q^2 C_trial ; rho = (sqrt(pi)/2) q^2.5 c_add rho_over_model
Cbar = float(np.mean([d['C_trial'] for d in C])); cadd = float(np.mean([d['c_add'] for d in C]))
big = [d['rho_ops_over_model'] for d in C if d['q'] >= 101]
rho_f = float(np.mean(big))
def qstar(kappa, Ct, ca, rf): return (12 * kappa * Ct / ((math.sqrt(math.pi) / 2) * ca * rf)) ** 2
kap_se = kappa_sd_log / math.sqrt(max(len(kap), 1))
cf = dict(C_trial=Cbar, c_add=cadd, rho_over_model_q_ge_101=rho_f, kappa=kappa_gm,
          log2_q_star=math.log2(qstar(kappa_gm, Cbar, cadd, rho_f)),
          log2_q_star_kappa_ci=[math.log2(qstar(kappa_gm * math.exp(s_ * 2 * kap_se), Cbar, cadd, rho_f)) for s_ in (-1, 1)])
cf['log2_Q_star'] = 5 * cf['log2_q_star']
out = dict(closed_form_crossover=cf, policy='isogeny-labs/experiment-seeds/v1 (explicit seeds in data/*.jsonl; seed ^ (q<<20) ^ 0x13051130)',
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
    if v and isinstance(v, dict): print(f"fit {k}: slope {v['slope']:.4f} [{v['lo']:.4f},{v['hi']:.4f}] n={v['n']} resid_sd={v['resid_sd']:.3f} (log2)")
print('kappa gm', kappa_gm, 'n', len(kap), 'sd(log)', kappa_sd_log)
print('crossover log2Q', x_cross, 'vs ideal rho', x_cross_ideal, x_cross_ci, 'frac boot crossing', frac_bs_cross)


print('closed-form crossover', cf)

# ---- figure: one drawing description rendered to SVG and PNG (PIL; no rsvg on this host)
from PIL import Image, ImageDraw, ImageFont
class Canvas:
    def __init__(self, w, h, scale=2):
        self.w, self.h, self.k = w, h, scale
        self.svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" font-family="sans-serif"><rect width="{w}" height="{h}" fill="white"/>']
        self.img = Image.new('RGB', (w * scale, h * scale), 'white'); self.d = ImageDraw.Draw(self.img)
    def _f(self, size): return ImageFont.load_default(size=int(size * self.k))
    def line(self, x1, y1, x2, y2, col='#000', sw=1, dash=None):
        da = f' stroke-dasharray="{dash}"' if dash else ''
        self.svg.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{col}" stroke-width="{sw}"{da}/>')
        k = self.k
        if dash:
            on, off = [float(v) for v in dash.split(',')]
            L = math.hypot(x2 - x1, y2 - y1); n = max(int(L / (on + off)), 1)
            for i in range(n + 1):
                a = i * (on + off) / L; b = min((i * (on + off) + on) / L, 1)
                if a > 1: break
                self.d.line([((x1 + (x2 - x1) * a) * k, (y1 + (y2 - y1) * a) * k), ((x1 + (x2 - x1) * b) * k, (y1 + (y2 - y1) * b) * k)], fill=col, width=int(sw * k))
        else:
            self.d.line([(x1 * k, y1 * k), (x2 * k, y2 * k)], fill=col, width=int(sw * k))
    def rect(self, x, y, w, h, col='#888'):
        self.svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="none" stroke="{col}"/>')
        self.d.rectangle([x * self.k, y * self.k, (x + w) * self.k, (y + h) * self.k], outline=col, width=self.k)
    def circle(self, x, y, r, col, fill=False):
        self.svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{col if fill else "none"}" stroke="{col}"/>')
        k = self.k
        self.d.ellipse([(x - r) * k, (y - r) * k, (x + r) * k, (y + r) * k], outline=col, fill=col if fill else None, width=k)
    def text(self, x, y, t, size=11, col='#000', anchor='start', rot=False, bold=False):
        te = t.replace('&', '&amp;').replace('<', '&lt;')
        tr = f' transform="rotate(-90 {x} {y})"' if rot else ''
        self.svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{col}" text-anchor="{anchor}"{tr}{" font-weight=\"bold\"" if bold else ""}>{te}</text>')
        f = self._f(size); k = self.k
        bb = self.d.textbbox((0, 0), t, font=f); tw, th = bb[2] - bb[0], bb[3] - bb[1] + 4 * k
        if rot:
            im = Image.new('RGBA', (tw + 4, th + 4), (255, 255, 255, 0)); ImageDraw.Draw(im).text((2, 0), t, font=f, fill=col)
            im = im.rotate(90, expand=True); px = int(x * k - im.width / 2 - 3 * k); py = int(y * k - im.height / 2)
            self.img.paste(im, (px, py), im)
        else:
            ox = {'start': 0, 'middle': tw / 2, 'end': tw}[anchor]
            self.d.text((x * k - ox, y * k - th + 2 * k), t, font=f, fill=col)
    def save(self, base):
        open(base + '.svg', 'w').write('\n'.join(self.svg) + '</svg>')
        self.img.save(base + '.png')

def fig(base):
    cv = Canvas(1120, 540)
    OR, GR = '#d95f02', '#1b9e77'
    def panel(x0, y0, w, h, xlo, xhi, ylo, yhi, xt, yt, xl, yl, title):
        sx = lambda v: x0 + (v - xlo) / (xhi - xlo) * w
        sy = lambda v: y0 + h - (v - ylo) / (yhi - ylo) * h
        cv.rect(x0, y0, w, h)
        for t in xt: cv.line(sx(t), y0, sx(t), y0 + h, '#ddd'); cv.text(sx(t), y0 + h + 16, str(t), 11, anchor='middle')
        for t in yt: cv.line(x0, sy(t), x0 + w, sy(t), '#ddd'); cv.text(x0 - 6, sy(t) + 4, str(t), 11, anchor='end')
        cv.text(x0 + w / 2, y0 + h + 36, xl, 12, anchor='middle'); cv.text(x0 - 40, y0 + h / 2, yl, 12, anchor='middle', rot=True)
        cv.text(x0, y0 - 10, title, 13, bold=True)
        return sx, sy
    fi, fr = fits['ic_model_cells'], fits['rho_cells']
    xa = [X(r['Q']) for r in per_q]
    xc = cf['log2_Q_star']
    xhi = max(xc + 12, max(xa) + 2)
    yat = lambda f_, x: f_['icpt'] + f_['slope'] * x
    ylo, yhi = 20, max(yat(fi, xhi), yat(fr, xhi)) + 6
    sx, sy = panel(80, 60, 470, 380, 10, xhi, ylo, yhi, list(range(20, int(xhi), 60)), list(range(20, int(yhi), 40)),
                   'log2 Q  (Q = q^5)', 'log2 total cost (F_p mults)', 'A  cost vs Q; fitted lines extended past the data')
    for f_, col in ((fi, OR), (fr, GR)):
        cv.line(sx(10), sy(yat(f_, 10)), sx(xhi), sy(yat(f_, xhi)), col, 1.5, '5,3')
    # the measured range
    cv.rect(sx(min(xa)), 60, sx(max(xa)) - sx(min(xa)), 380, '#bbb')
    for r in per_q:
        cv.circle(sx(X(r['Q'])), sy(lb(r['ic_model'])), 3.5, OR)
        cv.circle(sx(X(r['Q'])), sy(lb(r['rho_muls'])), 3.5, GR, True)
        if r['ic_meas']: cv.circle(sx(X(r['Q'])), sy(lb(r['ic_meas'])), 3.5, OR, True)
    cv.line(sx(xc), 60, sx(xc), 440, '#666', 1, '2,3')
    cv.text(sx(xc) - 4, 76, f'closed-form crossover log2 Q = {xc:.0f}', 11, anchor='end')
    cv.text(90, 82, f'IC: free fit slope {fi["slope"]:.3f} [{fi["lo"]:.3f}, {fi["hi"]:.3f}]', 11, OR)
    cv.text(90, 98, f'rho (neg. map): free fit slope {fr["slope"]:.3f} [{fr["lo"]:.3f}, {fr["hi"]:.3f}]', 11, GR)
    cv.text(90, 114, 'filled orange: complete verified DLP; hollow: calibrated cost; green: measured rho', 10, '#444')
    cv.text(90, 128, 'grey box: measured range q = 11..1021', 10, '#444')
    rb = [lb(r['ratio_model']) for r in per_q]
    lo, hi = math.floor(min(rb)) - 1, math.ceil(max(rb)) + 1
    xlo2, xhi2 = min(xa) - 2, max(xa) + 2
    sx2, sy2 = panel(650, 60, 440, 380, xlo2, xhi2, lo, hi, list(range(int(xlo2) // 5 * 5 + 5, int(xhi2), 5)), list(range(lo, hi + 1, 2)),
                     'log2 Q  (Q = q^5)', 'log2 (IC cost / rho cost)', 'B  distance remaining: IC / matched rho')
    pts = [(sx2(X(r['Q'])), sy2(lb(r['ratio_model']))) for r in per_q]
    for (a, b), (c_, d_) in zip(pts, pts[1:]): cv.line(a, b, c_, d_, OR, 1, '3,2')
    for r in per_q:
        cv.circle(sx2(X(r['Q'])), sy2(lb(r['ratio_model'])), 3.5, OR)
        if r['ratio_meas']: cv.circle(sx2(X(r['Q'])), sy2(lb(r['ratio_meas'])), 3.5, OR, True)
    cv.line(sx2(xlo2), sy2(yat({'icpt': ratio_fit['icpt'], 'slope': ratio_fit['slope']}, xlo2)), sx2(xhi2), sy2(yat({'icpt': ratio_fit['icpt'], 'slope': ratio_fit['slope']}, xhi2)), '#555', 1.2)
    cv.text(660, 82, f'ratio slope per log2 Q: {ratio_fit["slope"]:.3f} [{ratio_fit["lo"]:.3f}, {ratio_fit["hi"]:.3f}]', 11)
    cv.text(660, 98, 'IC beats rho only below log2 ratio = 0', 11)
    cv.text(80, 520, '[pcc:unverified]  F_p multiplications, 1 thread, contended host.  Relation oracle = MITM (set-equal to F4 on every checked case); each attempt charged the measured F4 cost.', 10, '#444')
    cv.save(base)
fig('fig_cost_vs_Q')
