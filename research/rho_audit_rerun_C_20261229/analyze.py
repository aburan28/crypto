#!/usr/bin/env python3
"""Plan C rerun analysis, exactly as frozen in PROTOCOL.md sections 5-7."""
import json, math, glob, os, sys
from collections import defaultdict
import numpy as np

SD = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(SD, 'raw')
RNG = np.random.default_rng(20261229)      # frozen in seeds.json
NB = 2000
R_INV, R_LMUL = 15.0, 1.1                  # N4V2_FIXED

def meq(r, r_inv=R_INV, r_l=R_LMUL):
    return r['c.mul'] + r_inv * r['c.inv'] + r_l * r['c.lmul']

rows = []
for f in sorted(glob.glob(os.path.join(RAW, '*.jsonl'))):
    grid = os.path.basename(f).split('_')[0]
    for line in open(f):
        line = line.strip()
        if not line.startswith('{'):
            continue
        r = json.loads(line)
        if r.get('rec') != 'rho':
            continue
        r['grid'] = grid
        rows.append(r)

out = {'n_runs': len(rows)}
by = defaultdict(list)
for r in rows:
    by[(r['grid'], r['arm'], r['q'], r['seed'])].append(r)

# ---------------------------------------------------------------- C1 identity control
c1 = defaultdict(dict)
for r in rows:
    if r['grid'] != 'C1':
        continue
    c1[(r['q'], r['seed'], r['i'])][r['arm']] = r
FIELDS = ['ok','steps','adds','dps','restarts','lookahead','cycles','cycle_adds',
          'c.mul','c.inv','c.add','c.lmul','c.ladd','c.hash','c.cmp']
mismatch, ncmp = [], 0
for k, d in sorted(c1.items()):
    if 'neg' not in d:
        continue
    for arm in ('lanesK1','lanesQ1'):
        if arm not in d:
            continue
        ncmp += 1
        bad = [f for f in FIELDS if d['neg'][f] != d[arm][f]]
        if bad:
            mismatch.append((k, arm, bad))
out['C1'] = {'pairs_compared': ncmp, 'mismatches': len(mismatch),
             'examples': [[list(m[0]), m[1], m[2]] for m in mismatch[:5]]}

# ---------------------------------------------------------------- per (arm, q) aggregates
agg = {}
for (grid, arm, q, seed), v in by.items():
    agg.setdefault((arm, q), []).extend(v)

def boot_mean(x, nb=NB):
    x = np.asarray(x, float)
    if len(x) == 0:
        return (float('nan'),)*3
    idx = RNG.integers(0, len(x), size=(nb, len(x)))
    bs = x[idx].mean(axis=1)
    return float(x.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))

PUB_RINV = {991:15.589, 2011:17.1899, 4051:18.4236, 8191:19.3786, 16363:20.4518, 32719:21.4998}
cells = {}
for (arm, q), v in sorted(agg.items()):
    ok = [r for r in v if r['ok']]
    ell = v[0]['ell']
    m, lo, hi = boot_mean([meq(r) for r in ok])
    mp_, lop, hip = boot_mean([meq(r, PUB_RINV[q], R_LMUL) for r in ok])
    st = np.mean([r['steps'] for r in ok]) if ok else float('nan')
    cells[(arm, q)] = dict(arm=arm, q=q, ell=ell, n=len(v), n_ok=len(ok),
                           meq=m, lo=lo, hi=hi, meq_pub=mp_, lo_pub=lop, hi_pub=hip,
                           steps=float(st), sse=float(st/math.sqrt(ell)),
                           wall=float(np.mean([r['wall'] for r in ok])) if ok else float('nan'))
out['cells'] = [cells[k] for k in sorted(cells)]

# ---------------------------------------------------------------- C2 calibration rule
excl = []
for (arm, q), c in sorted(cells.items()):
    if arm == 'plain':
        band = (1.0, 1.5)
    elif arm == 'neg':
        band = (0.75, 1.15)
    else:
        band = (0.75, 1.5)
    if not (band[0] <= c['sse'] <= band[1]):
        excl.append(dict(arm=arm, q=q, sse=c['sse'], band=band))
out['C2_excluded'] = excl
EX = {(e['arm'], e['q']) for e in excl}

# ---------------------------------------------------------------- G4 A/A
aa = []
for q in sorted({r['q'] for r in rows if r['grid'] == 'G4'}):
    A = [meq(r) for r in rows if r['grid']=='G4' and r['q']==q and r['arm']=='neg' and r['i'] < 30 and r['ok']]
    B = [meq(r) for r in rows if r['grid']=='G4' and r['q']==q and r['arm']=='neg' and r['i'] >= 30 and r['ok']]
    if not A or not B:
        continue
    A, B = np.array(A), np.array(B)
    bs = (A[RNG.integers(0,len(A),(NB,len(A)))].mean(1) / B[RNG.integers(0,len(B),(NB,len(B)))].mean(1))
    aa.append(dict(q=q, nA=len(A), nB=len(B), ratio=float(A.mean()/B.mean()),
                   lo=float(np.percentile(bs,2.5)), hi=float(np.percentile(bs,97.5))))
out['AA'] = aa
AA_SPREAD = max([max(abs(a['ratio']-1), a['hi']-1, 1-a['lo']) for a in aa], default=0.0)
out['AA_spread'] = AA_SPREAD

# ---------------------------------------------------------------- phi: strong-rho factor
def phi(ref, arm, q, r_inv=None):
    a = [meq(r, r_inv, R_LMUL) if r_inv else meq(r) for r in agg.get((ref,q),[]) if r['ok']]
    b = [meq(r, r_inv, R_LMUL) if r_inv else meq(r) for r in agg.get((arm,q),[]) if r['ok']]
    if not a or not b:
        return None
    a, b = np.array(a), np.array(b)
    bs = a[RNG.integers(0,len(a),(NB,len(a)))].mean(1) / b[RNG.integers(0,len(b),(NB,len(b)))].mean(1)
    return dict(ref=ref, arm=arm, q=q, phi=float(a.mean()/b.mean()),
                lo=float(np.percentile(bs,2.5)), hi=float(np.percentile(bs,97.5)))

QS = sorted({q for (_, q) in cells})
ARMS = sorted({a for (a, _) in cells if a.startswith('lanes') and not a.endswith('1')})
phis = {}
for ref in ('neg','plain'):
    for arm in ARMS:
        for q in QS:
            if (arm,q) in EX or (ref,q) in EX:
                continue
            p = phi(ref, arm, q)
            if p:
                pp = phi(ref, arm, q, PUB_RINV[q])
                p['phi_pub_rinv'] = pp['phi'] if pp else None
                phis[(ref,arm,q)] = p
out['phi'] = [phis[k] for k in sorted(phis)]

def best_phi(ref, q):
    cand = [v for (rf,a,qq), v in phis.items() if rf==ref and qq==q]
    return max(cand, key=lambda v: v['phi']) if cand else None
out['phi_best'] = {f'{ref}@{q}': best_phi(ref,q) for ref in ('neg','plain') for q in QS if best_phi(ref,q)}

# ---------------------------------------------------------------- repricing the published cells
# row 16 (B0, quartic_n4_20261019/n4v2), published against rho_neg and rho_plain
PUB = []
for l in open(os.path.join(SD, 'published.jsonl')):
    PUB.append(json.loads(l))

def verdict(lo0, hi0, lo1, hi1):
    if lo0 > 1 and lo1 > 1:
        return 'REVERSED'
    if hi0 < 1 and hi1 < 1:
        return 'SURVIVES'
    return 'UNRESOLVED'

rep = []
for p in PUB:
    q, ref = p['q'], p['rho']
    bp = best_phi(ref, q)
    if bp is None:
        rep.append(dict(p, phi=None, note='no measured phi at this q (outside the frozen panel)'))
        continue
    f, flo, fhi = bp['phi'], bp['lo'], bp['hi']
    r = dict(p)
    r['phi_arm'], r['phi'], r['phi_lo'], r['phi_hi'] = bp['arm'], f, flo, fhi
    for i, w in enumerate(('w0','w01','w1')):
        r[f'new_{w}']    = p['ratio'][i]*f
        r[f'new_{w}_lo'] = p['lo'][i]*flo
        r[f'new_{w}_hi'] = p['hi'][i]*fhi
    r['verdict'] = verdict(r['new_w0_lo'], r['new_w0_hi'], r['new_w1_lo'], r['new_w1_hi'])
    r['published_verdict'] = verdict(p['lo'][0], p['hi'][0], p['lo'][2], p['hi'][2])
    rep.append(r)
out['repriced'] = rep

# ---------------------------------------------------------------- reproduction check
PUB_RHO_MEQ = {('plain',991):1429569.0,('plain',2011):4317426.0,('plain',4051):12297850.0,
               ('plain',8191):38843370.0,('plain',16363):108777900.0,('plain',32719):268900200.0,
               ('neg',991):1269777.0,('neg',2011):3130471.0,('neg',4051):9113939.0,
               ('neg',8191):25166510.0,('neg',16363):72093970.0,('neg',32719):228256900.0}
# published rho_meq[0] in n4v2 summary.json uses that size's MEASURED r_inv (PUB_RINV)
reproduction = []
for (arm,q), pm in sorted(PUB_RHO_MEQ.items()):
    c = cells.get((arm,q))
    if not c:
        continue
    reproduction.append(dict(arm=arm, q=q, published=pm, measured=c['meq_pub'],
                             rel=c['meq_pub']/pm - 1.0,
                             published_sse=None, measured_sse=c['sse']))
out['reproduction'] = reproduction

json.dump(out, open(os.path.join(SD,'analysis.json'),'w'), indent=1)
print(json.dumps({k:out[k] for k in ('n_runs','C1','C2_excluded','AA','AA_spread')}, indent=1))
print('\nphi_best:'); 
for k,v in out['phi_best'].items(): print(' ', k, round(v['phi'],4), [round(v['lo'],4),round(v['hi'],4)], v['arm'], 'pub_rinv', round(v['phi_pub_rinv'],4) if v.get('phi_pub_rinv') else None)
print('\ncells:')
for c in out['cells']:
    print(f"  {c['arm']:10s} q={c['q']:6d} n_ok={c['n_ok']:3d}/{c['n']:3d} meq={c['meq']:.4e} [{c['lo']:.3e},{c['hi']:.3e}] steps/sqrt_ell={c['sse']:.3f} wall={c['wall']:.3f}")
print('\nreproduction (measured/published - 1, at the published r_inv):')
for r in out['reproduction']: print(f"  {r['arm']:6s} q={r['q']:6d} {r['rel']*100:+6.1f}%  sse={r['measured_sse']:.3f}")
print('\nrepriced:')
for r in out['repriced']:
    if r.get('phi') is None:
        print(f"  {r['row']} {r['ic']} vs {r['rho']} q={r['q']}: {r['note']}"); continue
    print(f"  row{r['row']} {r['ic']}/{r['rho']} q={r['q']:6d} phi={r['phi']:.3f}[{r['phi_lo']:.3f},{r['phi_hi']:.3f}]({r['phi_arm']})"
          f"  w0 {r['ratio'][0]:.3f}->{r['new_w0']:.3f}[{r['new_w0_lo']:.3f},{r['new_w0_hi']:.3f}]"
          f"  w1 {r['ratio'][2]:.3f}->{r['new_w1']:.3f}[{r['new_w1_lo']:.3f},{r['new_w1_hi']:.3f}]"
          f"  {r['published_verdict']} -> {r['verdict']}")
