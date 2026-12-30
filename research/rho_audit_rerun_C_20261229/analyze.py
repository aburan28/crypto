#!/usr/bin/env python3
"""Plan C rerun analysis, as frozen in PROTOCOL.md sections 5-7.

Revision 2 (2026-12-30, after the verifier's rejection; see ADDENDUM-20261229.md
items 5-13).  Changes, all of them analysis-side only, on the same raw data:

  * D1  the per-(arm, q) aggregate is DEDUPLICATED by (arm, q, seed, i).  G4 and
        C1 re-execute (q, seed, i) keys that G1/G2 already ran, with the same
        planted k and the same walk stream (seeds.json "duplicate_streams_
        declared"), so those records are byte-identical replays, not new runs.
        Revision 1 pooled them, which weighted i < 30 up to 3x and inflated the
        effective sample size.  Duplicates are asserted identical and dropped.
  * D5  seed-matched phi is computed alongside the frozen pooled phi.  G3 runs
        seeds 1-3 only while the reference pools seeds 1-5; the pooled form is
        kept because PROTOCOL.md 6.1 freezes it, the matched form is reported
        next to it as a disclosed sensitivity.
  * D3  the q = 65479 repricing promised by PROTOCOL.md 7 is produced, from the
        published ratio and the panel's largest measured phi, flagged
        extrapolated=True (no run at that q, exactly as frozen).
  * D9  PUB_RINV/PUB_RLMUL now carry their source: the per-size medians printed
        by research/quartic_n4v2_20261020/results/summary.json (kind=ic_size,
        fields r_inv/r_lmul), which is the convention summ2.rs L208 uses for the
        published rho_meq.  Revision 1 used an uncited table that matched
        neither the source nor this host.
"""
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

rows, ratios = [], []
for f in sorted(glob.glob(os.path.join(RAW, '*.jsonl'))):
    grid = os.path.basename(f).split('_')[0]
    for line in open(f):
        line = line.strip()
        if not line.startswith('{'):
            continue
        r = json.loads(line)
        r['grid'] = grid
        if r.get('rec') == 'ratios':
            ratios.append(r)
        if r.get('rec') != 'rho':
            continue
        rows.append(r)

out = {'n_runs': len(rows), 'analysis_revision': 2}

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

# ---------------------------------------------------------------- D1: deduplicate replays
# The identity key of a run is (arm, q, seed, i): the instance is Inst::search(q, seed),
# the planted k is the (i+1)-th draw of Rng::new(seed ^ 0x1234) and the walk stream is
# Rng::new((seed*1000 + i) ^ tag).  Nothing else varies, so a repeat of the key is a
# bitwise replay of the same run.
GRID_ORDER = {'G1': 0, 'G2': 1, 'G3': 2, 'G4': 3, 'C1': 4}
bykey = defaultdict(list)
for r in rows:
    bykey[(r['arm'], r['q'], r['seed'], r['i'])].append(r)
dupes, dup_discrepant = 0, []
uniq = []
for k, v in sorted(bykey.items()):
    v = sorted(v, key=lambda r: (GRID_ORDER.get(r['grid'], 9), r['grid']))
    if len(v) > 1:
        dupes += len(v) - 1
        for o in v[1:]:
            bad = [f for f in FIELDS if v[0][f] != o[f]]
            if bad:
                dup_discrepant.append([list(k), v[0]['grid'], o['grid'], bad])
    uniq.append(v[0])
out['dedup'] = {'records_read': len(rows), 'distinct_keys': len(uniq),
                'duplicate_records_dropped': dupes,
                'duplicate_keys': sum(1 for v in bykey.values() if len(v) > 1),
                'duplicates_with_differing_counts': len(dup_discrepant),
                'examples': dup_discrepant[:5],
                'grid_pairs': {}}
gp = defaultdict(int)
for k, v in bykey.items():
    if len(v) > 1:
        gp['+'.join(sorted(x['grid'] for x in v))] += 1
out['dedup']['grid_pairs'] = dict(sorted(gp.items()))

agg = defaultdict(list)
for r in uniq:
    agg[(r['arm'], r['q'])].append(r)

def boot_mean(x, nb=NB):
    x = np.asarray(x, float)
    if len(x) == 0:
        return (float('nan'),)*3
    idx = RNG.integers(0, len(x), size=(nb, len(x)))
    bs = x[idx].mean(axis=1)
    return float(x.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))

# D9: the published summary's own per-size medians (kind=ic_size, r_inv / r_lmul in
# research/quartic_n4v2_20261020/results/summary.json), which is what summ2.rs L208
# prices the published rho_meq with.
PUB_RINV  = {991:11.8614, 2011:14.4942, 4051:14.5207, 8191:17.1311,
             16363:18.8147, 32719:19.4678}
PUB_RLMUL = {991:1.5528, 2011:1.6137, 4051:1.5513, 8191:1.5506,
             16363:1.5508, 32719:1.5510}
# This host's own measured conversion ratios, from the raw `ratios` records.
HOST_RINV = {}
for r in ratios:
    HOST_RINV.setdefault(r['q'], []).append(r['r_inv'])
HOST_RINV = {q: float(np.median(v)) for q, v in HOST_RINV.items()}
out['r_inv_tables'] = {'frozen_N4V2_FIXED': R_INV, 'published_source': PUB_RINV,
                       'measured_here_median': HOST_RINV}

cells = {}
for (arm, q), v in sorted(agg.items()):
    ok = [r for r in v if r['ok']]
    ell = v[0]['ell']
    m, lo, hi = boot_mean([meq(r) for r in ok])
    mp_, lop, hip = boot_mean([meq(r, PUB_RINV[q], PUB_RLMUL[q]) for r in ok])
    st = np.mean([r['steps'] for r in ok]) if ok else float('nan')
    cells[(arm, q)] = dict(arm=arm, q=q, ell=ell, n=len(v), n_ok=len(ok),
                           seeds=sorted({r['seed'] for r in v}),
                           meq=m, lo=lo, hi=hi, meq_pub=mp_, lo_pub=lop, hi_pub=hip,
                           steps=float(st), sse=float(st/math.sqrt(ell)),
                           meq_per_step=float(m/st) if st else float('nan'),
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
def _vals(arm, q, r_inv, seeds=None):
    v = [r for r in agg.get((arm, q), []) if r['ok']]
    if seeds is not None:
        v = [r for r in v if r['seed'] in seeds]
    if r_inv is None:
        return [meq(r) for r in v]
    return [meq(r, r_inv, PUB_RLMUL[q]) for r in v]

def phi(ref, arm, q, r_inv=None, seeds=None):
    a, b = _vals(ref, q, r_inv, seeds), _vals(arm, q, r_inv, seeds)
    if not a or not b:
        return None
    a, b = np.array(a), np.array(b)
    bs = a[RNG.integers(0,len(a),(NB,len(a)))].mean(1) / b[RNG.integers(0,len(b),(NB,len(b)))].mean(1)
    return dict(ref=ref, arm=arm, q=q, phi=float(a.mean()/b.mean()),
                lo=float(np.percentile(bs,2.5)), hi=float(np.percentile(bs,97.5)),
                n_ref=len(a), n_arm=len(b))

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
                # D5: seed-matched on the intersection of the two arms' seed sets
                sm = sorted(set(cells[(ref,q)]['seeds']) & set(cells[(arm,q)]['seeds']))
                p['seeds_ref'] = cells[(ref,q)]['seeds']
                p['seeds_arm'] = cells[(arm,q)]['seeds']
                p['seeds_matched'] = sm
                p['seed_matched'] = (p['seeds_ref'] == p['seeds_arm'])
                ps = phi(ref, arm, q, None, set(sm))
                if ps:
                    p['phi_sm'], p['phi_sm_lo'], p['phi_sm_hi'] = ps['phi'], ps['lo'], ps['hi']
                # steps ratio, seed-matched, for the mechanism table
                sa = np.mean([r['steps'] for r in agg[(ref,q)] if r['ok'] and r['seed'] in sm])
                sb = np.mean([r['steps'] for r in agg[(arm,q)] if r['ok'] and r['seed'] in sm])
                p['steps_ratio_sm'] = float(sb/sa)
                ma = np.mean(_vals(ref, q, None, set(sm))) / sa
                mb = np.mean(_vals(arm, q, None, set(sm))) / sb
                p['meq_per_step_ratio_sm'] = float(ma/mb)
                phis[(ref,arm,q)] = p
out['phi'] = [phis[k] for k in sorted(phis)]

def best_phi(ref, q):
    cand = [v for (rf,a,qq), v in phis.items() if rf==ref and qq==q]
    return max(cand, key=lambda v: v['phi']) if cand else None
out['phi_best'] = {f'{ref}@{q}': best_phi(ref,q) for ref in ('neg','plain') for q in QS if best_phi(ref,q)}

# panel-wide maxima, used for the frozen q = 65479 extrapolation (PROTOCOL.md 7)
def panel_max(ref):
    cand = [v for (rf,_,_), v in phis.items() if rf == ref]
    return max(cand, key=lambda v: v['phi']) if cand else None
out['phi_panel_max'] = {ref: panel_max(ref) for ref in ('neg','plain') if panel_max(ref)}

# ---------------------------------------------------------------- repricing the published cells
PUB = []
for l in open(os.path.join(SD, 'published.jsonl')):
    l = l.strip()
    if l.startswith('{'):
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
    extrapolated = False
    if bp is None:
        # PROTOCOL.md 7: q = 65479 is repriced from the published ratio WITHOUT a run.
        # The only honest rho-side factor available is the largest phi measured
        # anywhere in the panel; it is an upper bound on what batching could buy,
        # and it is reported as an extrapolation, never as a measurement at this q.
        bp = out['phi_panel_max'].get(ref)
        extrapolated = True
        if bp is None:
            rep.append(dict(p, phi=None, note='no measured phi for this reference arm'))
            continue
    f, flo, fhi = bp['phi'], bp['lo'], bp['hi']
    r = dict(p)
    r['phi_arm'], r['phi'], r['phi_lo'], r['phi_hi'] = bp['arm'], f, flo, fhi
    r['phi_from_q'], r['extrapolated'] = bp['q'], extrapolated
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
reproduction = []
for (arm,q), pm in sorted(PUB_RHO_MEQ.items()):
    c = cells.get((arm,q))
    if not c:
        continue
    host = float(np.mean(_vals(arm, q, HOST_RINV[q])))
    reproduction.append(dict(arm=arm, q=q, published=pm,
                             measured_at_published_rinv=c['meq_pub'],
                             rel=c['meq_pub']/pm - 1.0,
                             measured_at_host_rinv=host, rel_host=host/pm - 1.0,
                             r_inv_published=PUB_RINV[q], r_inv_host=HOST_RINV[q],
                             measured_sse=c['sse']))
out['reproduction'] = reproduction

json.dump(out, open(os.path.join(SD,'analysis.json'),'w'), indent=1)
print(json.dumps({k:out[k] for k in ('n_runs','analysis_revision','dedup','C1','C2_excluded','AA','AA_spread')}, indent=1))
print('\nphi_best (deduplicated, pooled as frozen; sm = seed-matched):')
for k,v in out['phi_best'].items():
    print(f"  {k:12s} {v['phi']:.4f} [{v['lo']:.4f},{v['hi']:.4f}] {v['arm']:9s} "
          f"seeds ref={v['seeds_ref']} arm={v['seeds_arm']} "
          f"sm {v.get('phi_sm',float('nan')):.4f} [{v.get('phi_sm_lo',float('nan')):.4f},{v.get('phi_sm_hi',float('nan')):.4f}]")
print('\ncells:')
for c in out['cells']:
    print(f"  {c['arm']:10s} q={c['q']:6d} n_ok={c['n_ok']:3d}/{c['n']:3d} meq={c['meq']:.4e} [{c['lo']:.3e},{c['hi']:.3e}] steps/sqrt_ell={c['sse']:.3f} meq/step={c['meq_per_step']:.1f}")
print('\nreproduction (measured/published - 1):')
for r in out['reproduction']:
    print(f"  {r['arm']:6s} q={r['q']:6d} at published r_inv={r['r_inv_published']:7.4f}: {r['rel']*100:+6.1f}%   at host r_inv={r['r_inv_host']:7.4f}: {r['rel_host']*100:+6.1f}%  sse={r['measured_sse']:.3f}")
print('\nrepriced:')
for r in out['repriced']:
    if r.get('phi') is None:
        print(f"  {r['row']} {r['ic']} vs {r['rho']} q={r['q']}: {r['note']}"); continue
    tag = ' EXTRAPOLATED' if r.get('extrapolated') else ''
    print(f"  row{r['row']} {r['ic']}/{r['rho']} q={r['q']:6d} phi={r['phi']:.3f}[{r['phi_lo']:.3f},{r['phi_hi']:.3f}]({r['phi_arm']}@q={r['phi_from_q']})"
          f"  w0 {r['ratio'][0]:.3f}->{r['new_w0']:.3f}[{r['new_w0_lo']:.3f},{r['new_w0_hi']:.3f}]"
          f"  w1 {r['ratio'][2]:.3f}->{r['new_w1']:.3f}[{r['new_w1_lo']:.3f},{r['new_w1_hi']:.3f}]"
          f"  {r['published_verdict']} -> {r['verdict']}{tag}")
print('\nmechanism, seed-matched steps and M-eq/step ratios vs the reference:')
for k in sorted(phis):
    v = phis[k]
    if v['ref'] != 'neg':
        continue
    print(f"  {v['arm']:9s} q={v['q']:6d} steps/neg={v['steps_ratio_sm']:.3f} meq_per_step neg/arm={v['meq_per_step_ratio_sm']:.3f} phi_sm={v.get('phi_sm',float('nan')):.3f}")
