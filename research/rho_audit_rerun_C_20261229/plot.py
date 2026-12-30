#!/usr/bin/env python3
import json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

SD = os.path.dirname(os.path.abspath(__file__))
a = json.load(open(os.path.join(SD,'analysis.json')))
fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6))

# (a) strong-rho factor phi against q, per batched arm, reference neg
ph = a['phi']
arms = sorted({p['arm'] for p in ph})
cols = plt.cm.viridis(np.linspace(0.05, 0.85, len(arms)))
for c, arm in zip(cols, arms):
    pts = sorted([p for p in ph if p['arm']==arm and p['ref']=='neg'], key=lambda p:p['q'])
    if not pts: continue
    q = [p['q'] for p in pts]; y=[p['phi'] for p in pts]
    lo=[p['phi']-p['lo'] for p in pts]; hi=[p['hi']-p['phi'] for p in pts]
    ax[0].errorbar(q, y, yerr=[lo,hi], marker='o', ms=4, lw=1.4, capsize=3, color=c, label=arm)
ax[0].axhline(1.0, color='0.3', lw=1, ls='-')
ax[0].axhspan(1-a['AA_spread'], 1+a['AA_spread'], color='0.85', zorder=0, label='A/A spread')
ax[0].axhspan(1.2, 1.6, color='#d98', alpha=.25, zorder=0, label="AUDIT's assumed 1.2-1.6")
ax[0].set_xscale('log'); ax[0].set_xlabel('q'); ax[0].set_ylabel(r'$\varphi$ = M-eq(rho_neg) / M-eq(batched)')
ax[0].set_title('(a) what batching actually buys')
ax[0].legend(fontsize=7, loc='upper left'); ax[0].grid(alpha=.3)

# (b) steps / sqrt(ell): the calibration control
for c, arm in zip(plt.cm.plasma(np.linspace(0.05,0.8,len(set(x['arm'] for x in a['cells'])))),
                  sorted({x['arm'] for x in a['cells']})):
    pts = sorted([x for x in a['cells'] if x['arm']==arm], key=lambda x:x['q'])
    ax[1].plot([p['q'] for p in pts], [p['sse'] for p in pts], marker='s', ms=4, lw=1.2, color=c, label=arm)
ax[1].axhline(np.sqrt(np.pi/4), color='k', ls='--', lw=1.2, label=r'$\sqrt{\pi/4}=0.886$')
ax[1].set_xscale('log'); ax[1].set_xlabel('q'); ax[1].set_ylabel(r'mean steps / $\sqrt{\ell}$')
ax[1].set_title('(b) calibration control C2'); ax[1].legend(fontsize=7, ncol=2); ax[1].grid(alpha=.3)

# (c) repriced ratios
rep = [r for r in a['repriced'] if r.get('phi')]
for k,(row,ic,rho,mk,col) in enumerate([(16,'B0','neg','o','#2b6cb0'),(16,'B0','plain','^','#2f855a'),(28,'B2','plain','s','#9b2c2c')]):
    pts = sorted([r for r in rep if r['row']==row and r['ic']==ic and r['rho']==rho], key=lambda r:r['q'])
    if not pts: continue
    q=[p['q'] for p in pts]
    ax[2].plot(q, [p['ratio'][0] for p in pts], marker=mk, ms=4, ls=':', lw=1, color=col, alpha=.55,
               label=f'row {row} {ic}/{rho} published (w=0)')
    meas = [p for p in pts if not p.get('extrapolated')]
    ax[2].errorbar([p['q'] for p in meas], [p['new_w0'] for p in meas],
                   yerr=[[p['new_w0']-p['new_w0_lo'] for p in meas],[p['new_w0_hi']-p['new_w0'] for p in meas]],
                   marker=mk, ms=5, lw=1.6, capsize=3, color=col, label=f'row {row} {ic}/batched rho (w=0)')
    ext = [p for p in pts if p.get('extrapolated')]
    if ext:
        ax[2].errorbar([p['q'] for p in ext], [p['new_w0'] for p in ext],
                       yerr=[[p['new_w0']-p['new_w0_lo'] for p in ext],[p['new_w0_hi']-p['new_w0'] for p in ext]],
                       marker=mk, ms=7, mfc='none', ls='none', lw=1.2, capsize=3, color=col,
                       label=f'row {row} {ic}/batched rho, extrapolated phi (no run)')
ax[2].axhline(1.0, color='k', lw=1)
ax[2].set_xscale('log'); ax[2].set_yscale('log'); ax[2].set_xlabel('q')
ax[2].set_ylabel('IC / rho   (>1 = rho lower)')
ax[2].set_title('(c) repriced against the batched rho'); ax[2].legend(fontsize=6.5); ax[2].grid(alpha=.3)

fig.suptitle('Plan C rerun: GHS-weak B0/B2 against a batched negation rho (counted M-eq, r_inv=15, r_lmul=1.1)', fontsize=11)
fig.tight_layout(rect=[0,0,1,0.95])
fig.savefig(os.path.join(SD,'figure.svg'))
fig.savefig(os.path.join(SD,'figure.png'), dpi=160)
print('figure written')
