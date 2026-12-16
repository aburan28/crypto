#!/usr/bin/env python3
"""Figures from records/SUMMARY.json (plotting only). SVG + 150 dpi PNG."""
import json, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, FixedLocator
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
o = json.load(open(os.path.join(ROOT, 'records', 'SUMMARY.json')))
FAM = [('dickson_coset', 'Dickson coset Tr(w·μ_d)', 'C0'), ('dickson_subgroup', 'Dickson subgroup Tr(μ_d)', 'C1'),
       ('smooth_order_union', 'smooth-order union', 'C2'), ('interval', 'interval 1..L (control)', 'C3')]
cells = [c | {'p': r['p'], 'seed': r['seed']} for r in o['records'] for c in r['arms']]
# Figure 1: z-scores of distinct m-sum counts against 20 matched random arms
fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), sharey=True)
for ax, m in zip(axes, (2, 3, 4)):
    for k, (fam, label, col) in enumerate(FAM):
        xs, ys = [], []
        for c in cells:
            if c['family'] == fam and c['m'] == m and c['z_distinct'] is not None and c['rand_sd'] > 0:
                xs.append(c['n']); ys.append(c['z_distinct'])
        ax.scatter(xs, ys, s=14, color=col, label=label if m == 2 else None, alpha=0.8)
    ap = [c for c in cells if c['family'] == 'arith_progression' and c['m'] == m and c['z_distinct'] is not None]
    if ap:
        ax.annotate(f'arithmetic-progression arms: z in [{min(c["z_distinct"] for c in ap):.0f}, {max(c["z_distinct"] for c in ap):.0f}] (off scale)',
                    (0.02, 0.04), xycoords='axes fraction', fontsize=7, color='C4')
    ax.axhspan(-3, 3, color='0.9', zorder=0); ax.axhline(0, color='0.6', lw=0.8)
    ax.set_xscale('log'); ax.xaxis.set_minor_formatter(NullFormatter()); ax.xaxis.set_major_locator(FixedLocator([100, 200, 500, 1000, 2000])); ax.set_xticklabels(['100', '200', '500', '1000', '2000']); ax.set_ylim(-4.5, 4.5); ax.set_title(f'm = {m}', fontsize=10); ax.set_xlabel('base size n (signed points)')
    sat = sum(1 for c in cells if c['m'] == m and c['family'] != 'arith_progression' and c['rand_sd'] == 0)
    if sat: ax.text(0.98, 0.95, f'{sat} saturated cells (sd = 0) not shown', ha='right', va='top', transform=ax.transAxes, fontsize=7)
axes[0].set_ylabel('z of distinct m-sum count vs 20 matched random arms')
axes[0].legend(fontsize=7, loc='upper left')
fig.suptitle('Ordinary prime-order curves, p ∈ {65557, 69119, 1048681, 1866239}, two master seeds: p+1-structured bases are random-like (|z| ≤ 3 band)', fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, 'figures', 'zscores.svg')); fig.savefig(os.path.join(ROOT, 'figures', 'zscores.png'), dpi=72)  # keep under the 64 KiB artifacts-store threshold; plt.close(fig)
# Figure 2: nodal positive control
fig, ax = plt.subplots(figsize=(6.4, 3.8))
seen = set()
for x in o['p3']:
    fam = 'coset' if 'coset' in x['arm'] else 'subgroup'
    col = 'C0' if fam == 'coset' else 'C1'
    lab = f'nodal {fam} arm (distinct sums)' if fam not in seen else None; seen.add(fam)
    ax.scatter(x['n'], x['distinct'], s=18, color=col, label=lab)
    if x['z_vs_nodal_random'] is not None and x['m'] == 2:
        ax.scatter(x['n'], x['distinct'] - x['z_vs_nodal_random'] * 0 + 0, s=0)
ns = sorted(set(x['n'] for x in o['p3']))
ax.plot(ns, [n * (n - 1) / 2 for n in ns], '--', color='0.5', lw=0.8, label='pairs n(n−1)/2 (random scale, m = 2)')
ax.plot(ns, [3 * n / 2 - 1 for n in ns], ':', color='C0', lw=0.8, label='(m+1)d − 1 at m = 2, coset (d = n/2)')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('base size n (signed points)'); ax.set_ylabel('distinct nonzero m-sums')
ax.set_title('Positive control: the same Dickson sets on the nodal cubic y² = x³ + νx² (group ≅ μ_{p+1})', fontsize=9)
ax.legend(fontsize=7); fig.tight_layout()
fig.savefig(os.path.join(ROOT, 'figures', 'nodal_control.svg')); fig.savefig(os.path.join(ROOT, 'figures', 'nodal_control.png'), dpi=110); plt.close(fig)
# Figure 3: p+1-half fraction of distinct sums
fig, ax = plt.subplots(figsize=(6.4, 3.4))
for fam, label, col in FAM:
    pts = [(c['n'], c['half_frac']) for c in cells if c['family'] == fam and c['m'] == 2 and c['half_frac'] is not None]
    if pts: ax.scatter(*zip(*pts), s=14, color=col, label=label, alpha=0.8)
ax.axhline(0.5, color='0.6', lw=0.8); ax.set_xscale('log'); ax.set_ylim(0.4, 0.6)
ax.set_xlabel('base size n'); ax.set_ylabel('fraction of distinct 2-sums in the p+1 half')
ax.set_title('Dickson bases lie entirely in the p+1 half; their sums split 1/2 : 1/2 like random sets', fontsize=9)
ax.legend(fontsize=7); fig.tight_layout()
fig.savefig(os.path.join(ROOT, 'figures', 'half_fraction.svg')); fig.savefig(os.path.join(ROOT, 'figures', 'half_fraction.png'), dpi=110); plt.close(fig)
print('figures written')
