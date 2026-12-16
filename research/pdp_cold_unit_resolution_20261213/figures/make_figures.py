#!/usr/bin/env python3
"""Figures from records/SUMMARY.json (plotting only). SVG + PNG."""
import json, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
o = json.load(open(os.path.join(ROOT, 'records', 'SUMMARY.json')))
PUB = {16777259: 7.8e6, 67108879: 44e6, 268435459: 142e6}   # PR #7923, as published

prim = [x for x in o['p5'] if x['label'] == 'primary']
prim.sort(key=lambda x: x['p'])
ps = [x['p'] for x in prim]
lab = [f"2^{p.bit_length()-1}\n{p:,}" for p in ps]

# Figure 1: the disagreement before and after commensurate charging
fig, ax = plt.subplots(figsize=(7.2, 4.0))
before = [PUB[p] for p in ps]
after = [x['residual_gap']['ratio'] if x['residual_gap'] else 1.0 for x in prim]
xs = range(len(ps))
ax.bar([x - 0.19 for x in xs], before, width=0.36, color='C3',
       label='as published (PR #7923): membership priced for one arm only')
ax.bar([x + 0.19 for x in xs], after, width=0.36, color='C0',
       label='commensurate charging (this study)')
for x, v in zip(xs, before):
    ax.text(x - 0.19, v * 1.4, f'{v:,.0f}x', ha='center', fontsize=7.5, color='C3')
for x, v in zip(xs, after):
    ax.text(x + 0.19, v * 1.4, f'{v:.2f}x', ha='center', fontsize=7.5, color='C0')
ax.set_yscale('log'); ax.set_ylim(0.5, 1e12)
ax.xaxis.set_major_locator(FixedLocator(list(xs))); ax.set_xticklabels(lab, fontsize=8)
ax.set_ylabel('cross-unit disagreement (x)')
ax.set_title('How much the cold-mechanism winner disagrees across units,\nbefore and after pricing every arm’s membership the same way',
             fontsize=10)
ax.legend(fontsize=7.5, loc='upper center')
fig.tight_layout()
fig.savefig(os.path.join(ROOT, 'figures', 'disagreement.svg'))
fig.savefig(os.path.join(ROOT, 'figures', 'disagreement.png'), dpi=100)
plt.close(fig)

# Figure 2: per-arm point comparisons, merged vs charged (median query)
p4 = [x for x in o['p4'] if x['label'] == 'primary']
p3 = [x for x in o['p3'] if x['label'] == 'primary']
arms = ['full_split', 'right_lazy', 'on_demand', 'both_lazy']
fig, axes = plt.subplots(1, len(ps), figsize=(3.4 * len(ps), 3.9), sharey=True)
if len(ps) == 1:
    axes = [axes]
for ax, p in zip(axes, ps):
    merged, charged = [], []
    for a in arms[:3]:
        rec = [x for x in p4 if x['p'] == p and x['arm'] == a][0]
        merged.append(max(rec['merged_pc'], 0.5)); charged.append(max(rec['charged_pc'], 0.5))
    rec = [x for x in p3 if x['p'] == p][0]
    merged.append(rec['scan_pc']); charged.append(rec['charged_pc'])
    xs = range(len(arms))
    ax.bar([x - 0.19 for x in xs], merged, width=0.36, color='C3', label='as merged')
    ax.bar([x + 0.19 for x in xs], charged, width=0.36, color='C0', label='membership priced')
    ax.set_yscale('log'); ax.set_ylim(0.5, 1e9)
    ax.xaxis.set_major_locator(FixedLocator(list(xs)))
    ax.set_xticklabels(arms, rotation=30, ha='right', fontsize=7.5)
    ax.set_title(f'p = {p:,}', fontsize=9)
axes[0].set_ylabel('point comparisons per median query')
axes[0].legend(fontsize=7.5)
fig.suptitle('Membership priced at zero (red) against membership counted (blue): the scan arm falls, the map arms rise',
             fontsize=9.5)
fig.tight_layout()
fig.savefig(os.path.join(ROOT, 'figures', 'per_arm.svg'))
fig.savefig(os.path.join(ROOT, 'figures', 'per_arm.png'), dpi=100)
plt.close(fig)
print('figures written')
