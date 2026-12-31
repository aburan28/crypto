#!/usr/bin/env python3
"""Row 8 phase 1 figure: where Cantor's field work goes, and the bound against
each cell's margin. Reads analysis.json. All numbers [pcc:unverified]."""
import json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
a = json.load(open(os.path.join(HERE, 'analysis.json')))
bd = a['breakdown']
cells = [('g3', 8209), ('g4', 8209), ('g6', 31), ('g7', 31), ('g8', 17), ('g10', 11)]
keys = [f'walk_add/{g}/p{p}' for g, p in cells]
lab = [f'g = {g[1:]}\np = {p}' for g, p in cells]

fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))

# (a) stage shares of the multiplications per group operation
comp = [bd[k]['compose_mul'] - bd[k]['xgcd_mul'] for k in keys]
xg = [bd[k]['xgcd_mul'] for k in keys]
red = [bd[k]['reduce_mul'] for k in keys]
tot = [bd[k]['mul_total'] for k in keys]
pc = lambda xs: [100 * x / t for x, t in zip(xs, tot)]
b = ax[0].bar(lab, pc(xg), label='compose: extended gcd', color='#4c72b0')
b2 = ax[0].bar(lab, pc(comp), bottom=pc(xg), label='compose: products', color='#8fb0dd')
ax[0].bar(lab, pc(red), bottom=[x + y for x, y in zip(pc(xg), pc(comp))],
          label='reduction loop', color='#dd8452')
for i, k in enumerate(keys):
    ax[0].text(i, 101.5, f"{bd[k]['mul_total']:.0f}m\n{bd[k]['inv_total']:.1f}i",
               ha='center', fontsize=7.5)
ax[0].set_ylim(0, 112)
ax[0].set_ylabel('share of F_p multiplications per group operation (%)')
ax[0].set_title('(a) where a Cantor group operation spends its work\n'
                'the extended gcd shrinks with genus, the reduction grows', fontsize=9.5)
ax[0].legend(fontsize=8, loc='lower left')
ax[0].grid(axis='y', alpha=0.25)

# (b) bound against the factor each cell needs
v = a['verdicts']['calibrated_at_g3_p8209']
order = ['g6/p31', 'g8/p17', 'g6/p53', 'g7/p31', 'g6/p101', 'g7/p53', 'g8/p31', 'g6/p211']
order = [k for k in order if k in v]
need = [v[k]['F_needed_to_flip'] for k in order]
bnd = [v[k]['B'] for k in order]
ba = [v[k]['B_A'] for k in order]
y = range(len(order))
ax[1].barh(list(y), need, color='#c44e52', alpha=0.85, label='factor the cell needs to reach rho')
ax[1].plot(bnd, list(y), 'k|', ms=18, mew=2.2, label='upper bound on any faster law')
ax[1].plot(ba, list(y), 'k.', ms=7, label='bound from the calibrated floor A')
ax[1].axvline(2.512, color='#55a868', ls='--', lw=1.4,
              label='measured at g = 3 (2.512) and g = 4 (2.313)')
ax[1].axvline(2.313, color='#55a868', ls=':', lw=1.4)
ax[1].set_yticks(list(y)); ax[1].set_yticklabels(order, fontsize=8.5)
ax[1].set_xscale('log'); ax[1].set_xlim(1.5, 120)
ax[1].set_xlabel('group-law speed-up factor (log scale)')
ax[1].set_title('(b) only g6 p=31 has its need below the bound\n'
                'and it clears by 1%; g8 p=17 misses by 2%', fontsize=9.5)
ax[1].legend(fontsize=7.5, loc='upper right', framealpha=0.95)
ax[1].grid(axis='x', alpha=0.25)
ax[1].invert_yaxis()

fig.suptitle('Audit row 8, phase 1: a Cantor step at genus 6-10 and the ceiling on a faster group law '
             '[pcc:unverified]', fontsize=10.5)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(os.path.join(HERE, 'figure.svg'))
fig.savefig(os.path.join(HERE, 'figure.png'), dpi=160)
print('wrote figure.svg, figure.png')
