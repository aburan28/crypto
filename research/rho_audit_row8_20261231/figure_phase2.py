#!/usr/bin/env python3
"""Row 8 phase 2 figure: the measured factor against the bound and against
what a flip would need. Writes figure_phase2.svg and .png.
Every number plotted is [pcc:unverified]."""
import json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
A = json.load(open(os.path.join(HERE, 'analysis_phase2.json')))
M = A['measured']
R = A['repricing']['FPM_1']

order = ['g3/p31', 'g3/p8209', 'g4/p31', 'g4/p8209', 'g6/p31', 'g6/p53',
         'g6/p101', 'g6/p211', 'g7/p17', 'g7/p31', 'g7/p53', 'g8/p11',
         'g8/p17', 'g8/p31', 'g10/p11', 'g10/p13']
cells = [c for c in order if c in M]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.4))
x = range(len(cells))

ax1.plot(x, [M[c]['cantor_fpm1'] for c in cells], 'o-', color='#1f4e79',
         label='Cantor (JCurve::cantor)')
ax1.plot(x, [M[c]['nagao_fpm1'] for c in cells], 's-', color='#c0504d',
         label='NagaoJ (this phase, genus-generic)')
fj = [(i, M[c]['fastj_fpm1']) for i, c in enumerate(cells) if 'fastj_fpm1' in M[c]]
if fj:
    ax1.plot([i for i, _ in fj], [v for _, v in fj], '^', color='#4f81bd',
             markersize=9, label='FastJ (explicit, genus 3-4 only)')
ax1.set_yscale('log')
ax1.set_xticks(list(x))
ax1.set_xticklabels(cells, rotation=60, ha='right', fontsize=8)
ax1.set_ylabel('FPM$_1$ per group operation (mul + 10 inv)')
ax1.set_title('A. What one group operation costs [pcc:unverified]', fontsize=11)
ax1.grid(alpha=0.3, which='both')
ax1.legend(fontsize=8)

ax2.plot(x, [M[c]['F_measured'] for c in cells], 's-', color='#c0504d',
         label='measured factor of the law written here')
ax2.plot(x, [M[c].get('B') for c in cells], 'd--', color='#777777',
         label="phase 1's bound B (accounting floor)")
need = [(i, R[c]['F_needed_to_flip']) for i, c in enumerate(cells)
        if c in R and R[c]['F_needed_to_flip'] and R[c]['below_rho_as_recorded']]
if need:
    ax2.plot([i for i, _ in need], [v for _, v in need], 'v', color='#1f4e79',
             markersize=9, label='factor the cell would need to reach rho')
for i, c in enumerate(cells):
    if c in R and R[c]['at_risk'] and R[c]['below_rho_as_recorded']:
        ax2.axvspan(i - 0.4, i + 0.4, color='#ffe08a', alpha=0.35, zorder=0)
ax2.set_yscale('log')
ax2.set_xticks(list(x))
ax2.set_xticklabels(cells, rotation=60, ha='right', fontsize=8)
ax2.set_ylabel('factor over Cantor (log)')
ax2.set_title('B. Measured, bounded, and needed (shaded: at-risk cells)',
              fontsize=11)
ax2.grid(alpha=0.3, which='both')
ax2.legend(fontsize=8)

fig.suptitle('Row 8 phase 2: a faster group law, measured, against what a flip '
             'would need  [pcc:unverified]', fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(os.path.join(HERE, 'figure_phase2.svg'))
fig.savefig(os.path.join(HERE, 'figure_phase2.png'), dpi=160)
print('wrote figure_phase2.svg and figure_phase2.png')
