#!/usr/bin/env python3
"""Presentation only: copy recorded native counters into a plot."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9,
                     'svg.hashsalt': 'p192-public-coverage-1939z'})
fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
for ax, coverage in zip(axes, (1024, 4096)):
    rows = [json.loads((root / 'publication/cases' /
            f'public_Q-c{coverage}-arm{arm}.json').read_text()) for arm in range(4)]
    for offset, stage, label, color in [
        (-.2, 'surface_formation', 'Surface formation', '#375c73'),
        (.2, 'surface_evaluation', 'Outer surface evaluation', '#b6783b')]:
        values = [r['main']['result']['costs'][stage]['extension_mul_outside_group']
                  for r in rows]
        bars = ax.bar([i+offset for i in range(4)], values, width=.38,
                      label=label, color=color)
        ax.bar_label(bars, fontsize=7, rotation=90, padding=3)
    ax.set_xticks(range(4), ['A0\ndirect', 'A1\npaired', 'A2\ndirect+MME', 'A3\npaired+MME'])
    ax.set_title(f'Coverage {coverage} · public_Q')
    ax.set_ylabel('Recorded extension multiply calls')
    ax.margins(y=.37)
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='y', alpha=.15)
    ax.set_axisbelow(True)
fig.legend(*axes[0].get_legend_handles_labels(), loc='lower center', ncol=2,
           frameon=False)
fig.suptitle('Polynomial work stays separate from group and FLINT internals')
fig.tight_layout(rect=(0, .08, 1, .98))
fig.savefig(root/'coverage-counts.svg', metadata={'Date': None})
fig.savefig(root/'coverage-counts.png', dpi=150)
