#!/usr/bin/env python3
"""Presentation only: plot copied native counters, without scientific execution."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
data = json.loads((root/'publication/original-summary.json').read_text())
rows = {r['id']: r for r in data['selected_native_rows']}
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                    'svg.hashsalt': 'p192-fp5-poles-2007z'})
fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.5))
for ax, title, row in zip(axes, ['Kernel pole K1', 'Nonpole G + K1'],
                          [rows['K_1'], rows['G_plus_K_1_positive']]):
    c = row['candidate']; r = row['generic_reference']['operations']
    # Derived presentation sum: named core + source guard + target guard.
    guarded = [c['extension_core'][core] + c['source_guard'][guard]
               + c['target_guard'][guard]
               for core, guard in [('multiply_calls', 'extension_mul_calls'),
                                   ('add_calls', 'extension_add_calls')]]
    for off, values, label, color in [
        (-.2, [r['extension_mul_calls'], r['extension_add_calls']],
         'Generic D/N/M, guards included', '#365c73'),
        (.2, guarded, 'Four jets, guards included', '#b37b3d')]:
        bars = ax.bar([off, 1+off], values, width=.38, label=label, color=color)
        ax.bar_label(bars, padding=3)
    ax.set_xticks([0, 1], ['Multiplication', 'Addition/subtraction'])
    ax.set_title(title)
    ax.set_ylabel('Fp5-capable Field API calls')
    ax.margins(y=.2)
    ax.grid(axis='y', alpha=.15)
    ax.set_axisbelow(True)
    ax.spines[['top', 'right']].set_visible(False)
fig.suptitle('Qualified Fp5 coordinates: pole overhead remains visible')
fig.legend(*axes[0].get_legend_handles_labels(), loc='lower center', ncol=2,
           frameon=False, fontsize=9)
fig.tight_layout(rect=(0, .09, 1, .98))
fig.savefig(root/'fp5-counts.svg', metadata={'Date': None})
fig.savefig(root/'fp5-counts.png', dpi=150)
