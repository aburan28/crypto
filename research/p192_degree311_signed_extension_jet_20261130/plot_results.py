#!/usr/bin/env python3
"""Presentation only: plot recorded native calls, with no new experiment."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
p = json.loads((root/'publication/p192.json').read_text())
t = json.loads((root/'publication/toy.json').read_text())
rows = [next(r for r in p['shift_translation_panel'] if r['j'] == 1),
        next(r for r in t['points'] if r['dispatch']['arm'] == 'extension_jet'
             and r['dispatch']['point'] is not None)]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
                     'svg.hashsalt':'p192-signed-extension-20261130'})
fig, axes = plt.subplots(1,2,figsize=(9.5,3.5))
for ax, title, row in zip(axes, ['P-192 nonrational x','F49 nonrational x'], rows):
    d = row['dispatch']; g = row['generic_reference']['operations']
    for off, values, label, color in [
        (-.2,[g['extension_mul_calls'],g['extension_add_calls']], 'D/N/M reference','#385d73'),
        (.2,[d['extension_core']['multiply_calls']+d['source_guard']['extension_mul_calls']+d['target_guard']['extension_mul_calls'],
             d['extension_core']['add_calls']+d['source_guard']['extension_add_calls']+d['target_guard']['extension_add_calls']], 'Four jets','#b17b42')]:
        bars=ax.bar([off,1+off],values,width=.38,label=label,color=color)
        ax.bar_label(bars,padding=3)
    ax.set_xticks([0,1],['Multiplication','Addition/subtraction'])
    ax.set_title(title);ax.set_ylabel('Extension-capable calls, both guards included')
    ax.margins(y=.2);ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.15);ax.set_axisbelow(True)
fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False,fontsize=9)
fig.suptitle('Exact call counts: P-192 reduction and retained toy regression',fontsize=12)
fig.tight_layout(rect=(0,.07,1,1))
fig.savefig(root/'extension-counts.svg',metadata={'Date':None})
fig.savefig(root/'extension-counts.png',dpi=150)
