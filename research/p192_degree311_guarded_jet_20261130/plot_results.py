#!/usr/bin/env python3
"""Presentation only: display precomputed native call counters without new experiments."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
prior=root.parent/'p192_degree311_basex_carrier_20261130'
old_p=json.loads((prior/'publication/p192.json').read_text())
new_p=json.loads((root/'publication/p192.json').read_text())
old_t=json.loads((prior/'publication/toy.json').read_text())
new_t=json.loads((root/'publication/toy.json').read_text())
def finite_core(doc):
    return next(r['dispatch']['base_core'] for r in doc['points'] if r['dispatch']['arm']=='base_x' and r['dispatch']['point'] is not None)
panels=[('P-192 actual R6',old_p['actual_R_6S']['positive']['dispatch']['base_core'],new_p['actual_R_6S']['positive']['dispatch']['base_core']),('F49 finite nonpole base-x',finite_core(old_t),finite_core(new_t))]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'svg.hashsalt':'p192-jet-20261130'})
fig,axes=plt.subplots(1,2,figsize=(9.6,3.5))
for ax,(title,old,new) in zip(axes,panels):
    for offset,obj,label,color in [(-.19,old,'Prior D/N/M','#385d73'),(.19,new,'Four jets','#b17b42')]:
        bars=ax.bar([offset,1+offset],[obj['multiply_calls'],obj['add_calls']],width=.36,label=label,color=color)
        ax.bar_label(bars,padding=3,fontsize=10)
    ax.set_xticks([0,1],['Multiplication','Addition/subtraction'])
    ax.set_title(title);ax.set_ylabel('Native base-core calls')
    ax.margins(y=.18);ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.15);ax.set_axisbelow(True)
axes[0].legend(frameon=False,fontsize=9)
fig.suptitle('Exact arithmetic calls; scaling, guards and setup remain separate',fontsize=12)
fig.tight_layout()
fig.savefig(root/'core-counts.svg',metadata={'Date':None})
fig.savefig(root/'core-counts.png',dpi=140)
