#!/usr/bin/env python3
"""Presentation only: copy already-computed native counters, no experiment code."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
rows=[json.loads((root/'publication'/f'{name}.json').read_text()) for name in ('toy','p192','carrier')]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'svg.hashsalt':'p192-basex-20261130'})
fig,ax=plt.subplots(figsize=(9,3.6))
positions=[0,1,2]
ax.barh([x+0.16 for x in positions],[r['arm_totals']['base_x'] for r in rows],height=.3,label='Base x',color='#385d73')
ax.barh([x-0.16 for x in positions],[r['arm_totals']['generic_extension'] for r in rows],height=.3,label='Generic extension',color='#b17b42')
ax.set_yticks(positions,['F49, all points and signs','P-192 fixed coordinate panel','P-192 transported carrier'])
ax.set_xlabel('Native candidate evaluation calls (references counted separately)')
ax.set_title('Both dispatch paths exercised; carrier uses base x')
ax.legend(frameon=False,loc='upper right')
ax.spines[['top','right']].set_visible(False)
ax.grid(axis='x',alpha=.15);ax.set_axisbelow(True)
for i,r in enumerate(rows):
 for offset,key in ((.16,'base_x'),(-.16,'generic_extension')):
  n=r['arm_totals'][key];ax.text(n+.8,i+offset,str(n),va='center',fontsize=10)
fig.tight_layout()
fig.savefig(root/'dispatch-counts.svg',metadata={'Date':None})
fig.savefig(root/'dispatch-counts.png',dpi=160)
