#!/usr/bin/env python3
"""Presentation-only: copy native counters, no arithmetic or research statistic."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
s=json.loads((p/'publication/endpoint-summary.json').read_text())
fig,axes=plt.subplots(2,1,figsize=(8,5.5),gridspec_kw={'height_ratios':[1,1.2]})
for ax in axes:ax.axis('off')
axes[0].set_title('Per endpoint and solver arm: identical outcomes',fontsize=14,pad=8)
labels=[('Returned scalar','recovered'),('Outside-prefix no-hit','no_hit'),('Zero denominator','zero_denominator')]
a=axes[0].table(cellText=[[label,str(s['status_counts']['source']['0'][key]),str(s['status_counts']['target']['0'][key])] for label,key in labels],colLabels=['Fixed nine-fixture panel','Source','Codomain'],colWidths=[.58,.19,.2],cellLoc='left',loc='center')
ops=s['transport_operation_totals']
b=axes[1].table(cellText=[['Extension multiply calls',str(ops['extension_mul_calls'])],['Extension add calls',str(ops['extension_add_calls'])],['Extension inverse calls',str(ops['extension_inverse_calls'])],['Map setup receipts',str(s['map_setups_retained'])]],colLabels=['Additional recorded transport','Count'],colWidths=[.73,.24],cellLoc='left',loc='center')
for table in (a,b):
 table.auto_set_font_size(False);table.set_fontsize(11);table.scale(1,1.55)
 for (r,c),cell in table.get_celld().items():
  cell.set_edgecolor('#c2ced6');cell.set_facecolor('#36556b' if r==0 else ('#edf2f6' if r%2 else '#ffffff'))
  if r==0:cell.set_text_props(color='white',weight='bold')
fig.text(.5,.06,'All 36 same-arm endpoint ledgers match. 48 scalar checks repeat six planted targets.',ha='center',fontsize=10)
fig.text(.5,.02,'Call types have different internal costs. Setup and guard receipts retained; no timing ratio or GAE total.',ha='center',fontsize=9)
fig.subplots_adjust(top=.91,bottom=.13,left=.04,right=.96,hspace=.16)
fig.savefig(p/'endpoint-counts.svg');fig.savefig(p/'endpoint-counts.png',dpi=160)
