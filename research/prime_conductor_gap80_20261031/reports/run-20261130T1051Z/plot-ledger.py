"""Render exact recorded API counts; no pricing, estimates or new computation."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).parent;v=json.loads((root/'plot-input.json').read_text())['native_norm_ledger']
fields=[('Inverse attempts','inverse_attempts'),('Batch modular products','batch_modular_products'),('Denominator reductions','denominator_reductions'),('Newton reductions','newton_remainder_calls'),('Monic leading cancellations','monic_leading_cancellations')]
fig,ax=plt.subplots(figsize=(9,3.1));values=[int(v[key]) for _,key in fields]
ax.barh([label for label,_ in fields],values,color='#276e9c');ax.invert_yaxis();ax.set_xlim(0,29)
for i,n in enumerate(values):ax.text(n+.6,i,str(n),va='center')
ax.set_xlabel('Recorded count per operation type; underlying bit work unpriced');ax.set_title('probe-a: one completed1-image map, native norm ledger')
ax.grid(axis='x',alpha=.2);ax.set_axisbelow(True);fig.text(.5,.01,'Counts are not comparable time/cost units · explicit general remainder/GCD/fallback all0 · L0 wall unadmitted',ha='center',fontsize=8)
fig.tight_layout(rect=(0,.05,1,1))
for ext in ['svg','png','pdf']:fig.savefig(root/f'native-ledger.{ext}',dpi=150)
