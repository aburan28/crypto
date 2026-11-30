"""Layout recorded counts only; expected target is explicitly labeled."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
v=json.loads((p/'coverage.json').read_text())
labels=['Requested\n(plan)','Recorded before\ntime cap','Validated complete\nround prefix','Partial final round\npreserved, not reused']
values=[v['requested_rows_from_frozen_protocol'],v['observed_censored_rows'],v['complete_prefix_rows_validated_by_successor'],v['partial_round_rows_preserved_not_reused']]
fig,ax=plt.subplots(figsize=(9.5,3.9),constrained_layout=True)
bars=ax.bar(labels,values,color=['#dddddd','#c86532','#356bb0','#8f8f8f'])
for b,value in zip(bars,values):ax.annotate(str(value),(b.get_x()+b.get_width()/2,b.get_height()),xytext=(0,5),textcoords='offset points',ha='center')
ax.set_ylabel('Raw rows');ax.set_title('20261130T1454Z: native resource exit124 at1,800s\nCoverage only; full endpoint replay was not reached',fontsize=11);ax.set_ylim(0,7600);ax.grid(axis='y',alpha=.2)
fig.savefig(p/'coverage.svg');fig.savefig(p/'coverage.png',dpi=150);fig.savefig(p/'coverage.pdf')
