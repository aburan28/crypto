"""Plot recorded, independently checked point orders only."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
v=json.loads((p/'plot-input.json').read_text())
fig,ax=plt.subplots(figsize=(8,3.4))
ax.bar(['Independent source probe R','Actual quotient image S'],[int(v['ell']),int(v['ell'])],color=['#286484','#9f5b24'],width=.45)
ax.set_ylabel('Exact prime point order')
ax.set_title('probe-a + check-probe-a: nonzero dual-kernel generator')
ax.ticklabel_format(axis='y',style='plain')
ax.bar_label(ax.containers[0],labels=[v['ell'],v['ell']],padding=4)
ax.set_ylim(0,int(v['ell'])*1.2)
fig.tight_layout(rect=(0,.13,1,1))
fig.text(.5,.015,'One probe/image pair; exact algebraic checks, no sampling uncertainty or performance comparison',ha='center',fontsize=8)
for ext in ['svg','pdf','png']:
    fig.savefig(p/f'probe-order.{ext}',dpi=150)
