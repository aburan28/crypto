"""Layout only: render six recorded clocks, no statistical estimation."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).parent
rows=json.loads((root/'plot-input.json').read_text())['rows']
fig,ax=plt.subplots(figsize=(9,3.4))
for i,row in enumerate(rows):
 ax.bar(i,row['process_wall_s_L0'],color='#2166ac' if row['mode']=='preinverse' else '#b35806')
 ax.text(i,row['process_wall_s_L0']+.08,f"{row['process_wall_s_L0']:.3f}",ha='center',fontsize=10)
ax.set_xticks(range(6),[r['run'].replace('-','\n',1) for r in rows])
ax.set_ylim(0,8); ax.set_ylabel('Process wall seconds (L0 unadmitted)')
ax.set_title('Degree33555419: six full33-image construction controls')
ax.grid(axis='y',alpha=.2); ax.set_axisbelow(True)
fig.text(.5,.01,'panel26-a · fixed order · 3 observations/mode · all33 outputs checked · no admitted timing ratio',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.05,1,1))
for ext in ['svg','png','pdf']: fig.savefig(root/f'construction-times.{ext}',dpi=150)
