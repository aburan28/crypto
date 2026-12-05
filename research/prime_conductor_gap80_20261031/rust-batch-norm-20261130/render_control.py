"""Layout of native-recorded counts/times only; no research computation."""
import json
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
raw=Path(sys.argv[1]);out=Path(sys.argv[2])
rows=[]
for name in ['individual','batch']:
    comparison=json.loads((raw/name/'comparison.json').read_text())
    times=dict(line.split('=',1) for line in (raw/name/'process-time.txt').read_text().splitlines())
    rows.append({'strategy':name,'native_comparison':comparison,'Bash_process_times':times})
(out/'plot-input.json').write_text(json.dumps(rows,indent=2)+'\n')
fig,axes=plt.subplots(1,2,figsize=(10,3.8))
for idx,name in enumerate(['individual','batch']):
    r=rows[idx]['native_comparison'];x=[j+(idx-.5)*.34 for j in range(3)]
    axes[0].bar(x,[int(r[k]) for k in ['inverse_attempts','batch_modular_products','denominator_reductions']],.33,label=name)
axes[0].set_xticks(range(3),['Polynomial\ninverse','Batch modular\nproduct','Denominator\nreduction'])
axes[0].set_ylabel('Actual primitive calls\n(different costs; do not sum)')
axes[0].legend()
axes[1].bar(['individual','batch'],[float(r['Bash_process_times']['real_s']) for r in rows],color=['#185c9b','#bc482b'])
axes[1].set_ylabel('Constructor process seconds\nL0 wall timing; unadmitted')
for axis in axes:axis.grid(axis='y',alpha=.2);axis.set_axisbelow(True)
fig.suptitle('Degree 33555419 · 33 point images match the prior PARI reference')
fig.text(.5,.01,'control26-a · one run/strategy, fixed order · counts include extra batch products/reductions · no admitted speed ratio',ha='center',fontsize=8)
fig.tight_layout(rect=(0,.07,1,.90))
for suffix in ['svg','png','pdf']:fig.savefig(out/f'control.{suffix}',dpi=150)
plt.close(fig)
