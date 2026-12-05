"""Render only Rust-recorded descriptive values; no research arithmetic/statistics."""
from pathlib import Path
import json,sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
source=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True)
label=sys.argv[3]
v=json.loads(source.read_text())
assert v['schema']=='conductor.compact-endpoint-analysis/v1'
assert v['wall_clock_admitted'] is False
models=['Original E','Compact C via Pi','E projected-generator control']
colors=['#3066be','#d26a17','#27844c']
methods=['rho.negation','bsgs.prime_mont4_v1','ic.generic_signed_2sum_bigcofactor_v2']
titles=['Negation rho','BSGS','Bounded signed-two-sum IC']
fig,axes=plt.subplots(1,3,figsize=(12.2,4.2),constrained_layout=True)
for ax,method,title in zip(axes,methods,titles):
 for m in range(3):
  row=next(r for r in v['solvers'] if r['model']==m and r['method']==method)
  cold=row['cold_total_ms'];core=row['core_ms']
  ax.vlines(m,cold['q25'],cold['q75'],color=colors[m],linewidth=4)
  ax.scatter(m,cold['median'],color=colors[m],s=42,zorder=3)
  ax.scatter(m,core['median'],facecolors='none',edgecolors='black',s=65,zorder=4)
 ax.set_xticks([0,1,2],['E','C via Pi','E control']);ax.set_ylabel('Milliseconds per cold solve (L0)')
 ax.set_title(title);ax.grid(axis='y',alpha=.25)
fig.suptitle(label+'\nMedian/IQR; 192 calls per arm/method. Filled: cold; hollow: core. L0 clocks unadmitted',fontsize=11)
fig.savefig(out/'solver-diagnostics.svg');fig.savefig(out/'solver-diagnostics.png',dpi=150);fig.savefig(out/'solver-diagnostics.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(10.5,4.6),constrained_layout=True)
scalar_values=[str(r['scalar']) for r in v['scalars'] if r['model']==0]
positions=list(range(len(scalar_values)))
for m in range(3):
 rows=[r for r in v['scalars'] if r['model']==m]
 ax.plot(positions,[r['whole_batch_ms']['median'] for r in rows],marker='o',color=colors[m],label=models[m])
 ax.fill_between(positions,[r['whole_batch_ms']['q25'] for r in rows],[r['whole_batch_ms']['q75'] for r in rows],color=colors[m],alpha=.15)
ax.set_xticks(positions,scalar_values);ax.set_xlabel('Scalar (categorical positions)');ax.set_ylabel('Milliseconds per 64-call batch including setup (L0)');ax.set_yscale('log');ax.grid(axis='y',alpha=.25);ax.legend(fontsize=9)
ax.set_title(label+'\n64-call batch median/IQR; 192 batches per arm/scalar. Every compact call lifts; L0 clocks unadmitted',fontsize=11)
fig.savefig(out/'scalar-diagnostics.svg');fig.savefig(out/'scalar-diagnostics.png',dpi=150);fig.savefig(out/'scalar-diagnostics.pdf');plt.close(fig)

for path in out.glob('*.svg'):
 path.write_text('\n'.join(line.rstrip() for line in path.read_text().splitlines())+'\n')
