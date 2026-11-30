"""Layout only: all descriptive values were computed by the frozen native analyzer."""
from pathlib import Path
import json, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = Path(sys.argv[1])
v = json.loads((out/'summary.json').read_text())
assert v['wall_clock_admitted'] is False
colors = ['#3066be','#d26a17','#27844c']
arms = ['Source E','Compact C via Pi','E projected-generator control']
methods = ['rho.negation','bsgs.prime_mont4_v1','ic.generic_signed_2sum_bigcofactor_v2']
titles = ['Negation rho','BSGS','Bounded generic signed-two-sum IC']
fig, axes = plt.subplots(1,3,figsize=(12.2,4.2),constrained_layout=True)
for ax, method, title in zip(axes, methods, titles):
    for i, f in enumerate(v['fields']):
        for m in range(3):
            x = i + [-.18,0,.18][m]
            row = next(r for r in f['solvers'] if r['model']==m and r['method']==method)
            q = row['cold_total_ms']
            ax.vlines(x,q['q25'],q['q75'],color=colors[m],linewidth=3)
            ax.scatter(x,q['median'],color=colors[m],s=30,label=arms[m] if i==0 else None)
    ax.set_xticks([0,1,2],[str(f['field_bits']) for f in v['fields']])
    ax.set_xlabel('Prime-field bits (categorical positions)')
    ax.set_ylabel('Cold milliseconds per solve (L0)')
    ax.set_title(title); ax.grid(axis='y',alpha=.25)
axes[0].legend(fontsize=7,loc='upper left')
fig.suptitle('Fixed 80-bit isogeny prime and 32-bit ECDLP subgroup: three complete fields\nNative medians/IQR, 192 calls per arm/method; L0 clocks unadmitted',fontsize=11)
for ext in ['svg','png','pdf']: fig.savefig(out/f'solver-fields.{ext}',dpi=150)
plt.close(fig)
fig, axes = plt.subplots(1,3,figsize=(12.2,4.5),sharey=True,constrained_layout=True)
ticks = ['1','2','3','17','65537','2^30-1','q-1']
positions = list(range(7))
for ax, f in zip(axes,v['fields']):
    for m in range(3):
        rows = [r for r in f['scalars'] if r['model']==m]
        ax.plot(positions,[r['whole_batch_ms']['median'] for r in rows],marker='o',color=colors[m],label=arms[m],markersize=3)
        ax.fill_between(positions,[r['whole_batch_ms']['q25'] for r in rows],[r['whole_batch_ms']['q75'] for r in rows],color=colors[m],alpha=.15)
    ax.set_xticks(positions,ticks,rotation=35,ha='right')
    ax.set_title(f"{f['field_bits']}-bit field")
    ax.set_xlabel('Scalar (categorical positions)'); ax.set_yscale('log'); ax.grid(axis='y',alpha=.25)
axes[0].set_ylabel('Milliseconds per 64-call batch with setup (L0)')
axes[0].legend(fontsize=7,loc='lower right')
fig.suptitle('Seven scalar values in every field; same 32-answer cohort, q=2489023279\nNative median/IQR, 192 batches per arm/scalar; every compact repetition lifts; L0 only',fontsize=11)
for ext in ['svg','png','pdf']: fig.savefig(out/f'scalar-fields.{ext}',dpi=150)
plt.close(fig)
for p in out.glob('*.svg'):p.write_text('\n'.join(x.rstrip() for x in p.read_text().splitlines())+'\n')
