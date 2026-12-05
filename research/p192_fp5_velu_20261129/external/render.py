"""Format native result/audit values; never execute crypto or recompute statistics."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

root = Path(__file__).resolve().parent
r = json.loads((root / 'runs/local-20261130-a/result.json').read_text())
a = json.loads((root / 'AUDIT.json').read_text())
families = r['families']
workloads = ['single', 'legacy6', 'signed40']
clocks = ['thread_cpu_ns_per_call', 'wall_ns_per_call']
labels = ['Rust direct', 'Rust paired', 'Rust trace', 'Rust polynomial',
          'GMP direct', 'GMP rational', 'PARI map', 'Rust affine add',
          'GMP affine add', 'PARI affine add', 'OpenSSL affine add']
row = {(x['workload'], x['arm'], x['clock']): x for x in a['rows']}
controls = {(x['workload'], x['family'], x['clock']): x for x in r['aa_controls']}

fig, axes = plt.subplots(1, 3, figsize=(11, 4.6), sharey=True, layout='constrained')
for ax, w in zip(axes, workloads):
    for i, f in enumerate(families):
        item = row[w, f+'_a', clocks[0]]
        low, med, high = [item['summary'][k]/1000 for k in ('min','median','max')]
        ax.errorbar(med, i, xerr=[[med-low], [high-med]], fmt='o', markersize=4,
                    capsize=3, color='#256288' if item['admitted'] else '#bd3535')
    ax.set_xscale('log'); ax.set_xlim(1, 70000); ax.set_title(w)
    ax.set_xlabel('CPU µs / call (log scale)'); ax.grid(axis='x', alpha=.2)
    ax.spines[['top','right']].set_visible(False)
axes[0].set_yticks(range(11), labels); axes[0].invert_yaxis()
fig.suptitle('Matched native degree-311 matrix: medians and observed min–max, n=9')
fig.savefig(root/'matrix-cpu.svg'); fig.savefig(root/'matrix-cpu.png',dpi=150)
plt.close(fig)

fig, ax = plt.subplots(figsize=(10, 4.5), layout='constrained')
cols = [(w,c) for w in workloads for c in clocks]
grid = [[int(controls[w,f,c]['accepted']) for w,c in cols] for f in families]
ax.imshow(grid, cmap=ListedColormap(['#f1bcbc','#d6e9de']),vmin=0,vmax=1,aspect='auto')
for i,f in enumerate(families):
    for j,(w,c) in enumerate(cols):
        item=controls[w,f,c]
        ax.text(j,i,f"{item['summary']['median']:.3f}" + ('' if item['accepted'] else ' FAIL'),ha='center',va='center',fontsize=8)
ax.set_xticks(range(6),[w+'\n'+('CPU' if c==clocks[0] else 'Wall') for w,c in cols])
ax.set_yticks(range(11),labels)
ax.set_title('Frozen A/A decisions: green passes; red fails (all individual ratios also tested)')
fig.savefig(root/'matrix-aa.svg'); fig.savefig(root/'matrix-aa.png',dpi=150)
plt.close(fig)
for name in ('matrix-cpu.svg','matrix-aa.svg'):
    p=root/name;p.write_text('\n'.join(s.rstrip() for s in p.read_text().splitlines())+'\n')

parts=[]
for w in workloads:
    parts += ['\\newpage','',f'## Complete arm-A table: {w}','',
              'Microseconds per call, native median [min, max], nine rounds. '
              '“Fail” means the family’s timing control rejects that clock; it is not a correctness failure.','',
              '| Family | CPU µs [min, max] | CPU A/A | Wall µs [min, max] | Wall A/A |',
              '|---|---:|---|---:|---|']
    for f,label in zip(families,labels):
        cells=[label]
        for c in clocks:
            item=row[w,f+'_a',c];s=item['summary']
            cells += [f"{s['median']/1000:.3f} [{s['min']/1000:.3f}, {s['max']/1000:.3f}]",'Pass' if item['admitted'] else '**Fail**']
        parts.append('| '+' | '.join(cells)+' |')
    parts += ['', '| Map / PARI paired ratio | CPU median [min, max] | Admit | Wall median [min, max] | Admit |',
              '|---|---:|---|---:|---|']
    for f,label in zip(families[:6],labels[:6]):
        cells=[label]
        for c in clocks:
            item=next(x for x in a['comparisons'] if (x['workload'],x['family'],x['clock'])==(w,f,c));s=item['summary']
            cells += [f"{s['median']:.6f} [{s['min']:.6f}, {s['max']:.6f}]",'Yes' if item['admitted'] else '**No**']
        parts.append('| '+' | '.join(cells)+' |')
    parts += ['', 'Full A/B arms, every paired ratio and all conditional models are retained in result.json and AUDIT.json. [pcc:unverified]', '']
template=(root/'REPORT.template.md').read_text()
(root/'REPORT.md').write_text(template.replace('<!-- GENERATED TABLES -->','\n'.join(parts)).rstrip()+'\n')
