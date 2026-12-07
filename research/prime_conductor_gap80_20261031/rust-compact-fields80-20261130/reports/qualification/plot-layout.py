"""Publication layout from copied GP-verified bit counts; no analysis/statistics."""
from pathlib import Path
import json,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
base=Path(__file__).resolve().parent
v=json.loads((base/'qualification-evidence.json').read_text())
labels=['Original field','Additional field 1','Additional field 2']
widths=[v['original_field_bits']]+[f['field_bits'] for f in v['fields']]
fig,ax=plt.subplots(figsize=(8.5,3.5))
ax.barh(labels,widths,color=['#8098af','#246b93','#246b93'])
for name,bits in zip(labels,widths):ax.text(bits+3,name,str(bits)+' bits',va='center')
ax.set_xlim(0,275);ax.set_xlabel('Prime-field bit length (independent GP)')
ax.set_title('Three fields; fixed 80-bit isogeny prime and 32-bit DLP subgroup')
ax.invert_yaxis();ax.grid(axis='x',alpha=.15);ax.set_axisbelow(True)
fig.tight_layout()
for ext in ('svg','png','pdf'):fig.savefig(base/f'field-widths.{ext}',dpi=150)
p=base/'field-widths.svg';p.write_text('\n'.join(s.rstrip() for s in p.read_text().splitlines())+'\n')
