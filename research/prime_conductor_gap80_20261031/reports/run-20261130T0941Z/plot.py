"""Layout exact native bit lengths only; candidate degree is not a crossed ratio."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).parent;c=json.loads((root/'plot-input.json').read_text())
labels=['Candidate prime degree ell','Field p','Chosen subgroup q'];values=[c['ell_bits'],c['field_bits'],c['r_bits']]
fig,ax=plt.subplots(figsize=(8,2.7));ax.barh(labels,values,color=['#8460a3','#236da0','#33836b']);ax.invert_yaxis()
for i,v in enumerate(values):ax.text(v+1,i,str(v),va='center')
ax.set_xlim(0,100);ax.set_xlabel('Exact bit length (native output; source checks pass)');ax.set_title('Actual44-bit source: quotient and images not yet evaluated');ax.grid(axis='x',alpha=.2);ax.set_axisbelow(True)
fig.text(.5,.01,'generate-a / verify-a · one actual public candidate · original80-bit criterion unchanged',ha='center',fontsize=8)
fig.tight_layout(rect=(0,.05,1,1))
for ext in ['svg','png','pdf']:fig.savefig(root/f'source-parameters.{ext}',dpi=150)
