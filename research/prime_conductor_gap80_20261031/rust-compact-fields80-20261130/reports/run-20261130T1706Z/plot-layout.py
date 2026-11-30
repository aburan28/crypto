"""Layout of recorded raw-row counts; no performance quantities computed."""
from pathlib import Path
import json,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
base=Path(__file__).resolve().parent
v=json.loads((base/'censor-evidence.json').read_text())
labels=['Retained complete JSON rows\n(includes a partial round)','Requested full panel']
vals=[v['raw_complete_json_rows'],v['requested_full_rows']]
fig,ax=plt.subplots(figsize=(8,2.8));ax.barh(labels,vals,color=['#b57829','#8796a7'])
for name,value in zip(labels,vals):ax.text(value+70,name,str(value),va='center')
ax.invert_yaxis();ax.set_xlim(0,7400);ax.set_xlabel('Raw records; no timing distribution from this partial segment')
ax.set_title('239-bit field: actual 1800-second resource-censored segment');fig.tight_layout()
for ext in ('svg','png','pdf'):fig.savefig(base/f'coverage.{ext}',dpi=150)
p=base/'coverage.svg';p.write_text('\n'.join(x.rstrip() for x in p.read_text().splitlines())+'\n')
