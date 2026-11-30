"""Render native result and independent check; no cryptographic computation."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
here=Path(__file__).resolve().parent
v=json.loads((here/'plot-input.json').read_text())
fig,axes=plt.subplots(1,2,figsize=(10,3.7),layout='constrained')
ax=axes[0]
ax.bar(['Source E','Actual quotient C'],[1,int(v['ell'])],color=['#286484','#a75d24'],width=.5)
ax.set_yscale('log');ax.set_ylim(.5,1e14)
ax.set_ylabel('Endomorphism-order conductor (log scale)')
ax.set_title('PARI-checked forward crossing')
for i,label,y in [(0,'1',1),(1,v['ell'],int(v['ell']))]:
    ax.annotate(label,(i,y),xytext=(0,6),textcoords='offset points',ha='center',fontsize=9)
ax=axes[1];ax.set_axis_off()
ax.text(.5,.87,'Same86-bit field; same32-bit subgroup',ha='center',fontsize=11)
ax.text(.12,.57,'E\nf =1',ha='center',va='center',bbox=dict(boxstyle='round',fc='#deedf5'))
ax.text(.88,.57,'C\nf =3124112184107',ha='center',va='center',bbox=dict(boxstyle='round',fc='#f4e6d7'))
ax.annotate('',xy=(.73,.57),xytext=(.23,.57),arrowprops=dict(arrowstyle='->',lw=2))
ax.text(.48,.66,'actual prime-degree map',ha='center',fontsize=9)
ax.text(.5,.29,'3 explicit nonkernel images pass\nFresh endpoint counts and scalar laws pass\nDual compositions / ECDLP panel: pending',ha='center',va='center',fontsize=10)
fig.suptitle('main-a + check-main-a:42-bit prime End-conductor ratio')
for ext in ['svg','pdf','png']:
    fig.savefig(here/f'forward-crossing.{ext}',dpi=150)
