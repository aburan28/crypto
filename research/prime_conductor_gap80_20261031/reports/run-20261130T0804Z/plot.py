"""Layout recorded checked relations and actual normalized map structure."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
v=json.loads((p/'plot-input.json').read_text())
fig,axs=plt.subplots(1,2,figsize=(10,3.6),layout='constrained')
a=axs[0];vals=[v['explicit_quotient_and_nonkernel_images'],1,v['independently_checked_normalized_dual_compositions']]
b=a.bar(['Forward\nscalar laws','Dual-kernel\norder','Normalized dual\ncompositions'],vals,color=['#286484','#8b702d','#4b8068'],width=.5)
a.bar_label(b,padding=4);a.set_ylim(0,4);a.set_yticks(range(5));a.set_ylabel('Exact point relations checked (one case)')
a.set_title('Independent PARI arithmetic')
a=axs[1];a.set_xlim(0,1);a.set_ylim(0,1);a.axis('off')
def box(x,y,s):a.text(x,y,s,ha='center',va='center',fontsize=9,bbox=dict(boxstyle='round,pad=.4',fc='#deedf5'))
box(.19,.79,'E\nEnd conductor1');box(.82,.79,'C\nf ='+v['prime_End_conductor_ratio']);box(.19,.22,'Scaled E\nEnd conductor1')
a.annotate('',xy=(.68,.79),xytext=(.33,.79),arrowprops=dict(arrowstyle='->',lw=1.6))
a.text(.5,.88,'actual forward map',ha='center',fontsize=9)
a.annotate('',xy=(.31,.24),xytext=(.81,.65),arrowprops=dict(arrowstyle='->',lw=1.6))
a.text(.69,.38,'actual normalized dual',ha='center',fontsize=9,rotation=33)
a.annotate('',xy=(.19,.35),xytext=(.19,.67),arrowprops=dict(arrowstyle='->',lw=1.6,color='#4b8068'))
a.text(.02,.51,'[ell] then\nknown scaling',ha='center',fontsize=8)
a.text(.55,.03,'All3 compositions and inverse transfers pass\nEndpoint ECDLP panel: pending',ha='center',fontsize=9)
fig.suptitle('Actual42-bit prime End-conductor crossing: forward and dual checked')
for ext in ['svg','pdf','png']:fig.savefig(p/f'checked-crossing.{ext}',dpi=150)
