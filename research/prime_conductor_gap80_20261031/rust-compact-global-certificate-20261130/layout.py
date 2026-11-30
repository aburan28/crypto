"""Publication layout only; no curve arithmetic, analysis or statistics."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
base=Path(__file__).resolve().parent
fig,ax=plt.subplots(figsize=(10,4.3)); ax.set_xlim(0,10);ax.set_ylim(0,4.3);ax.axis('off')
boxes=[(0.4,2.7,'T auxiliary / CM19\nCM5 maximal-order argument'),(6.1,2.7,'C0 pointed normalization\nconnected, unramified genus-1 argument'),(0.4,0.55,'E = quadratic twist of T\n32-bit subgroup; measured endpoint'),(6.1,0.55,'Cd compact normalized twist\n80-bit conductor inference awaits review')]
for x,y,label in boxes:
 ax.add_patch(FancyBboxPatch((x,y),3.5,0.8,boxstyle='round,pad=0.1',facecolor='#edf3fa',edgecolor='#23415b'))
 ax.text(x+1.75,y+0.4,label,ha='center',va='center',fontsize=9)
def arrow(a,b,label,xy):
 ax.annotate('',xy=b,xytext=a,arrowprops={'arrowstyle':'->','color':'#23415b','lw':1.6})
 ax.text(*xy,label,ha='center',va='center',fontsize=9)
arrow((4,3.2),(6,3.2),'dual Phi0; kernel <K>',(5,3.6))
arrow((6,2.9),(4,2.9),'pi0; degree ell',(5,2.5))
arrow((4,1.1),(6,1.1),'Phi; lift above [ell]P',(5,1.5))
arrow((6,0.8),(4,0.8),'Pi = (dX, d²C)',(5,0.4))
arrow((2.15,2.55),(2.15,1.55),'quadratic twist',(1.15,2.05))
arrow((7.85,2.55),(7.85,1.55),'twist via tau = -1',(8.9,2.05))
ax.text(5,4.05,'Typed correspondence: explicit arithmetic; global proof review pending',ha='center',fontsize=12,weight='bold')
fig.tight_layout(pad=.2)
for ext in ('svg','png','pdf'):fig.savefig(base/f'correspondence.{ext}',dpi=150)

# Normalize renderer whitespace for repository hygiene.
p=base/'correspondence.svg'
p.write_text('\n'.join(line.rstrip() for line in p.read_text().splitlines())+'\n')
