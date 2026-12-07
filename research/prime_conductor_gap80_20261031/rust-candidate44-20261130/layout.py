"""Render a declared execution plan, not a numerical result."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
root=Path(__file__).parent
labels=[('Already qualified','Exact070c binary\n6240 independent polynomial cases\n4 map modes;6 full33-point controls'),('Planned source stage','44-bit degree;89..91-bit field\nActual coordinates then PARI counts\nKernel/subgroup/nonstable witness'),('Planned actual maps','Main → probe → dual\nExplicit equations and3/1/3 images\nActual compositions; all checks'),('Required endpoint panel','After checked crossing only\n32 targets ×6 rounds ×3 models\nRho / BSGS / bounded IC; scalars')]
fig,ax=plt.subplots(figsize=(11,2.6));ax.set_xlim(0,4);ax.set_ylim(0,1);ax.axis('off')
for i,(title,body) in enumerate(labels):
 ax.add_patch(FancyBboxPatch((i+.035,.22),.92,.61,boxstyle='round,pad=.01',facecolor='#e6f1fa' if i==0 else '#f3f3f3',edgecolor='#345'))
 ax.text(i+.495,.71,title,ha='center',va='center',weight='bold',fontsize=10)
 ax.text(i+.495,.48,body,ha='center',va='center',fontsize=8.5)
 if i<3:ax.annotate('',xy=(i+1.03,.51),xytext=(i+.96,.51),arrowprops={'arrowstyle':'->'})
fig.text(.5,.055,'44-bit attempt protocol · only leftmost box completed · original80-bit requirement unchanged',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.08,1,1))
for ext in ['svg','png','pdf']:fig.savefig(root/f'planned-pipeline.{ext}',dpi=150)
