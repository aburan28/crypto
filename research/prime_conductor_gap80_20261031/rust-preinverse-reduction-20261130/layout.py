"""Layout of compiled control flow; no cryptographic computation."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
fig,ax=plt.subplots(figsize=(10,4.1));ax.set_xlim(0,1);ax.set_ylim(0,1);ax.axis('off')
def box(x,y,s,c):
    ax.text(x,y,s,ha='center',va='center',fontsize=9,bbox=dict(boxstyle='round,pad=.5',facecolor=c,edgecolor='#334755'))
box(.5,.86,'Opt-in helper: monic h, degree n >0\nPrepared reciprocal of reverse(h)\nReject invalid modulus before native call','#deedf5')
box(.16,.44,'len(A) < n+1\nReturn owned copy\nNo Newton call','#edf4e5')
box(.5,.44,'n+1 <= len(A) <=2n+4\nAt most4 monic cancellations\nNewton only at len(A) <=2n','#f6ead6')
box(.85,.44,'len(A) >2n+4\nGeneral remainder\nRetained fallback','#edf4e5')
box(.5,.08,'Return remainder; retain actual-call ledger\nIndependent numerical qualification: pending','#deedf5')
for x in [.16,.5,.85]:
    ax.annotate('',xy=(x,.58),xytext=(.5,.72),arrowprops=dict(arrowstyle='->',color='#334755'))
    ax.annotate('',xy=(.5,.19),xytext=(x,.30),arrowprops=dict(arrowstyle='->',color='#334755'))
fig.suptitle('Compiled Rust reciprocal reduction: generic remains default',fontsize=13)
fig.tight_layout(rect=(0,.01,1,.94))
for ext in ['svg','pdf','png']:
    fig.savefig(p/f'control-flow.{ext}',dpi=150)
