"""Layout literal producer coverage counts; no curve math or derived statistics."""
from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
p=Path(__file__).parent
e=json.loads((p/"evidence.json").read_text())
fig,axes=plt.subplots(1,2,figsize=(9,3.3))
for ax,title,names,values in [(axes[0],"Native degree3: exact branch coverage",list(e["native_small"]["branches"]),list(e["native_small"]["branches"].values())),(axes[1],"GP-only actual120 formula controls",["sums","inverse pairs","wrong fibers"],[1089,32,32])]:
 bars=ax.barh(names,values,color="#2b6b93");ax.bar_label(bars,padding=3);ax.invert_yaxis();ax.set_title(title,fontsize=10);ax.set_xlabel("Cases checked (not timings)");ax.set_xmargin(.23);ax.spines[["top","right"]].set_visible(False)
fig.tight_layout()
for ext in ["svg","png","pdf"]:fig.savefig(p/("coverage."+ext),dpi=150)
