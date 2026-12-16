#!/usr/bin/env python3
"""Render recorded file-identity counts and the documented metadata container."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
root=Path(__file__).resolve().parent
d=json.loads((root/'REPORT_DATA_V1.json').read_text())
out=root/'report-v1';out.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none',
                     'pdf.use14corefonts':False,'text.antialiased':False,
                     'patch.antialiased':False,'lines.antialiased':False})
fig=plt.figure(figsize=(9,4.6))
ax=fig.add_axes([.03,.48,.94,.48]);ax.set_xlim(0,10);ax.set_ylim(0,3);ax.axis('off')
ax.text(0,2.72,'Dependency metadata: what matches',fontsize=16,weight='bold')
def box(x,y,w,title,body):
    ax.add_patch(FancyBboxPatch((x,y),w,1.08,boxstyle='round,pad=.05',facecolor='#e9eef5',edgecolor='#354550'))
    ax.text(x+w/2,y+.82,title,ha='center',weight='bold')
    ax.text(x+w/2,y+.34,body,ha='center',va='center')
box(.05,1.1,2.65,'Standalone .rmeta','Raw metadata bytes')
box(3.35,1.1,2.65,'Complete .rlib','AR / lib.rmeta / ELF .rmeta')
box(6.7,1.1,3.1,'Documented payload check',f"{d['direct_payload_matches']} / {d['direct_pairs']} byte-identical")
ax.annotate('',(6.55,1.65),(6.08,1.65),arrowprops={'arrowstyle':'->'})
ax.text(.05,.45,'Pinned Rust loader/locator; GNU ar, readelf and objcopy. Original inputs unchanged.',fontsize=10)
bar=fig.add_axes([.40,.22,.54,.20]);bar.set_xlim(0,35);bar.set_ylim(-.6,1.6)
bar.barh(1,d['direct_payload_matches'],height=.48,color='#50836b')
bar.barh(0,d['historical_archive_matches'],height=.48,color='#50836b')
bar.barh(0,d['historical_archive_differences'],left=d['historical_archive_matches'],height=.48,color='#d8a04f')
bar.set_yticks([1,0],['Own archive payload vs standalone','Current vs historical archive'])
bar.text(17.5,1,'35 match',ha='center',va='center',color='white',weight='bold')
bar.text(13.5,0,'27 match',ha='center',va='center',color='white',weight='bold')
bar.text(31,0,'8 differ',ha='center',va='center',fontsize=9)
bar.set_xlabel('Named direct dependency pairs (35 total per row)')
bar.spines[['top','right']].set_visible(False)
fig.text(.035,.065,'Rows ask different identity questions. Different bytes do not prove ABI incompatibility.',fontsize=9)
fig.text(.035,.020,'PR #8432 | Static input evidence only; full Root/link/profile unqualified; zero comparison clocks.',fontsize=9)
fig.savefig(out/'correspondence.svg');fig.savefig(out/'correspondence.png',dpi=150);fig.savefig(out/'correspondence.pdf')
