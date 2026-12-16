#!/usr/bin/env python3
"""Render literal compiler outcomes and source-only proposals. No measurements."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
root = Path(__file__).resolve().parent
app = json.loads((root/'ROOT_APP_FAILURE_V1.json').read_text())
lib = json.loads((root/'ROOT_CONTROL_FAILURE_V1.json').read_text())
out = root/'report-v1'
out.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none',
                     'text.antialiased':False,'patch.antialiased':False,'lines.antialiased':False})
fig, ax = plt.subplots(figsize=(10,5.6))
ax.set_xlim(0,10); ax.set_ylim(0,6); ax.axis('off')
ax.text(.05,5.7,'Whole-source Root: outcomes and next leads',fontsize=16,weight='bold')
ax.text(.05,5.3,'PR #8420 | Complete frozen control sources; no comparison clocks',fontsize=10)
def box(x,y,w,h,title,body,color):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.06',facecolor=color,edgecolor='#37464d'))
    ax.text(x+w/2,y+h-.24,title,ha='center',va='center',weight='bold',fontsize=10)
    ax.text(x+w/2,y+h/2-.18,body,ha='center',va='center',fontsize=10)
box(.10,3.95,2.7,1.05,'Fresh maintained libraries','Producer + checker: exit 0\n16 IR members each + metadata','#e5f0e6')
box(3.35,3.95,2.7,1.05,'Whole Root library',f'Compiler exit {lib["actual_compiler_exit"]}: timeout\nNo complete Root archive','#f6e4df')
box(6.60,3.95,3.15,1.05,'Whole-source application',f'Compiler exit {app["actual_compiler_exit"]}: 23 extern errors\nMetadata supplied instead of rlibs','#f6e4df')
for x in [2.85,6.10]:ax.annotate('',(x+.43,4.48),(x,4.48),arrowprops={'arrowstyle':'->','color':'#37464d'})
ax.text(.1,3.45,'No executable, no Root runtime qualification. Both failures and raw metadata retained.',fontsize=10)
box(.10,1.8,4.65,1.15,'Lead 1: ordered native work map','Avoid scanning every pending key\nKeep comparator, reductions, proofs and caps','#e8edf6')
box(5.10,1.8,4.65,1.15,'Lead 2: transfer owned conversion terms','Use the existing normalization helper\nKeep all arithmetic and accounting','#e8edf6')
ax.text(.1,1.35,'Blue boxes are unimplemented source-supported hypotheses, not measured improvements.',fontsize=10)
ax.text(.1,.9,'Original compiler allowances charged: 3487 / 3600 seconds; 113 remain.',fontsize=10)
ax.text(.1,.50,'These are budget reservations, not comparison times. Original 15x remains unachieved.',fontsize=10)
ax.text(.1,.10,'Evidence: ROOT_CONTROL_FAILURE_V1.json, ROOT_APP_FAILURE_V1.json, SOURCE_LEADS_V1.json',fontsize=9)
fig.tight_layout(pad=.6)
fig.savefig(out/'mechanism.svg');fig.savefig(out/'mechanism.png',dpi=150);fig.savefig(out/'mechanism.pdf')
