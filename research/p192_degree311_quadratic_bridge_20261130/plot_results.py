#!/usr/bin/env python3
"""Presentation only: copies native call counts; performs no curve arithmetic."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
row=json.loads((ROOT/"publication/p192.json").read_text())["actual_R_6S"]
c=row["operations"]
labels=["Extension multiply calls", "Extension add calls", "Extension inverse calls"]
values=[c["extension_mul_calls"],c["extension_add_calls"],c["extension_inverse_calls"]]
fig,ax=plt.subplots(figsize=(7.2,3.4))
ax.axis("off")
ax.set_title("Actual Round72 shift: degree311 bridge",fontsize=15,pad=14)
table=ax.table(cellText=[[label,str(value)] for label,value in zip(labels,values)],colLabels=["Recorded call type", "Count"],loc="center",cellLoc="left",colWidths=[.72,.25])
table.auto_set_font_size(False);table.set_fontsize(13);table.scale(1,1.8)
for (r,col),cell in table.get_celld().items():
    cell.set_edgecolor("#bdcbd5")
    if r==0:cell.set_facecolor("#36556b");cell.set_text_props(color="white",weight="bold")
    else:cell.set_facecolor("#edf2f6" if r%2 else "#ffffff")
fig.text(.5,.145,f'{c["horner_steps"]} Horner steps; {c["polynomial_evaluations"]} polynomial evaluations; {c["curve_checks"]} curve guards.',ha="center",fontsize=10)
fig.text(.5,.045,"Guards and Horner are included in call counts. Different call types have different internal costs.\nThese are opaque Field calls, not CPU weights or group-addition equivalents.",ha="center",fontsize=9)
fig.subplots_adjust(top=.85,bottom=.25,left=.05,right=.95)
fig.savefig(ROOT/"shift-calls.svg");fig.savefig(ROOT/"shift-calls.png",dpi=160)
