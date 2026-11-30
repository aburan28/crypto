"""Layout of recorded partial native progress; no coverage extrapolation."""
import json
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
raw=Path(sys.argv[1]);out=Path(sys.argv[2])
lines=(raw/'progress.jsonl').read_text().splitlines()
events=[];truncated=False
for idx,line in enumerate(lines):
    try:events.append(json.loads(line))
    except json.JSONDecodeError:
        if idx!=len(lines)-1:raise
        truncated=True
rectangles=[{k:e[k] for k in ['i','j','elapsed_ns']} for e in events if e['phase']=='rectangle-complete']
(out/'plot-input.json').write_text(json.dumps({'scope':'recorded partial progress only; no full coverage claim','last_event':events[-1],'truncated_final_line':truncated,'completed_rectangle_events':rectangles},indent=2)+'\n')
fig,ax=plt.subplots(figsize=(8,3.6))
ax.plot([e['j'] for e in rectangles],[int(e['elapsed_ns']) for e in rectangles],color='#185c9b')
ax.set_xlabel('Recorded giant-block offset j (baby offset i=0)')
ax.set_ylabel('Recorded elapsed nanoseconds\nsince native progress initialization')
ax.set_title('Original80 batch attempt: partial processing before timeout')
ax.grid(alpha=.2)
fig.text(.5,.01,'original80-a · fixed 60-second/12-GiB cap · exit124 · no quotient/images · no coverage fraction or speed comparison',ha='center',fontsize=8)
fig.tight_layout(rect=(0,.07,1,1))
for suffix in ['svg','png','pdf']:fig.savefig(out/f'partial-progress.{suffix}',dpi=150)
plt.close(fig)
