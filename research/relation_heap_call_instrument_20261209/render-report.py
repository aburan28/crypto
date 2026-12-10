"""Draw the validated path and recorded checks; no numerical experiment or clocks."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

s=Path(__file__).resolve().parent
out=json.loads((s/'OUTCOME.json').read_text())
fig,ax=plt.subplots(figsize=(9,1.7));ax.axis('off')
labels=['API: wire replay\n+ native checks','Extra worker\nTree replay','Proof files\n+ bindings','Parent Tree replay\n+ basis/Stats']
for i,label in enumerate(labels):
    x=0.12+i*0.25
    ax.text(x,0.55,label,ha='center',va='center',fontsize=11,
            bbox=dict(boxstyle='round,pad=0.55',facecolor='#e5eff6',edgecolor='#336c93'))
    if i<3:ax.annotate('',xy=(x+0.16,0.55),xytext=(x+0.10,0.55),arrowprops=dict(arrowstyle='->',color='#336c93'))
ax.text(0.5,0.05,'Validated transport path: clocks disabled; identical caller source selects Tree or Heap',ha='center',fontsize=10)
fig.tight_layout();fig.savefig(s/'validated-path.pdf',bbox_inches='tight');fig.savefig(s/'validated-path.svg',bbox_inches='tight');plt.close(fig)
tex=r'''\documentclass[10pt]{article}
\usepackage[margin=0.65in]{geometry}
\usepackage{graphicx,parskip,booktabs}
\pagestyle{empty}
\begin{document}
{\LARGE\bfseries Source-matched Tree/Heap full-call instrument}\par
\textbf{Original 15$\times$ remains unproven. Comparative clocks collected: 0.}\par
All 192 previous arm keys and launchers remain. Previous candidates join the
controls. The new pair shares caller source and the same direct API. A total
of 264 controls faces 72 Heap candidates: 528 A/A arms, 336 A/B arms, five rounds,
six fixed systems and 25,920 declared future cells.\par
\includegraphics[width=\linewidth]{validated-path.pdf}\par
\textbf{Actual no-clock qualification.} 59 parent and six caller unit tests pass.
All 864 API/native/transport/parent-proof calls and 5,184 semantic refusals pass.
Input, worker, dependency and source postchecks pass. These are repeated encodings
of six seed7 LAST-star systems at $p=2147483647,9007199254740881$, $n=3,4,6$.\par
\textbf{Synthetic analyzer checks: every clock value is invented.}\par
\begin{tabular}{lrrcc}
\toprule
Fixture & Cells & Full proof replays & Arithmetic threshold & Admitted\\
\midrule
Neutral &25,920&25,920&fails&no\\
Invented positive &25,920&25,920&passes&no\\
\bottomrule
\end{tabular}\par
Altered-clock and duplicate-cell copies are refused for their specific semantic
defects. Synthetic worker receipts and monitor rows are labelled; they do not
attest to any worker execution, contention measurement or runtime gain.\par
\textbf{Failures preserved.} The first pretty summary exceeds the unchanged
16MiB read cap. Versioned compact JSON preserves all values/cells and gates,
including the dormant collector. An initial runner supplied summary as MONITOR;
the resulting conservative noise refusal is retained. Corrected runner uses
monitor.jsonl without changing source algorithms, data or thresholds.\par
\textbf{Source and admission scope.} Production source is immutable496897f946;
all256genuine production objects/metadata were reverified and reused with the
qualified thin-archive/GNU route. Ordinary root Cargo archive101 remains a
failure; no new root codegeneration, optimized/whole-suite/global-gate pass.
Older worker hashes are retained; their images/profiles are not newly qualified.
Both collectors and bare new callers refuse real execution, including forged
approval/profile pins. Canonical timing condition and all strongest controls,
proof/failure/degree/PQ/scalar gates remain.\par
{\small CPU0, one numerical thread, zero new cloud compute. Unsigned producer
correctness; no independent-host execution/signature or native operation-counter
attestation. Exact results:OUTCOME.json; source/input/worker manifests and complete
data/raw archive accompany this report. [pcc:unverified]}
\end{document}
'''
for a,b in {'seed7':'seed 7','16MiB':'16 MiB','immutable496897f946':'immutable 496897f946','all256genuine':'all 256 genuine','archive101':'archive 101','CPU0':'CPU 0','results:OUTCOME':'results: OUTCOME'}.items():tex=tex.replace(a,b)
(s/'report.tex').write_text(tex)
print('Render recorded validation path/results only; no modeled/measured speed credit.')
