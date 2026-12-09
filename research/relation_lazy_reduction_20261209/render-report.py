"""Render Rust-emitted operation counts; no statistics or experiment."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

s=Path(__file__).resolve().parent
d=json.loads((s/'OUTCOME.json').read_text())
fig,ax=plt.subplots(figsize=(8.5,2.3))
counts=[d['baseline_identity_product_moduli'],d['lazy_group_moduli']]
bars=ax.barh(['Current Heap','Lazy Heap'],counts,color=['#566b80','#2e7d72'])
ax.invert_yaxis();ax.set_xlabel('Actual modular reductions in identity accumulation; no runtime ratio')
ax.bar_label(bars,labels=[f'{x:,}' for x in counts],padding=5)
ax.set_xlim(0,850000)
ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
for suffix in ['pdf','svg','png']:fig.savefig(s/f'modular-reductions.{suffix}',dpi=150,bbox_inches='tight')
p=s/'modular-reductions.svg';p.write_text('\n'.join(l.rstrip() for l in p.read_text().splitlines())+'\n')
plt.close(fig)
(s/'report.tex').write_text(r'''\documentclass[10pt]{article}
\usepackage[margin=0.68in]{geometry}
\usepackage{graphicx,parskip,booktabs}
\pagestyle{empty}
\begin{document}
{\LARGE\bfseries Lazy modular reduction: a checker arithmetic lead}\par
\textbf{All 731,280 products retained. No comparative clocks.}\par
The candidate sums raw coefficient products in u128 within each equal-monomial
heap group, then reduces once. Both fixed primes are below $2^{53}$ and the
unchanged local identity cap permits $10^6$ products: raw sums are below
$2^{126}$. Checked addition remains defensive. No work charge or proof check
is omitted.\par
\includegraphics[width=\linewidth]{modular-reductions.pdf}\par
Counts include 87,720 cancelling groups. Heap entries grow from 48 to 64 bytes;
heap/cache and tracing costs can offset arithmetic savings. Counts exclude
producer, native checks, other arithmetic, parsing, files and transport.\par
\begin{tabular}{lr}
\toprule
Recorded qualification & Count\\
\midrule
Inherited plus new unit tests &24\\
Proof records / fixed systems &360 / 6\\
Complete positive replays, five paths &1,800\\
Mutations / exact-diagnostic refusals &2,520 / 12,600\\
\bottomrule
\end{tabular}\par
Every basis/Stats field matches production Tree/Heap, copied Tree/Heap and
lazy Heap; each basis also matches its previously qualified native basis.
All records reuse seed7 LAST-star, $p=2147483647,9007199254740881$, $n=3,4,6$.
Source/input guards pass. The 360 encodings are not independent new instances.\par
\textbf{Source.} Isolated complete checker prototype only. Original Tree/Heap
accumulation and complete verify/wire bodies are byte-exact; lazy verifier
differs only in signature/name and arithmetic type. Qualified production
496897f946 is unedited. No new root, producer, native or full-call qualification.\par
\textbf{Failures retained.} Initial offline dependency refusal before compiler;
exact locked crate fetched. Then23/24units: a new budget test generated4,096
terms instead of5,000. Frozen original source/logs remain; versioned test-only
fix asserts cardinality, final24/24pass. No algorithm or gate relaxed.\par
\textbf{Next.} Full-production integration needs all native/mutation/auditor/
byte/caller gates. Original15$\times$ remains open and canonical timing
condition pending. All old controls, source/failures and degree/PQ/scalar gates
remain. No regularity claim or cost-model/performance credit from these counts.\par
{\small Sources: PLAN.json, OUTCOME.json, CODE\_PRESERVATION.json, source/input
manifests, original packed::combination\_heap and prior heap/native/pruning
records. CPU0/thread1, opt0, AS2GiB, no new cloud. KB unavailable; official u128
docs captured, no novelty claim. Unsigned producer evidence. [pcc:unverified]}
\end{document}
''')
print('Rendered recorded structural counts only.')
