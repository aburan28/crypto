"""Render recorded object sizes and correctness results; no numerical experiment."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
s=Path(__file__).resolve().parent
d=json.loads((s/'STATIC_CODEGEN.json').read_text())['fixed_primes']
fig,ax=plt.subplots(figsize=(8,2.1))
labels=['M31 ordinary','M31 fold','p53 ordinary','p53 fold']
values=[d[k]['symbol_bytes']for k in ['reference-m31','fold-m31','reference-p53','fold-p53']]
bars=ax.bar(labels,values,color=['#536e86','#b47845','#536e86','#b47845'])
ax.bar_label(bars,padding=3);ax.set_ylabel('Exported symbol bytes')
ax.set_ylim(0,430);ax.spines[['top','right']].set_visible(False)
ax.set_title('No general remainder call in any fixed-prime entry; not a runtime comparison',fontsize=10)
fig.tight_layout()
for suffix in ['svg','png','pdf']:fig.savefig(s/f'fixed-codegen.{suffix}',dpi=150,bbox_inches='tight')
p=s/'fixed-codegen.svg';p.write_text('\n'.join(l.rstrip()for l in p.read_text().splitlines())+'\n');plt.close(fig)
(s/'report.tex').write_text(r'''\documentclass[10pt]{article}
\usepackage[margin=0.65in]{geometry}
\usepackage{graphicx,parskip,booktabs}
\pagestyle{empty}
\begin{document}
{\Large\bfseries Fixed-checker fold premise: not supported by codegen}\par
\textbf{Correct arithmetic; no demonstrated runtime gain. Variant parked.}\par
The isolated complete checker replaces four coefficient/group remainder sites
with bounded special-form folds. Production source de2965bbe8 and every prior
control remain unedited. M31 four folds and p53 two folds support every u128,
then one subtraction canonicalizes.\par
\includegraphics[width=\linewidth]{fixed-codegen.pdf}\par
LLVM already lowers ordinary fixed-prime remainder without a general-library
call at opt0. Handwritten exports are larger:343 vs157bytes for M31 and309
vs229bytes for p53. This does not prove slower execution; symbol bytes are not
time, throughput, instruction count or cost-model credit.\par
\begin{tabular}{lr}
\toprule
Recorded component qualification & Count\\
\midrule
Inherited plus primitive unit tests &29\\
Deterministic limb/complement reference comparisons &2,097,152\\
Frozen proof records / old plus new checker paths &360 /13\\
Complete positive / exact-diagnostic negative replays &4,680 /32,760\\
New root, native or caller executions &0\\
\bottomrule
\end{tabular}\par
Every basis/Stats field and frozen native basis agrees. All guards pass. The
records reuse six seed7 LAST-star systems at $p=2147483647,9007199254740881$,
$n=3,4,6$; encodings are not new independent instances. No new selection seed.\par
\textbf{Narrowed lead.} A versioned runtime-modulus diagnostic contains the
general \texttt{\_\_umodti3} call; a guarded dispatcher keeps it only in generic
fallback. The producer already has M31 folding. Its p53/native dynamic paths
require new matched integration and qualification, not a fixed-checker claim.\par
\textbf{Ordering error retained.} A yielded fetch delayed writing PLAN\_V2;
the diagnostic compiled before that file existed. Actual two source hashes
were captured, partial manifest retained; post-source coverage is separate.
No prospective V2 plan-file claim, rerun, relaxed cap or changed numeric result.\par
\textbf{Next.} Review runtime-modulus operands and operation accounting.
No comparative clocks while canonical condition remains pending. Original15$\times$
is unproven; every old proof/failure/degree/PQ/scalar gate remains.\par
{\small Sources: PLAN/OUTCOME/STATIC\_CODEGEN, exact source and object manifests,
raw disassembly, producer/native/packed source and HAC14.3.4/Algorithm14.47.
CPU0/thread1, opt0, AS2GiB/file128MiB/600s, zero new cloud. KB unavailable;
no novelty claim. Unsigned producer evidence, no independent host/signature.
Conductor/checkpoint/S3 waived. [pcc:unverified]}
\end{document}
''')
print('Rendered source-scoped static negative and full correctness results.')
