"""Render Rust-emitted arithmetic/correctness records, no statistics or clocks."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

s=Path(__file__).resolve().parent
d=json.loads((s/'OUTCOME.json').read_text())
checker=json.loads((s/'CHECKER_OUTCOME.json').read_text())
ledger=d['caller_ledger']
panels=[('API identity accumulation\n360 records / six fixed systems',
         [checker['baseline_identity_product_moduli'],checker['lazy_group_moduli']],['Current Heap','Lazy Heap']),
        ('Three named positive proof replays\n432 calls per backend / six fixed systems',
         [ledger['tree'][1],ledger['lazy-heap'][2]],['Tree + Tree + Tree','Lazy + Tree + Tree'])]
fig,axes=plt.subplots(1,2,figsize=(9,2.9))
for ax,(title,counts,labels) in zip(axes,panels):
    bars=ax.bar([0,1],counts,color=['#596f84','#2e7d72']);ax.set_xticks([0,1],labels,fontsize=9)
    ax.set_title(title,fontsize=10);ax.bar_label(bars,labels=[f'{x:,}'for x in counts],fontsize=9,padding=3)
    ax.set_ylim(0,max(counts)*1.23);ax.ticklabel_format(axis='y',style='plain');ax.tick_params(axis='y',labelsize=8)
    ax.spines[['top','right']].set_visible(False)
axes[0].set_ylabel('Actual identity modular reductions')
fig.text(.5,.01,'Structural counts only; other work and qualification/mirror overhead excluded. No runtime ratio.',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.04,1,1))
for suffix in ['svg','png','pdf']:fig.savefig(s/f'modulus-ledger.{suffix}',dpi=150,bbox_inches='tight')
p=s/'modulus-ledger.svg';p.write_text('\n'.join(l.rstrip()for l in p.read_text().splitlines())+'\n');plt.close(fig)
(s/'report.tex').write_text(r'''\documentclass[9pt]{extarticle}
\usepackage[margin=0.60in]{geometry}
\usepackage{graphicx,parskip,booktabs}
\pagestyle{empty}
\begin{document}
{\Large\bfseries Production lazy replay: complete source and caller checks}\par
\textbf{No comparative clocks. Original15$\times$ remains open.}\par
Library source de2965bbe8; immutable qualified baseline496897f946.
Two declared production files differ across the old4,527-path closure. The
4,555-path complete build source was frozen before compilation. Tree remains
default; explicit LazyHeap is untraced, with a separate traced API.\par
\includegraphics[width=\linewidth]{modulus-ledger.pdf}\par
All coefficient products remain. Counts include cancelling groups; heap entries
grow48$\to$64bytes. The right panel covers only three positive identity replay
paths. It excludes native/construction/parsing/I/O/transport, qualification
canaries and post-call mirror overhead. Counts are not runtime or model credit.\par
\begin{tabular}{lr}
\toprule
Recorded source-scoped check & Count\\
\midrule
Checker units / complete positive / negative replays &25 / 3,240 / 22,680\\
Native original / PairGraph / TreeHeap / TreeHeapLazy &36 /108 /216 /216\\
Native mutations: legacy / prior Heap / new Lazy &1,116 /1,836 /1,836\\
Separate full Tree audits &36 /108 /216 /216\\
Literal complete old files / new Lazy proof files &614+865 /648\\
New parent units / shared-caller unit executions &13 /9\\
API/native/workerTree/parentTree calls / semantic refusals &1,296 /7,776\\
Actual bare/forged entry refusals before input/files &6\\
\bottomrule
\end{tabular}\par
All source/input/image guards pass. New source preserves every old control and
proof/failure/degree/PQ/scalar gate. All records reuse the same six seed7
LAST-star systems, $p=2147483647,9007199254740881$, $n=3,4,6$; encodings are
not independent new instances. Old full-call0..6 image hashes remain untouched
and are not newly executed or performance-qualified.\par
\textbf{Full production codegen and retained failure.} All256fresh genuine ELF
objects and complete metadata are pinned/reverified. Opt0, LTOoff, rootCG256,
dependencyCG16, non-test root, default features off. Ordinary Cargo exits101at
archive mapping CGU187. Fixed prior AS12GiB/physical14GiB/file1GiB/growth6GiB/
free1GiB/900s checks pass; no resource supervisor refusal or cap change.
The known complete-object GNU route links under original2GiB/256MiB/120s caps.\par
\textbf{Other failures retained.} Initial nativeE0463 omitted17 current direct
dependency directories; versioned commands add them without changing source,
libraries or caps. Probe/parent warnings remain. No root retry, ordinary Cargo,
optimized/historical profile, whole-root-unit-suite or global-gate pass.\par
\textbf{Next.} Review costs remaining in common Tree/native/construction phases.
Actual15$\times$ requires authorized repeated full-boundary matched controls,
A/A, all six cases and every gate. Canonical condition stays pending.\par
{\small Sources: PLAN.json, SOURCE\_DELTA.json, OUTCOME.json, complete build/
image/input manifests, four separate audits and native/caller raw records.
One CPU0/numerical thread, no new cloud. Unsigned producer correctness/custody;
no independent-host execution/signature or native operation-counter attestation.
KB unavailable, exact prior-source review; no novelty claim. Conductor/checkpoint/
S3 waived. [pcc:unverified]}
\end{document}
''')
print('Rendered arithmetic and correctness scope from Rust outputs only.')
