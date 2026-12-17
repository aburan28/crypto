"""Render exact Rust output; no experimental computation, fitting or timing."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

s=Path(__file__).resolve().parent
j=json.loads((s/'ANALYSIS_V1.json').read_text())
out=s/'reports/run-20261215-v1'
out.mkdir(parents=True,exist_ok=False)
rows={r['id']:r for r in j['configurations']}
selected=[rows[f'p{p}-n{n}-packed-dag-products231'] for p in [2147483647,9007199254740881] for n in [3,4,6]]
plt.rcParams.update({'font.size':9,'svg.fonttype':'none','pdf.fonttype':42})
fig,ax=plt.subplots(figsize=(9,3.2),layout='constrained')
for index,label,color in [(0,'Original dense','#b9c5ce'),(2,'Dense, zero skipping','#4e8cb4'),(3,'Retained factorization','#17595b')]:
    positions=[x+(index if index==0 else index-1)*.25-.25 for x in range(6)]
    values=[r['costs'][index]['complete_constructor']['modular_products']for r in selected]
    ax.bar(positions,values,width=.235,label=label,color=color)
ax.set_xticks(range(6),['p31 / n3','p31 / n4','p31 / n6','p53 / n3','p53 / n4','p53 / n6'])
ax.set_ylabel('Complete-constructor modular products')
ax.set_title('Fixed slice: packed DAG, kernel231; all72 configurations retained',loc='left',fontsize=11)
ax.legend(frameon=False,loc='upper left',fontsize=8)
ax.spines[['right','top']].set_visible(False);ax.yaxis.grid(True,alpha=.15);ax.set_axisbelow(True)
ax.margins(y=.25)
fig.savefig(out/'field-work.svg');fig.savefig(out/'field-work.png',dpi=150)
fig.savefig(out/'field-work.pdf',metadata={'CreationDate':None,'ModDate':None});plt.close(fig)
tex=r'''\documentclass[10pt]{article}
\usepackage[margin=0.65in]{geometry}
\usepackage{txfonts,graphicx,hyperref}
\setlength{\parindent}{0pt}\setlength{\parskip}{6pt}
\begin{document}
{\Large\bf Retained quotient factorization: an arithmetic lead}\par
15 December 2026. Fixed six systems; zero comparison clocks.

\textbf{Result.} All 288 complete coupled-crate constructor calls preserve
every historical proof byte. Retained factorization uses no more modular
products or nontrivial inversions than dense zero skipping in every tested
configuration, with strict improvement. This meets the preregistered arithmetic
criterion. It establishes neither runtime speedup nor a lower solving degree.

\includegraphics[width=\linewidth]{field-work.pdf}
\small Displayed: the fixed six packed-DAG231 cells. All 72 configurations,
including every arm, are in \texttt{ANALYSIS\_V1.json}; no best-case selection.

\textbf{Concrete comparison.} At p31, n6, packed-DAG231, the original dense,
dense zero-skipping and retained paths use 19750, 19465 and 18419 complete-constructor
products, respectively; nontrivial inversions are 70, 70 and 53. All three retain
11908 coefficient updates. The counts include projection, coordinates, canonical
change-order, local verification, input/pair witnesses and full wire export.
They are not a timing model or a complete instruction/allocation ledger.

\textbf{Method.} Reuse normalized residual columns and transforms into the
original independent columns. Preserve the quotient power basis, monomial
enumeration and every rewrite proof. Compare with unchanged dense A/A and a
dense control that only skips zero arithmetic. This is established incremental
linear algebra, without a novelty claim. Both primes 2147483647/9007199254740881,
$n=3,4,6$, seed7 LAST-star, packed/flat, sparse/DAG and kernels103/231/487 stay fixed.

\textbf{Checks.} Four targeted units pass (97 unrelated tests filtered).
Original run: 864 Tree/Heap/Lazy replays and2592 semantic refusals.
Separate stored reader: another864 replays and2592 refusals, all288 records.
One actual timing/profile entry refuses before output. Source/reference guards
and original sampled resource limits pass. CPU0, one numerical thread, no new
capacity. Direct local execution is unsigned; no independent-host attestation.

\textbf{Limits and next lead.} This compiles the entire coupled producer and
checker crates, unoptimized, not the Root application. Production496897f946
and qualified controlf7d4e5ae90 remain immutable. Alternative quotient bases
remain untested. Trace remaining construction/proof/export/replay work before
choosing the next change. Root native checks, strongest full-call comparisons,
canonical timing protocol, closed degree space, augmented P/Q and scalar gates
remain open. The original15$\times$ objective is unachieved.

\textbf{Sources.} Executed checkpoint4f8abd3a16; \texttt{run-v1.rs},
\texttt{quotient\_discriminator.rs}, \texttt{PLAN\_V1.json}, full analysis and
custody records in the study. Preregistered source reviewe5a98f9efe; KB unavailable.
No mathematical/compiler/proof failure; metadata preflight failures retained.
\end{document}
'''
(out/'report.tex').write_text(tex)
print(out)
