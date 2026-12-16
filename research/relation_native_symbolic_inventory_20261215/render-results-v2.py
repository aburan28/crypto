"""Render already validated Rust counts; no experiment, fitting or timing."""
from pathlib import Path
import json
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

s=Path(__file__).resolve().parent
j=json.loads((s/'CENSUS_ANALYSIS_V1.json').read_text())
assert j['configurations_verified']==648 and j['clock_observations']==0
groups={(g['prime'],g['n'],g['native_kind']):g for g in j['groups']}
for n in [3,4,6]:
    for kind in ['root-exhaustive','root-pairgraph']:
        a=groups[2147483647,n,kind];b=groups[9007199254740881,n,kind]
        assert a['counts_min']==a['counts_max']==b['counts_min']==b['counts_max']
        assert a['configurations']==b['configurations']==54
out=s/'reports/run-20261215-v2'
out.mkdir(parents=True,exist_ok=False)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'svg.fonttype':'none'})
fig,axes=plt.subplots(1,2,figsize=(10.5,3.15),layout='constrained')
for ax,kind,title in zip(axes,['root-exhaustive','root-pairgraph'],['Exhaustive native check','Pair-graph native check']):
    rows=[groups[2147483647,n,kind]['counts_min']for n in [3,4,6]]
    distinct=[r['distinct_requests']for r in rows];repeated=[r['repeated_requests']for r in rows]
    ax.bar([0,1,2],distinct,color='#23779c',label='Distinct monomials')
    ax.bar([0,1,2],repeated,bottom=distinct,color='#b7c7cf',label='Repeated requests')
    for x,row in enumerate(rows):
        ax.text(x,row['requests'],str(row['requests']),ha='center',va='bottom',fontsize=10)
        ax.text(x,row['distinct_requests']+max(r['requests']for r in rows)*.018,str(row['distinct_requests']),ha='center',va='bottom',color='#173d4e')
    ax.set_xticks([0,1,2],['n=3','n=4','n=6']);ax.set_ylim(0,max(r['requests']for r in rows)*1.16)
    ax.set_title(title,loc='left',fontweight='bold');ax.set_ylabel('Requests in one native certificate scope')
    ax.spines[['top','right']].set_visible(False);ax.yaxis.grid(True,alpha=.15);ax.set_axisbelow(True)
axes[0].legend(loc='upper left',frameon=False,fontsize=9)
fig.savefig(out/'native-repetition.svg')
fig.savefig(out/'native-repetition.pdf',metadata={'CreationDate':None,'ModDate':None})
fig.savefig(out/'native-repetition.png',dpi=110)
plt.close(fig)
tex=r'''\documentclass[10pt]{article}
\usepackage[margin=0.65in]{geometry}
\usepackage{txfonts,graphicx,booktabs,hyperref}
\hypersetup{colorlinks=true,urlcolor=blue}
\setlength{\parindent}{0pt}\setlength{\parskip}{6pt}
\begin{document}
{\Large\bf Native symbolic reuse: an executed discriminator}\par
\small 15 December 2026. Fixed six systems; no comparative clocks.

\textbf{Observation.} Both primes (2147483647 and 9007199254740881),
$n\in\{3,4,6\}$, seed 7, LAST-star. All 648 configurations retain complete
API results, proofs and native counters. Each of the 12 system/native-kind
groups contains all 54 form/kernel/checker combinations; their counts agree.

\includegraphics[width=\linewidth]{native-repetition.pdf}
\small The dark segment counts distinct monomial requests. The full bar counts
all requests in one immutable-basis native check. These are frequency counts,
not runtime ratios. Both primes give the displayed values.

\textbf{Concrete lead.} In the stronger pair-graph check at $n=6$, 202 requests
use 58 distinct monomials. Of 808 requested tail shifts, 576 repeat previously
requested support. A call-local plan could reuse divisor selection and shifted
support. Coefficient updates, all proof checks, setup and storage remain charged.
No cache has been executed. The deeper internal quotient-basis/factorization
proposal remains a separate, unexecuted lead for the larger whole-call target.

\textbf{Checked scope.} Nine observer-helper tests; nine caller tests; 13 parent
tests. Four native suites and four frozen auditors pass; all 2344 files match
the strongest qualified control in bytes and mode. Separately, 1296 application
calls and parent replays pass, 7776 semantic canaries reject, and six real
bare/forged-profile entries refuse. The census adds 1296 paired constructor
calls, 1296 Root public readbacks and 648 Tree readbacks. A separate Rust reader
replays all 648 stored proofs, checks first-divisor/entry totals and rejects a
counter tamper.

\textbf{Source and limits.} Executed Root source \texttt{abde73acb6}, based on
mathematical source \texttt{3d58bd7d64}; opt0/CG256/LTOoff, non-libtest, default
features off, explicit observer/frontier/p53 features. All 256 fresh ELF objects
and full metadata passed source/profile/resource checks. Ordinary rustc archive
assembly failed with ENOMEM; this failure remains. Complete verified checkpoint
and all-object GNU linking qualify the stated diagnostics. Existing producer
and checker artifacts are reused read-only. Later main integration is a separate
source context.

\textbf{Limits of the result.} Runtime savings, solving degree, regularity and
scalar recovery are unmeasured here. No original proof/failure/degree-space/PQ/
scalar gate is relaxed. The original 15$\times$ objective remains open.

\textbf{Replay and sources.} Exact rows: \texttt{CENSUS\_ANALYSIS\_V1.json};
executed reader: \texttt{analyze-census-v1.rs}; complete inputs/proofs and custody
receipts are linked from the study README. Proposal and prior-art review:
\href{https://github.com/isogeny-labs/crypto/blob/e5a98f9efe4443cecc725c380586924c0f13c610/research/relation_structural_leads_20261215/README.md}{frozen structural-leads dossier}.
\end{document}
'''
(out/'report.tex').open('x').write(tex)
print(out)
