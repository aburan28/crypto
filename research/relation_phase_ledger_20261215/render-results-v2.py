"""Render existing Rust counts; no experiment, fitting, pricing or timing."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

s=Path(__file__).resolve().parent
j=json.loads((s/'ANALYSIS_COMPACT_V1.json').read_text())
out=s/'reports/run-20261215-v2';out.mkdir(parents=True,exist_ok=False)
config={r['id']:r for r in j['configurations']}
rows=[]
for p in [2147483647,9007199254740881]:
    for n in [3,4,6]:
        r=config[f'p{p}-n{n}-packed-dag-batch487']
        rows.append(next(a for a in r['arms']if a['arm']=='incremental-skip'))
phases=[('projection','Projection'),('coordinates','Coordinates'),('proof_rewrite','Proof rewrite'),('definition_local_identity','Definition identity'),('final_certificate_verification','Final certificate'),('linear_dependence_query','Dependence'),('input_witnesses','Input witnesses'),('pair_witnesses','Pair witnesses')]
matrix=[[r['producer_exclusive_by_phase'][name][0]for r in rows]for name,_ in phases]
root={r['id']:r for r in j['old_Root_baseline']['records']}
selected=[root[f'p{p}-n{n}-root-pairgraph-packed-dag-products231-lazy']for p in [2147483647,9007199254740881]for n in [3,4,6]]
plt.rcParams.update({'text.antialiased':False,'lines.antialiased':False,'patch.antialiased':False,'font.size':9,'svg.fonttype':'none','pdf.fonttype':42})
fig,(ax,bx)=plt.subplots(1,2,figsize=(9.3,3.3),layout='constrained',gridspec_kw={'width_ratios':[1.45,1]})
ax.imshow(matrix,aspect='auto',cmap='Blues')
for y,row in enumerate(matrix):
    for x,v in enumerate(row):ax.text(x,y,str(v),ha='center',va='center',fontsize=8,color='black',bbox={'facecolor':'white','edgecolor':'none','alpha':.72,'pad':.4})
labels=['31/3','31/4','31/6','53/3','53/4','53/6']
ax.set_xticks(range(6),labels);ax.set_yticks(range(len(phases)),[label for _,label in phases]);ax.tick_params(length=0)
ax.set_title('Selected exclusive product counts',fontsize=10,loc='left');ax.set_xlabel('Prime label / n; packed DAG487, retained factors')
bx.bar([i-.18 for i in range(6)],[r['source_derived_unit_input_normalizations']for r in selected],width=.34,label='Input',color='#609fbd')
bx.bar([i+.18 for i in range(6)],[r['source_derived_unit_output_normalizations']for r in selected],width=.34,label='Output',color='#24636a')
bx.set_xticks(range(6),labels);bx.set_ylim(0,12);bx.set_ylabel('Unit-leading normalizations');bx.set_xlabel('Prime label / n; old Root records')
bx.set_title('Proposed Root inverse-of-1 guard',fontsize=10,loc='left');bx.legend(frameon=False,fontsize=8)
bx.spines[['right','top']].set_visible(False);bx.yaxis.grid(True,alpha=.15);bx.set_axisbelow(True)
fig.savefig(out/'phase-leads.svg');fig.savefig(out/'phase-leads.png',dpi=150,pil_kwargs={'compress_level':9,'optimize':True})
fig.savefig(out/'phase-leads.pdf',metadata={'CreationDate':None,'ModDate':None});plt.close(fig)
tex=r'''\documentclass[10pt]{article}
\usepackage[margin=0.65in]{geometry}
\usepackage{txfonts,graphicx,hyperref}
\setlength{\parindent}{0pt}\setlength{\parskip}{6pt}
\begin{document}
{\Large\bf Relation phase counts expose a Root normalization lead}\par
15 December 2026. Primes2147483647/9007199254740881, $n=3,4,6$, seed7 LAST-star; zero comparison clocks.

\textbf{Executed diagnostic.} All576 complete coupled-crate constructor calls
preserve frozen8411 counts, query traces, metadata and full historical proof bytes.
Every producer/checker counter reconciles through exclusive phases; A/A agrees.
This is an incomplete full-application ledger, without a runtime or degree result.

\includegraphics[width=\linewidth]{phase-leads.pdf}
\small Left: a fixed slice of the complete72-configuration/four-arm table;
all phases and cells remain in the Rust analysis. Right: source-derived
opportunities from checked old Root data, not execution of a new fast path.
The panels use different units and are never combined or priced.

\textbf{Where to look next.} In the stronger existing batch487 p31/n6/packed-DAG
case, retained factorization uses16387 products/17 nontrivial inversions;
dependence contributes396/2. Existing coordinate batching already reduces that
phase to1363/9 versus3955/45 in kernel231. Proof rewriting and verification
deserve further inspection. Field counts do not rank wall time; schema,
serialization, allocations, Root normalization and transport remain unpriced.

\textbf{New Root lead.} Executed \texttt{scale\_monic} calls inversion and rescales
every coefficient even when the leading coefficient is1. Both field-specific
paths exponentiate1. Old data show4+6,6+7,10+9 unit-leading input/output
normalizations per Root API entry at$n=3,4,6$, on both primes. A guarded unit
shortcut would retain sorting, merging, validation and every proof/native check.
It is proposed, not implemented or qualified. Source files match executed
Rootabde73acb6 byte-exactly; the current manual3GiB Root prelaunch is not admitted.

\textbf{Checks and custody.} Six observer units, four factorization units and
the whole31-test checker suite pass (includes six observer tests again).
Original1728 paired replays/2592 refusals; separate reader1728 stored-new-wire
replays/2592 refusals plus648 old Root records/1944 replays. An exclusive-count
tamper rejects specifically. Restored executable reproduces the entire raw analysis byte-identically (another3672 replays/2592 refusals). One actual timing entry refuses before output.
All source/reference/resource guards pass. Archive:5761 files,748 objects,
3635860 bytes; actual fresh restore is byte/mode exact. Source and all4 new
runtime/unit images are included; Cargo intermediates stay local.

\textbf{Build history.} CG1024 is already closed: the genuine20261209
immutable-production496897 opt3 attempt fails allocation before Root objects
or complete metadata. No retry or cap increase. Late link optimization of whole
library bitcode is only a different future hypothesis, requiring primary-source,
compatibility, prior-attempt and original-budget checks before any build.

\textbf{Limits.} Production496897 and qualified controlf7d4e5a remain immutable;
no merged-main or timing-profile promotion. No new Root API/fastpath execution.
Direct unsigned local evidence, no independent-host or mechanical-tier attestation.
Full-call comparisons, degree-space, augmented P/Q and scalar gates remain open.
The original15$\times$ objective remains active and unachieved.

\textbf{Sources.} Executed1157a81f65; \texttt{run-v1.rs}, shared stdledger,
\texttt{ANALYSIS\_COMPACT\_V1.json}, full indexed runtime and source-review records.
The raw2358097-byte analysis is retained; compact metadata preserves every value.
Pre-build manifest-size and interrupted-command failures remain recorded.
\end{document}
'''
(out/'report.tex').write_text(tex)
print(out)
