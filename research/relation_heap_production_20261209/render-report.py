"""Render recorded Rust validation counts only; no arithmetic experiments or clocks."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

s = Path(__file__).resolve().parent
out = json.loads((s / 'OUTCOME.json').read_text())
counts = {lane: json.loads((s / f'{lane}-AUDIT.json').read_text())['case_count']
          for lane in ['original', 'pairgraph', 'heap']}
(s / 'proof-replay-counts.json').write_text(json.dumps({
    'source': 'Rust separate full-proof auditors', 'counts': counts,
    'same_fixed_systems': 6, 'performance_statistic': False}, indent=2) + '\n')
plt.rcParams.update({'font.size': 11, 'font.family': 'DejaVu Sans'})
fig, ax = plt.subplots(figsize=(7.4, 2.3))
labels = ['Legacy native cases', 'Legacy matched pairs', 'New Tree/Heap pairs']
values = [counts[k] for k in ['original', 'pairgraph', 'heap']]
ax.barh(labels, values, color='#336c93')
ax.invert_yaxis()
ax.set_xlim(0, 250)
ax.set_xlabel('Complete separate proof replays (validation work; same six systems)')
for i, value in enumerate(values):
    ax.text(value, i, ' ' + str(value), va='center')
for side in ['right', 'top', 'left']:
    ax.spines[side].set_visible(False)
ax.tick_params(axis='y', length=0)
fig.tight_layout()
for ext in ['svg', 'pdf']:
    fig.savefig(s / ('proof-replay-counts.' + ext), bbox_inches='tight')
plt.close(fig)
tex = r'''\documentclass[10pt]{article}
\usepackage[margin=0.65in]{geometry}
\usepackage{graphicx,xcolor,parskip}
\pagestyle{empty}
\begin{document}
{\LARGE\bfseries Production heap replay: native qualification}\par
\textbf{Correctness passes. Original 15$\times$ speedup remains unproven.}\par
An explicit heap accumulator merges shifted generator streams before final map
insertion. Existing Tree APIs and defaults remain. Every membership, reduced-basis,
input-reduction, standard S-pair and work-budget check is retained.\par
\includegraphics[width=\linewidth]{proof-replay-counts.pdf}\par
\textbf{Recorded checks.} Production20and frozen14unit tests pass.
All432complete three-path replays and3024exact-diagnostic negative replays pass.
The new native216pairs reject1836public mutations and8unsupported inputs;
legacy36cases/108pairs retain1116mutations and6unsupported refusals.
Separate auditors replay36/108/216full proofs and reject2/5/5sabotage views.\par
\textbf{Exact output.} All614legacy files and648new original/proof/basis files
match the frozen archive literally. Worker, input and source postchecks pass.
All figures describe repeated encodings of six seed7 LAST-star systems, over
$p\in\{2147483647,9007199254740881\}$ with $n\in\{3,4,6\}$.\par
\textbf{Build scope and failures.} All256fresh production objects/metadata are
pinned. Ordinary Cargo archive assembly fails ENOMEM101. Complete-object thin
archive/GNU BFD linking produces all three native workers within unchanged
limits. The initial independent-auditor E0618name collision and setup refusals
are retained. No ordinary Cargo, optimized build or whole-root-suite pass.\par
\textbf{Limits.} CPU0, one numerical thread, zero new cloud compute. Unsigned
producer evidence; no independent-host attestation. Native operation counters
are not independently reexecuted. No comparative application-call clocks, degree
reduction or curve-labelled P/Q logarithm claim. Canonical timing condition and
all strongest controls/degree/scalar/proof gates remain unchanged.\par
{\small Source lineage:9a94938e1plus the two-file production patch;
exact source in PRODUCTION\_SOURCE.json and BUILD\_SOURCE.sha256.
Recorded result:OUTCOME.json; every full proof:the native archive. [pcc:unverified]}
\end{document}
'''
# Spacing is editorial only; all displayed counts are already recorded by Rust.
for a, b in {
    'Production20and frozen14unit': 'Production 20 and frozen 14 unit',
    'All432complete': 'All 432 complete', 'and3024exact-diagnostic': 'and 3024 exact-diagnostic',
    'native216pairs': 'native 216 pairs', 'reject1836public': 'reject 1836 public',
    'and8unsupported': 'and 8 unsupported', 'legacy36cases/108pairs': 'legacy 36 cases/108 pairs',
    'retain1116mutations': 'retain 1116 mutations', 'and6unsupported': 'and 6 unsupported',
    'replay36/108/216full': 'replay 36/108/216 full', 'reject2/5/5sabotage': 'reject 2/5/5 sabotage',
    'All614legacy': 'All 614 legacy', 'and648new': 'and 648 new', 'seed7': 'seed 7',
    'All256fresh': 'All 256 fresh', 'ENOMEM101': 'ENOMEM 101', 'E0618name': 'E0618 name',
    'CPU0': 'CPU 0', 'lineage:9a94938e1plus': 'lineage: 9a94938e1 plus',
    'result:OUTCOME': 'result: OUTCOME', 'proof:the': 'proof: the',
}.items():
    tex = tex.replace(a, b)
(s / 'report.tex').write_text(tex)
print('Report/plot render recorded validation work only; no runtime comparison.')
