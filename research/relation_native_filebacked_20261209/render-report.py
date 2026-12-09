"""Render recorded Rust proof counts and scope only; no research computation."""
from pathlib import Path
from datetime import datetime, timezone
import json
import subprocess
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt

s = Path(__file__).resolve().parent
data = json.loads((s / 'proof-replay-counts.json').read_text())
plt.rcParams.update({'font.family': 'DejaVu Sans', 'svg.fonttype': 'none',
                     'svg.hashsalt': 'relation-native-20261209'})
fig, ax = plt.subplots(figsize=(7.1, 1.8))
ax.barh([1, 0], [x['value'] for x in data['series']], color=['#285d89', '#107a67'], height=0.48)
ax.set_yticks([1, 0], [x['label'] for x in data['series']])
ax.set_xlim(0, 122)
ax.set_xticks([0, 36, 72, 108])
ax.set_xlabel('Complete proof records replayed (same six fixed systems)', fontsize=9)
for y, row in zip([1, 0], data['series']):
    ax.text(row['value'] + 2, y, str(row['value']), va='center', fontsize=10)
ax.spines[['top', 'right', 'left']].set_visible(False)
ax.tick_params(axis='y', length=0)
fig.tight_layout()
date = datetime(2026, 12, 9, tzinfo=timezone.utc)
fig.savefig(s / 'proof-replay-counts.svg', metadata={'Date': date.isoformat()})
fig.savefig(s / 'proof-replay-counts.pdf', metadata={'CreationDate': date, 'ModDate': date})
plt.close(fig)
tex = r'''\documentclass[10pt,a4paper]{article}
\usepackage[margin=17mm]{geometry}\usepackage{booktabs,graphicx,hyperref}
\pagestyle{empty}\begin{document}
\noindent{\Large\bfseries Current-source native relation qualification}\\[4pt]
{\small 9 December 2026. Source main 9a94938e1. Original 15$\times$ remains open.}
\paragraph{Outcome.} The unchanged actual production-code tests pass all
36 original cases and 108 matched pairs, including 1,116 mutation assertions
and six unsupported-input refusals. Separate auditors replay all 144 complete
proofs and reject seven semantic sabotage views. Every 181 original and 433
matched output file equals the frozen canonical cohort byte for byte.
These are six fixed systems in repeated encodings, unsigned producer evidence;
native operation counters are not independently reexecuted. [pcc:unverified]
\begin{center}\includegraphics[width=.92\linewidth]{proof-replay-counts.pdf}\end{center}
\noindent Fixed primes: 2147483647 and 9007199254740881; $n=3,4,6$,
seed 7 LAST-star. Complete fixed rosters, not independent random samples.
\begin{center}\begin{tabular}{lrr}\toprule
Completed obligation & Original & Matched\\\midrule
Native records / separate proofs & 36 & 108\\
Mutation assertions & 252 & 864\\
Unsupported-input refusals & 2 & 4\\
Separate semantic canaries & 2 & 5\\
Byte-matched mathematical files & 181 & 433\\\bottomrule
\end{tabular}\end{center}
\paragraph{Actual build route.} Full non-test production Rust codegen emits
all 256 objects and raw metadata. Ordinary Cargo then exits 101 at archive
mapping; that failure remains. A metadata-only Rust interface plus a complete
256-member native thin archive permits ordinary lazy extraction with GNU BFD
grouping and its low-memory options. Both genuine test executables build and
run from fresh immutable copies. Every original object remains available and
byte-exact. No source mathematics, key, test or acceptance gate is changed.
[pcc:unverified]
\paragraph{Fixed resources.} Rust 1.100.0/0ef1bc386, optimization 0, LTO off,
root codegen 256, dependencies/native callers 16, debug 0, incremental off,
default features disabled. CPU 0/job 1/numerical thread 1, zero new cloud compute. Full compiler:
12 GiB address,14 GiB physical refusal,900s. Later native compilers:
2 GiB address,256 MiB file,120s. Native/auditor calls:2 GiB address,128 MiB file,1200s.
No failed context is passed by raising its limits.
\paragraph{Failures retained.} Ordinary archive mapping101; separate fat
archive SIGXFSZ at 1 GiB; GNU/LLVM partial-link and LLVM final-link allocation
failures at 2 GiB; omitted proc-macro search paths corrected before native
codegen. The unused 96-version lock refresh, missing old cache artifacts,
first formatting/prose findings and setup errors remain documented. Prior
global-library/optimized/53-bit ordinary-F4/CI failures retain their scopes.
\paragraph{Evidence.} PLAN and separate link plans; BUILD\_SOURCE and
PRECALL manifests; GNU\_COMMANDS; original/pairgraph-AUDIT;
NATIVE\_EQUIVALENCE; native-current and run-record archives. Reproduction uses
the exact unchanged tests, original compiled artifacts and complete separate
proof replay. Figure source is proof-replay-counts.json/SVG. Existing cost and
degree graphs remain unchanged because this adds no new such value.
\paragraph{Remaining work.} Production heap-verifier integration and fresh
controls come next. Comparative timing is still held on the unchanged VLT1
canonical protocol document; Conductor/checkpoint access is waived. This
qualifies unoptimized native integration; ordinary Cargo archive packaging,
optimized performance, the whole library suite and full-pipeline 15$\times$
acceptance remain separate. [pcc:unverified]
\end{document}
'''
(s / 'report.tex').write_text(tex)
with (s / 'raw/report-build.stdout').open('x') as out, (s / 'raw/report-build.stderr').open('x') as err:
    subprocess.run(['xelatex', '-interaction=nonstopmode', '-halt-on-error',
                    '-output-directory', str(s), str(s / 'report.tex')], cwd=s,
                   check=True, stdout=out, stderr=err)
