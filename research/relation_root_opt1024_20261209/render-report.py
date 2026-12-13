"""Render recorded build metadata only; no experiment or timing analysis."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

s = Path(__file__).resolve().parent
d = json.loads((s / 'OUTCOME.json').read_text())
assert d['root_object_files'] == 0 and d['genuine_compiler_Cargo_exit'] == 101
fig, ax = plt.subplots(figsize=(9, 2.1))
ax.axis('off')
items = [
    ('Frozen full source\n+ dependency-only cache', '#e5eff6'),
    ('Observed root flags\nopt3 / CG1024', '#e5eff6'),
    ('Allocation failure\nCargo101 / SIGABRT', '#f8dedb'),
    ('Zero root objects\nNo worker qualification', '#f8dedb'),
]
for i, (label, color) in enumerate(items):
    x = .12 + .25 * i
    ax.text(x, .57, label, ha='center', va='center', fontsize=10,
            bbox=dict(boxstyle='round,pad=.5', facecolor=color, edgecolor='#465d6d'))
    if i < 3:
        ax.annotate('', xy=(x+.15, .57), xytext=(x+.10, .57),
                    arrowprops=dict(arrowstyle='->', color='#465d6d'))
ax.text(.5, .05, 'Fixed AS10GiB; one genuine compiler attempt; no comparative clocks',
        ha='center', fontsize=10)
fig.tight_layout()
for suffix in ('svg', 'pdf', 'png'):
    fig.savefig(s / f'build-path.{suffix}', bbox_inches='tight', dpi=150)
p = s / 'build-path.svg'
p.write_text('\n'.join(line.rstrip() for line in p.read_text().splitlines()) + '\n')
plt.close(fig)
(s / 'report.tex').write_text(r'''\documentclass[10pt]{article}
\usepackage[margin=0.7in]{geometry}
\usepackage{graphicx,parskip,booktabs}
\pagestyle{empty}
\begin{document}
{\LARGE\bfseries Full-production CG1024 build: failed}\par
\textbf{Cargo101 / SIGABRT. Zero root objects. No optimized workers.}\par
Immutable production source: 496897f9464939dc9e6b5d882a8921044bc8d452.
The new mixed profile optimizes the entire production library at opt3/CG1024
and both algebra crates at opt3, retaining other dependencies at opt0.
Actual compiler arguments match; root is a non-test dependency with default
features disabled. This is build feasibility, not performance qualification.\par
\includegraphics[width=\linewidth]{build-path.pdf}\par
\textbf{Observed failure.} rustc reports failed allocations of 10,304 and
176 bytes and aborts. An early inspection saw a dependency file and a 4,096-byte metadata
temporary; the later saved artifact inventory contains only the dependency file. The declared supervisor and final resource checks pass;
the compiler's 10GiB address-space cap stays fixed. No alternate link is
eligible without complete fresh root objects and metadata.\par
\begin{tabular}{ll}
\toprule
Declared constraint & Fixed value\\
\midrule
CPU / numerical threads / new cloud & CPU0 / one / zero\\
Address-space / physical refusal & 10GiB / 14GiB\\
Target / per-file / minimum free & 1.5GiB / 1GiB / 1GiB\\
Command cap / compiler attempts & 900s / one\\
\bottomrule
\end{tabular}\par
\textbf{Setup failure retained.} Initial Cargo CLI101 refuses feature flags
for a dependency outside the harness workspace before any compiler starts.
Versioned correction uses the known harness test --tests --no-run route.
No tests execute. No profile, cap, source algorithm, control, seed or gate
changes. Both source guards pass. The v2 command JSON names the old source
manifest; actual pre/post guards execute SOURCE\_V2.sha256. Original retained.\par
\textbf{Scope.} Discrete resource samples are not continuous peaks or a
compiler-phase diagnosis. The five earlier optimized failures are preserved
with their different source/profile contexts. Increasing codegen units did
not resolve this exact context; other optimized profiles are not ruled out.\par
\textbf{Next.} Do not retry this context or raise caps. Review algorithmic
cost evidence before a new discriminating no-clock test. Original15$\times$
remains open; canonical timing condition stays pending. All strongest controls,
fixed six seed7 systems and proof/failure/degree/PQ/scalar gates remain.\par
{\small Sources: PLAN.json, PRIOR\_CONTEXTS.json, COMPILER-root.json,
BUILD\_OUTCOME\_V2.json, OUTCOME.json and raw/v2-build.stderr. One-page visual
records metadata only; no new mathematical or speed result. Unsigned producer
evidence. Conductor/checkpoint/S3 waived. [pcc:unverified]}
\end{document}
''')
print('Rendered recorded build path; no performance observations.')
