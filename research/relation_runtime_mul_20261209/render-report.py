"""Render already-recorded results; no experimental or verifier arithmetic."""
from pathlib import Path
import json
import subprocess
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

s = Path(__file__).resolve().parent
v = json.loads((s / "VERIFICATION.json").read_text())
fig, ax = plt.subplots(figsize=(10.5, 2.25))
ax.set(xlim=(0, 10.5), ylim=(0, 2.25))
ax.axis("off")
ax.text(5.25, 2.05, "One existing product charge before dispatch", ha="center", fontsize=11)
cards = [
    (0.2, "Existing M31 guard", "Original M31 fold\nunchanged", "#edf1f5"),
    (3.72, "New p53 operand guard", "Two bounded folds\nthen one subtraction", "#d8eee8"),
    (7.24, "Otherwise", "Original generic remainder\nand p=0 refusal", "#f2e9d7"),
]
for x, title, text, color in cards:
    ax.add_patch(FancyBboxPatch((x, 0.38), 3.05, 1.15, boxstyle="round,pad=0.06", linewidth=0.8, facecolor=color, edgecolor="#50636e"))
    ax.text(x+1.525, 1.25, title, ha="center", fontsize=10, weight="bold")
    ax.text(x+1.525, 0.79, text, ha="center", va="center", fontsize=10)
ax.text(5.25, 0.04, "Same residue, counters, complete proof bytes and refusals; no timing comparison", ha="center", fontsize=10)
fig.tight_layout(pad=0.2)
for ext in ["pdf", "svg", "png"]:
    fig.savefig(s / f"dispatch.{ext}", dpi=160, bbox_inches="tight")
p=s/"dispatch.svg";p.write_text("\n".join(line.rstrip() for line in p.read_text().splitlines())+"\n")
tex = r"""\documentclass[10pt]{article}
\usepackage[margin=0.65in]{geometry}
\usepackage{fontspec,graphicx,booktabs,amsmath}
\setmainfont{Latin Modern Roman}
\setlength{\parindent}{0pt}\setlength{\parskip}{5pt}
\pagestyle{empty}
\begin{document}
{\Large\bfseries Runtime p53 producer: mechanism supported, speed unmeasured}\par
\textbf{Complete isolated producer comparison; production unchanged.}

The candidate adds a guarded multiplication path for $p=2^{53}-111$ in a complete
copy of qualified producer source de2965bbe8. Existing M31 code, arbitrary-u64
fallback, counter charge, constructor obligations and all prior source remain.
\par\noindent\includegraphics[width=\linewidth]{dispatch.pdf}

For $a,b\le 2^{53}-1$, the product is below $2^{106}$. First fold
$\operatorname{low}_{53}(x)+111\operatorname{high}_{53}(x)<2^{60}$ fits u64;
the second is at most $(2^{53}-1)+111^2<2p$. One subtraction suffices.
Checked stage bounds and differential/boundary/fallback tests guard this standard reduction.

\begin{tabular}{@{}lr@{}}\toprule
Recorded scoped qualification & Count\\\midrule
Producer units (93 inherited + 4 new) & UNITCOUNT\\
Deterministic actual mul/reference comparisons & 3,145,728\\
Unique retained form/kernel configurations & 108\\
Actual paired complete constructor calls & 216\\
Old wire bindings matched to fresh candidate bytes & 360\\
Complete positive / exact-diagnostic negative replays & 4,680 / 32,760\\\bottomrule
\end{tabular}

\textbf{Actual linked code.} Both real producer mul functions are present in the
executed, hash-pinned opt0 probe. The reference p53 path calls through GOT 8e5dc0;
the ELF relative relocation resolves to 8bd100, the actual \texttt{\_\_umodti3}
symbol. The candidate's guarded p53 branch bypasses that fallback. Its original
counter call still precedes dispatch. Function bytes 251/439 are not throughput,
and imply no speed or cost-model ratio.

\textbf{Preserved scope.} Proof bytes, all constructor diagnostics and all three
operation counters agree. Every basis/Stats field and frozen native basis agrees
through all 13 prior checker paths and seven mutations per record. Same six
seed7 LAST-star systems: $p=2147483647,9007199254740881$, $n=3,4,6$.
Repeated encodings are not independent instances; no new selection seed.

\textbf{Retained process issues.} Format precheck item order corrected before
freeze. Offline lock generation drift caught before numerical stages; original
generated lock retained and exact prior registry blocks restored. Planned rlib
inspection was unavailable at its path: post-run V3 explicitly inspects the
already-executed linked image, with no new codegen or rerun. A brief disconnect
was followed by checking which patch landed. All previous failures remain.

\textbf{Next.} Qualify an explicit production option and complete native/caller
path against the strongest matched control. Original 15$\times$ is unachieved.
No comparative clocks while the canonical condition is pending; no repeated question.

{\footnotesize Sources: PLAN/STATIC\_V2/V3, OUTCOME, CONTROL\_PRESERVATION,
STATIC\_SYMBOLS/BRANCHES, raw disassembly/GOT records, exact locks and guards;
official HAC14.3.4/Algorithm14.47. CPU0/thread1, opt0, AS2GiB/file128MiB/600s,
zero new cloud. No production/root/native/caller/optimized/historical/global
qualification or degree/scalar claim. Complete generated evidence archive with
literal-byte/mode index. Conductor/checkpoint/S3 waived, authorized Git storage.
Unsigned producer evidence. [pcc:unverified]}
\end{document}
""".replace("UNITCOUNT", str(v["units_passed"]))
(s/"report.tex").write_text(tex)
subprocess.run(["xelatex", "-interaction=nonstopmode", "-halt-on-error", "report.tex"], cwd=s, stdout=subprocess.DEVNULL, check=True)
subprocess.run(["pdftoppm", "-png", "-singlefile", "-scale-to", "1300", "report.pdf", "report-preview"], cwd=s, stdout=subprocess.DEVNULL, check=True)
