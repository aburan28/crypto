"""Render recorded scope/results; no experimental arithmetic or comparator."""
from pathlib import Path
import json
import subprocess
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

s=Path(__file__).resolve().parent
q=json.loads((s/"ROOT_QUALIFICATION.json").read_text())
fig, ax=plt.subplots(figsize=(10.5,1.7))
ax.set(xlim=(0,10.5),ylim=(0,1.7));ax.axis("off")
for x, title, body in [
    (0.1,"Producer off + on","Frozen / prototype / production"),
    (2.75,"Complete Root code","256 fresh objects + metadata"),
    (5.4,"Native + frozen audits","All prior matrices / byte checks"),
    (8.05,"Complete callers","Worker Tree + parent Tree kept"),
]:
    ax.add_patch(FancyBboxPatch((x,0.52),2.3,0.92,boxstyle="round,pad=0.04",facecolor="#e1eee9",edgecolor="#4b675f",linewidth=0.8))
    ax.text(x+1.15,1.15,title,ha="center",fontsize=9.5,weight="bold")
    ax.text(x+1.15,0.79,body,ha="center",fontsize=8)
ax.text(5.25,0.17,"Correctness only: ordinary Cargo archive failure retained; full-object GNU link used",ha="center",fontsize=10,color="#7a3e24")
fig.tight_layout(pad=0.15)
for ext in ["pdf","png","svg"]:fig.savefig(s/f"scope.{ext}",bbox_inches="tight",dpi=160)
p=s/"scope.svg";p.write_text("\n".join(line.rstrip()for line in p.read_text().splitlines())+"\n")
tex=r"""\documentclass[10pt]{article}
\usepackage[margin=0.65in]{geometry}
\usepackage{fontspec,graphicx,booktabs,amsmath}
\setmainfont{Latin Modern Roman}
\setlength{\parindent}{0pt}\setlength{\parskip}{5pt}\pagestyle{empty}
\begin{document}
{\Large\bfseries Opt-in p53 reduction: complete correctness path qualified}\par
\textbf{Default behavior preserved. No measured speedup; original15$\times$ unachieved.}

Production source f7d4e5ae90 adds default-off \texttt{p53-fold}, forwarded by Root
\texttt{relation-p53-fold}. The guarded $p=2^{53}-111$ path uses two bounded folds
and one subtraction. Existing M31/generic code, product charge and inherited tests
remain byte-exact after removal of the gated addition. No acceptance code changes.
\par\noindent\includegraphics[width=\linewidth]{scope.pdf}

\begin{tabular}{@{}lr@{}}\toprule
Actual scoped qualification & Result\\\midrule
Producer units / actual mul comparisons, each feature state & 97 / 3,145,728\\
Complete constructors / retained wire bindings, each state & 324 / 360\\
Complete positive / negative replays, each state (13 paths) & 4,680 / 32,760\\
Fresh complete Root ELF objects / full metadata & 256 / 260,999,952 bytes\\
Native original / pairgraph / Heap / Lazy matrices & 36 / 108 / 216 / 216\\
Prior native files and modes equal literally & 2,344\\
Current parent tests / caller unit executions & 13 / 9\\
Complete application calls / full parent replays & 1,296 / 1,296\\
Semantic refusals / separate actual entry refusals & 7,776 / 6\\\bottomrule
\end{tabular}

\textbf{Genuine full Root context.} Actual Root/checker/producer argv matches
opt0, RootCG256/depsCG16/LTOoff; default Root features false, Root only
relation-p53-fold, producer only p53-fold, checker no features, Root non-libtest.
All256 objects and metadata are fresh, ELF/hash/mtime checked. Ordinary Cargo
exits101 mapping CGU187 during archive packing; that failure is retained.
Source and resource gates pass. Existing GNU full-object linking then succeeds;
this does not make ordinary Cargo, optimized or global gates pass.

\textbf{Preserved obligations.} All producer proof/constructor/counter fields,
basis/Stats/native pins and all old mutations/refusals agree. Four separate
frozen Tree auditors recheck the native outputs. Every old native file matches.
Real caller qualification keeps the extra worker Tree and parent Tree, all
seven historical image hashes and all old catalogue keys; it promotes no old
image/profile. New namespace/pins bind the actual source checkpoint.

\textbf{Entry-count correction retained.} An early uncommitted summary included
six real entry refusals before their separate execution. Original summary
preimages and correction are retained. The Rust entry harness now executes all
six real bare/forged attempts, checks the specific refusal, empty stdout and
absent output. No semantic-call rerun or source/profile/clock change.

\textbf{Boundary and limits.} Same six seed7 LAST-star systems:
$p=2147483647,9007199254740881$, $n=3,4,6$; repeated encodings are not new instances.
CPU0/thread1, zero new cloud. Root AS12GiB/physical14GiB/file1GiB/growth6GiB/
free1GiB/900s; producer AS2GiB/file128MiB/600s. Literal dependency copies exclude
Root/checker/producer outputs and fingerprints. No Root retry, source extraction,
fingerprint substitution or cap increase. All pre/post guards pass.

\textbf{Still open.} New default Root, optimized/historical profiles, whole Root
unit suite, global/signed/performance gates, intrinsic degree/regularity and
actual scalar recovery remain unqualified. Every old proof/failure/degree/PQ/
scalar gate remains. No component/count ratio replaces application speed.
Comparative clocks stay disabled while canonical condition is pending; no repeated question.

{\footnotesize Sources: PLAN/PRODUCTION\_DELTA, both PRODUCER results,
compiler/BUILD/ARCHIVE/GNU records, four native audits/literal custody,
CALLER/ENTRY results and guards. Complete generated raw/paired/native/caller data
archive with literal byte/mode index; caches/images retained separately.
Standard HAC14.3.4 reduction, no novelty claim. Conductor/checkpoint/S3 waived;
authorized Git storage. Unsigned producer evidence. [pcc:unverified]}
\end{document}
""".replace("original15", "original 15").replace("All256", "All 256").replace("exits101", "exits 101")
(s/"report.tex").write_text(tex)
subprocess.run(["xelatex","-interaction=nonstopmode","-halt-on-error","report.tex"],cwd=s,stdout=subprocess.DEVNULL,check=True)
subprocess.run(["pdftoppm","-png","-singlefile","-scale-to","1300","report.pdf","report-preview"],cwd=s,stdout=subprocess.DEVNULL,check=True)
