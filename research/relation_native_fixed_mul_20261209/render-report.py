"""Render already recorded metadata; no experiments or mathematical comparison."""
from pathlib import Path
import json
import subprocess
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

s = Path(__file__).resolve().parent
records = [json.loads((s / p).read_text()) for p in
           ["BUILD_OUTCOME.json", "root512-build/BUILD_OUTCOME.json"]]
fig, ax = plt.subplots(figsize=(9.5, 2.45))
values = [r["resource_refusal"]["cgroup_memory_bytes"] for r in records]
ax.barh(["Root CG256", "Root CG512"], values, color=["#a35740", "#956346"], height=.46)
ax.axvline(15032385536, color="#243f53", linewidth=1.5, linestyle="--",
           label="Fixed physical cap: 15,032,385,536 bytes")
for i, value in enumerate(values):
    ax.text(value - 200000000, i, f"{value:,} bytes; stopped", va="center", ha="right", color="white", fontsize=9)
ax.set_xlabel("Observed cgroup memory at refusal (bytes); n=1 per profile")
ax.ticklabel_format(axis="x", style="sci", scilimits=(0, 0))
ax.set_xlim(0, 17000000000)
ax.legend(loc="lower right", fontsize=8)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
for ext in ["svg", "png", "pdf"]:
    fig.savefig(s / f"resources.{ext}", dpi=150, bbox_inches="tight")
p = s / "resources.svg"
p.write_text("\n".join(line.rstrip() for line in p.read_text().splitlines()) + "\n")
tex = r"""\documentclass[10pt]{article}
\usepackage[margin=0.65in]{geometry}
\usepackage{fontspec,graphicx,booktabs}
\setmainfont{Latin Modern Roman}
\setlength{\parindent}{0pt}\setlength{\parskip}{5pt}\pagestyle{empty}
\sloppy
\begin{document}
{\Large\bfseries Guarded native multiplication: unit pass, Root refused}\par
\textbf{Default-off candidate; full application unqualified. Original 15$\times$ open.}

Source bde7c1d149 adds pure guarded M31/p53 products via
\texttt{relation-native-fixed-mul}. The Root wrapper keeps its original
multiplication charge and generic fallback, including zero-modulus behavior.
Existing producer arithmetic stays unchanged. Strongest qualified control
f7d4e5ae90 (receipt 2c36d3f418) remains separate; later main unions gain no qualification.

\begin{tabular}{@{}ll@{}}\toprule
Actually executed & Recorded outcome\\\midrule
Producer feature off / on & 97 / 101 tests pass\\
Deterministic eligibility/residue checks, on & 3,145,728\\
Genuine Root CG256 / CG512 & Both physical-cap refused (SIGTERM)\\
Partial ELF objects, each / full objects required & 48 / 256 or 512\\
Conditional cold context & Prebuild gate false; no compiler spawned\\
Link preparation, two actual attempts & Both refuse before linking\\
New native / caller / separate entry calls & 0 / 0 / 0\\\bottomrule
\end{tabular}

\includegraphics[width=\linewidth]{resources.pdf}
{\footnotesize One monitor refusal sample per profile, no uncertainty interval
recorded; these are not runtime or replicated peak measurements. Build ids:
relation-native-fixed-root-build-20261209 and relation-native-fixed-root512-build-20261209.
Sources: both BUILD\_OUTCOME.json files and raw/build.resource.tsv.}

\textbf{Actual full-source attempts.} Root non-libtest opt0/LTOoff,
default features false; Root and producer native-fixed+p53, checker none;
dependenciesCG16. CPU0/jobs1, AS12GiB/physical14GiB/file1GiB/growth6GiB/
free-floor1GiB/900s. Both captured profiles match, source guards pass, and
partial outputs/metadata are hash-pinned. Neither context is linked.
Falling final memory after termination does not override the refusal.

\textbf{Focused remedies and failures retained.} Read-only own-file page advice
initially meets its frozen condition: 5,203,263,488 to 3,049,115,648 bytes.
After a fresh dependency copy, 3,719,348,224 bytes exceeds the frozen 3 GiB
initial threshold, closing the cold context. No threshold change or compiler
spawn follows. The read-only residency tool's real-file test passes; its broad
inventory hits the 128 MiB report cap (exit 153). The exact truncated report and
first 12 complete sorted prefix records remain, with no full-inventory claim.

\textbf{Flow and remaining gates.} Two unit contexts complete; two full Root
attempts fail; one conditional cold context is excluded by rule. Native matrices,
frozen Tree auditors, all 2,344 old file/mode comparisons, parent/caller tests,
1,296 actual calls, 7,776 semantic canaries and six separate entry attempts
remain planned and unexecuted for this option. Helpers are prospective.
All prior controls/source/keys/failures/proof/closed-degree/PQ/scalar gates remain.
Same six seed7 LAST-star systems, p2147483647/9007199254740881, n3/4/6;
zero new cloud compute or selection seeds. No comparative clocks while the
canonical condition is pending. No performance, intrinsic-degree, scalar,
optimized/default Root, historical-profile or global pass is inferred.

\textbf{Next discriminating work.} Audit repeated owned certification work
for an algorithmic successor under a new plan. Another unchanged build retry
or cap increase is not supported by this result. Original application speed
acceptance criteria remain unchanged.

{\footnotesize PR7567. Sources: PLAN, SUMMARY, PRODUCTION\_DELTA,
BASELINE\_STATIC/CALL\_PATH, both compiler/build/partial-custody records,
cold-build plan/advice and RESIDENCY\_REFUSAL. Complete raw evidence archive
and literal SHA256/size/mode index; source checks and original caches retained.
README gives extraction/readback and requirement statuses. Existing HAC14.3.4
reference, no novelty claim. Unsigned evidence. Conductor/checkpoint/S3 waived;
authorized Git storage. [pcc:unverified]}
\end{document}
"""
(s / "report.tex").write_text(tex)
subprocess.run(["xelatex", "-interaction=nonstopmode", "-halt-on-error", "report.tex"],
               cwd=s, stdout=subprocess.DEVNULL, check=True)
subprocess.run(["pdftoppm", "-png", "-singlefile", "-scale-to", "1500", "report.pdf", "report-preview"],
               cwd=s, stdout=subprocess.DEVNULL, check=True)
