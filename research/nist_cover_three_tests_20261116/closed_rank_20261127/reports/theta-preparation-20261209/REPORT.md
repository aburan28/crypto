---
title: "P-192 theta-target preparation"
date: "9 December 2026"
geometry: "margin=0.7in"
fontsize: 10pt
---

The proposed theta-target verifier has been reconstructed and committed at
`b9fd68224244dc88f1cfeca4b6c2268cfce65a49`, tracked by
[PR #7490](https://github.com/isogeny-labs/crypto/pull/7490).
**The research test has not run.** The checkpoint upload required by
`AGENTS.md` is unavailable in the restored environment. The recorded
original-factor-base result remains closed rank six from merged
[PR #5265](https://github.com/isogeny-labs/crypto/pull/5265).
[pcc:unverified]

![Solid arrows describe preparation; dashed arrows are pending research. No new quantitative result is available, so this report uses a workflow diagram.](flow.pdf)

The proposed test
-----------------

On the retained genus-three plane quartic, let $H$ be the canonical
hyperplane class, $2\theta=H$, and $h$ the original signed image word for
$H$. Write $\kappa=f_*H$. A rational theta class would give the necessary
six-image target $T=3\kappa/2$ and weighted elliptic relation
$2W-3h=0$. The proposal concerns rational theta classes, including
non-effective ones; it does not assume a rational effective bitangent.
This is the literature-backed proposal in [THETA_SIX_PROTOCOL.md](../../THETA_SIX_PROTOCOL.md),
not a new formal proof or a constructed theta divisor. [pcc:unverified]

The new C++ source reuses the recorded actual-map and ramification replay
prefix, the unchanged shifted-triple engine, and two distinct elliptic
arithmetic implementations. It is designed to compare the target with both
signs of eight completed targets and reuse existing receipts on overlap.
Nonempty reuse requires a formal-reference witness to preserve the span
under the affine change of row coefficients. Otherwise the proposed worker
will test the original signed alphabet and form weighted old-only rows.
Its controls and arithmetic checks have not yet been executed.

Execution and evidence boundary
-------------------------------

The local checkpoint document was reconstructed after the gate first
reported it missing. A subsequent upload attempt reported no AWS profile
`ecc-challenges-new`, no `CHECKPOINT_UPLOAD_TOKEN`, and no documented token
file. No experiment worker was launched. Existing completed experiments
were not rerun. [pcc:unverified]

A separate compile-only software check is specified by the protocol's
`syntax-only` mode. It uses `-fsyntax-only`; it does not link or execute
an arithmetic binary. The strict C++17 syntax check exited 0; the
[task-card receipt](../../cards/CARD-p192-theta-syntax-20261209-1.receipt.json)
and [assessment](../../cards/CARD-p192-theta-syntax-20261209-1.assessment.yaml)
record the check. The assessment marks a launcher deviation: the task-card
CLI started in `/workspace` through a parent-created tools alias, while
the card command itself ran at the physical repository root. The compiler
outcome cannot establish any cover, control or rank result. It is not an
execution-conformity sign-off.
Resource limits remain one CPU, 1 GiB address space, compiler at most
300 seconds, each eventual native research worker at most 600 seconds,
and the existing dense/source/row caps. Conductor remains excluded by the
user's instruction. No scalar recovery is part of this step.

To proceed with the research run, restore the documented checkpoint upload
capability and pass `scripts/checkpoint.sh gate`; then freeze a new task
card and execute the protocol once. A positive image candidate must still
be realized as actual theta/divisor/RR/KM data and pass separate elliptic
and elimination replay before it can establish additional rank.

Sources and standing
--------------------

Primary-source review carried forward from the earlier session:
Poonen--Rains, *Self cup products and the theta characteristic torsor*,
[Proposition 3.6(a), Remark 3.10](https://math.mit.edu/~poonen/papers/selfcup.pdf);
Ottaviani, [sections 1.1 and 4.2](https://doi.org/10.1007/s11565-024-00528-2);
Bruin--Lewis, [section 2](https://www.math.auckland.ac.nz/~sgal018/ANTS/papers/Bruin-Lewis.pdf).
No novelty claim. Sources checked (KB): MCP absent and repository wrapper
executable absent; fallback is the recorded study on main `9a94938e` and
its frozen protocols. No Lean toolchain is installed in the restored
runtime, and no Lean theorem has been checked here. The required structural
formalization remains open; a group identity alone would not certify the
algebraic-geometric construction. [pcc:unverified]

Historical `REPORT.md`, `REPORT.pdf`, `ranks.svg`, `ranks.pdf` and all
46 attempt reports are unchanged: preparation supplies no new rank or
coverage value to plot. The source PR contains source and execution planning,
not a completed mathematical result. A fresh worker output, if obtained,
requires its own source-linked report and independent interpretation.
