#set page(paper: "a4", margin: (x: 1.9cm, y: 2.0cm), numbering: "1 / 1")
#set text(font: ("DejaVu Sans",), size: 9.4pt)
#set par(justify: true)
#show heading.where(level: 1): it => block(above: 1.1em, below: 0.6em, text(size: 13pt, weight: "bold", it.body))
#show heading.where(level: 2): it => block(above: 0.9em, below: 0.45em, text(size: 10.6pt, weight: "bold", it.body))
#show raw: set text(font: ("DejaVu Sans Mono",), size: 8.2pt)

#align(center)[
  #text(size: 15pt, weight: "bold")[I1/I2 verification of the elliptic-net L[1/2] ECDLP preprint]
  #v(0.25em)
  #text(size: 9.4pt)[Study `elliptic_net_lhalf_i1i2_20261217` · verified 2026-12-17 · PR #8529]
  #v(0.1em)
  #text(size: 9.4pt)[`crypto` @ `02c56cf948` · OpenCode session `ses_d82e07892ffeNqDKilxH8hLjN5` · Conductor T-920]
  #v(0.1em)
  #text(size: 8.6pt, style: "italic")[Verification study only: no new algorithm, no measurement of an attack, no leaderboard row, no benchmark record. Everything below is `[pcc:unverified]` — one host, one session, no independent replay.]
]

#v(0.4em)

= Results

*I1 — Lean rebuild of Theorem 1.1: PASSED.* Clean-room rebuild of
`lean/ec-dlog-lean/certified` (508 modules, Mathlib `5450b53e5ddc`, Lean
`4.30.0-rc2`) under `exp build`, with no cached proof objects reused; the
axiom audit and the finite-example replay report 0 `sorryAx` occurrences and
end `PASS 508 source modules audited in 139.3 s`. Logs: `logs/i1_lean_check.txt`,
`logs/i1_axiom_audit.txt`. [pcc:unverified]

*I2 — toy end-to-end of section 5 (nodal degeneration) on the F_47 order-49
instance: ALL CHECKS PASSED.* On `y^2 = x^3 + x + 8` over F_47 with
P = (0,14) of order 49, Q = [2]P = (25,17), chain [0,1,4,13,22,49] (gaps
1,3,9,9,27): the F_47[S] family at u = (2,3) gives xi = (2,36), deg D(S) = 9,
E_0(0) = 36 = 6^2 and E_1(0) = 14 = 22^2 (both squares, so both Hensel
branches of the nodal fibre exist); the Tate system identities eq:tatenet /
eq:tatequot hold coefficientwise on the + branch at precisions 32/96/256
(9 tests each); the c_quot family-vs-direct sweep agrees on all 28 pairs;
the four cheap sphere sums are 0 by both routes; the answer sphere (C,J) =
(3,1) gives 34 by both routes with witness 2; and the stage-(a) bounds hold
concretely: m = 39694 <= e_0 = 11558708, deg G <= 104113067 <=
K = 5918059008 (e_0 = h_0 H_W^2 + (H_C+2)^2 sum b^2 per tate.tex:23, with
gate census h_0 = 90, H_W = 357, h_1 = 10, H_C = 5, sum b^2 = 1802), and
the branch interpolation identity holds at precisions 256 and 512 on the
real (N, m). [pcc:unverified]

#v(0.3em)
#align(center)[#image("verification.svg", width: 100%)]
#v(0.3em)

= Contents

- `logs/` — the I1 Lean build log and axiom audit (0 `sorryAx`).
- `toy/` — the eight Python scripts of the F_47 toy (direct oracle, family,
  section-5 core, Tate formulas and series, sphere grid, stage-(a) checks,
  final report), `verify_a_report.json`, and `reverify.py` with its
  committed transcript `reverify_transcript.txt` (the re-verification driver
  re-runs the deterministic checks and the reported stage-(a) results in one
  pass).
- `figure.py`, `verification.svg`, `verification.pdf` — the visual record
  above and its source.
- `report.typ`, `report.pdf` — this report.

= Provenance (no-Python rule)

The Python scripts are frozen evidence written during this session, landed
under the repository's exception for frozen evidence/source snapshots with
stated Python provenance (#8503 precedent; AGENTS.md "Implementation
language: no Python"). The canonical native implementation of the
finite-check machinery is already on main: `src/cryptanalysis/elliptic_net_lhalf.rs`
and the `elliptic_net_lhalf/` module (15 fast tests, including
`sphere_log_search_f47_order49` on this exact F_47 instance), from
#8507/#8518; this study references those artifacts rather than duplicating
them. The figure is rendered by `figure.py` with the system matplotlib
(`/usr/bin/python3`, 3.10.7+dfsg1) from the numbers committed in
`toy/verify_a_report.json`; the report PDF is built from this file with
typst 0.14.2. [pcc:unverified]

= Run report

== What was done

- Rebuilt the I1 Lean specification clean-room and audited it; built and ran
  the I2 toy (direct oracle, family, Tate checks, sphere grid, stage-(a)
  bounds); wrote the re-verification driver and captured its transcript;
  staged this directory with its README run report, session-log entry and
  visual record. [pcc:unverified]
- #8503 (assessment and ranked ideas) was re-merged after #8504 landed
  first (merge commit `2a4a6f449da` against main `02c56cf948`), landing on
  main 2026-12-17T07:50:14Z. [pcc:unverified]

== Decisions made

- I1 and I2 passed their #8503 kill criteria (exact agreement in all
  checks), so no error localization in section 5 was needed; Theorems 1.1
  and 1.2 of the preprint move from unverified to verified at the
  toy/specification level. [pcc:unverified]
- The remaining four unconfirmed sphere sums (C = 3 J = 2; C = 6 J = 0/1/2)
  finish in a background `exp compute` job; `stage_a_report.json` lands in
  a follow-up PR rather than holding this one open. [pcc:unverified]

== Open threads

- `stage_a_report.json` (all nine sphere sums vs the oracle, per-sum bounds)
  in a follow-up PR when the sphere grid job finishes. [pcc:unverified]
- I3–I6 from #8503's IDEAS.md (Appendix A stress, epsilon-extrapolation,
  Lemma 6.1 tightening, sibling-preprint credibility probe) remain
  unstarted. [pcc:unverified]

== Errors

- `exp compute --log` is ignored in non-durable mode, so the first
  reverify launch buffered its transcript through a `tail` pipe; relaunched
  with plain shell redirection to the transcript file, which is what lands
  here. [pcc:unverified]
- The #8503 re-merge initially staged a stale workflow blob from a
  concurrent checkout; diagnosed with `git merge-tree` and fixed by aborting
  and re-merging (session log 2026-12-17). [pcc:unverified]
