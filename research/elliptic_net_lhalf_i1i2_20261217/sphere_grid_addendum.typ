#set page(paper: "a4", margin: (x: 1.9cm, y: 2.0cm), numbering: "1 / 1")
#set text(font: ("DejaVu Sans",), size: 9.4pt)
#set par(justify: true)
#show heading.where(level: 1): it => block(above: 1.1em, below: 0.6em, text(size: 13pt, weight: "bold", it.body))
#show heading.where(level: 2): it => block(above: 0.9em, below: 0.45em, text(size: 10.6pt, weight: "bold", it.body))
#show raw: set text(font: ("DejaVu Sans Mono",), size: 8.2pt)

#align(center)[
  #text(size: 15pt, weight: "bold")[Follow-up: the completed sphere grid and per-sum stage-(a) bounds]
  #v(0.25em)
  #text(size: 9.4pt)[Study `elliptic_net_lhalf_i1i2_20261217` · verified 2026-12-17 · follow-up to PR #8529]
  #v(0.1em)
  #text(size: 9.4pt)[branch `research/ecdlp-net-lhalf-sphere-grid-20261217` · OpenCode session `ses_d82e07892ffeNqDKilxH8hLjN5`]
  #v(0.1em)
  #text(size: 8.6pt, style: "italic")[Verification study only: no new algorithm, no measurement of an attack, no leaderboard row, no benchmark record. Everything below is `[pcc:unverified]` — one host, one session, no independent replay.]
]

#v(0.4em)

= Results

*The nine-sum sphere grid is complete: all nine sums confirm family = direct.*
The background `exp compute` job that PR #8529 left running finished at
12:11 local on 2026-12-17 after 53653.7 s. On `y^2 = x^3 + x + 8` over F_47
with P = (0,14) of order 49, every cell (C,J) of the 3x3 grid gives the
same value by the F_47[S] family at S = 1 and by the direct oracle: the
eight non-answer sums are 0 and the answer sphere (C,J) = (3,1) gives 34
with witness 2 (scalar 2, digits [-1]). The J = 2 cells are trivially 0 (no
x with x^2 = 2 mod 3). Cumulative per-sum times from the job transcript:
(0,0) 20 s, (0,1) 253 s, (3,0) 1678 s, (3,1) 6059 s, (6,0) 21427 s,
(6,1) 53654 s. [pcc:unverified]

*Stage-(a) bounds hold per sum, and the report is all-ok.* `toy/final_report.py`
folded the completed `sphere_results.json` and `verify_a_report.json` into
`toy/stage_a_report.json`: every cell passes `direct_matches`,
`oracle_agrees`, `m_le_e0` and `deg_G_le_K`, and the answer-sphere checks
(`at_one_matches`, `interp_256`, `interp_512`) all pass; `all_ok` is true.
Per-sum stage-(a) quantities (m, e_0, deg G upper bound, K):
(0,0) m = 3260, e_0 = 247914, deg G <= 2235196, K = 126932480;
(0,1) m = 10165, e_0 = 1895072, deg G <= 17068288, K = 970277376;
(3,0) m = 23997, e_0 = 3713256, deg G <= 33472305, K = 1901187584;
(3,1) m = 39694, e_0 = 11558708, deg G <= 104113067, K = 5918059008;
(6,0) m = 85462, e_0 = 11278026, deg G <= 101673350, K = 5774349824;
(6,1) m = 115970, e_0 = 29421200, deg G <= 265016639, K = 15063654912.
The heaviest cell, (6,1), carries deg N = [1269569, 1269567, 1269567,
1269565] and ran ~14.9 h; the answer sphere (3,1) reproduces the stage-(a)
figures reported in #8529 exactly. [pcc:unverified]

#v(0.3em)
#align(center)[#image("sphere_grid_complete.svg", width: 100%)]
#v(0.3em)

= Contents

- `toy/stage_a_report.json` — the completed grid: per-sum direct vs family
  at S = 1, m and numerator degrees, sphere points, gate census, e_0 / K /
  deg-G bounds and the per-cell checks, plus the answer-sphere checks.
- `sphere_grid_figure.py`, `sphere_grid_complete.svg`,
  `sphere_grid_complete.pdf` — the visual record above and its source,
  rendered with the system matplotlib (`/usr/bin/python3`, 3.10.7+dfsg1)
  from the committed numbers of `toy/stage_a_report.json`.
- `sphere_grid_addendum.typ`, `sphere_grid_addendum.pdf` — this report,
  built with typst 0.14.2.
- The frozen #8529 artifacts (`report.typ`, `report.pdf`, `figure.py`,
  `verification.svg`, `verification.pdf`, `toy/run_sphere.py`,
  `toy/final_report.py`) are untouched; this addendum only adds.

= Provenance (no-Python rule)

The Python scripts are frozen evidence from the original session, already
on main under the repository's exception for frozen evidence/source
snapshots with stated Python provenance (#8503 precedent; AGENTS.md
"Implementation language: no Python"). This follow-up commits only the
result JSON, the addendum figure source and this report; the canonical
native implementation remains `src/cryptanalysis/elliptic_net_lhalf.rs`
and the `elliptic_net_lhalf/` module (15 fast tests) from #8507/#8518.
A second, independent recomputation of the heavy cells ((6,1), (6,2)) was
left running from a sibling session as a cross-check
(`toy/run_sphere_resumable.py`, durable job `enet-i2-sphere`); it writes
its own annotated `sphere_results.json` in this directory and is not the
source of the committed numbers. [pcc:unverified]

= Run report

== What was done

- Awaited the completion of the sphere-grid job (all nine sums, every one
  family == direct), snapshotted `sphere_results.json` (sha256
  `11096756…f7687`) before the sibling session's resumable recomputation
  could touch it, ran `toy/final_report.py` to produce
  `toy/stage_a_report.json` (all checks true, `all_ok` true), and built
  the follow-up visual record and this addendum. [pcc:unverified]
- Recorded the tuning status of the sphere algorithm (pmul fast path plus
  memoized Dpow / c_quot / omega / vsdiv_scalar: (0,0) 20 s -> 16.8 s,
  (0,1) 253 s -> 192.6 s, ~1.4x, exact match on direct / family / m /
  deg N; reprofile shows numpy convolution on long polynomials now
  dominates) in the session log; no tuning code lands here. [pcc:unverified]

== Decisions made

- The original job's output is the authoritative artifact; the resumable
  job is kept running only as an independent cross-check and its directory
  artifacts (`run_sphere_resumable.py`, `sphere_checkpoint.json`,
  `logs/sphere_resumable.log`) are left untouched. [pcc:unverified]
- The #8529 visual record stays frozen; the completed grid gets its own
  figure and addendum rather than editing the frozen report. [pcc:unverified]

== Open threads

- Sphere-algorithm CPU tuning: whether to continue past the verified ~1.4x
  (next lever: faster long-polynomial multiplication) is an owner
  decision; the job is finished, so tuning is forward-looking.
  [pcc:unverified]
- I3–I6 from #8503's IDEAS.md remain unstarted. [pcc:unverified]

== Errors

- None in this follow-up. (The run-1 reverify failure and the
  `exp compute --log` buffering issue are recorded in the #8529 report and
  are not repeated here.) [pcc:unverified]

No PCC claim is minted; all prose claims are tagged `[pcc:unverified]`.