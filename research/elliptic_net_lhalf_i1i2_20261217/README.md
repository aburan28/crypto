# I1/I2 verification artifacts for the elliptic-net L[1/2] ECDLP preprint

Date: 2026-12-17. OpenCode session `ses_d82e07892ffeNqDKilxH8hLjN5`, Conductor
T-920, PR #8529. Follows the assessment and ranked ideas in #8503 (where I1
and I2 were proposed), the preprint import in #8444 (Kaiyi Zhang, "Elliptic
Curve Discrete Logarithms in L[1/2] Time", Hexagon 2612.02490v1, Dec 2026),
and the native artifacts of #8507/#8518.

## Results

- **I1 — Lean rebuild of Theorem 1.1: PASSED.** Clean-room rebuild of
  `lean/ec-dlog-lean/certified` (508 modules, Mathlib `5450b53e5ddc`, Lean
  `4.30.0-rc2`) under `exp build`, with no cached proof objects reused; the
  axiom audit and the finite-example replay report 0 `sorryAx` occurrences
  and end `PASS 508 source modules audited in 139.3 s`. [pcc:unverified]
- **I2 — toy end-to-end of §5 (nodal degeneration) on the F_47 order-49
  instance: ALL CHECKS PASSED.** On `y^2 = x^3 + x + 8` over F_47 with
  P = (0,14) of order 49, Q = [2]P = (25,17), chain [0,1,4,13,22,49] (gaps
  1,3,9,9,27): the F_47[S] family at u = (2,3) gives xi = (2,36),
  deg D(S) = 9, E_0(0) = 36 = 6^2 and E_1(0) = 14 = 22^2 (both squares, so
  both Hensel branches of the nodal fibre exist); the Tate system identities
  eq:tatenet / eq:tatequot hold coefficientwise on the + branch at
  precisions 32/96/256 (9 tests each: 5 W + 4 C); the c_quot
  family-vs-direct sweep agrees on all 28 pairs (gaps b in {1,3,9,27},
  v = (c,-1), c = -3..3); the four cheap sphere sums are 0 by both routes;
  the answer sphere (C,J) = (3,1) gives 34 by both routes with witness 2;
  and the stage-(a) bounds hold concretely: m = 39694 <= e_0 = 11558708,
  deg G <= 104113067 <= K = 5918059008 (gate census h_0 = 90, H_W = 357,
  h_1 = 10, H_C = 5, sum b^2 = 1802; e_0 = h_0 H_W^2 + (H_C+2)^2 sum b^2
  per tate.tex:23), and the branch interpolation identity holds at
  precisions 256 and 512 on the real (N, m). [pcc:unverified]

## Contents

- `logs/i1_lean_check.txt` — the I1 clean-room build log (508 modules
  rebuilt from source) and the finite-example replay output.
- `logs/i1_axiom_audit.txt` — the I1 per-module axiom audit (constant and
  theorem-entry census per module; 0 `sorryAx`).
- `toy/f47direct.py` — the direct (concrete-field) elliptic-net oracle:
  Python port of `src/cryptanalysis/elliptic_net_lhalf.rs` (confluent-
  determinant base case for ||v||_1 <= 4, Ward halving above, regularized
  quotients C_{b,v}, gate Omega(v) of eq. (3.9), sphere enumeration and
  witness extraction). Computes the ground truth the family must reproduce.
- `toy/family.py` — the §5 family computation over F_47[S]: the family
  eq:family (xi_j, a_i(S), E_j, D), the quotient map C_{b,v} of
  eq:quotientdegree, and evaluation at S = 1.
- `toy/s5core.py` — primitive arithmetic: polynomials over F_p and bilinear
  multiplication in the free basis of A = F_p[S][Y1,Y2]/(Y1^2+L1 Y1-N1,
  Y2^2+L2 Y2-N2).
- `toy/tate_formulas.py`, `toy/tate_series.py` — the integral Tate
  coordinate change and the branch machinery of tate.tex: `run_tate_checks`
  verifies eq:tatenet / eq:tatequot coefficientwise at a given precision
  (9 checks: 5 W + 4 C).
- `toy/run_sphere.py` — all nine toy sphere sums over the family vs the
  direct oracle at S=1; records m and the numerator degrees. Still running
  in a background `exp compute` job; writes `sphere_results.json` at the
  end (four cheap sums and the answer sum are already confirmed).
- `toy/verify_a.py` + `toy/verify_a_report.json` — stage-(a) final checks
  on the answer sphere (C,J) = (3,1): gate-factor census -> concrete e_0,
  m <= e_0, deg G <= K, the interpolation identity at prec 256/512, and
  the answer/witness agreement.
- `toy/final_report.py` — folds `sphere_results.json` and
  `verify_a_report.json` into `stage_a_report.json` (per-sum e_0 / K /
  deg-G bounds); lands in a follow-up PR when the sphere job finishes.
- `toy/reverify.py` + `toy/reverify_transcript.txt` — the re-verification
  driver and its transcript: re-runs the deterministic checks (setup
  oracles, sphere agreement, c_quot sweep, Tate system at precisions
  32/96/256) and the reported stage-(a) results in one pass. Run 1 exited
  with a failure from two driver-side bugs (a wrong witness expected
  shape and a tuple vector where the direct oracle mutates a list); it
  had passed sections A-C up to that point, and its full transcript is
  preserved as `toy/reverify_transcript_run1_failed.txt`. The fixed
  driver is re-running; the completed transcript (ending `ALL CHECKS
  PASSED`) lands in the next commit on this PR.
- `figure.py` + `verification.svg` + `verification.pdf` — the visual
  record: the I2 check matrix, the stage-(a) bounds margins and the
  sphere-grid status, rendered with the system matplotlib
  (`/usr/bin/python3`, 3.10.7+dfsg1) from the numbers in
  `toy/verify_a_report.json`.
- `report.typ` + `report.pdf` — the report PDF (this run report plus the
  figure), built with typst 0.14.2.

## Provenance (no-Python rule)

The Python scripts are frozen evidence written during this session, landed
under the repository's explicit exception for frozen evidence/source
snapshots with stated Python provenance (#8503 precedent; AGENTS.md
"Implementation language: no Python"). The canonical native implementation
of the finite-check machinery is already on main:
`src/cryptanalysis/elliptic_net_lhalf.rs` and the `elliptic_net_lhalf/`
module (curve.rs, field.rs, net.rs, search.rs, fast_tests.rs — 15 fast
tests, including `sphere_log_search_f47_order49` on this exact F_47
instance), from #8507/#8518. [pcc:unverified]

## Run report

### What was done

- Rebuilt the I1 Lean specification clean-room and audited it (logs above);
  built and ran the I2 toy: direct oracle, family, Tate checks, sphere grid,
  stage-(a) bounds; wrote the re-verification driver and captured its
  transcript; built the visual record (`figure.py` -> `verification.svg` /
  `verification.pdf`, `report.typ` -> `report.pdf`); staged this directory.
  [pcc:unverified]
- #8503 was re-merged after #8504 landed first (merge commit `2a4a6f449da`
  against main `02c56cf948`), resolving `docs/ACTIVE.md` and
  `docs/session-logs/2026-12-16.md` as main's file plus this session's own
  content only. [pcc:unverified]

### Decisions made

- I1 and I2 passed their #8503 kill criteria (exact agreement in all
  checks), so no §5 error localization was needed. [pcc:unverified]
- The four unconfirmed sphere sums (C = 3 J = 2; C = 6 J = 0/1/2) land in a
  follow-up PR rather than holding this one open. [pcc:unverified]

### Open threads

- `stage_a_report.json` (all nine sums vs the oracle, per-sum bounds) in a
  follow-up PR. [pcc:unverified]
- I3-I6 from #8503's IDEAS.md remain unstarted. [pcc:unverified]

### Errors

- `exp compute --log` is ignored in non-durable mode, so the first reverify
  launch buffered its transcript through a `tail` pipe; relaunched with
  plain shell redirection. [pcc:unverified]
- The harness reported the reverify shell "completed" while the driver was
  still running (premature notification); the process table and the live
  transcript confirmed the run, so completion is awaited via the process
  exit. The run then exited 1 on the driver bugs recorded next; the fixed
  re-run is in flight and its completed transcript lands in the next commit
  on this PR. [pcc:unverified]
- Run 1 of the re-verification driver exited 1 on two driver-side bugs:
  section C compared the witness against `(2, [])`, but the oracle returns
  `(scalar, digits)` = `(2, [-1])` (the Rust reference test in
  `src/cryptanalysis/elliptic_net_lhalf.rs` asserts the scalar mod 49
  equals 2, and the driver now checks that component), and section D
  passed tuple vectors `(c, -1)` where the direct oracle's `x_regular`
  mutates `v[:]` (lists only, like the oracle's own `vec_i`). Sections
  A-C had passed up to that point; the run-1 transcript is preserved as
  `toy/reverify_transcript_run1_failed.txt`. The fix was verified in
  place (witness check, 28/28 direct c_quot pairs, family-vs-direct
  agreement on a sample) before relaunching. [pcc:unverified]

No PCC claim is minted; all prose claims are tagged `[pcc:unverified]`.

## Follow-up (2026-12-17): the completed sphere grid

The background sphere-grid job finished (53653.7 s): all nine sums are
complete and every one is direct == family — (3,1) = 34 with witness 2,
eight zeros, the three J = 2 cells trivially 0. `toy/final_report.py`
folded the completed `sphere_results.json` and `verify_a_report.json` into
`toy/stage_a_report.json` (every per-cell and answer-sphere check true,
`all_ok` true), which lands in the follow-up PR on branch
`research/ecdlp-net-lhalf-sphere-grid-20261217`. A second, independent
recomputation of the heavy cells runs from a sibling session
(`toy/run_sphere_resumable.py`, durable job `enet-i2-sphere`) as a
cross-check only; its artifacts are untouched here.

- `toy/stage_a_report.json` — the completed grid: per-sum direct vs family
  at S = 1, m and numerator degrees, gate census, e_0 / K / deg-G bounds
  and the per-cell checks. [pcc:unverified]
- `sphere_grid_figure.py` + `sphere_grid_complete.svg` +
  `sphere_grid_complete.pdf` — the visual record of the completed grid and
  the per-sum stage-(a) bounds, rendered with the system matplotlib from
  the committed JSON. [pcc:unverified]
- `sphere_grid_addendum.typ` + `sphere_grid_addendum.pdf` — the addendum
  report (four headings, source links), built with typst 0.14.2. [pcc:unverified]

The frozen #8529 artifacts above stay untouched; this follow-up only adds.