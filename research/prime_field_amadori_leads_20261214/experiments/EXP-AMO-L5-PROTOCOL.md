# EXP-AMO-L5 — Deterministic affine-interval factor-base coverage audit

## Lead record

- **Lead:** L5, deterministic affine-interval factor-base sumset coverage
  audit for ePrint 2026/3020 and Saroha ePrint 2026/3145.
- **Family:** adjacent 2026 ePrint / source audit.
- **Status:** `frozen_design_unrun`; no experiment, implementation or
  measurement in this PR. Source-extraction gate remains open. All locally
  added statements are `[pcc:unverified]`.
- **Shared contract:** [EXPERIMENTS.md](../EXPERIMENTS.md) §0; seeds in
  [SEED_MANIFEST.json](../SEED_MANIFEST.json); machine card in
  [EXPERIMENTS.json](../EXPERIMENTS.json).

## Objective and scope

Isolate and test the combinatorial coverage ingredient of Liu–Zhang–Ren,
*Deterministic Subexponential-time Algorithm for the Discrete Logarithm
Problem* (ePrint 2026/3020, audited copy SHA-256
`a3dce4f9939394d74dc1b273408d09c3e47586bb0a80fb0264a0d5a990fc1023`):
the deterministic affine-interval factor-base family whose sumset covers the
group. This does **not** depend on the OpenAI Appendix D contraction
theorem, any BTN contraction, or the Stage-II fixed-shift filter. It also
checks the parameter correction of Saroha (ePrint 2026/3145) independently.

An external workspace audit already reproduced `stage1_exact.py` checks at
small groups (orders 52–83): `91 PASS, 0 FAIL` for the Stage-I moment
identities and `76 PASS, 0 FAIL` for the toy Stage-II run in
`workspace:docs/notes/eprint-2026-3020-audit/README.md` and its committed
outputs. Those workspace results are quoted context `[pcc:unverified]`, not
results of this experiment. This protocol tests the exact coverage
statement at larger toy prime groups and the charged construction/interval
size, without a contraction backend.

## Source extraction gate (must pass before any call)

1. Read in full `workspace:docs/notes/eprint-2026-3020-audit/README.md`,
   `stage1_exact.py`, `check_constants.py` and their committed outputs;
   verify the audit copy hash above. Read the full 2026/3145 text if
   accessible; if the PDF is still blocked, record the exact access failure
   as a source gap rather than inferring formulas from an abstract.
2. Extract, with page/line citations, the exact Stage-I definitions:
   - block seed `(α,β)` and affine-interval membership
     `(α·x+β) mod p < T` (including the parity/lift split for elliptic-curve
     points);
   - block count `n`, interval threshold `T`, arity `m = ceil((log b)^{1/4})`,
     small-regime conditions (`n^m > 16 g_ord`, `g_ord/n <= 64/63`, etc.),
     moment potential `Φ`, the `64/57` condition, `δ>7/8`, and the exact
     sumset statement `D+D=G` or its stated equivalent;
   - the block-construction / conditional-expectation algorithm and every
     deterministic seed scanning rule;
   - Saroha's corrected parameter ranges/inequality and the first admissible
     bit size under the published contraction parameters.
3. Freeze the extracted formulas, exact `b`, `m`, `n`, `T`, `p`, group
   orders, block seed-scan bounds, hashes and source file pins in
   `experiments/EXP-AMO-L5-PARAMS.json`; commit it before running. Do not
   implement from the abstract or from this protocol alone.

## Frozen fixtures (after gate)

The exact curves/generators for the coverage panel are:

| ID | registry slug | `p` | `a` | `b` | group order/`r` | `G=(x,y)` | bit length of `r` |
|:--|:--|--:|--:|--:|--:|:--|--:|
| `C12` | `icv1-fp12-t19-d4a315df` | 3907 | 1 | 3 | 3889 | `(6,15)` | 12 |
| `C16` | `icv1-fp16-t351-d433f24e` | 65353 | 1 | 16 | 65003 | `(1,15165)` | 16 |
| `C20` | `icv1-fp20-t157-e39da206` | 550813 | 310059 | 228047 | 550657 | `(470175,462863)` | 20 |

All are prime-order, cofactor-one public curves. Verify `r` primality, curve
equation and `G` order before use. Also replay each rung as the abstract
cyclic group `Z_r` with the extracted additive affine-interval membership
law, so a curve-model mistake cannot be mistaken for a construction defect.

The parameter manifest must freeze for each rung: the paper's canonical
`(b,m,n,T)` choice, a power-of-two/grid choice if the paper's rounding is
ambiguous, the block seed scan range, and the Saroha-corrected comparison
row. No parameter may be changed after coverage counts are observed.

## Procedure

1. **Deterministic block construction.** Port the audited Stage-I seed
   construction and conditional-expectation bit-by-bit choice to Rust.
   For each fixture and the frozen parameter set, construct the prescribed
   `m` block families from the fixed deterministic seed scan (use
   `SEED_MANIFEST.json` only for the randomized null arm; the paper's
   construction is deterministic and its scan order is frozen in the
   parameter manifest). Record every block seed `(α_i,β_i)`, block size
   `|F_i|`, duplicate memberships, membership-scan operations, rejected
   prefix/candidate counts, moment `Φ` at every step and its final value,
   and whether `Φ<64/57`, `δ>7/8` hold.
2. **Exact sumset coverage.** For each group and parameter row compute the
   exact set `D` (and the prescribed `2m`-fold sumset / `D+D` object named in
   the extracted definition) over the full group:
   - build exact integer multiplicity/indicator arrays over `Z_r` (or curve
     points represented by an evaluator log table; verify every log by
     affine addition);
   - compute cyclic convolution/sumset by exact integer arithmetic (NTT/CRT
     with checked integer bounds, or exact bitset/rotation where smaller);
     no floating-point acceptance and no probabilistic Monte Carlo coverage;
   - record distinct elements covered, missing elements, coverage fraction
     `|S|/r`, minimum/maximum/mean representation multiplicity, total
     multiplicity checksum and hash of the full count vector.
3. **Null / size-matched controls.** Using the `coverage-null` stream with
   30 logical indices `0..29` (or the frozen seed panel; see manifest),
   construct equal-size random affine-interval block families and equal-size
   random point subsets, compute the same exact coverage counts; report the
   null median/range. Include the workspace audit toy group order 52–83 as a
   small sanity replay against its committed output. A control must not use
   the deterministic construction's final seed.
4. **Saroha parameter check.** From the extracted 2026/3145 formulas (or a
   source-gated closed-form substitution if the paper is inaccessible),
   compute the required interval/block parameters at `C12,C16,C20` and at
   representative `b=128,256` key sizes, and the first bit size where the
   published algorithm is not cheaper than exhaustive search. Keep exact
   integer/rational arithmetic and the citation to each inequality. Compare
   against the claimed `2^{O(b/(log b)^{1/4})}` regime without asserting a
   theorem beyond the source.
5. **Charged construction ledger.** Record field/group operation counts for
   block membership construction, conditional-expectation updates, interval
   certificate construction, exact coverage verification/audit, null
   blocks, and any memory used. Compare coverage yield per charged work to
   equal-size random sets. Do not run any Boolean tensor contraction or
   claim a Stage-II solve.

## Frozen prediction and decision rules

- **Prediction:** the extracted coverage relation holds in its stated finite
  toy regime (matching the workspace audit's small checks and giving exact
  full coverage only at the sizes/parameters the construction predicts),
  but at practical 12–20-bit groups the interval/base size and
  construction/certificate work needed for full coverage exceed the bound
  compatible with the paper's admitted contraction parameter; Saroha's
  corrected range keeps the first admissible size beyond deployed curves.
  No charged coverage/construction advantage appears below 32 bits, and
  representation counts show no exploitable excess over equal-size random
  sets.
- **Source gap (not a negative):** full 2026/3145 text or an exact Stage-I
  definition cannot be obtained; stop before implementing or substitute no
  invented formula. Quote the audit copy's exact equation if used and mark
  the unresolved source dependency.
- **Negative/obstructed:** controls pass, exact coverage is complete on all
  three rungs, and the charged construction/interval size exceeds the
  declared `O(b)`/rho budget at all three rungs; or a constant-size interval
  base fails to cover the stated group in the tested regime. Record as a
  practical-obstruction finding, not a disproof of the conditional theorem.
- **Positive gate:** a non-galactic exact coverage certificate with full
  charged construction/verification and independent replay that lowers cost below the
  declared budget, plus a fresh held-out bit size; a constant-factor gain
  only is a component finding, not an exponent claim.
- **Kill/stop:** a control mismatch or an exact-coverage implementation error
  invalidates the run; preserve raw failures and diagnose before any retry
  under a new protocol amendment. Never report a floating-point or sampled
  coverage estimate as exact.

## Implementation target and checks

Rust-first: a small Rust crate/binary under this study (or root-crate
example) with arbitrary-width integer arithmetic from the existing workspace
(checked NTT/CRT convolution, exact checksums), explicit fixture/curve
arithmetic, deterministic conditional-expectation block builder, and
`#[cfg(test)]` tests that reproduce the audited committed Stage-I toy
outputs before touching `C12/C16/C20`. Do not add a new Python entry point
or commit raw large count vectors (>64 KiB moves to the artifact store).
Commit source/protocol/manifest/parameter hashes before dispatch; no
benchmark/leaderboard/PCC update is authorized here.

## Source notes and claim limits

Sources: `workspace:docs/notes/eprint-2026-3020-audit/` (audited 2026-11-27,
PR #194), ePrint 2026/3020 record (CC BY, revised 2026-12-03), ePrint
2026/3145 abstract (full text access gap recorded in REPORT/PRIOR_ART).
This experiment audits the coverage/parameter ingredient only; it does not
audit Appendix D/Theorem 4.3 or claim the conditional theorem false outside
the parameter analysis. All predictions, thresholds and audit status are
`[pcc:unverified]`.
