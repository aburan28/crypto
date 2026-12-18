# mechanism of the AP-chain relation-matrix effect at m=2 — difference-set, walk-coefficient and row-linkage hypotheses (follow-up to #8170)

Status: complete. Decision: **mechanism identified — step-orbit linkage** (relations of consecutive AP targets are
implied by one another through weight-2 relations of the small multiples `[k]T` of the step over the factor base, at
every small lag); H1 (difference set) excluded, H2 (walk coefficients) excluded as the mechanism of the factor-base
effect, H3 (row linkage) excluded (`REPORT.md`, every number `[pcc:unverified]`). The draft PR isogeny-labs/crypto#8538
was opened as the task's first step (owner rule, 2026-11-16) and is the only PR for this work.

## Question
Is the replicated giant-component and rank effect of arithmetic-progression targets explained by the step lying in
the factor-base difference set, by the affine walk-coefficient columns, or by row linkage between consecutive targets?

## Layout
- `PROTOCOL.md`, `SEEDS.json` — frozen before any statistic of this study was measured (commit `8063849352`), with
  dated pre-measurement corrections (commits `346562e759`, `6517b4e5f4`) that change no rule, seed or instance.
- `native/ap-mechanism/` — zero-dependency Rust crate (arithmetic, PRNG, JSON, statistics and signed-graph code
  vendored from #8170's `apctl` with credit; the difference set, the seven arms, the carrier matrix, the linkage and
  overlap statistics, the panel driver and the SVG figures); 46 tests including the planted linkage control and the
  A/A fixture against #8170's committed per-cell receipts.
- `results/{primary,confirm}/` — `results-summary.json` (every rule verdict and the decision word), replay receipts,
  figures, `.artifacts.json` pointers to the per-cell receipts in the `isogeny-labs/artifacts` store
  (study `20261217-prime-correlated-la-ap-mechanism`); `results/instances.json` — the exact instance constants.
- `lean/ApMechanism.lean` — the 4-term derived relation, same-sign sharing needs the difference set, rank preservation
  under derived rows, the affine carrier, and the point identity behind "a valid carrier adds at most one rank"; core
  Lean 4 only (`leanprover/lean4:v4.35.0`), receipt under `lean/receipt/` (PASS, 38 theorems, 0 `sorry`).
- `REPORT.md` — the result, with the decision word and the list of what is still open.

## Standing
Public synthetic toy instances only (14–22 bit prime-order curves, `j != 0, 1728`). Every number in this directory is
an unverified assertion tagged `[pcc:unverified]` until a signed verdict exists. No `PCC-*` id is minted: this study
builds no coordinate-input evaluator. No sub-rho, ECDLP-breakthrough or NIST-size claim is made or implied.
