# Is the AP-chain relation-matrix deviation at m = 2 an artifact? Order, selection, duplicate-target, step and coverage controls (follow-up to #8148)

Status: complete. Decision: **reproduced adverse effect (open lead)** — "survives the controls" in the frozen vocabulary
of `PROTOCOL.md` (`REPORT.md`). The draft PR (isogeny-labs/crypto#8170) was opened as the task's first step (owner rule,
2026-11-16) and is the only PR for this work.

## Question
isogeny-labs/crypto#8148 (`research/prime_correlated_la_spectral_20261213`, merged `73e3f263d9`) reported, as a
replicated deviation **outside** its own frozen falsifier, that at `m = 2` the `ap_chain` target schedule gives
a lower rank over `F_r` than both nulls and a much smaller giant component of the signed relation graph, and
said "I do not have a mechanism". Is that deviation an artifact of the probe **order**, of **duplicate
targets**, of the **AP code path**, of the **step** `T`, or of the factor-base **coverage** — or does it
survive all five controls?

## Layout
- `PROTOCOL.md`, `SEEDS.json` — frozen before any statistic of this study was measured (commit `8a7353d641`);
  `PROTOCOL_ADDENDUM.md` — the post-freeze arms, statistics, proofs and readouts (§1–§9), none changing a frozen rule.
- `native/apctl/` — zero-dependency Rust crate: independent `F_p`/curve arithmetic, the schedules and the
  controls, the signed-graph statistics, exact rank over `F_r` by sparse elimination, the matched Pollard rho
  reference (plain and negation-map), the SVG figures and the panel driver.
- `results/{primary,confirm,density}/` — `results-summary.json` (every rule verdict and the decision word),
  per-matrix `results-summary.cells.jsonl`, the replay receipt and the figures;
  `results/addendum/posthoc.json` — the post-hoc mechanism diagnostics (labelled; decides nothing).
- `lean/SignedRelationGraph.lean` — switching invariance, iterated peeling to a fixpoint (the gap #8148
  recorded), the weight-2 cycle cases, row operations and the AP support bound, in left-null-space form; core
  Lean 4 only, toolchain pinned in `lean/lean-toolchain`, receipt under `lean/receipt/`.
- `REPORT.md` — the result, with the decision word.

## Standing
Public synthetic toy instances only (14-22 bit prime-order curves, `j != 0, 1728`). Every number in this
directory is an unverified assertion tagged `[pcc:unverified]` until CI signs a verdict. No `PCC-*` id is
minted: this study builds no coordinate-input evaluator (AGENTS.md "Coordinate-Input Gate"). No sub-rho,
ECDLP-breakthrough, speed-up or NIST-size claim is made or implied; the study has no solver, so the cold
end-to-end cost is **unknown**, never zero.
