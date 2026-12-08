# X7 — CF-LIN shape calibration: A1's ≈1.0b prediction is killed; the canonical modular gadget sets the floor

Date: 2026-12-04. Campaign NEXT.md item 7, from delphi a1 (CF-LIN
calibration) and a2 (SR link). Same branch/worktree.

## Scope decision

- **SR link encoding** (a2-mythos-w2, reduce-before-multiply S3 link,
  predicted 1.25–1.5b): structurally the same reduce-early nested-grid
  family as X3-exp2's `thue-skel` (measured 1.225b lower slope). Folded
  into X3 rather than rebuilt.
- **CF-LIN** (a1-m51med-w3): a constant-folded polynomial with S4's
  monomial shape — 125 monomials of per-variable degree ≤ 4 in three
  small-x words — with **no b×b product of unknowns and no ×c gate with a
  free b-bit operand**; predicted width ≈ b + O(1) (the adder grid),
  calibration kill: slope > 1.5. Built here as `cf-lin-shape` with
  generic deterministic coefficients — a shape-calibration object,
  **not S4** (the campaign's own review correction forbids presenting a
  non-S4 circuit as S4 evidence).

## Measurements (`cf_lin_rows.json`, schoolbook, 2 restarts)

| b | vertices | lower bound | min-fill | lazy | ρ_lower |
|---|----------|-------------|----------|------|---------|
| 8  | 46,697  | 29 | 80  | 159 | 3.6 |
| 12 | 69,268  | 41 | —   | 271 | 3.4 |

Validation passed (exhaustive over the small-x cube at b = 8: 3,064
evaluations; 3,000 random at b = 12).

## Verdict

- **A1's calibration prediction is killed**: the fitted lower-bound slope
  is ≈ 3.0/bit (kill threshold 1.5). A product-free constant-folded
  network does not floor at ~b in this harness.
- **What it shows instead** corroborates X8: each modular multiplication
  by a small-x word or a constant is the encoder's full canonical gadget
  (schoolbook rows + free quotient witness + θ·q + equality + canonical
  checks), ≈ 1.1b lower-bound slope per live gadget (X8's cm-rand). The
  125-monomial CF-LIN shape stacks hundreds of them along the
  accumulation chain, so the floor lands at ~3.5b — well above the adder
  grid's ~b.
- Consequence for reading the campaign's table: the ~2b cluster of the
  chained family is "two live canonical residues" (X5's mechanism), and
  the 1.94b of the x-only family is the same gadget count in a different
  layout — consistent with X2's finding that the finding-model cost is
  governed by enumeration (0.458b amortized), not by these dense widths.
  A1's "gate-choice artifact" reading is directionally right, but its
  CF-LIN model of the gates (narrow lookups) does not describe this
  encoder.

## Reproduction

    ./target/release/tensor-treewidth --bits 8,12 --relations cf-lin-shape \
      --multipliers schoolbook --restarts 2 --minfill-max-bits 8 \
      --out research/cf_lin_20261204/cf_lin_rows.json
