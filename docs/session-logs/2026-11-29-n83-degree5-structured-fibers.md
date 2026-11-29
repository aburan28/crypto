# Session log: structured n83 degree-five fibers

## Goal

Reopen the degree-five n=83 norm-label route that merged PR #4759 screened only
under an independent-uniform label model. Implement and measure the actual
two-parameter map before accepting a rejection. [pcc:unverified]

## Work completed

- Restored a sparse, blob-filtered checkout because the managed environment
  started without the repository. An interrupted full clone was moved intact
  to `/workspace/scratch/crypto-incomplete-20261129T1701Z`.
- Confirmed PR #4759 is merged and created follow-up branch
  `codex/n83-degree5-structured-fibers-20261129` from current `origin/main`.
- Added the lane to `docs/ACTIVE.md`, committed it alone, pushed it, and opened
  tracking PR #5623. That PR merged before the implementation commits; the
  completed work merged in result PR #5672. Evidence compaction is in draft
  PR #5677.
- Read the transfer and report-evidence workflows. They require a typed map,
  subgroup and exceptional-case certificates, separate model/measurement
  evidence, complete costs and an explicit open boundary.
- Checked the owner-private cryptography research ledger; no exact structured
  n83 degree-five fiber record was present.
- Re-read the degree-four exact gate, the higher-degree random-label screen,
  the projector/norm implementation and primary literature listed in the
  frozen protocol.
- Froze `research/n83_degree5_structured_fibers_20261129/PROTOCOL.md` and
  `REQUIREMENTS.md` before implementation or measurement.
- Extended the certified cover transfer to factor effective supports through
  degree five, retain repeated factors, norm each irreducible component by its
  complete Frobenius orbit, reconstruct the support and sum the target images.
- Added `n83_degree5_structured_fiber_audit`, which constructs the actual
  two-parameter chart, verifies reconstruction and both norm-sum identities,
  records exact factorization types and complete 2+3 fibers, and compares a
  matched seeded random-label control.
- The dedicated release target passes `cargo check`. The full library test
  target is unavailable in this sparse checkout because unrelated unit tests
  use many omitted `include_str!`/`include_bytes!` fixtures; the new path is
  exercised end to end by the audit binary instead.
- Development slice: scalar 1, all 261,632 `(k0,k1)` pairs, 43,948 type-2+3
  candidates, all 127 labels reached, fiber sizes 285--416, 219--284 occupied
  `k1` slices per label, no affine-line fiber, maximum deterministic first hit
  5,435 candidates, and zero reconstruction/norm/projected-sum failures.
  This is producer-local development evidence, not the registered primary
  result. [pcc:unverified]
- Registered primary completed all 32,965,632 candidates in 1,336,731 ms on
  four shared workers. It found 5,559,012 type-2+3 candidates; every one of
  the 126 classes reached all 127 labels; all reconstruction, norm-sum and
  projected-sum checks passed. `validate.py` independently replayed compact
  denominators, per-class summaries and digests (13/13 groups). [pcc:unverified]
- Derived the quadratic norm coordinates for `g=u^2+s*u+t` and
  `V=A*u+B mod g`. The generic formula passed 43,594/43,594 residue-orbit
  comparisons in a complete class; 354 `t+s^2=0` cases were isolated. Each
  target occupied 220--281 `s` slices and 285--416 quadratic supports.
  [pcc:unverified]
- Added the optimistic free-inverse cost gate. The two-label pair-sum route
  costs `B^2+r/B`, balanced at `r^(2/3)` (54.0 n=83 leading bits), 13.5 bits
  above source rho. A one-large-prime birthday control has the same balance.
- Wrote `RESULTS.md`, `INVERSE_SYSTEM.md`, `COST_MODEL.json` and the exact
  evidence hashes. The registered Prym/ambient/exceptional distributional
  controls remain unrun and are stated as a limitation.
- `cargo check --release --lib` and the dedicated release audit binary pass.
  The focused prose lint reports zero findings. A repository-wide lib test is
  blocked by unrelated sparse-checkout fixture files, and `clippy -D warnings`
  reaches 12 pre-existing unrelated library warnings; neither is represented
  as a passing check for this branch.
- Artifact autofix could not upload the 5,076,969-byte producer certificate
  because the configured AWS access key is invalid. `compact_primary.py`
  removes only the repetitive per-label first-witness vectors, retaining each
  class/arm maximum witness and all count, geometry and digest vectors. The
  resulting 597,687-byte certificate passes policy and replay; both compact
  and full-producer SHA-256 values are pinned in `RESULTS.md`.

## Decisions

- The old `(B/r)^a` model is a null comparison, not a conservative lower bound:
  the 2+3 tuple has a fixed sum and arises from a two-dimensional parameter
  chart.
- The primary arm is not downscaled: all 126 nonidentity transported classes
  and all `512*511` degree-five parameters are required.
- A failed or missing inverse-fiber analysis leaves the route open. Only a
  complete charged route can support rejection or advancement.
- The merged random-label PR and tracking PR remain historical; the completed
  correction is isolated in merged result PR #5672, with policy cleanup in
  draft PR #5677.
- The one-class fiber distribution is broadly similar to its matched random
  control, but this does not cost an algebraic inverse-fiber solver and cannot
  support rejection.
- The ordinary factor-base matrix use is rejected independently of inverse
  cost: it remains `r^(2/3)` even if an exact inverse is free. This does not
  reject a direct algebraic use that avoids pair-sum membership and the
  factor-base matrix.

## Open threads

- Implement a fixed-`s` resultant/root solver only together with a proposed
  direct use that avoids the `r^(2/3)` outer barrier; otherwise the solver
  cannot rescue the screened relation calculus.
- Run the registered Prym-coset, ambient and exceptional controls if a broader
  distributional claim becomes necessary.
- Obtain independent PCC replay before promoting producer-local evidence.
